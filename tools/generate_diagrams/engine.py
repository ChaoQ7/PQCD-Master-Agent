"""Read/write three-part diagram files plus separate physics and bookkeeping."""
from copy import deepcopy
from pathlib import Path

from core_architecture.standard_diagram import KEYS, compile_diagram, fields_for, from_internal
from utils.io_utils import read_json, write_json, sha256

FORMAT = 'cpqcd_endpoint_diagrams.v1'


def read_documents(path):
    """CXZ is a UTF-8 YAML stream, with one three-part document per graph."""
    path = Path(path)
    if path.suffix.lower() in ('.yaml', '.yml', '.cxz'):
        import yaml
        class UniqueLoader(yaml.SafeLoader):
            pass
        def mapping(loader, node, deep=False):
            result = {}
            for k, v in node.value:
                key = loader.construct_object(k, deep=deep)
                if key in result:
                    raise ValueError('Duplicate YAML key: ' + str(key))
                result[key] = loader.construct_object(v, deep=deep)
            return result
        UniqueLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, mapping)
        try:
            documents = list(yaml.load_all(path.read_text(encoding='utf-8'), Loader=UniqueLoader))
        except yaml.YAMLError as exc:
            raise ValueError('Invalid standard diagram YAML: ' + str(exc)) from exc
        if not documents or any(not isinstance(doc, dict) for doc in documents):
            raise ValueError('Diagram input must contain nonempty mapping documents')
        if path.suffix.lower() != '.cxz' and len(documents) != 1:
            raise ValueError('Multiple diagram documents require a .cxz file')
        return documents
    return [read_json(path)]


def read_document(path):
    """Read the first document to dispatch input readers; bundles load all."""
    return read_documents(path)[0]


def write_documents(path, documents):
    path = Path(path)
    if not documents:
        raise ValueError('Cannot write an empty diagram file')
    if path.suffix.lower() in ('.yaml', '.yml', '.cxz'):
        if path.suffix.lower() != '.cxz' and len(documents) != 1:
            raise ValueError('Multiple diagram documents require a .cxz file')
        import yaml
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(yaml.safe_dump_all(documents, allow_unicode=True, sort_keys=False), encoding='utf-8')
    else:
        if len(documents) != 1:
            raise ValueError('Multiple diagram documents require a .cxz file')
        write_json(path, documents[0])


def write_document(path, document):
    write_documents(path, [document])


def sibling(path, name):
    if not isinstance(name, str) or Path(name).name != name or name in ('.', '..'):
        raise ValueError('Diagram inputs must be named sibling files')
    return path.parent / name


def stored_internal_lines(document):
    """Read line identities for Fourier/jet routing, without compiling a graph.

    CXZ endpoint pairs are the persistent line identifiers. Later stages need
    their particle kind and endpoints, not regenerated indices or momenta.
    """
    ports = {}
    for vertex in document['vertices']:
        for component, value in vertex['components'].items():
            kind = component.rstrip("'")
            for port in value['ports']:
                ports[port] = (vertex['id'], kind)
    lines = []
    for rule in document['rules']:
        left, right = rule['lhs'], rule['rhs']
        if rule['status'] != 'active' or left not in ports or right not in ports:
            continue
        a, b = ports[left], ports[right]
        if {a[1], b[1]} == {'F', 'ΔF'}:
            particle, rule_id = 'quark', 'quark_propagator'
        elif a[1] == b[1] == 'B':
            particle, rule_id = 'gluon', 'gluon_propagator'
        else:
            raise ValueError('Unsupported stored internal-line endpoint kinds')
        lines.append({'id': left+'__'+right, 'kind': 'internal',
                      'particle': particle, 'rule_id': rule_id,
                      'endpoints': [left, right], 'vertices': [a[0], b[0]]})
    return lines


def write_bundle(path, graphs, process, *, files=None, source=None):
    """CXZ stores the entire collection; YAML/JSON keep one file per graph.

    Every drawing document still has exactly three top-level sections. The
    manifest contains only physics references and annotations, never old edges.
    """
    from utils.graph_input import manifest_path
    path = Path(path)
    if not graphs:
        raise ValueError('Cannot write an empty standard diagram collection')
    entries, documents, targets = [], [], []
    packed = path.suffix.lower() == '.cxz'
    for i, graph in enumerate(graphs):
        if Path(graph['id']).name != graph['id'] or not graph['id'] or graph['id'] in ('.', '..'):
            raise ValueError('Invalid graph ID for filename')
        target = path if packed or i == 0 else path.with_name(path.stem + '.' + graph['id'] + path.suffix)
        metadata = {k: deepcopy(graph[k]) for k in ('id','topology_id','current_id','prefactor')}
        document = from_internal(graph, process)
        rebuilt = compile_diagram(document, process, metadata)
        for key in ('vertices', 'edges', 'free_indices'):
            old = deepcopy(graph[key])
            if key == 'edges':
                for edge, new in zip(old, rebuilt[key]):
                    if edge['kind'] == 'internal' and 'momentum' not in edge:
                        edge['momentum'] = new['momentum']
            if old != rebuilt[key]:
                raise ValueError('Cannot silently discard inconsistent internal graph ' + key)
        documents.append(document)
        targets.append(target)
        entries.append({'file': target.name, **({'document': i} if packed else {}), **metadata})
    if packed:
        write_documents(path, documents)
    else:
        for target, document in zip(targets, documents):
            write_document(target, document)
    manifest = {'format': FORMAT, 'graph_file': path.name, 'graph_process': deepcopy(process),
                'diagrams': entries, 'files': files or {}}
    if source is not None:
        manifest['source'] = source
    write_json(manifest_path(path), manifest)
    for entry in ([] if packed else entries[1:]):
        local = {**manifest, 'graph_file': entry['file'], 'diagrams': [entry]}
        write_json(manifest_path(path.parent / entry['file']), local)
    return path


def read_bundle(path, *, amplitude_only=False, lcda_paths=None, topology_only=False,
                annotations_only=False):
    """Compile only stored endpoint documents. Never regenerate their edges."""
    from utils.graph_input import manifest_path, _merge, _lcda_paths, GRAPH_KEYS
    path = Path(path)
    manifest_file = manifest_path(path)
    manifest = read_json(manifest_file)
    if manifest.get('format') != FORMAT or manifest.get('graph_file') != path.name:
        raise ValueError('Standard diagram manifest does not match entry file')
    process = manifest['graph_process']
    result = {'momentum_basis': deepcopy(process['momentum_basis']), 'fields': fields_for(process), 'graphs': []}
    paths = [manifest_file]
    annotations, physics_process = {}, None
    roles = () if topology_only else ('physics',) if amplitude_only else ('physics','task_plan','calculation_settings','provenance')
    for role in roles:
        if role not in manifest['files']:
            if role == 'physics':
                raise ValueError('Amplitude calculation requires a companion physics file and LCDA definitions')
            continue
        config = sibling(path, manifest['files'][role])
        paths.append(config)
        part = read_json(config)
        for gid, extra in part.pop('_graph_annotations', {}).items():
            if set(extra) & GRAPH_KEYS:
                raise ValueError('Annotations cannot override graph data')
            _merge(annotations.setdefault(gid, {}), extra)
        if 'graph_process' in part:
            physics_process = part['graph_process']
            if physics_process != process:
                raise ValueError('Manifest process differs from physics process')
        _merge(result, part)
    if not topology_only and physics_process is None:
        raise ValueError('Physics must declare graph_process')
    entries = manifest.get('diagrams', [])
    if not isinstance(entries, list) or not entries:
        raise ValueError('Manifest must list stored diagrams')
    packed = path.suffix.lower() == '.cxz'
    documents = read_documents(path) if packed else None
    if packed and len(documents) != len(entries):
        raise ValueError('CXZ document count does not match the diagram manifest')
    ids, filenames, indices = set(), set(), set()
    for entry in entries:
        expected = {'file','id','topology_id','current_id','prefactor'} | ({'document'} if packed else set())
        if set(entry) != expected:
            raise ValueError('Unexpected fields in diagram manifest annotations')
        if entry['id'] in ids or (not packed and entry['file'] in filenames):
            raise ValueError('Duplicate diagram ID or file')
        if packed:
            index = entry['document']
            if (entry['file'] != path.name or type(index) is not int or
                    not 0 <= index < len(entries) or index in indices):
                raise ValueError('Invalid or duplicate CXZ document reference')
            indices.add(index)
        ids.add(entry['id']); filenames.add(entry['file'])
        file = sibling(path, entry['file'])
        paths.append(file)
        annotation = {k: v for k, v in entry.items() if k not in ('file','document')}
        document = documents[entry['document']] if packed else read_document(file)
        if annotations_only:
            # Read the producer's connections; do not compile or solve them again.
            graph = deepcopy(annotation)
            graph['internal_lines'] = stored_internal_lines(document)
            graph['endpoint_document'] = deepcopy(document)
        else:
            graph = compile_diagram(document, process, annotation)
        _merge(graph, annotations.get(graph['id'], {}))
        result['graphs'].append(graph)
    if path.name not in filenames:
        raise ValueError('Entry file is missing from its diagram manifest')
    if topology_only:
        result['graph_process'] = deepcopy(process)
    else:
        from symbolic.lcda import load_and_attach, companion_path
        lcda = _lcda_paths(path, manifest)
        lcda.extend(Path(p) for p in (lcda_paths or []))
        if lcda:
            result.setdefault('projectors', {})
            result = load_and_attach(result, lcda)
            paths.extend(lcda)
            paths.extend(companion_path(p) for p in lcda if companion_path(p).is_file())
    return result, {str(p.resolve()) if p.parent.resolve() != path.parent.resolve() else p.name: sha256(p)
                    for p in dict.fromkeys(paths)}


def read_for_drawing(path):
    from utils.graph_input import read_spec
    if set(read_document(path)) == KEYS:
        return read_bundle(path, topology_only=True)[0]
    return read_spec(path)
