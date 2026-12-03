"""Store graphs separately from physics, planning, later settings and provenance.

The in-memory workflow contract stays unchanged. A split input is losslessly
reassembled at that boundary; standalone amplitudes read only graphs + physics.
"""
from copy import deepcopy
from pathlib import Path

from .io_utils import read_json, write_json, sha256


REPRESENTATION = 'channel_graph_set'
PHYSICS_KEYS = {
    'backend_profile', 'convention_lock', 'metric', 'light_cone', 'kinematics',
    'partons', 'projectors', 'currents', 'color', 'external_state_convention',
    'lcda_phases', 'da_normalizations', 'normalization_ownership', 'graph_process',
    'unresolved',
}
SETTINGS_KEYS = {'precision_matrix', 'approximations', 'evolution_scheme',
                 'numerical_settings', 'integration_settings'}
PROVENANCE_KEYS = {'graph_generation', 'source_provenance', 'review_required',
                   'resolved_draft_items', 'graph_note', 'projector_notes'}
DEFINITION_PHYSICS = {'version', 'symbols', 'functions', 'derived', 'vectors',
                      'epsilon', 'coupling', 'field_order', 'phase_convention'}
DEFINITION_PLAN = {'projections', 'observable_dimensions'}
DEFINITION_CHECKS = {'validation_samples', 'identities'}
GRAPH_KEYS = {'id', 'topology_id', 'current_id', 'vertices', 'edges',
              'free_indices', 'prefactor'}


def split_spec(spec):
    """Partition without changing values or inventing any physical input."""
    docs = {name: {} for name in ('physics', 'task_plan', 'calculation_settings', 'provenance')}
    graph = {'representation': REPRESENTATION}
    for key, value in deepcopy(spec).items():
        if key in ('fields', 'momentum_basis'):
            graph[key] = value
        elif key == 'graphs':
            graph[key] = []
            for entry in value:
                graph[key].append({k: v for k, v in entry.items() if k in GRAPH_KEYS})
                for k, v in entry.items():
                    if k not in GRAPH_KEYS:
                        role = 'task_plan' if k == 'observables' else 'provenance'
                        docs[role].setdefault('_graph_annotations', {}).setdefault(entry['id'], {})[k] = v
        elif key == 'process_definitions':
            if not value:
                docs['physics'][key] = {}
            for k, v in value.items():
                role = ('physics' if k in DEFINITION_PHYSICS else 'task_plan' if k in DEFINITION_PLAN
                        else 'provenance' if k in DEFINITION_CHECKS else 'calculation_settings')
                docs[role].setdefault(key, {})[k] = v
        else:
            role = ('physics' if key in PHYSICS_KEYS else 'calculation_settings' if key in SETTINGS_KEYS
                    else 'provenance' if key in PROVENANCE_KEYS else 'task_plan')
            docs[role][key] = value
    for key, field in (('convention_lock', 'fourier_convention'), ('normalization_ownership', 'fourier')):
        values = docs['physics'].get(key, {})
        if field in values:
            docs['calculation_settings'].setdefault(key, {})[field] = values.pop(field)
    return graph, docs


def manifest_path(path):
    return Path(path).with_suffix('.inputs.json')


def write_graph_input(path, spec, *, source=None, standard=True):
    """Write one graph entry point and its named sibling configuration files."""
    path = Path(path)
    graph, docs = split_spec(spec)
    files = {role: path.stem + '.' + role + '.json' for role in docs}
    lcda_name = None
    if spec.get('projectors') and spec.get('graph_process'):
        # Authoritative LCDA projectors are external to the diagram and physics
        # document. Their existing definitions and normalization stay exact.
        from symbolic.lcda_cq import export
        records, bindings = export(spec)
        lcda_name = path.stem + '.lcda.cq'
        write_json(path.parent / lcda_name, records)
        docs['physics'].pop('projectors')
        docs['physics']['projectors'] = {}
        docs['physics']['_lcda_bindings'] = bindings
    for role, document in docs.items():
        write_json(path.parent / files[role], document)
    if standard and spec.get('graph_process') and spec.get('graphs'):
        from .diagram_input import write_bundle
        result = write_bundle(path, spec['graphs'], spec['graph_process'], files=files, source=source)
        if lcda_name:
            manifest_files = [manifest_path(path)]
            manifest = read_json(manifest_files[0])
            if path.suffix.lower() != '.cxz':
                manifest_files.extend(manifest_path(path.parent / entry['file']) for entry in manifest['diagrams'][1:])
            for manifest_file in manifest_files:
                document = read_json(manifest_file)
                document['lcda'] = [lcda_name]
                write_json(manifest_file, document)
        return result
    manifest = {'format': 'cpqcd_graph_input', 'graph_file': path.name, 'files': files}
    if lcda_name:
        manifest['lcda'] = [lcda_name]
    if source is not None:
        manifest['source'] = source
    write_json(manifest_path(path), manifest)
    write_json(path, graph)
    return path


def _read_manifest(path):
    manifest = read_json(manifest_path(path))
    if manifest.get('format') != 'cpqcd_graph_input' or manifest.get('graph_file') != path.name:
        raise ValueError('Graph input manifest does not match the selected file')
    return manifest


def _sibling(path, manifest, role):
    name = manifest['files'][role]
    if not isinstance(name, str) or Path(name).name != name or name in ('.', '..'):
        raise ValueError('Configuration must be a named sibling of the graph file')
    return path.parent / name


def _graph_data(document):
    if set(document) - {'representation', 'graphs', 'fields', 'momentum_basis'}:
        raise ValueError('Graph file may contain only graphs, fields and momentum_basis')
    if document.get('representation') != REPRESENTATION:
        raise ValueError('Expected channel_graph_set')
    for graph in document.get('graphs', []):
        if set(graph) - GRAPH_KEYS:
            raise ValueError('Non-graph data found in graph entry: ' + str(graph.get('id')))
    return {k: deepcopy(v) for k, v in document.items() if k != 'representation'}


def _merge(target, source):
    for key, value in source.items():
        if key in target:
            if isinstance(target[key], dict) and isinstance(value, dict):
                _merge(target[key], value)
            else:
                raise ValueError('Duplicate input definition: ' + key)
        else:
            target[key] = deepcopy(value)


def _lcda_paths(path, manifest):
    """Resolve LCDA files from the task directory or project resources."""
    names = manifest.get('lcda', manifest.get('files', {}).get('lcda', []))
    if isinstance(names, str):
        names = [names]
    if not isinstance(names, list):
        raise ValueError('Manifest lcda entry must be a file name or list of file names')
    root = Path(__file__).resolve().parents[2]
    paths = []
    for name in names:
        if not isinstance(name, str) or not name.strip():
            raise ValueError('LCDA file names must be nonempty strings')
        candidate = Path(name)
        resolved = (root / candidate if not candidate.is_absolute() and
                    (candidate.parts and candidate.parts[0] == 'resources')
                    else path.parent / candidate).resolve()
        if root not in resolved.parents and path.parent.resolve() not in resolved.parents:
            raise ValueError('LCDA file must stay inside the project or task input directory')
        paths.append(resolved)
    return paths


def read_spec(path, *, lcda_paths=None, convolution_only=False):
    """Accept both historical monolithic input and new split input."""
    path = Path(path)
    if manifest_path(path).is_file():
        manifest = read_json(manifest_path(path))
        if manifest.get('planning_yaml'):
            raise ValueError('Compiled current graph inputs are retired; regenerate endpoints from the original planning YAML')
    from .diagram_input import read_document, read_bundle
    from core_architecture.standard_diagram import KEYS
    document = read_document(path)
    if isinstance(document, dict) and set(document) == KEYS:
        return read_bundle(path, lcda_paths=lcda_paths, annotations_only=convolution_only)[0]
    if document.get('representation') != REPRESENTATION:
        if lcda_paths:
            from symbolic.lcda import load_and_attach
            return load_and_attach(document, [Path(p) for p in lcda_paths])
        return document
    result = _graph_data(document)
    manifest = _read_manifest(path)
    by_id = {g['id']: g for g in result.get('graphs', [])}
    for role in ('physics', 'task_plan', 'calculation_settings', 'provenance'):
        part = read_json(_sibling(path, manifest, role))
        annotations = part.pop('_graph_annotations', {})
        _merge(result, part)
        for graph_id, extra in annotations.items():
            if graph_id not in by_id:
                raise ValueError('Annotation references missing graph: ' + graph_id)
            if set(extra) & GRAPH_KEYS:
                raise ValueError('Annotations cannot override graph data')
            _merge(by_id[graph_id], extra)
    from symbolic.lcda import load_and_attach
    paths = _lcda_paths(path, manifest)
    if lcda_paths:
        paths.extend(Path(p) for p in lcda_paths)
    if paths:
        result = load_and_attach(result, paths)
    return result


def read_amplitude_input(path):
    """Build from the original plan and stored graphs; legacy readers remain for existing artifacts."""
    path = Path(path)
    if manifest_path(path).is_file():
        manifest = read_json(manifest_path(path))
        if manifest.get('planning_yaml'):
            raise ValueError('Compiled current graph inputs are retired; regenerate endpoints from the original planning YAML')
    from .diagram_input import read_document, read_bundle
    from core_architecture.standard_diagram import KEYS
    document = read_document(path)
    if isinstance(document, dict) and set(document) == KEYS:
        return read_bundle(path, amplitude_only=True)
    result = _graph_data(document)
    manifest = _read_manifest(path)
    physics_path = _sibling(path, manifest, 'physics')
    _merge(result, read_json(physics_path))
    from symbolic.lcda import load_and_attach, companion_path
    lcda_paths = _lcda_paths(path, manifest)
    if lcda_paths:
        result = load_and_attach(result, lcda_paths)
    companions = [companion_path(p) for p in lcda_paths if companion_path(p).is_file()]
    hashes = {p.name: sha256(p) for p in (path, manifest_path(path), physics_path, *lcda_paths, *companions)}
    return result, hashes


def main():
    import argparse
    parser = argparse.ArgumentParser(description='Split an actual calculation input into graphs and sibling definitions')
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.resolve() == args.input.resolve() or args.output.exists():
        parser.error('Choose a new output file; preserve the original input')
    write_graph_input(args.output, read_spec(args.input),
                      source={'path': str(args.input.resolve()), 'sha256': sha256(args.input)})
    print(args.output.resolve())


if __name__ == '__main__':
    main()
