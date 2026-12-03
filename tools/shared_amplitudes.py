"""Single Python handoff with streamed, shared kernels and lazy graph views.

The executable header exposes the usual mappings. Commented Python blocks hold
the exact expressions, not an external data file. A byte index permits reading
and compiling bounded chunks; the complete expression source is never parsed.
Only scalar multiplication and linear assembly occur when resolving a graph.
"""
from collections import OrderedDict
from collections.abc import Mapping
import hashlib
import json
from pathlib import Path

FORMAT = 'pqcd.simplified_amplitudes.python.v3'
MAGIC = b'# PQCD shared amplitudes v3\n'
PREFIX = b'#| '
CHUNK_BYTES = 64 * 1024


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def is_shared(path):
    with Path(path).open('rb') as handle:
        return handle.readline() == MAGIC


class _Block:
    def __init__(self, owner):
        self.owner, self.pending, self.size, self.chunks = owner, [], 0, []

    def append(self, line):
        encoded = (line + '\n').encode('utf-8')
        if self.size and self.size + len(encoded) > CHUNK_BYTES:
            self.flush()
        self.pending.append(encoded)
        self.size += len(encoded)

    def flush(self):
        if not self.pending:
            return
        source = b''.join(self.pending)
        compile(source, str(self.owner.path), 'exec')
        encoded = b''.join(PREFIX + line for line in source.splitlines(keepends=True))
        start = self.owner.handle.tell()
        self.owner.handle.write(encoded)
        self.chunks.append([start, len(encoded)])
        self.pending, self.size = [], 0

    def finish(self):
        self.flush()
        self.owner.handle.flush()
        return self.chunks


class _Expressions:
    def __init__(self, block):
        self.block, self.memo, self.serial = block, {}, 0

    def emit(self, value):
        from symbolic.engine_api import scalar as sp, NAME
        from .python_artifact import code
        if type(value) is int:
            return 'sp.Integer(' + repr(value) + ')'
        if isinstance(value, sp.MatrixBase):
            return 'sp.Matrix([' + ', '.join('[' + ', '.join(self.emit(value[i, j])
                for j in range(value.cols)) + ']' for i in range(value.rows)) + '])'
        if value in self.memo:
            return self.memo[value]
        args, kind = value.args, type(value).__name__
        if args and kind in ('Add', 'Mul', 'Pow', 'Max', 'Min', 'conjugate',
                             'sin', 'cos', 'tan', 'log', 'exp', 'Abs'):
            rendered = [self.emit(a) for a in args]
            # An n-ary sum may itself have thousands of terms. Bound individual
            # statements too; exact associative constructors retain all terms.
            if kind in ('Add', 'Mul') and len(rendered) > 128:
                while len(rendered) > 128:
                    grouped = []
                    for i in range(0, len(rendered), 128):
                        name = self.assign('sp.' + kind + '(' + ', '.join(rendered[i:i+128]) + ')')
                        grouped.append(name)
                    rendered = grouped
            body = 'sp.' + kind + '(' + ', '.join(rendered) + ')'
        elif NAME == 'native' and kind == 'FunctionSymbol':
            body = 'sp.Function(' + repr(value.get_name()) + ')(' + ', '.join(self.emit(a) for a in args) + ')'
        else:
            body = code(value)
        self.memo[value] = self.assign(body) if args else body
        return self.memo[value]

    def assign(self, body):
        name = '_e' + str(self.serial)
        self.serial += 1
        self.block.append(name + ' = ' + body)
        return name


def _run_chunks(path, chunks):
    from symbolic.engine_api import scalar as sp
    namespace = {'sp': sp}
    with Path(path).open('rb') as handle:
        for start, size in chunks:
            handle.seek(start)
            encoded = handle.read(size)
            lines = encoded.splitlines(keepends=True)
            if any(not line.startswith(PREFIX) for line in lines):
                raise ValueError('Invalid shared-amplitude block')
            source = b''.join(line[len(PREFIX):] for line in lines)
            exec(compile(source, str(path), 'exec'), namespace)
    return namespace['VALUE']


class SharedWriter:
    def __init__(self, path, header):
        self.path = Path(path)
        self.temporary = self.path.with_name(self.path.name + '.incomplete')
        if self.path.exists() or self.temporary.exists():
            raise ValueError('Shared output already exists: ' + str(self.path))
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.handle = self.temporary.open('xb')
        self.index = {'header': None, 'kernels': {}, 'graphs': {}, 'summary': None}
        bootstrap = (MAGIC.decode() + "FORMAT = " + repr(FORMAT) + '\n'
            'from tools.shared_amplitudes import exports as _pqcd_exports\n'
            'globals().update(_pqcd_exports(__file__))\n'
            '# Exact expression blocks below are read on demand.\n')
        compile(bootstrap, str(self.path), 'exec')
        self.handle.write(bootstrap.encode())
        self.index['header'] = self.literal(header)

    def literal(self, value):
        block = _Block(self)
        block.append('VALUE = ' + repr(value))
        return block.finish()

    def kernel(self, family):
        kid = family['id']
        if kid in self.index['kernels']:
            raise ValueError('Independent kernel written twice: ' + kid)
        block, base = _Block(self), None
        emit = _Expressions(block).emit
        block.append('VALUE = {}')
        for key, (obj, record) in family['result'].items():
            # Graph-specific normalization, routing and source records belong
            # to the graph reference. Only chain endpoints are needed here.
            saved = {name: record.get(name, {}) for name in
                     ('open_spinor_chains', 'external_spinors', 'formal_vector_components')}
            if saved != base:
                block.append('_record = ' + repr(saved))
                base = saved
            value = emit(obj['expression'])
            matrices = '{' + ', '.join(repr(n) + ': ' + emit(m)
                for n, m in obj['open_spinor_coefficients'].items()) + '}'
            block.append('VALUE[' + repr(key) + '] = ({"expression": ' + value +
                         ', "open_spinor_coefficients": ' + matrices + '}, _record)')
        self.index['kernels'][kid] = dict(chunks=block.finish(),
            representative_graph=family['graph_id'], representative_branch=family['branch_id'],
            component_count=len(family['result']))

    def load_kernel(self, kid):
        self.handle.flush()
        return _run_chunks(self.temporary, self.index['kernels'][kid]['chunks'])

    def graph(self, gid, record, obj, job):
        if gid in self.index['graphs']:
            raise ValueError('Duplicate graph in shared output: ' + gid)
        block = _Block(self)
        emit = _Expressions(block).emit
        block.append('VALUE = {"record": ' + repr(record) + ', "reference": {}}')
        block.append('_ref = VALUE["reference"]')
        branches = []
        for branch in job['branches']:
            family = branch['family']
            branches.append('{"kernel_id": ' + repr(family['id'] if family else None) +
                ', "branch_id": ' + str(branch['number']) + ', "weight": ' + emit(branch['weight']) + '}')
        block.append('_ref["branches"] = [' + ', '.join(branches) + ']')
        block.append('_ref["shape"] = ' + repr(list(obj['expression'].shape)
            if hasattr(obj['expression'], 'shape') else None))
        block.append('_ref["denominators"] = [' + ', '.join(emit(d) for d in obj['denominators']) + ']')
        block.append('_ref["distribution_products"] = {}')
        for key, part in obj['lcda_components'].items():
            block.append('_ref["distribution_products"][' + repr(key) + '] = ' + emit(part['distribution_product']))
        self.index['graphs'][gid] = block.finish()

    def finish(self, summary):
        from .python_artifact import _register
        self.index['summary'] = self.literal(summary)
        start = self.handle.tell()
        encoded = json.dumps(self.index, ensure_ascii=True, separators=(',', ':')).encode()
        for i in range(0, len(encoded), CHUNK_BYTES):
            self.handle.write(PREFIX + encoded[i:i+CHUNK_BYTES] + b'\n')
        size = self.handle.tell() - start
        self.handle.write(('# PQCD_INDEX ' + str(start) + ' ' + str(size) + '\n').encode())
        self.handle.close()
        self.temporary.rename(self.path)
        _register(self.path, file_digest(self.path))

    def close(self):
        if not self.handle.closed:
            self.handle.close()


class Archive:
    def __init__(self, path):
        from symbolic.engine_api import NAME
        self.path = Path(path)
        with self.path.open('rb') as handle:
            if handle.readline() != MAGIC:
                raise ValueError('Not a shared-amplitude Python file')
            handle.seek(0, 2)
            end = handle.tell()
            handle.seek(max(0, end - 160))
            footer = handle.read().splitlines()[-1].split()
            if len(footer) != 4 or footer[:2] != [b'#', b'PQCD_INDEX']:
                raise ValueError('Shared-amplitude output is incomplete')
            start, size = map(int, footer[2:])
            if start < len(MAGIC) or start + size > end:
                raise ValueError('Invalid shared-amplitude index')
            handle.seek(start)
            self.index = json.loads(b''.join(line[len(PREFIX):].rstrip(b'\n')
                for line in handle.read(size).splitlines(keepends=True)))
        self.header = _run_chunks(self.path, self.index['header'])
        if self.header['SYMBOL_ENGINE'] != NAME:
            raise ValueError('Symbol engine mismatch')
        self.summary = _run_chunks(self.path, self.index['summary'])
        self.kernel_cache, self.graph_cache, self.object_cache = OrderedDict(), OrderedDict(), OrderedDict()

    def _cached(self, cache, key, read):
        if key in cache:
            return cache[key]
        cache.clear()  # Read views keep at most one graph/family materialized.
        value = read()
        cache[key] = value
        return value

    def kernel(self, kid):
        return self._cached(self.kernel_cache, kid,
            lambda: _run_chunks(self.path, self.index['kernels'][kid]['chunks']))

    def graph(self, gid):
        return self._cached(self.graph_cache, gid,
            lambda: _run_chunks(self.path, self.index['graphs'][gid]))

    def object(self, gid):
        return self._cached(self.object_cache, gid, lambda: self._assemble(gid))

    def _assemble(self, gid):
        from symbolic.engine_api import scalar as sp
        saved = self.graph(gid)
        record, ref = saved['record'], saved['reference']
        empty = lambda: sp.zeros(*ref['shape']) if ref['shape'] else sp.S.Zero
        descriptors = record.get('open_spinor_chains', {})
        names = {(tuple(d['free_component']), d['left']['name'], d['right']['name']): name
                 for name, d in descriptors.items()}
        parts = {key: dict(distribution_product=weight, coefficient=empty(),
                 open_spinor_coefficients={name: sp.zeros(4, 4) for name in descriptors})
                 for key, weight in ref['distribution_products'].items()}
        for branch in ref['branches']:
            if branch['kernel_id'] is None:
                continue
            rows = self.kernel(branch['kernel_id'])
            if set(rows) != set(parts):
                raise ValueError('Kernel/graph LCDA inventories differ at ' + gid)
            weight = branch['weight']
            for key, (obj, meta) in rows.items():
                part = parts[key]
                part['coefficient'] += weight * obj['expression']
                for local, matrix in obj['open_spinor_coefficients'].items():
                    d = meta['open_spinor_chains'][local]
                    endpoint = (tuple(d['free_component']), d['left']['name'], d['right']['name'])
                    part['open_spinor_coefficients'][names[endpoint]] += weight * matrix
        total = sum((r['distribution_product'] * r['coefficient'] for r in parts.values()), empty())
        chains = {name: sum((r['distribution_product'] * r['open_spinor_coefficients'][name]
                            for r in parts.values()), sp.zeros(4, 4)) for name in descriptors}
        return dict(expression=total, denominators=ref['denominators'],
                    lcda_components=parts, open_spinor_coefficients=chains)


class View(Mapping):
    """Read-on-demand view; materialize a dict before retaining edited values."""
    def __init__(self, keys, read):
        self.keys_index, self.read = keys, read

    def __iter__(self):
        return iter(self.keys_index)

    def __len__(self):
        return len(self.keys_index)

    def __getitem__(self, key):
        if key not in self.keys_index:
            raise KeyError(key)
        return self.read(key)


def exports(path):
    archive = Archive(path)
    graphs = archive.index['graphs']
    objects = View(graphs, archive.object)
    result = dict(archive.header, FORMAT=FORMAT, HARD_TENSOR_REUSE=archive.summary,
        HARD_TENSORS=View(archive.index['kernels'], archive.kernel),
        GRAPH_RECORDS=View(graphs, lambda gid: archive.graph(gid)['record']),
        GRAPH_REFERENCES=View(graphs, lambda gid: archive.graph(gid)['reference']),
        _SHARED_ARCHIVE=archive, _OBJECTS_VIEW=objects)
    for exported, field in [('AMPLITUDES', 'expression'), ('DENOMINATORS', 'denominators'),
                            ('LCDA_COMPONENTS', 'lcda_components'),
                            ('OPEN_SPINOR_COEFFICIENTS', 'open_spinor_coefficients')]:
        result[exported] = View(graphs, lambda gid, field=field: objects[gid][field])
    return result


def load(path, *, metadata_only=False):
    from .python_artifact import _simplified_record
    fields = exports(path)
    payload = _simplified_record(fields)
    return payload if metadata_only else (payload, fields['_OBJECTS_VIEW'])
