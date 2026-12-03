"""Single-file Python amplitudes with verified direct or shared exports."""
import ast
import hashlib
import json
from pathlib import Path


def _record_path(path):
    from .common import SANDBOX
    path = Path(path).resolve()
    if not path.is_relative_to(SANDBOX.resolve()):
        return None
    for directory in path.parents:
        if not directory.is_relative_to(SANDBOX.resolve()):
            break
        record = directory / 'execution.json'
        if record.is_file():
            return record
    return path.parent / 'execution.json'


def _register(path, digest):
    record_path = _record_path(path)
    if record_path is None:
        return
    record = json.loads(record_path.read_text(encoding='utf-8')) if record_path.is_file() else {'kind': 'python_artifacts'}
    key = Path(path).resolve().relative_to(record_path.parent).as_posix()
    record.setdefault('artifact_hashes', {})[key] = digest
    temporary = record_path.with_suffix('.tmp')
    temporary.write_text(json.dumps(record, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    temporary.replace(record_path)


def _write_source(path, source):
    path = Path(path)
    compile(source, str(path), 'exec')
    path.write_text(source, encoding='utf-8')
    _register(path, hashlib.sha256(path.read_bytes()).hexdigest())


def _verified_path(path):
    from .common import SANDBOX
    path = Path(path).resolve()
    if not path.is_relative_to(SANDBOX.resolve()):
        raise ValueError('Python handoff must be generated inside runs')
    from .shared_amplitudes import file_digest
    digest = file_digest(path)
    record_path = _record_path(path)
    record = json.loads(record_path.read_text(encoding='utf-8')) if record_path.is_file() else {}
    key = path.relative_to(record_path.parent).as_posix()
    expected = record.get('artifact_hashes', {}).get(key)
    if expected is None:
        # Import old, already generated runs once; new writers do not create
        # or require a companion JSON file.
        legacy_path = path.with_suffix('.json')
        if legacy_path.is_file():
            expected = json.loads(legacy_path.read_text(encoding='utf-8')).get('python_artifact_sha256')
            if expected == digest:
                _register(path, digest)
    if expected is None or expected != digest:
        raise ValueError('Generated Python handoff was modified or has no recorded hash')
    return path


def _verified_source(path):
    path = _verified_path(path)
    return path, path.read_bytes()


def read_payload(path):
    """Read old metadata or adapt the direct Python exports in memory."""
    from .shared_amplitudes import is_shared, load
    if is_shared(path):
        return load(_verified_path(path), metadata_only=True)
    path, source = _verified_source(path)
    fields = {}
    for node in ast.parse(source, filename=str(path)).body:
        if isinstance(node, ast.Assign):
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, TypeError):
                continue
            for target in node.targets:
                if isinstance(target, ast.Name):
                    fields[target.id] = value
    if isinstance(fields.get('PAYLOAD'), dict):
        return fields['PAYLOAD']
    if fields.get('FORMAT') == 'pqcd.simplified_amplitudes.python.v2':
        return _simplified_record(fields)
    return _tensor_record(fields)


def planning_fingerprint(plan):
    """Bind a calculation to YAML content while permitting harmless formatting."""
    source = json.dumps(plan, sort_keys=True, ensure_ascii=False, separators=(',', ':'))
    return hashlib.sha256(source.encode('utf-8')).hexdigest()


def _simplified_record(fields):
    """Adapt direct reduced exports for existing in-memory consumers."""
    return dict(status='simplified', representation='momentum_space_amplitudes',
        source=fields['SOURCE'], input_hashes=fields['SOURCE_HASHES'],
        algebra_backend=fields['ALGEBRA_BACKEND'], algebra_simplified=True,
        matrix_element=fields.get('MATRIX_ELEMENT'),
        pqcd_reduction=fields.get('PQCD_REDUCTION'),
        hard_tensor_reuse=fields.get('HARD_TENSOR_REUSE'),
        amplitudes=[dict(entry, graph_id=gid) for gid, entry in fields['GRAPH_RECORDS'].items()])


def _tensor_record(fields):
    if fields.get('FORMAT') != 'pqcd.amplitudes.python.v2':
        raise ValueError('Unrecognized amplitude Python format')
    entries = []
    for gid, network in fields['AMPLITUDES'].items():
        if network['metadata']['graph_id'] != gid:
            raise ValueError('Amplitude key disagrees with graph ID')
        entries.append(dict(graph_id=gid, expression=network,
            denominators=[dict(rule_id=f['rule_id'], **f['bindings'])
                          for f in network['factors'] if f['rule_id'].endswith('_propagator')],
            internal_momenta=network['metadata']['internal_momenta'],
            routing_residuals=network['metadata']['routing_residuals'],
            normalization=network['metadata']['normalization']))
    return dict(status='generated', representation='momentum_space_tensor_amplitudes',
        algebra_backend=fields['ALGEBRA_BACKEND'], input_hashes=fields['SOURCE_HASHES'],
        hard_kernel_approximations_applied=False, algebra_simplified=False,
        lcda_stage='expanded', dirac_traces_evaluated=False,
        internal_steps=['symbolic_lcda_assembly', 'explicit_lcda_substitution'],
        amplitudes=entries,
        symbolic_amplitudes=[dict(graph_id=gid, expression=n) for gid,n in fields['SYMBOLIC_AMPLITUDES'].items()],
        lcda_expansions=fields['LCDA_EXPANSIONS'],
        matrix_element=fields.get('MATRIX_ELEMENT'),
        pqcd_reduction=fields.get('PQCD_REDUCTION'),
        external_lcda_measure=fields['INTEGRATION_MEASURE'],
        convolutions=[dict(graph_id=gid, expression=n) for gid,n in fields['CONVOLUTIONS'].items()],
        kinematics=fields['KINEMATICS'], plan_fingerprint=fields['PLAN_FINGERPRINT'])


def read_stage_input(plan_path, amplitude_path):
    """Stage three's file inputs are the original YAML and stage-two Python."""
    from .common import _safe
    import yaml
    plan = yaml.safe_load(_safe(str(plan_path)).read_text(encoding='utf-8'))
    if not isinstance(plan, dict) or 'kinematics' not in plan or 'interaction' not in plan:
        raise ValueError('Expected the original planning YAML')
    record = read_payload(amplitude_path)
    expected = record.get('plan_fingerprint')
    if expected is None or expected != planning_fingerprint(plan):
        raise ValueError('Planning YAML does not match the amplitude Python; regenerate stage two')
    return record


def code(value):
    from symbolic.engine_api import scalar as sp, NAME
    if isinstance(value, sp.MatrixBase):
        return 'sp.Matrix([' + ', '.join('[' + ', '.join(code(value[i,j]) for j in range(value.cols)) + ']' for i in range(value.rows)) + '])'
    # N-ary constructors also avoid a left-deep AST for long printed sums.
    if NAME == 'native':
        class Constructors(ast.NodeTransformer):
            def visit_Name(self, node):
                return ast.Attribute(ast.Name('sp', ast.Load()), node.id, ast.Load())
            def visit_Constant(self, node):
                # Native Complex prints rational real/imaginary parts as
                # arithmetic; Python integer division must not introduce floats.
                if type(node.value) is int:
                    return ast.Call(ast.Attribute(ast.Name('sp', ast.Load()), 'Integer', ast.Load()), [node], [])
                return node
        tree = Constructors().visit(ast.parse(sp.srepr(value), mode='eval'))
        return ast.unparse(ast.fix_missing_locations(tree))
    return 'sp.sympify(' + repr(sp.srepr(value.doit())) + ')' 


def write_artifact(path, payload, objects):
    from symbolic.engine_api import NAME
    path = Path(path)
    lines = ['# Generated symbolic handoff. Do not edit.',
             'from symbolic.engine_api import scalar as sp, NAME',
             'assert NAME == ' + repr(NAME) + ', "Symbol engine mismatch"',
             'PAYLOAD = ' + repr(payload), 'OBJECTS = {}']
    for gid, entry in objects.items():
        lines.append('OBJECTS[' + repr(gid) + '] = {"expression": ' + code(entry['expression']) + ', "denominators": [' + ', '.join(code(x) for x in entry['denominators']) + ']}')
    source = '\n'.join(lines) + '\n'
    _write_source(path, source)


def write_simplified_artifact(path, record, objects):
    """Stage three exports the actual expressions and denominators directly."""
    from symbolic.engine_api import NAME
    entries = record['amplitudes']
    ids = [entry['graph_id'] for entry in entries]
    if len(set(ids)) != len(ids) or set(ids) != set(objects):
        raise ValueError('Simplified graph records and calculation objects differ')
    graph_records = {entry['graph_id']: {key: value for key, value in entry.items()
                     if key not in ('graph_id', 'simplified')} for entry in entries}
    fields = dict(FORMAT='pqcd.simplified_amplitudes.python.v2',
        ALGEBRA_BACKEND=record['algebra_backend'], SOURCE=record['source'],
        SOURCE_HASHES=record['input_hashes'], GRAPH_RECORDS=graph_records)
    fields['MATRIX_ELEMENT']=record.get('matrix_element')
    fields['HARD_TENSOR_REUSE']=record.get('hard_tensor_reuse')
    lines = ['# Generated simplified amplitudes. Do not edit.',
        'from symbolic.engine_api import scalar as sp, NAME',
        'assert NAME == ' + repr(NAME) + ', "Symbol engine mismatch"',
        *[key + ' = ' + repr(value) for key, value in fields.items()],
        'AMPLITUDES = {}', 'DENOMINATORS = {}', 'OPEN_SPINOR_COEFFICIENTS = {}', 'LCDA_COMPONENTS = {}']
    from symbolic.engine_api import scalar as sp
    serial = 0
    memo = {}
    def emit(value):
        """Write shared subexpressions once; preserve exact engine objects."""
        nonlocal serial
        if isinstance(value, sp.MatrixBase):
            return 'sp.Matrix(['+', '.join('['+', '.join(emit(value[i,j]) for j in range(value.cols))+']'
                                          for i in range(value.rows))+'])'
        if value in memo:
            return memo[value]
        args=value.args
        kind=type(value).__name__
        if args and kind in ('Add','Mul','Pow','Max','Min','conjugate','sin','cos','tan','log','exp','Abs'):
            body='sp.'+kind+'('+', '.join(emit(a) for a in args)+')'
        elif NAME=='native' and kind=='FunctionSymbol':
            body='sp.Function('+repr(value.get_name())+')('+', '.join(emit(a) for a in args)+')'
        else:
            body=code(value)
        if args:
            name='_lcda_expr_'+str(serial);serial+=1
            lines.append(name+' = '+body)
            memo[value]=name
        else:
            memo[value]=body
        return memo[value]
    for gid in ids:
        memo.clear()
        entry = objects[gid]
        lines.append('DENOMINATORS[' + repr(gid) + '] = [' +
                     ', '.join(emit(value) for value in entry['denominators']) + ']')
        chains=entry.get('open_spinor_coefficients',{})
        parts = entry.get('lcda_components', {})
        lines.append('LCDA_COMPONENTS[' + repr(gid) + '] = {}')
        for key, part in parts.items():
            matrices = '{' + ', '.join(repr(name)+': '+emit(value)
                for name,value in part['open_spinor_coefficients'].items()) + '}'
            lines.append('LCDA_COMPONENTS['+repr(gid)+']['+repr(key)+'] = {"distribution_product": '+emit(part['distribution_product'])+
                ', "coefficient": '+emit(part['coefficient'])+', "open_spinor_coefficients": '+matrices+'}')
        if parts:
            # Direct rows are the stored calculation. Derive the public totals
            # by linear addition on import instead of printing them repeatedly.
            value=entry['expression']
            zero=('sp.zeros('+str(value.rows)+', '+str(value.cols)+')'
                  if isinstance(value,sp.MatrixBase) else 'sp.Integer(0)')
            rows='LCDA_COMPONENTS['+repr(gid)+'].values()'
            lines.append('AMPLITUDES['+repr(gid)+'] = sum((row["distribution_product"] * row["coefficient"] for row in '+rows+'), '+zero+')')
            matrices=[]
            for name,matrix in chains.items():
                matrices.append(repr(name)+': sum((row["distribution_product"] * row["open_spinor_coefficients"]['+repr(name)+'] for row in '+rows+'), sp.zeros('+str(matrix.rows)+', '+str(matrix.cols)+'))')
            lines.append('OPEN_SPINOR_COEFFICIENTS['+repr(gid)+'] = {'+', '.join(matrices)+'}')
        else:
            lines.append('AMPLITUDES['+repr(gid)+'] = '+emit(entry['expression']))
            lines.append('OPEN_SPINOR_COEFFICIENTS['+repr(gid)+'] = {'+
                         ', '.join(repr(key)+': '+emit(value) for key,value in chains.items())+'}')
    _write_source(path, '\n'.join(lines) + '\n')


def load_artifact(path):
    from .shared_amplitudes import is_shared, load
    if is_shared(path):
        return load(_verified_path(path))
    path, source = _verified_source(path)
    namespace = {'__file__': str(path), '__name__': '__pqcd_artifact__'}
    exec(compile(source, str(path), 'exec'), namespace)
    if namespace.get('FORMAT') == 'pqcd.amplitudes.python.v2':
        return _tensor_record(namespace), {gid: {'expression': network}
            for gid, network in namespace['AMPLITUDES'].items()}
    if namespace.get('FORMAT') == 'pqcd.simplified_amplitudes.python.v2':
        amplitudes, denominators = namespace['AMPLITUDES'], namespace['DENOMINATORS']
        if set(amplitudes) != set(denominators) or set(amplitudes) != set(namespace['GRAPH_RECORDS']):
            raise ValueError('Simplified amplitude and denominator graph sets differ')
        return _simplified_record(namespace), {gid: dict(expression=value, denominators=denominators[gid],
            open_spinor_coefficients=namespace.get('OPEN_SPINOR_COEFFICIENTS',{}).get(gid,{}),
            lcda_components=namespace.get('LCDA_COMPONENTS',{}).get(gid,{}))
                                               for gid, value in amplitudes.items()}
    return namespace['PAYLOAD'], namespace['OBJECTS']


def write_tensor_artifact(path,payload):
    """One Python file with direct amplitude exports and resolved kinematics."""
    from symbolic.engine_api import NAME
    path=Path(path)
    fields = dict(FORMAT='pqcd.amplitudes.python.v2',
        ALGEBRA_BACKEND=payload.get('algebra_backend', 'general'), SOURCE_HASHES=payload.get('input_hashes', {}),
        PLAN_FINGERPRINT=payload.get('plan_fingerprint'), KINEMATICS=payload.get('kinematics'),
        MATRIX_ELEMENT=payload.get('matrix_element'),
        PQCD_REDUCTION=payload.get('pqcd_reduction'),
        AMPLITUDES={e['graph_id']: e['expression'] for e in payload['amplitudes']},
        SYMBOLIC_AMPLITUDES={e['graph_id']: e['expression'] for e in payload.get('symbolic_amplitudes', [])},
        LCDA_EXPANSIONS=payload.get('lcda_expansions', {}),
        INTEGRATION_MEASURE=payload.get('external_lcda_measure'),
        CONVOLUTIONS={e['graph_id']: e['expression'] for e in payload.get('convolutions', [])})
    source='\n'.join([
        '# Generated finite tensor contractions. Do not edit.',
        'from tools.tensor_amplitude import evaluate',
        'from symbolic.engine_api import NAME',
        'assert NAME == ' + repr(NAME) + ', "Symbol engine mismatch"',
        *[key+' = '+repr(value) for key,value in fields.items()],
        'def contract(graph_id, values):',
        '    return evaluate(AMPLITUDES[graph_id], values)',
        'def convolution_point(point, values):',
        '    from tools.convolution_measure import bind_point',
        '    if INTEGRATION_MEASURE is None: raise ValueError("No external LCDA measure")',
        '    return bind_point(INTEGRATION_MEASURE, point, values)',
        '',
    ])
    _write_source(path, source)
