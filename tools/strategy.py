"""Data-only strategy selection and covariant coefficient extraction."""
from copy import deepcopy
import ast
import re
from pathlib import Path
import yaml


def definitions(strategy):
    return strategy['matrix_element_definitions']


def observables(entry):
    return entry['observables']


def decomposed(strategy):
    return definitions(strategy) is not None


def validate_kinematic_bindings(plan, strategy):
    """Check executable basis names/shapes against YAML, without doing algebra.

    Narrative p1/p2 labels are not bindings. Unknown scalar parameters remain
    legal; vector operands must be explicitly declared in the original plan.
    This is preparation input validation, not stage-four coefficient solving.
    """
    if not decomposed(strategy):
        return
    kin = plan.get('kinematics', {})
    vectors = {s['momentum'] for s in kin.get('states', [])}
    vectors.update(p['momentum'] for s in kin.get('states', []) for p in s.get('partons', []))
    vectors.update(v['id'] for v in kin.get('vectors', []))
    expected_shapes = dict(vector=(4, 1), tensor=(4, 4), matrix=(4, 4), scalar=None)
    matrix_functions = {'Identity', 'Gamma5', 'Gamma', 'Sigma'}
    scalar_functions = {'sqrt', 'Sqrt', 'conjugate'}

    for definition in definitions(strategy):
        if definition.get('decomposition_type', 'covariant') != 'covariant':
            continue
        for position, text in enumerate(definition['basis'], 1):
            context = 'interaction ' + definition['interaction'] + ', basis[' + str(position) + '] ' + repr(text)
            unknown = set()

            def fail(reason):
                missing = ('; undeclared vector candidates: ' + ', '.join(sorted(unknown))) if unknown else ''
                raise ValueError('Physical-basis binding error at ' + context + ': ' + reason + missing +
                    '; declared YAML vectors: ' + ', '.join(sorted(vectors)) +
                    '. Use the exact YAML names, or declare aliases in kinematics.vectors; prose does not define them.')

            def vector_arg(node, function):
                if shape(node) != (4, 1):
                    fail(function + ' requires declared four-vector operands')

            def shape(node):
                if isinstance(node, ast.Constant) and type(node.value) is int:
                    return None
                if isinstance(node, ast.Name):
                    if node.id in vectors:
                        return (4, 1)
                    unknown.add(node.id)
                    return None
                if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
                    return shape(node.operand)
                if isinstance(node, ast.BinOp):
                    left, right = shape(node.left), shape(node.right)
                    if isinstance(node.op, (ast.Add, ast.Sub)):
                        if left != right:
                            fail('addition/subtraction mixes scalar and matrix/vector shapes')
                        return left
                    if isinstance(node.op, ast.Mult):
                        if left is None:
                            return right
                        if right is None:
                            return left
                        if left[1] != right[0]:
                            fail('incompatible matrix/vector multiplication')
                        return (left[0], right[1])
                    if isinstance(node.op, ast.Div):
                        if right is not None:
                            fail('division requires a scalar denominator')
                        return left
                    if isinstance(node.op, ast.Pow):
                        if right is not None or (left is not None and left[0] != left[1]):
                            fail('invalid matrix/vector power')
                        return left
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
                    name = node.func.id
                    if name in matrix_functions:
                        return (4, 4)
                    if name == 'Vec':
                        if any(shape(arg) is not None for arg in node.args):
                            fail('Vec requires scalar components')
                        return (len(node.args), 1)
                    if name in ('Slash', 'SpinSum'):
                        if not node.args:
                            fail(name + ' requires a vector')
                        vector_arg(node.args[0], name)
                        return (4, 4)
                    if name in ('Wedge', 'SP', 'Dipole', 'EpsilonVec'):
                        for arg in node.args:
                            vector_arg(arg, name)
                        return {'Wedge': (4, 4), 'SP': None, 'Dipole': (4, 4), 'EpsilonVec': (4, 1)}[name]
                    if name in scalar_functions and len(node.args) == 1:
                        result = shape(node.args[0])
                        if name != 'conjugate' and result is not None:
                            fail(name + ' requires a scalar')
                        return result
                fail('unsupported executable basis expression')

            actual = shape(ast.parse(text.replace('^', '**'), mode='eval').body)
            expected = expected_shapes[definition['current']]
            if actual != expected:
                fail('expected ' + str(expected or 'scalar') + ', got ' + str(actual or 'scalar'))


def load_strategy(path=None):
    value=yaml.safe_load(Path(path).read_text(encoding='utf-8')) if path else {
        'matrix_element_definitions':None,'extraction_method':None}
    return validate_strategy(value)


def validate_strategy(value):
    value=deepcopy(value)
    required={'matrix_element_definitions','extraction_method'}
    if not isinstance(value,dict) or not required <= set(value) or set(value)-required-{'pqcd_reduction'}:
        raise ValueError('策略 requires matrix_element_definitions and extraction_method')
    if 'pqcd_reduction' in value:
        from .pqcd_reduction import configuration
        if value['pqcd_reduction'] is None:
            raise ValueError('pqcd_reduction requires {enabled: true/false}')
        value['pqcd_reduction']=configuration(value['pqcd_reduction'])
    entries,methods=definitions(value),value['extraction_method']
    map_key='observables'
    defs=entries
    if defs is None and methods is None: return value
    if not isinstance(defs,list) or not defs or not isinstance(methods,list) or not methods:
        raise ValueError('Fill both strategy fields, or set both to null')
    for entries in (defs,methods):
        ids=[e.get('interaction') for e in entries if isinstance(e,dict)]
        if len(ids)!=len(entries) or any(not isinstance(i,str) or not i for i in ids) or len(set(ids))!=len(ids):
            raise ValueError('Each strategy entry requires a unique interaction')
    if {e['interaction'] for e in defs}!={e['interaction'] for e in methods}:
        raise ValueError('Definitions and extraction methods must match by interaction')
    # Strategy YAML is a physics-facing document; accept the conventional
    # caret power notation in executable arithmetic and normalize it before
    # the restricted Python AST parser. XOR is not a supported strategy op.
    for entry in defs:
        if isinstance(entry.get('basis'), list):
            entry['basis'] = [x.replace('^', '**') if isinstance(x, str) else x for x in entry['basis']]
        if isinstance(entry.get(map_key), dict):
            entry[map_key] = {k: (v.replace('^', '**') if isinstance(v, str) else v)
                                     for k, v in entry[map_key].items()}
    for entry in defs:
        for key in ('current','matrix_element','decomposition','conventions','basis','coefficients',map_key):
            if not entry.get(key): raise ValueError('Missing matrix-element definition: '+key)
        if entry['current'] not in ('vector','tensor','matrix','scalar'): raise ValueError('Unsupported physical projection representation')
        if not isinstance(entry['basis'],list) or not isinstance(entry['coefficients'],list) or not isinstance(entry[map_key],dict):
            raise ValueError('Use basis/coefficients lists and an observables expression map')
        if any(not isinstance(c, str) or not re.fullmatch('[a-z][a-z0-9_]*', c) for c in entry['coefficients']):
            raise ValueError('Projection coefficient identifiers must be lowercase')
        if len(entry['basis']) != len(entry['coefficients']) or len(set(entry['coefficients'])) != len(entry['coefficients']):
            raise ValueError('Projection basis requires one unique coefficient per element')
        for expression in entry['basis'] + list(entry[map_key].values()):
            if not isinstance(expression, str):
                raise ValueError('Projection expressions must be arithmetic strings')
            try:
                tree = ast.parse(expression, mode='eval')
            except SyntaxError as exc:
                raise ValueError('Invalid executable projection expression: '+expression) from exc
            allowed = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Name, ast.Load,
                       ast.Constant, ast.Call, ast.Add, ast.Sub, ast.Mult, ast.Div,
                       ast.Pow, ast.USub, ast.UAdd)
            if any(not isinstance(node, allowed) for node in ast.walk(tree)):
                raise ValueError('Unsupported projection expression: '+expression)
    for entry in methods:
        if entry.get('method') not in ('gram_projection','tensor_contraction','component_solve','angular_projection','helicity_projection'):
            raise ValueError('Unsupported extraction method')
        if not entry.get('steps') or not entry.get('checks'):
            raise ValueError('Extraction steps and checks are required')
        for field in ('substitutions','numerator_substitutions'):
            conditions=entry.get(field,{})
            if not isinstance(conditions,dict) or any(not isinstance(k,str) or not isinstance(v,(str,int)) for k,v in conditions.items()):
                raise ValueError('Projection substitutions must be an exact arithmetic mapping')
    for definition in defs:
        kind=definition.get('decomposition_type','covariant')
        if kind not in ('covariant','partial_wave','helicity'):
            raise ValueError('Unknown decomposition_type; use covariant, partial_wave or helicity')
        method=next(m for m in methods if m['interaction']==definition['interaction'])
        if kind=='covariant' and method['method'] in ('angular_projection','helicity_projection'):
            raise ValueError('Extraction method does not match decomposition_type')
        if kind=='partial_wave':
            if method['method']!='angular_projection' or not definition.get('angular_variables'):
                raise ValueError('Partial waves require angular_variables and angular_projection; a scalar component solve cannot separate angular functions')
        if kind=='helicity' and method['method']!='helicity_projection':
            raise ValueError('Physical helicity decomposition requires helicity_projection; algebra mode helicity alone does not project external spins')
    return value


def mode(strategy):
    return 'decomposed' if decomposed(strategy) else 'components'


def supported_extraction(strategy):
    return all(e.get('decomposition_type','covariant')=='covariant'
               for e in definitions(strategy) or []) and all(
        e['method'] in ('component_solve','gram_projection','tensor_contraction')
        for e in strategy['extraction_method'] or [])


def configure(spec,strategy):
    """The strategy is authoritative for projection definitions, not the fixture."""
    spec=deepcopy(spec)
    if not decomposed(strategy):return spec
    entries=definitions(strategy); methods={e['interaction']:e for e in strategy['extraction_method']}
    currents={c['id']:c for c in spec['graph_process']['currents']}
    if {e['current'] for e in entries}!=set(currents):
        raise ValueError('Strategy must cover exactly the currents in the calculation input')
    projections={};names=[]
    for entry in entries:
        current=entry['current'];method=methods[entry['interaction']]['method']
        if current not in ('vector','tensor') or method not in ('gram_projection','tensor_contraction','component_solve'):
            raise ValueError('Extraction method is incompatible with current')
        if current in projections:raise ValueError('Duplicate current definition')
        projections[current]={'basis':entry['basis'],'coefficients':entry['coefficients'],'observables':observables(entry)}
        currents[current]['observables']=list(observables(entry))
        names.extend(observables(entry))
    if len(names)!=len(set(names)):raise ValueError('Observable names must be unique')
    spec['process_definitions']['projections']=projections
    spec['process_definitions']['observable_dimensions']={k:0 for k in names}
    spec['observables']=names
    for graph in spec['graphs']:
        if 'observables' in graph:
            graph['observables']=list(projections[graph['current_id']]['observables'])
    return spec


