"""CQ records and a restricted Python-expression compiler for LCDA projectors.

CQ is UTF-8 JSON containing a list of external states. Expressions are data:
they are parsed into the existing algebra trees, never evaluated as Python.
The legacy matrix adapter consumes mesons. Three-quark planned graphs use
tools.baryon_projector to compile paired open-index CQ structures.
"""
from copy import deepcopy
import ast
import json
from pathlib import Path
import re


FIELDS = {'name', 'type', 'state', 'normalization', 'source'}
DEFINITION_FIELDS = {'color', 'matrix_element', 'definitions', 'field_convention',
                     'momentum_fractions', 'charge_conjugation', 'reference_vectors',
                     'p_wave_polarizations'}
FUNCTIONS = {'GA', 'GS', 'SP', 'Sigma', 'Sqrt', 'Exp', 'EpsilonGamma'}


def term_group(key):
    return key == 'twist-unclassified' or re.fullmatch(r'twist-[1-9][0-9]*', key) is not None


def term_group_order(key):
    return (1, 0) if key == 'twist-unclassified' else (0, int(key[6:]))


def expression_tree(expression):
    """Validate Python syntax; reject executable constructs and unknown calls."""
    if not isinstance(expression, str) or not expression.strip() or len(expression) > 16000:
        raise ValueError('CQ expression must be a nonempty short string')
    try:
        tree = ast.parse(expression, mode='eval').body
    except (SyntaxError, RecursionError) as exc:
        raise ValueError('Invalid CQ Python expression: ' + expression) from exc
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and node.id.startswith('_'):
            raise ValueError('Private names are not CQ expressions')
        if (isinstance(node, ast.Name) and node.id not in
                {'I', 'E', 'Pi', 'Infinity', 'Identity4'} and not node.id.islower()
                and not any(isinstance(call, ast.Call) and call.func is node for call in ast.walk(tree))):
            raise ValueError('CQ symbol names must be lowercase: ' + node.id)
        if isinstance(node, ast.Attribute) and node.attr != 'T':
            raise ValueError('Only matrix transpose .T is allowed in CQ')
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.keywords:
                raise ValueError('CQ calls require a simple function name and positional arguments')
            if not node.func.id[:1].isupper():
                raise ValueError('CQ function names must start uppercase: ' + node.func.id)
            # Scalar DA function names are declared by the task, not executed.
            if node.func.id not in FUNCTIONS and not re.fullmatch('[A-Za-z][A-Za-z0-9_]*', node.func.id):
                raise ValueError('Invalid CQ function name')
            if node.func.id in {'eval', 'exec', 'open', 'compile', 'getattr', 'setattr', 'globals', 'locals', 'input'}:
                raise ValueError('Executable calls are not CQ expressions')
        if isinstance(node, ast.Constant) and type(node.value) is not int:
            raise ValueError('CQ expressions use integers and exact rational arithmetic')
        if not isinstance(node, (ast.Name, ast.Load, ast.Constant, ast.UnaryOp, ast.UAdd, ast.USub,
                                 ast.BinOp, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow,
                                 ast.Call, ast.Attribute, ast.Subscript, ast.Tuple)):
            raise ValueError('Unsupported CQ expression syntax: ' + type(node).__name__)
    return tree


def validate(records):
    if not isinstance(records, list) or not records:
        raise ValueError('CQ must contain a nonempty array of external-state records')
    names = set()
    for record in records:
        if not isinstance(record, dict) or not FIELDS <= set(record):
            raise ValueError('CQ state requires name, type, state, normalization and source')
        if any(not isinstance(record[k], str) for k in FIELDS):
            raise ValueError('CQ metadata and normalization must be strings')
        if not record['name'] or record['name'] in names or not record['type']:
            raise ValueError('CQ state names must be nonempty and unique')
        names.add(record['name'])
        if record['state'] not in ('initial', 'final'):
            raise ValueError('CQ state must be initial or final')
        expression_tree(record['normalization'])
        twists = []
        for key, terms in record.items():
            if key in FIELDS or key in DEFINITION_FIELDS:
                continue
            if not term_group(key):
                raise ValueError('Unknown CQ field: ' + key)
            twists.append(key)
            if not isinstance(terms, list) or not terms:
                raise ValueError('Each CQ term group must contain a nonempty term array')
            for term in terms:
                if 'baryon' in record['type']:
                    if not isinstance(term, dict) or len(term) != 2:
                        raise ValueError('Baryon CQ terms require two indexed spinor factors')
                    for group, formula in term.items():
                        if not re.fullmatch(r'(alpha|beta|gamma)(-(alpha|beta|gamma))*', group):
                            raise ValueError('Invalid baryon spinor-index group')
                        expression_tree(formula)
                else:
                    expression_tree(term)
        if not twists:
            raise ValueError('CQ state must provide at least one explicit term group')
        if 'p_wave_polarizations' in record:
            groups = record['p_wave_polarizations']
            if (record['type'] != 'P-wave two-meson' or not isinstance(groups, dict)
                    or groups.keys() != {'L', 'T'}
                    or any(not isinstance(group, list) or not group
                           or any(not isinstance(name, str) or not name.isidentifier() for name in group)
                           for group in groups.values())):
                raise ValueError('P-wave CQ polarization metadata requires nonempty L and T distribution lists')
            tagged = groups['L'] + groups['T']
            distributions = {node.id for twist in twists for term in record[twist]
                             for node in ast.walk(expression_tree(term))
                             if isinstance(node, ast.Name) and node.id.startswith(('phi_', 'psi_'))}
            if len(set(tagged)) != len(tagged) or set(tagged) != distributions:
                raise ValueError('P-wave CQ polarization metadata must classify each distribution exactly once')
        definitions=record.get('definitions',{})
        for name,text in definitions.items():
            if not name.isidentifier():raise ValueError('CQ definition needs a symbol name')
            expression_tree(text)
        dependencies={name:{n.id for n in ast.walk(expression_tree(text)) if isinstance(n,ast.Name)} & definitions.keys() for name,text in definitions.items()}
        while dependencies:
            ready={name for name,refs in dependencies.items() if not refs}
            if not ready:raise ValueError('Cyclic CQ matrix definitions: '+', '.join(dependencies))
            dependencies={name:refs-ready for name,refs in dependencies.items() if name not in ready}
        if 'matrix_element' in record:
            definition = record['matrix_element']
            if not isinstance(definition, dict) or not isinstance(definition.get('prefactor'), str):
                raise ValueError('CQ matrix_element requires a definition and prefactor')
            expression_tree(definition['prefactor'])
        if 'reference_vectors' in record:
            from tools.reference_vectors import validate_definition
            validate_definition(record['reference_vectors'])
        _validate_field_conventions(record)
    return deepcopy(records)


def _validate_field_conventions(record):
    """Validate definition data only; no automatic C or argument conversion."""
    keys = {'field_convention', 'momentum_fractions', 'charge_conjugation'}
    if not keys & record.keys():
        return  # Task-local CQ files may contain only the explicit projector.
    if not keys <= record.keys():
        raise ValueError('CQ field, fraction and C definitions must be supplied together')
    fields = record['field_convention']['fields']
    slots = [f['slot'] for f in fields]
    indices = [f['spinor_index'] for f in fields]
    expected = 3 if 'baryon' in record['type'] else 2
    if (len(slots) != expected or len(set(slots)) != expected or
            len(set(indices)) != expected):
        raise ValueError('CQ field definitions require unique ordered field and spinor slots')
    for f in fields:
        if f['field'] not in ('q', 'bar_q'):
            raise ValueError('CQ field kind must be q or bar_q')
        parton = ('quark' if (f['field'] == 'q') == (record['state'] == 'initial')
                  else 'antiquark')
        if f['external_parton'] != parton:
            raise ValueError('CQ field/parton assignment disagrees with bra/ket orientation')
    fractions = record['momentum_fractions']['field_fractions']
    maps = record['charge_conjugation']['field_maps']
    if [f['field_slot'] for f in fractions] != slots or [m['slot'] for m in maps] != slots:
        raise ValueError('CQ fractions and C maps must cover the ordered field slots exactly')
    for f, fraction, mapping in zip(fields, fractions, maps):
        expression_tree(fraction['expression'])
        if fraction['parton'] != f['external_parton'] or fraction['flavor'] != f['flavor']:
            raise ValueError('CQ fraction owner disagrees with its field slot')
        target = 'bar_q' if f['field'] == 'q' else 'q'
        target_parton = 'antiquark' if f['external_parton'] == 'quark' else 'quark'
        if (mapping['target_field'] != target or mapping['position'] != f['position'] or
                mapping['color_index'] != f['color_index'] or mapping['flavor'] != f['flavor'] or
                mapping['target_parton'] != target_parton):
            raise ValueError('CQ field-preserving C map changes a position, flavor or color slot')
        forward, inverse = (('C', 'C_inverse') if f['field'] == 'q'
                            else ('-(C_inverse).T', '-C.T'))
        if mapping['forward_spinor_matrix'] != forward or mapping['inverse_spinor_matrix'] != inverse:
            raise ValueError('CQ field C matrices disagree with the declared Dirac convention')
    if record['charge_conjugation']['field_permutation'] != list(range(expected)):
        raise ValueError('CQ field-preserving C definition cannot also permute the fields')
    chart = record['momentum_fractions']['charge_conjugation_same_slots']
    variables = record['momentum_fractions']['variables']
    if chart != {v: v for v in variables}:
        raise ValueError('CQ field-preserving C definition cannot also reflect fractions')
    if record['charge_conjugation']['complex_conjugate_scalars'] is not False:
        raise ValueError('Unitary CQ charge conjugation must not conjugate scalar coefficients')


def read_records(path):
    path = Path(path)
    if path.suffix.lower() != '.cq':
        raise ValueError('LCDA files must use .cq; the old JSON LCDA format is retired')
    def unique(pairs):
        value = {}
        for key, item in pairs:
            if key in value:
                raise ValueError('Duplicate CQ key; use a term array: ' + key)
            value[key] = item
        return value
    return validate(json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=unique))


def compile_expression(expression, aliases=None):
    """Compile meson expressions into the existing fixed-engine algebra AST."""
    aliases = aliases or {}
    def visit(node):
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            name = aliases.get(node.id, node.id)
            if not isinstance(name, str) or not name.isidentifier() or name.startswith('_'):
                raise ValueError('CQ symbol bindings must name declared task objects')
            return {'op': 'Identity', 'args': []} if name == 'Identity4' else {'op': 'Symbol', 'name': name}
        if isinstance(node, ast.UnaryOp):
            value = visit(node.operand)
            if isinstance(node.op, ast.UAdd):
                return value
            return -value if type(value) is int else {'op': 'Times', 'args': [-1, value]}
        if isinstance(node, ast.Attribute) and node.attr == 'T':
            return {'op': 'Transpose', 'args': [visit(node.value)]}
        if isinstance(node, ast.BinOp):
            a, b = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add): return {'op': 'Plus', 'args': [a, b]}
            if isinstance(node.op, ast.Sub): return {'op': 'Plus', 'args': [a, {'op': 'Times', 'args': [-1, b]}]}
            if isinstance(node.op, ast.Mult): return {'op': 'Times', 'args': [a, b]}
            if isinstance(node.op, ast.Div): return {'op': 'Times', 'args': [a, {'op': 'Power', 'args': [b, -1]}]}
            if isinstance(node.op, ast.Pow): return {'op': 'Power', 'args': [a, b]}
        if isinstance(node, ast.Call):
            name = node.func.id
            if name == 'GS' and len(node.args) == 1:
                return {'op': 'Slash', 'args': [visit(node.args[0])]}
            if name == 'GA' and len(node.args) == 1 and isinstance(node.args[0], ast.Constant) and node.args[0].value == 5:
                return {'op': 'Gamma5', 'args': []}
            if name in ('GA','Sigma','EpsilonGamma'):
                return {'op': {'GA':'Gamma'}.get(name,name), 'args':[visit(a) for a in node.args]}
            if name == 'Sqrt' and len(node.args) == 1:
                return {'op': 'Power', 'args': [visit(node.args[0]), '1/2']}
            # Scalar functions go through Expressions.read's declared whitelist.
            if name in ('SP', 'Exp') or name not in FUNCTIONS:
                if any(isinstance(n, (ast.Attribute, ast.Subscript)) for n in ast.walk(node)):
                    raise ValueError('Indexed expressions require a baryon computation backend')
                class Rename(ast.NodeTransformer):
                    def visit_Name(self, n):
                        return ast.copy_location(ast.Name(id=aliases.get(n.id, n.id), ctx=ast.Load()), n)
                return ast.unparse(Rename().visit(deepcopy(node)))
        raise ValueError('CQ operator is not supported by the meson backend: ' + ast.unparse(node))
    return visit(expression_tree(expression))


def python_expression(node):
    """Serialize fixed-engine algebra nodes as ordinary Python expressions."""
    if type(node) is int: return str(node)
    if isinstance(node, str):
        expression_tree(node)
        return node
    if not isinstance(node, dict):
        raise ValueError('Unsupported LCDA algebra value')
    op = node.get('op')
    if op == 'Symbol': return node['name']
    args = [python_expression(a) for a in node.get('args', [])]
    if op == 'Identity' and not args: return 'Identity4'
    if op == 'ChargeConjugationMatrix' and not args: return '(I*GA(2)*GA(0))'
    if op == 'Gamma5' and not args: return 'GA(5)'
    if op == 'Slash' and len(args) == 1: return 'GS(' + args[0] + ')'
    if op in ('Gamma','Sigma','EpsilonGamma'):return ('GA' if op=='Gamma' else op)+'('+', '.join(args)+')'
    if op == 'Transpose' and len(args) == 1: return '(' + args[0] + ').T'
    if op in ('Times', 'NCProduct') and args: return '(' + ' * '.join('(' + a + ')' for a in args) + ')'
    if op == 'Plus' and args: return '(' + ' + '.join('(' + a + ')' for a in args) + ')'
    if op == 'Power' and len(args) == 2: return '(' + args[0] + ')**(' + args[1] + ')'
    raise ValueError('Unsupported LCDA algebra operation: ' + str(op))


def split_terms(matrix, count):
    """Split the explicitly declared number of additive projector terms."""
    if count == 1:
        return [matrix]
    candidates = []
    def find(node, path=()):
        if not isinstance(node, dict): return
        if node.get('op') == 'Plus' and len(node.get('args', [])) == count:
            candidates.append(path)
        for i, child in enumerate(node.get('args', [])):
            find(child, path + (i,))
    find(matrix)
    if len(candidates) != 1:
        raise ValueError('LCDA additive terms are ambiguous; supply explicit CQ terms')
    path = candidates[0]
    selected = matrix
    for i in path: selected = selected['args'][i]
    result = []
    for value in selected['args']:
        copy = deepcopy(matrix)
        if not path:
            copy = deepcopy(value)
        else:
            parent = copy
            for i in path[:-1]: parent = parent['args'][i]
            parent['args'][path[-1]] = deepcopy(value)
        result.append(copy)
    return result


def export(spec):
    """Return CQ states and non-LCDA task bindings; never infer twist labels."""
    records, bindings = [], {}
    process = spec.get('graph_process', {})
    roles = {process[s]['projector']: s for s in ('initial', 'final') if s in process}
    for name, projector in spec.get('projectors', {}).items():
        if 'name' in projector and any(term_group(k) for k in projector):
            records.append(deepcopy(projector))
            bindings[name] = {'external_amplitude': '1', 'metadata': {}}
            continue
        labels = projector.get('cq_twist_labels')
        if labels is None:
            twists = projector.get('twists')
            if twists is None and type(projector.get('twist')) is int:
                twists = [projector['twist']]
            if not isinstance(twists, list) or not twists or any(type(t) is not int or t < 1 for t in twists):
                raise ValueError('Projector requires explicit per-term twists for CQ export: ' + name)
            labels = ['twist-' + str(t) for t in twists]
        if not isinstance(labels, list) or not labels or any(not isinstance(k, str) or not term_group(k) for k in labels):
            raise ValueError('Invalid explicit CQ term labels: ' + name)
        state = roles.get(name, projector.get('state'))
        if state not in ('initial', 'final'):
            raise ValueError('Projector requires an explicit initial/final role: ' + name)
        record = {'name': name, 'type': projector.get('type', 'meson'), 'state': state,
                  'normalization': ast.unparse(expression_tree(python_expression(projector['normalization'])))}
        amplitude = ast.unparse(expression_tree(python_expression(projector['amplitude'])))
        terms = projector.get('cq_terms') or [python_expression(t) for t in split_terms(projector['matrix'], len(labels))]
        if len(terms) != len(labels):
            raise ValueError('LCDA term/twist count mismatch: ' + name)
        for label, term in sorted(zip(labels, terms), key=lambda pair: term_group_order(pair[0])):
            expression = term if amplitude == '1' else '(' + term + ') * (' + amplitude + ')'
            expression = ast.unparse(expression_tree(expression))
            record.setdefault(label, []).append(expression)
        record['source'] = projector.get('source', '')
        if 'color' in projector: record['color'] = deepcopy(projector['color'])
        if 'reference_vectors' in projector: record['reference_vectors'] = deepcopy(projector['reference_vectors'])
        records.append(record)
        metadata = {k: deepcopy(v) for k, v in projector.items()
                    if k not in ('normalization', 'matrix', 'amplitude', 'cq_terms', 'color')}
        bindings[name] = {'external_amplitude': amplitude, 'metadata': metadata}
    return validate(records), bindings


def projectors(records, bindings=None):
    result = {}
    bindings = bindings or {}
    for record in validate(records):
        if 'baryon' in record['type']:
            raise ValueError('The legacy two-index adapter is meson-only; planned graphs use tools.baryon_projector')
        name = record['name']
        binding = bindings.get(name, {})
        aliases = binding.get('symbols', {})
        amplitude = binding.get('external_amplitude', '1')
        amp_tree = expression_tree(amplitude)
        matrices, terms = [], []
        labels = []
        for key in sorted((k for k in record if term_group(k)), key=term_group_order):
            for term in record[key]:
                labels.append(key)
                expression = term
                if amplitude != '1':
                    tree = expression_tree(term)
                    if not (isinstance(tree, ast.BinOp) and isinstance(tree.op, ast.Mult) and
                            ast.dump(tree.right) == ast.dump(amp_tree)):
                        raise ValueError('CQ term does not contain its declared external amplitude: ' + name)
                    expression = ast.unparse(tree.left)
                terms.append(expression)
                matrices.append(compile_expression(expression, aliases))
        matrix = matrices[0] if len(matrices) == 1 else {'op': 'Plus', 'args': matrices}
        value = deepcopy(binding.get('metadata', {}))
        value.pop('color', None)
        value.update(normalization=compile_expression(record['normalization'], aliases), matrix=matrix,
                     amplitude=compile_expression(amplitude, aliases), cq_terms=terms)
        value.setdefault('status', 'task_input_requires_review')
        value.update(type=record['type'], state=record['state'], source=record['source'])
        value.pop('twist', None)
        value.pop('twists', None)
        value.pop('cq_twist_labels', None)
        if 'twist-unclassified' in labels:
            value['cq_twist_labels'] = labels
        else:
            value['twists'] = [int(k[6:]) for k in labels]
        if 'color' in record: value['color'] = deepcopy(record['color'])
        if 'reference_vectors' in record: value['reference_vectors'] = deepcopy(record['reference_vectors'])
        result[name] = value
    return result


def canonical_spec(spec):
    """Normalize a task to its persisted CQ representation for cache equality."""
    if not spec.get('projectors') or not spec.get('graph_process'):
        return deepcopy(spec)
    records, bindings = export(spec)
    result = deepcopy(spec)
    result['projectors'] = projectors(records, bindings)
    return result
