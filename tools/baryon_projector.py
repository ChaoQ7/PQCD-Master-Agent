"""Three-fermion CQ projectors, preserving each paired term and slot order.

The YAML parton order binds CQ alpha,beta,gamma. No flavor permutation,
conjugation or colour restoration is inferred from a hadron's spelling.
"""
import ast
from copy import deepcopy
from itertools import permutations

SLOTS = ('alpha', 'beta', 'gamma')
PROJECTOR_RULES = ('external_projector', 'baryon_projector')


def matrix_element_definition(record):
    """Restore open SU(3) colour from Q_CQ = a * epsilon * W.

    The stored CQ right-hand side is not silently redefined. The left-hand
    scalar a belongs to that same library definition, not to a task parameter.
    epsilon_abc epsilon^abc = 3! fixes W = epsilon * Q_CQ / (6*a).
    """
    import sympy as sp
    definition = deepcopy(record.get('matrix_element'))
    if not isinstance(definition, dict):
        raise ValueError('Baryon CQ requires its matrix_element definition: '+record['name'])
    required = {'relation','prefactor','colors','epsilon_order','orientation',
                'operator_latex','positions_latex','definition_status','references','notes'}
    if set(definition) != required:
        raise ValueError('Baryon matrix_element requires a complete definition and provenance')
    if (not isinstance(definition['operator_latex'],str) or not definition['operator_latex'].strip()
            or not isinstance(definition['positions_latex'],list)
            or len(definition['positions_latex']) != 3
            or any(not isinstance(s,str) or not s.strip() for s in definition['positions_latex'])):
        raise ValueError('Matrix-element operator and three positions must be specified')
    if definition['definition_status'] not in ('explicit_source_definition','matched_source_basis',
                                                'flavor_extension_of_source_basis'):
        raise ValueError('Matrix-element definition requires its source status')
    refs=definition['references']
    if not isinstance(refs,list) or not refs:
        raise ValueError('Matrix-element definition requires source references')
    for ref in refs:
        if (not isinstance(ref,dict) or set(ref) != {'doi','equations','pdf_pages'}
                or not isinstance(ref['doi'],str) or not ref['doi'].strip()
                or not isinstance(ref['equations'],list) or not ref['equations']
                or any(not isinstance(s,str) or not s.strip() for s in ref['equations'])
                or not isinstance(ref['pdf_pages'],list)
                or any(type(n) is not int or n < 1 for n in ref['pdf_pages'])):
            raise ValueError('Matrix-element source reference is incomplete')
    if not isinstance(definition['notes'],list) or any(not isinstance(s,str) for s in definition['notes']):
        raise ValueError('Matrix-element notes must be strings')
    if definition.get('relation') != 'cq_equals_prefactor_times_epsilon_contracted_open':
        raise ValueError('Unsupported baryon matrix-element relation')
    if definition.get('colors') != 3 or definition.get('epsilon_order') != list(SLOTS):
        raise ValueError('Baryon matrix element requires ordered SU(3) epsilon')
    orientation = ('vacuum_to_baryon' if record['state']=='initial' else
                   'antibaryon_to_vacuum' if 'antibaryon' in record['type'] else 'baryon_to_vacuum')
    if definition.get('orientation') != orientation:
        raise ValueError('Matrix-element bra/ket differs from CQ external state')
    from symbolic.lcda_cq import expression_tree
    tree = expression_tree(definition.get('prefactor'))
    arithmetic_nodes=(ast.Name,ast.Load,ast.Constant,ast.UnaryOp,ast.UAdd,ast.USub,
                      ast.BinOp,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow,ast.Call)
    if any(not isinstance(n,arithmetic_nodes) for n in ast.walk(tree)):
        raise ValueError('Matrix-element prefactor requires exact scalar arithmetic')
    if any(isinstance(n, ast.Name) and n.id not in ('nc','Sqrt') for n in ast.walk(tree)):
        raise ValueError('Matrix-element prefactor must be fixed by the colour convention')
    if any(isinstance(n, ast.Call) and n.func.id != 'Sqrt' for n in ast.walk(tree)):
        raise ValueError('Only Sqrt is allowed in the matrix-element prefactor')
    a = sp.sympify(definition['prefactor'], locals={'nc':sp.Integer(3),'Sqrt':sp.sqrt})
    if a.is_positive is not True or a.free_symbols:
        raise ValueError('Matrix-element prefactor must be a fixed positive real number')
    factor = sp.simplify(1/(6*a))
    explicit = record.get('color',{}).get('normalization')
    if explicit is not None:
        raise ValueError('Baryon colour normalization is derived from matrix_element; do not supply it twice')
    # The fixed evaluator already accepts sqrt and exact rational strings.
    return definition, str(factor)


def epsilon(indices):
    if len(set(indices)) != 3: return 0
    return (-1)**sum(indices[i] > indices[j] for i in range(3) for j in range(i+1,3))


def _indexed(expression):
    from symbolic.lcda_cq import expression_tree
    n = expression_tree(expression)
    if not isinstance(n, ast.Subscript) or not isinstance(n.slice, ast.Tuple) or len(n.slice.elts) != 2:
        raise ValueError('Baryon CQ factors require explicit two-index matrix components')
    indices = []
    for x in n.slice.elts:
        if isinstance(x, ast.Name) and x.id in SLOTS: indices.append(x.id)
        elif isinstance(x, ast.Constant) and x.value == 0: indices.append(0)
        else: raise ValueError('Invalid baryon component index')
    return n.value, indices


def compile_terms(record, selected, aliases):
    """Compile paired M and (E U)/(bar U E), without multiplying term sums."""
    from symbolic.lcda_cq import compile_expression, term_group_order
    terms = []
    for group in sorted(selected, key=term_group_order):
        for i, term in enumerate(record[group], 1):
            if set(term) != {'alpha-beta', 'gamma'}:
                raise ValueError('This three-quark compiler requires the CQ alpha-beta / gamma grouping')
            pair, order = _indexed(term['alpha-beta'])
            spin, spin_order = _indexed(term['gamma'])
            if set(order) != {'alpha', 'beta'} or sorted(map(str,spin_order)) != ['0','gamma']:
                raise ValueError('CQ baryon terms must cover alpha,beta,gamma exactly once')
            external = sorted({n.id for n in ast.walk(spin) if isinstance(n,ast.Name) and n.id.startswith(('u_', 'ubar_', 'v_', 'vbar_'))})
            if len(external) != 1: raise ValueError('CQ baryon term must declare one external spinor')
            spinor = external[0]
            row = spin_order == [0, 'gamma']
            # The scalar/matrix product must have its only spinor at the end
            # appropriate to its row/column shape. No implicit adjoint is used.
            def leaves(n):
                return leaves(n.left)+leaves(n.right) if isinstance(n,ast.BinOp) and isinstance(n.op,ast.Mult) else [n]
            ls = leaves(spin)
            if not isinstance(ls[0 if row else -1],ast.Name) or ls[0 if row else -1].id != spinor:
                raise ValueError('External spinor must be the first row or last column factor')
            class Remove(ast.NodeTransformer):
                def visit_Name(self,n):
                    return ast.copy_location(ast.Name(id='Identity4',ctx=ast.Load()),n) if n.id == spinor else n
            e = Remove().visit(deepcopy(spin))
            pair_text, spin_text = ast.unparse(pair), ast.unparse(spin)
            auxiliary = set()
            # CQ suppresses the shared transverse Lorentz indices. Both sides
            # use the SAME component; never sum the two factors separately.
            for n in ast.walk(pair):
                if isinstance(n,ast.Name) and '_perp_' in n.id: auxiliary.add(n.id)
            shared = 2 if any('perp_perp_prime' in n for n in auxiliary) else int(bool(auxiliary))
            terms.append(dict(label=group+':'+str(i), pair_order=order, spinor_order=spin_order,
                row_spinor=row, external_spinor=aliases.get(spinor,spinor),
                pair=compile_expression(pair_text,aliases), spinor=compile_expression(spin_text,aliases),
                external_matrix=compile_expression(ast.unparse(e),aliases),
                auxiliary_rank=shared, auxiliary_dimension=2 if shared else None,
                cq_pair=term['alpha-beta'], cq_spinor=term['gamma']))
    return terms


def symbolic_terms(projector, key):
    out = []
    for i,t in enumerate(projector['matrix']['terms'],1):
        name = key+'_r'+str(i)
        m = dict(op='LCDAPlaceholder', name='M_'+name)
        e = dict(op='LCDAPlaceholder', name='E_'+name)
        u = dict(op='Symbol', name=t['external_spinor'])
        out.append({k:deepcopy(t[k]) for k in ('label','pair_order','spinor_order','row_spinor','external_spinor','auxiliary_rank','auxiliary_dimension')})
        out[-1].update(pair=m, external_matrix=e,
            spinor=dict(op='Times',args=[u,e] if t['row_spinor'] else [e,u]))
    return dict(op='BaryonLCDA',terms=out, stage='symbolic')


def spin_tensor(projector, values):
    """Evaluate rank-three spin tensor, before colour and overall normalization."""
    import numpy as np
    from .tensor_amplitude import projector_matrix
    out = np.zeros((4,4,4),complex)
    for term in projector['matrix']['terms']:
        pair = np.asarray(projector_matrix(term['pair'],values),complex)
        spin = np.asarray(projector_matrix(term['spinor'],values),complex)
        expected_spin = (1,4) if term['row_spinor'] else (4,1)
        axes = (2,)*term['auxiliary_rank']
        if pair.shape != axes+(4,4) or spin.shape != axes+expected_spin:
            raise ValueError('Wrong CQ paired tensor shape for '+term['label']+': '+str((pair.shape,spin.shape)))
        # Sum over suppressed Lorentz components only after the paired product.
        rank3 = np.einsum('lab,lc->abc',pair.reshape((-1,4,4)),spin.reshape((-1,4)))
        order = [*term['pair_order'],'gamma']
        out += np.transpose(rank3,[order.index(s) for s in SLOTS])
    return out
