"""Stage-four physical bases for saved scalar amplitudes and open Dirac chains.

Uses the original strategy and stage-three expressions. No graph enumeration,
LCDA expansion, colour contraction, Dirac trace or upstream acceptance check.
"""
import ast
import hashlib
from pathlib import Path

from symbolic.engine_api import scalar as sp, algebra, substitute, NAME
from symbolic.reporting.calculation_record import expression
from .projection_checks import component_projection, normal, saved_check
from .strategy import decomposed, definitions as strategy_definitions, observables, mode, validate_kinematic_bindings


def _pair_polarization(entry, component):
    distributions = {name for selection in entry['lcda_decomposition']['components'][component]['selections']
                     for name in selection['distribution_names']}
    for factor in entry['tensor_contraction']['factors']:
        projector = factor.get('projector',{})
        aliases = projector.get('symbol_aliases',{})
        for polarization,names in projector.get('p_wave_polarizations',{}).items():
            if distributions.intersection(aliases[name] for name in names if name in aliases):
                return polarization
    raise ValueError('No L/T assignment for P-wave LCDA component '+component)


class Expressions:
    """Restricted strategy arithmetic plus explicit four-dimensional bases."""
    def __init__(self, context, coefficients=()):
        self.context=context
        self.coefficients=dict(coefficients)

    def read(self, text, extra=None):
        if extra is not None:return Expressions(self.context,extra).read(text)
        ctx=self.context
        def explicit(value):
            return value.as_explicit() if hasattr(value,'as_explicit') else value
        identity=explicit(algebra.Identity() if callable(getattr(algebra,'UU',None)) else algebra.UU)
        gamma=lambda mu:explicit(algebra.GA(int(mu)))
        slash=lambda p:explicit(algebra.GS(p))
        sigma=lambda mu,nu:explicit(algebra.Sigma(int(mu),int(nu)))
        def dipole(eps,q):
            metric=(1,-1,-1,-1)
            return sum((sp.I*metric[mu]*metric[nu]*eps[mu]*q[nu]*sigma(mu,nu)
                        for mu in range(4) for nu in range(4)),sp.zeros(4,4))
        functions=dict(Identity=lambda:identity, Gamma5=lambda:gamma(5), Gamma=gamma,
            Slash=slash, Sigma=sigma, SpinSum=lambda p,m:slash(p)+m*identity,
            Vec=lambda *xs:sp.ImmutableMatrix(xs), Dipole=dipole,
            SP=algebra.MinkowskiDot,
            EpsilonVec=lambda a,b,c:ctx.epsilon_vector(a,b,c),
            Wedge=lambda a,b:sp.ImmutableMatrix(4,4,lambda i,j:a[i]*b[j]-b[i]*a[j]),
            sqrt=sp.sqrt, Sqrt=sp.sqrt, conjugate=sp.conjugate)
        def visit(node):
            if isinstance(node,ast.Constant) and type(node.value) is int:return sp.Integer(node.value)
            if isinstance(node,ast.Name):
                if node.id in self.coefficients:return self.coefficients[node.id]
                return ctx.vectors[node.id] if node.id in ctx.vectors else ctx.read(node.id)
            if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.USub,ast.UAdd)):
                return (-1 if isinstance(node.op,ast.USub) else 1)*visit(node.operand)
            if isinstance(node,ast.BinOp):
                a,b=visit(node.left),visit(node.right)
                if isinstance(node.op,ast.Add):return a+b
                if isinstance(node.op,ast.Sub):return a-b
                if isinstance(node.op,ast.Mult):return a*b
                if isinstance(node.op,ast.Div):return a/b
                if isinstance(node.op,ast.Pow):return a**b
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and not node.keywords:
                if node.func.id in functions:return functions[node.func.id](*(visit(a) for a in node.args))
            raise ValueError('Unsupported physical-basis expression: '+ast.dump(node))
        return visit(ast.parse(str(text).replace('^','**'),mode='eval').body)


def assemble(plan, strategy, payload, objects, source, strategy_path=None, *, save=expression, contexts=None):
    validate_kinematic_bindings(plan, strategy)
    if any(e.get('decomposition_type','covariant')!='covariant' for e in strategy_definitions(strategy) or []):
        raise ValueError('Angular/helicity physical projection is not implemented')
    from .tensor_reduction import Context
    from .pair_angle import ANGLE_POINT, reduced_pair
    from .strategy_reduction import TRANSVERSE_PAIR_FACTORS
    reduced = reduced_pair(plan)
    definitions={e['interaction']:e for e in strategy_definitions(strategy)}
    methods={e['interaction']:e for e in strategy['extraction_method']}
    result=dict(status='projected',representation='momentum_space_physical_coefficients',
        mode=mode(strategy),projection_only=True,convolution_assembled=False,
        matrix_element=payload.get('matrix_element',plan.get('task',{}).get('matrix_element')),
        assembly_scope='per_graph_and_lcda_component',
        algebra_backend=payload['algebra_backend'],symbol_engine=NAME,strategy=strategy,
        source=str(source),source_sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest(),
        input_hashes=payload['input_hashes'],amplitudes=[],physical_validation='requires_review')
    if strategy_path:result['strategy_sha256']=hashlib.sha256(Path(strategy_path).read_bytes()).hexdigest()
    if reduced:
        result['p_wave_angular_reduction'] = {'algebraic_zeta':ANGLE_POINT,
            'longitudinal':'divide by cos(theta)', 'transverse':'cancel through the transverse covariants',
            'normalized_angular_integral':1}
    for entry in payload['amplitudes']:
        gid=entry['graph_id']; obj=objects[gid]
        network=entry.get('tensor_contraction',{})
        operator=network.get('metadata',{}).get('operator')
        key=operator if operator in definitions else None
        if key is None:
            candidates=[k for k,d in definitions.items() if d['current']==entry.get('current')]
            if len(candidates)==1:key=candidates[0]
        if key is None and len(definitions)==1:
            candidate=next(iter(definitions))
            if candidate in plan['interaction']['names']:key=candidate
        if key is None:raise ValueError('No physical-basis definition for graph '+gid+' operator '+str(operator))
        definition,method=definitions[key],methods[key]
        # Only bind supplied/saved kinematics. No validation of upstream routing.
        ctx=contexts[gid] if contexts else Context(plan,[network] if network else [],check_declared_momenta=False)
        reader=ctx.expr if hasattr(ctx,'expr') else Expressions(ctx)
        operations={reader.read(k):reader.read(v) for k,v in method.get('substitutions',{}).items()}
        numerator_operations={reader.read(k):reader.read(v) for k,v in method.get('numerator_substitutions',{}).items()}
        if any(isinstance(k,sp.MatrixBase) or isinstance(v,sp.MatrixBase) for k,v in (*operations.items(),*numerator_operations.items())):
            raise ValueError('Projection substitutions must be scalar; use explicit matrices for spinor conditions')
        apply=lambda value:substitute(value,operations) if operations else value
        numerator_apply=lambda value:apply(substitute(value,numerator_operations) if numerator_operations else value)
        basis=[numerator_apply(reader.read(v)) for v in definition['basis']]
        want_matrix=definition['current'] in ('matrix','vector','tensor')
        expected=(4,1) if definition['current']=='vector' else (4,4)
        if any(isinstance(b,sp.MatrixBase)!=want_matrix or (want_matrix and b.shape!=expected) for b in basis):
            shapes = [list(b.shape) if isinstance(b, sp.MatrixBase) else 'scalar' for b in basis]
            raise ValueError('Physical basis for graph ' + gid + ', interaction ' + key +
                ' requires ' + str(expected if want_matrix else 'scalar') +
                ', got ' + str(shapes) + '; use the vectors declared in plan.yaml: ' + ', '.join(sorted(ctx.vectors)))
        left=numerator_apply(reader.read(method['left_projector'])) if 'left_projector' in method else None
        right=numerator_apply(reader.read(method['right_projector'])) if 'right_projector' in method else None
        if any(p is not None and (not isinstance(p,sp.MatrixBase) or p.shape!=(4,4)) for p in (left,right)):
            raise ValueError('Spinor comparison projectors require explicit 4x4 matrices')
        if not want_matrix and (left is not None or right is not None):
            raise ValueError('Spinor comparison projectors apply only to matrix amplitudes')
        reduced_factors = {name:sp.S.Zero for name in observables(definition)}
        def project_target(value, requested=None, weight=None):
            if numerator_operations:
                denominator=sp.prod(obj['denominators'])
                value=numerator_apply(normal(value*denominator))/apply(denominator)
            else:value=apply(value)
            if not want_matrix and (entry.get('external_spinors') or isinstance(value,sp.MatrixBase)):
                raise ValueError('Open spinor amplitudes require matrix projection; do not absorb spin components into scalar coefficients')
            coefficients,check=component_projection(value,basis,left=left,right=right)
            values=dict(zip(definition['coefficients'],coefficients))
            factor_reader=Expressions(ctx,values)
            factors={k:factor_reader.read(v) for k,v in observables(definition).items()
                     if requested is None or k in requested}
            if any(isinstance(v,sp.MatrixBase) for v in factors.values()):
                raise ValueError('Physical coefficients must be scalars')
            if weight is not None:
                for name,factor in factors.items():
                    reduced_factors[name] += weight*factor
            return dict(basis_coefficients={k:save(v) for k,v in values.items()},
                observables={k:save(v) for k,v in factors.items()},
                reconstruction=saved_check(check,save))
        def project_object(value, matrices, requested=None, weight=None):
            if want_matrix:
                if not matrices:
                    if isinstance(value,sp.MatrixBase):return {'matrix':project_target(value,requested,weight)}
                    if value==0:return {'zero':project_target(sp.zeros(4,4),requested,weight)}
                    raise ValueError('No saved open-chain matrix for graph '+gid)
                return {chain:project_target(matrix,requested,weight) for chain,matrix in matrices.items()}
            return {'scalar':project_target(value,requested,weight)}
        record=dict(graph_id=gid,current=definition['current'],interaction=key,
            projection_basis={name:save(b) for name,b in zip(definition['coefficients'],basis)},
            comparison_conditions=dict(substitutions=method.get('substitutions',{}),
                numerator_substitutions=method.get('numerator_substitutions',{}),
                left_projector=method.get('left_projector'),right_projector=method.get('right_projector'),
                conventions=definition['conventions'],implicit_on_shell_conditions=False),
            open_spinor_chains=entry.get('open_spinor_chains',{}),
            denominators=[save(d) for d in obj['denominators']],normalization=entry.get('normalization'),
            projections=project_object(obj['expression'],obj.get('open_spinor_coefficients',{}),set() if reduced else None),
            lcda_projections={})
        for name,part in obj.get('lcda_components',{}).items():
            requested = None
            if reduced:
                polarization = _pair_polarization(entry,name)
                requested = {factor for factor in observables(definition)
                             if (factor in TRANSVERSE_PAIR_FACTORS)==(polarization=='T')}
            record['lcda_projections'][name]=dict(distribution_product=save(part['distribution_product']),
                projections=project_object(part['coefficient'],part.get('open_spinor_coefficients',{}),requested,
                                           part['distribution_product'] if reduced else None))
        if reduced:
            if not record['lcda_projections'] or set(record['projections'])!={'matrix'}:
                raise ValueError('P-wave reduction needs a closed current with separated LCDA components')
            record['projections']['matrix']['observables'] = {name:save(value) for name,value in reduced_factors.items()}
        result['amplitudes'].append(record)
        checks=[p['reconstruction'] for p in record['projections'].values()]
        checks += [p['reconstruction'] for row in record['lcda_projections'].values() for p in row['projections'].values()]
        if not all(check['passed'] for check in checks):result['status']='projection_failed'
    return result
