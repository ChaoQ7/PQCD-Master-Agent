"""Compile reviewed task data, never Python code, into four-dimensional objects."""
from copy import deepcopy
import ast
import re

from .engine_api import (scalar as sp, algebra, SCALAR_FUNCTIONS, SCALAR_CONSTANTS,
                         OPERATORS, substitute, positive, rational, homogeneous_linear, task_symbol)
GA, GS = algebra.GA, algebra.GS
FromLightCone, MinkowskiDot = algebra.FromLightCone, algebra.MinkowskiDot
OrderedWickSign, ColorContraction = algebra.OrderedWickSign, algebra.ColorContraction


def identity():
    return algebra.Identity() if callable(getattr(algebra, 'UU', None)) else algebra.UU

PROFILE = 'task_sympy_qqbar_lo_v1'


def simplify(value):
    return value.applyfunc(sp.factor) if isinstance(value, sp.MatrixBase) else sp.factor(value)


class Expressions:
    """Small arithmetic interpreter; only the matrix attribute .T is allowed."""
    def __init__(self, names, functions=()):
        self.names = dict(names)
        self.functions = set(functions)
        if any(not re.fullmatch('[A-Z][A-Za-z0-9_]*', name) for name in self.functions):
            raise ValueError('External function names must start uppercase')

    def read(self, value, extra=None):
        names = {**self.names, **(extra or {})}
        def visit(node):
            if isinstance(node, ast.Constant) and type(node.value) is int:
                return sp.Integer(node.value)
            if isinstance(node, ast.Name) and node.id in names:
                return names[node.id]
            if isinstance(node, ast.Attribute) and node.attr == 'T':
                return algebra.DiracTranspose(visit(node.value))
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
                return (-1 if isinstance(node.op, ast.USub) else 1)*visit(node.operand)
            if isinstance(node, ast.BinOp):
                a, b = visit(node.left), visit(node.right)
                if isinstance(node.op, ast.Add): return a+b
                if isinstance(node.op, ast.Sub): return a-b
                if isinstance(node.op, ast.Mult): return a*b
                if isinstance(node.op, ast.Div): return a/b
                if isinstance(node.op, ast.Pow): return a**b
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
                args = [visit(a) for a in node.args]
                functions = {**SCALAR_FUNCTIONS, 'SP': MinkowskiDot,
                             'Wedge': lambda a,b: sp.ImmutableMatrix(4,4,lambda i,j:a[i]*b[j]-b[i]*a[j])}
                if node.func.id in functions: return functions[node.func.id](*args)
                if node.func.id in self.functions and node.func.id[:1].isupper():
                    return sp.Function(node.func.id)(*args)
            raise ValueError('Unsupported expression node or undeclared name: '+ast.dump(node))
        if type(value) is int: return sp.Integer(value)
        if not isinstance(value, str) or len(value)>4000: raise ValueError('Expected a short arithmetic expression')
        return visit(ast.parse(value, mode='eval').body)

    def matrix(self, node):
        if not isinstance(node, dict): return self.read(node)
        op = node.get('op')
        if op == 'ChargeConjugationMatrix':return sp.I*GA(2)*GA(0)
        if op == 'Symbol': return self.read(node['name'])
        args = [self.matrix(a) for a in node.get('args', [])]
        if op == 'Identity' and not args: return identity()
        if op == 'Gamma5' and not args: return GA(5)
        if op == 'Gamma' and len(args)==1: return GA(int(args[0]))
        if op == 'Slash' and len(args)==1: return GS(args[0])
        if op == 'Transpose' and len(args)==1:
            return algebra.DiracTranspose(args[0])
        if op == 'Power' and len(args)==2 and not any(isinstance(a,sp.MatrixBase) for a in args):
            return args[0]**args[1]
        if op in ('Times','NCProduct') and args:
            result = sp.S.One
            for a in args: result = result*a
            return result
        if op == 'Plus' and args:
            result = args[0]
            for a in args[1:]: result = result+a
            return result
        raise ValueError('Unsupported projector operation: '+str(op))

    def scalar(self, node):
        """Read scalar LCDA factors without constructing a Dirac operator."""
        if not isinstance(node, dict):
            return self.read(node)
        op = node.get('op')
        if op == 'Symbol':
            return self.read(node['name'])
        args = [self.scalar(arg) for arg in node.get('args', [])]
        if op == 'Power' and len(args) == 2:
            return args[0]**args[1]
        if op == 'Times' and args:
            return sp.prod(args)
        if op == 'Plus' and args:
            return sum(args, sp.S.Zero)
        raise ValueError('Unsupported scalar LCDA operation: '+str(op))


class ProcessDefinitions:
    """An isolated definition context for ONE approved channel_spec."""
    def __init__(self, spec, *, amplitude_only=False, stored_graphs=False,
                 convolution_only=False):
        if amplitude_only and convolution_only:
            raise ValueError('Choose an amplitude or convolution context')
        self.spec = deepcopy(spec)
        spec = self.spec
        if spec.get('backend_profile') != PROFILE: raise ValueError('Wrong task backend')
        if spec.get('unresolved'): raise ValueError('Unresolved task inputs')
        self.data = d = spec['process_definitions']
        from pathlib import Path
        import json
        from utils.contracts import schema_errors
        schema=json.loads((Path(__file__).resolve().parents[4]/'resources/schemas/process_definitions.schema.json').read_text(encoding='utf-8'))
        if amplitude_only:
            from utils.graph_input import DEFINITION_PHYSICS
            schema['required'] = sorted(DEFINITION_PHYSICS)
        elif convolution_only:
            schema['required'] = [key for key in schema['required']
                                  if key not in ('validation_samples', 'identities', 'field_order', 'phase_convention')]
        checked_data = d
        if convolution_only:
            checked_data = {key: value for key, value in d.items() if key not in
                            ('validation_samples', 'identities', 'field_order', 'phase_convention')}
        errors=schema_errors(checked_data,schema)
        if errors: raise ValueError('; '.join(errors))
        if d['version'] != 'pqcd.process_definitions.v1': raise ValueError('Unsupported definitions version')
        self.process = process = spec['graph_process']
        if any(key in spec for key in ('kinematics','partons','output_basis')):
            raise ValueError('Use process_definitions as the sole executable kinematics and projection source')
        from core_architecture.graph_enumerator import enumerate_process, validate_process
        if convolution_only:
            pass  # Read the saved line endpoints; do not solve upstream routing.
        elif amplitude_only or stored_graphs:
            validate_process(process)
        else:
            generated = enumerate_process(process)
        if set(process['momentum_basis'])!={'p1','p2','k1','k2'} or any(
            process[s][key]!=value for s,key,value in (('initial','momentum','p1'),('final','momentum','p2'),
                ('initial','spectator_momentum','k1'),('final','spectator_momentum','k2'))):
            raise ValueError('Current graph adapter uses p1,p2,k1,k2 as external role identifiers')
        if not amplitude_only and not stored_graphs and not convolution_only and spec['graphs'] != generated['graphs']:
            raise ValueError('Graphs differ from the declared process')
        for state in ('initial', 'final'):
            if not convolution_only and (process[state]['active']['antiparticle'] or not process[state]['spectator']['antiparticle']):
                raise ValueError('Task backend requires a quark active line and antiquark spectator; supply the reviewed conjugate process')
        if any(c['id'] != c['kind'] for c in process['currents']):
            raise ValueError('Current IDs must currently be vector/tensor')
        required_conventions = {'metric':'g=(1,-1,-1,-1)', 'gamma5_scheme':'four_dimensional_LO_only',
                                'gauge':'Feynman', 'sigma':'i[gamma^mu,gamma^nu]/2',
                                'color_normalization':'Tr(Ta Tb)=delta_ab/2', 'i0_prescription':'Feynman_i0_preserved',
                                'fourier_convention':'Phi(b)=int d2k exp(-i k.b) Phi(k); inverse d2b/(2pi)^2'}
        if amplitude_only:
            required_conventions.pop('fourier_convention')
        elif convolution_only:
            required_conventions = {key: required_conventions[key] for key in
                                    ('metric', 'i0_prescription', 'fourier_convention')}
        if any(spec['convention_lock'].get(k)!=v for k,v in required_conventions.items()):
            raise ValueError('Unsupported algebra/propagator/Fourier convention')
        if not amplitude_only and spec['precision_matrix']['hard_scattering'] != 'LO':
            raise ValueError('Only LO hard scattering implemented')
        if not convolution_only and d['phase_convention']!='incoming_spectator_minus_outgoing_plus':
            raise ValueError('Unsupported LCDA phase convention')
        if any(type(v) is not int for v in d['functions'].values()): raise ValueError('External function dimensions must be integers')
        if any(not re.fullmatch('[A-Z][A-Za-z0-9_]*',k) or k in
               set(SCALAR_FUNCTIONS) | set(SCALAR_CONSTANTS) | {'SP','Wedge','nc'}
               for k in d['functions']):
            raise ValueError('Invalid external function identifier')
        self.symbols = {}
        for key, definition in d['symbols'].items():
            if not re.fullmatch('[a-z][a-z0-9_]*',key) or key in {'nc'}:
                raise ValueError('Invalid symbol identifier: '+key)
            if not definition['name'].islower():
                raise ValueError('Symbol names must be lowercase: '+definition['name'])
            assumptions=definition.get('assumptions',{})
            if set(assumptions)-{'positive','nonnegative','real'} or any(type(v) is not bool for v in assumptions.values()):
                raise ValueError('Unsupported symbol assumption')
            self.symbols[key] = task_symbol(key, definition, d['symbols'])
            if type(definition['dimension']) is not int: raise ValueError('Integer mass dimensions required')
        if len(set(self.symbols.values())) != len(self.symbols): raise ValueError('Duplicate symbol objects')
        self.expr = Expressions({**self.symbols, **SCALAR_CONSTANTS, 'nc':sp.Integer(3)}, d['functions'])
        for definition in d['derived']:
            self._define(definition['id'], self.expr.read(definition['expression']))
        for definition in d['vectors']:
            vector = sp.ImmutableMatrix([self.expr.read(x) for x in definition['components']])
            if vector.shape != (4,1): raise ValueError('Four vector needs four components')
            if definition['coordinates']=='light_cone': vector=FromLightCone(vector)
            elif definition['coordinates']!='cartesian': raise ValueError('Unknown vector coordinates')
            self._define(definition['id'],vector)
        if not amplitude_only and not convolution_only and not d['validation_samples']:
            raise ValueError('Independent trace samples are required')
        self.momenta = {name:self.expr.read(name) for name in process['momentum_basis']}
        self.masses = {process[s]['active']['flavor']:self.expr.read(process[s]['active']['mass']) for s in ('initial','final')}
        self.mass_bindings = {process[s]['active']['flavor']:process[s]['active']['mass'] for s in ('initial','final')}
        self.spectator = 'anti_'+process['initial']['spectator']['flavor']
        self.projectors = [spec['projectors'][process[s]['projector']] for s in ('initial','final')]
        if not convolution_only:
            self.matrices = [self.expr.matrix(p['matrix']) for p in self.projectors]
            if any(not isinstance(m,OPERATORS) and
                   (not isinstance(m,sp.MatrixBase) or m.shape!=(4,4)) for m in self.matrices):
                raise ValueError('Projectors must be Dirac operators')
        # Convolution needs the scalar DA factors, never the Dirac projectors.
        self.external_factor = sp.prod(self.expr.scalar(p['amplitude']) if convolution_only
                                      else self.expr.matrix(p['amplitude']) for p in self.projectors)
        if isinstance(self.external_factor,(sp.MatrixBase, *OPERATORS)) or (not convolution_only and any(isinstance(self.expr.matrix(p['normalization']),(sp.MatrixBase, *OPERATORS)) for p in self.projectors)):
            raise ValueError('Projector normalization and external amplitudes must be scalar')
        self.epsilon = self.expr.read(d['epsilon'])
        if not positive(self.epsilon, d['symbols'], self.symbols): raise ValueError('epsilon must be positive')
        self.coupling = self.expr.read(d['coupling'])
        if amplitude_only:
            for graph in spec['graphs']: self.wick(graph)
            return
        self.numerator_operations = self.substitutions(d['approximations']['numerator'])
        self.denominator_operations = self.substitutions(d['approximations']['denominator'])
        self.coupling_operations = self.substitutions(d['coupling_substitutions'])
        self.transverse = [self.symbols[x] for x in d['fourier']['transverse_symbols']]
        if len(self.transverse)!=4 or len(set(self.transverse))!=4: raise ValueError('Four transverse symbols required')
        self.collinear = dict.fromkeys(self.transverse,sp.S.Zero)
        for roles in ('impact_symbols','fraction_symbols'):
            values=d['fourier'][roles]
            if len(values)!=2 or len(set(values))!=2 or not set(values)<=set(self.symbols):
                raise ValueError('Fourier requires two distinct declared '+roles)
        currents={c['kind'] for c in process['currents']}
        if set(d['projections']) != currents: raise ValueError('Projection/current mismatch')
        outputs={k for p in d['projections'].values() for k in p['observables']}
        if outputs != set(spec['observables']): raise ValueError('Observable projection coverage mismatch')
        if set(d['observable_dimensions'])!=outputs or any(type(x) is not int for x in d['observable_dimensions'].values()):
            raise ValueError('Observable mass dimensions must cover the declared outputs')
        for c in process['currents']:
            if set(c['observables']) != set(d['projections'][c['kind']]['observables']):
                raise ValueError('Graph observable bindings differ from projections')
            projection=d['projections'][c['kind']]
            names=projection['coefficients']
            if (len(names)!=len(set(names)) or set(names)&set(self.expr.names)
                    or any(not re.fullmatch('[a-z][a-z0-9_]*', name) for name in names)):
                raise ValueError('Projection coefficient names must be distinct lowercase symbols')
            basis=[self.expr.read(value) for value in projection['basis']]
            shape=(4,1) if c['kind']=='vector' else (4,4)
            if not basis or len(basis)!=len(names) or any(not isinstance(v,sp.MatrixBase) or v.shape!=shape for v in basis):
                raise ValueError('Projection basis shapes or count invalid')
            if c['kind']=='tensor' and (len(basis)!=1 or simplify(basis[0]+basis[0].T)!=sp.zeros(4)):
                raise ValueError('Tensor projection requires one antisymmetric basis')
            extra={k:sp.Symbol(k) for k in names}
            for value in projection['observables'].values():
                expression=self.expr.read(value,extra)
                if not homogeneous_linear(expression, extra.values()):
                    raise ValueError('Observable must be a homogeneous linear map of computed coefficients')
        self.limits = [(self.symbols[key],self.expr.read(lo),self.expr.read(hi)) for key,lo,hi in d['convolution']['limits']]
        if len({lim[0] for lim in self.limits})!=len(self.limits): raise ValueError('Duplicate integration variable')
        required_variables={self.symbols[x] for role in ('impact_symbols','fraction_symbols') for x in d['fourier'][role]}
        if {lim[0] for lim in self.limits}!=required_variables: raise ValueError('Convolution must integrate the four declared radial/fraction variables')
        for key,value in d['convolution']['distributions'].items():
            if key not in self.symbols: raise ValueError('Unknown distribution symbol')
            self.expr.read(value)
        for key in ('measure','coupling_factor'): self.expr.read(d['convolution'][key])
        if 'evolution' in d['convolution']:
            raise ValueError('Evolution expressions are assembled from external partons and Fourier routing, not supplied as task inputs')
        if not convolution_only:
            for sample in d['validation_samples']:
                if not set(sample)<=set(self.symbols): raise ValueError('Unknown sampling symbol')
                if any(not rational(self.expr.read(v)) or self.expr.read(v).free_symbols for v in sample.values()):
                    raise ValueError('Sampling values must be exact rational constants')
            for graph in spec['graphs']: self.wick(graph)

    def _define(self, key, value):
        if not re.fullmatch('[a-z][a-z0-9_]*', key):
            raise ValueError('Definition identifiers must be lowercase: '+key)
        if key in self.expr.names: raise ValueError('Duplicate definition: '+key)
        self.expr.names[key]=value

    def substitutions(self, operations):
        return [{self.symbols[k]:self.expr.read(v) for k,v in operation.items()} for operation in operations]

    @staticmethod
    def apply(value, operations):
        for operation in operations: value=substitute(value,operation)
        return simplify(value)

    def momentum(self, coefficients):
        return sum((sp.Rational(v)*self.momenta[k] for k,v in coefficients.items()),sp.zeros(4,1))

    def wick(self, graph):
        from tools.symbolic_tensor import from_graph
        projectors={v['id']:{} for v in graph['vertices'] if v['rule_id']=='external_projector'}
        return {'sign':sp.Integer(from_graph(graph,projectors)['sign'])}

    def normalization(self, graph):
        from tools.symbolic_tensor import from_graph,normalization
        external=[v for v in graph['vertices'] if v['rule_id']=='external_projector']
        projectors={v['id']:p for v,p in zip(external,self.projectors)}
        network=from_graph(graph,projectors)
        return normalization(graph,self,network)


def definition_errors(spec):
    try:
        ProcessDefinitions(spec)
        return []
    except (ValueError,KeyError,TypeError,SyntaxError,IndexError,AttributeError,ZeroDivisionError,sp.PolynomialError) as exc:
        return [str(exc)]
