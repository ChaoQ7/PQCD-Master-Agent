"""Compile frozen, declarative S-wave line shapes into scalar expressions.

Only the listed arithmetic/functions are accepted. No eval, executable CQ or
P-wave moment conversion is used. The same expression feeds Python and C++.
"""
import ast
import math
import sympy as sp


_BINARY={ast.Add:lambda a,b:a+b,ast.Sub:lambda a,b:a-b,
         ast.Mult:lambda a,b:a*b,ast.Div:lambda a,b:a/b,ast.Pow:lambda a,b:a**b}
_COMPARE={ast.Lt:sp.Lt,ast.LtE:sp.Le,ast.Gt:sp.Gt,ast.GtE:sp.Ge}


def formula(text, resolve, *, call=None):
    def read(node):
        if isinstance(node,ast.Constant) and type(node.value) in (int,float) and math.isfinite(node.value):
            return sp.Rational(str(node.value))
        if isinstance(node,ast.Name) and not node.id.startswith('_'):
            return {'I':sp.I,'Pi':sp.pi}.get(node.id) if node.id in ('I','Pi') else resolve(node.id)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.UAdd,ast.USub)):
            return -read(node.operand) if isinstance(node.op,ast.USub) else read(node.operand)
        if isinstance(node,ast.BinOp) and type(node.op) in _BINARY:
            return _BINARY[type(node.op)](read(node.left),read(node.right))
        if isinstance(node,ast.Compare) and len(node.ops)==1 and type(node.ops[0]) in _COMPARE:
            return _COMPARE[type(node.ops[0])](read(node.left),read(node.comparators[0]))
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and not node.keywords:
            name=node.func.id;args=[read(a) for a in node.args]
            if name=='Select' and len(args)==3:return sp.Piecewise((args[1],args[0]),(args[2],True))
            if name=='Max' and len(args)==2:return sp.Max(*args)
            if name=='CSqrt' and len(args)==1:
                # Principal positive-imaginary root below each real threshold.
                x=args[0]
                return sp.sqrt(sp.Max(x,0))+sp.I*sp.sqrt(sp.Max(-x,0))
            functions={'Sqrt':sp.sqrt,'Exp':sp.exp,'Log':sp.log,'Abs':sp.Abs}
            if name in functions and len(args)==1:return functions[name](*args)
            if call is not None:return call(name,args)
        raise ValueError('Unsupported S-wave formula syntax: '+ast.dump(node))
    if not isinstance(text,str) or len(text)>16000:raise ValueError('Invalid S-wave formula')
    return read(ast.parse(text,mode='eval').body)


def recipe_expression(recipe, parameters, omega):
    if set(recipe)!={'auxiliary','expression'} or not isinstance(recipe['auxiliary'],dict):
        raise ValueError('Invalid frozen S-wave recipe')
    aux=recipe['auxiliary'];memo={}
    def resolve(name,stack=()):
        if name in memo:return memo[name]
        if name=='omega':return omega
        if name in parameters:return parameters[name]
        if name in stack:raise ValueError('Cyclic S-wave line-shape recipe: '+name)
        if name not in aux:raise ValueError('Undefined S-wave symbol: '+name)
        result=formula(aux[name],lambda n:resolve(n,(*stack,name)))
        memo[name]=result
        return result
    return formula(recipe['expression'],resolve)


def validate_recipe(record, recipe):
    parameters={n:sp.Symbol(n,real=True) for n in record['parameters']}
    # All recipes use real mass coordinates, and explicit CSqrt for closed channels.
    recipe_expression(recipe,parameters,sp.Symbol('omega',real=True))


def form_factor_expression(model, recipe):
    parameters={n:sp.Rational(str(model.parameter(n))) for n in model.record['parameters']}
    return recipe_expression(recipe,parameters,sp.Symbol('omega',real=True))


def validate_parameters(model):
    for name in ('m_f','m_pi','m_pi0','m_k','m_k0','m_eta','m_one','m_two','width','a_bugg'):
        if name in model._values and model._values[name] <= 0:
            raise ValueError(name+': S-wave mass/scale must be positive')
    for name in ('alpha','alpha_above','alpha_below'):
        if name in model._values and model._values[name] < 0:
            raise ValueError(name+': S-wave damping must be nonnegative')
    if model._values['nc'] != 3:raise ValueError('S-wave projector has fixed Nc=3')
    if model.record['s_wave']['model'] in ('f500_bw','f500_bugg') and model._values['m_f']<=2*model._values['m_pi']:
        raise ValueError('f500 reference mass must be above the pion threshold')
    if model.record['s_wave']['model']=='lass_epjc2021':
        if model._values['m_f'] <= model._values['m_one']+model._values['m_two']:
            raise ValueError('LASS pole must be above daughter threshold')
        if model._values['a_lass']==0:raise ValueError('LASS scattering length must be nonzero')


def threshold(model):
    return float(formula(model.record['s_wave']['threshold_expression'],
                         lambda n:sp.Rational(str(model.parameter(n)))))


def check_coordinates(model, coordinates):
    import numpy as np
    z=np.asarray(coordinates['z']);omega=np.asarray(coordinates['omega'])
    if (np.iscomplexobj(z) or np.iscomplexobj(omega) or not np.all(np.isfinite(z))
            or not np.all(np.isfinite(omega)) or np.any(z<=0) or np.any(z>=1)
            or np.any(omega<=0) or np.any(omega<threshold(model))):
        raise ValueError(model.record['name']+': require 0<z<1 and real omega at/above the physical daughter threshold')


def evaluate(model,symbol,coordinates):
    import numpy as np
    check_coordinates(model,coordinates)
    from .cpp_program import da_expression
    cache=getattr(model,'_s_wave_functions',{})
    if symbol not in cache:
        cache[symbol]=sp.lambdify([sp.Symbol(n,real=True) for n in model.record['variables']],
                                 da_expression(model,symbol),'numpy')
        model._s_wave_functions=cache
    value=complex(cache[symbol](*[coordinates[n] for n in model.record['variables']]))
    if not np.isfinite(value):raise ValueError(symbol+': nonfinite S-wave model value')
    return value
