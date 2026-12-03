"""Numerical special functions and preservation of declared boundary limits."""
import numpy as np
import sympy as sp
from scipy import special


BESSEL_NODES=(sp.besseli,sp.besselk,sp.besselj,sp.bessely,sp.hankel1,sp.hankel2)


def balance_numeric_products(expression):
    """Fold compensating coefficients before conversion to binary64.

    Symbolic rational collection can leave a tiny scalar multiplying a sum
    with huge coefficients, even when every expanded coefficient is ordinary.
    Expanding multiplication only on this exceptional path avoids 0 * inf in
    both generated Python and C++, without changing any physical parameter.
    """
    def outside(number):
        value=float(number)
        return not np.isfinite(value) or (value==0 and number.is_zero is not True)
    if any(outside(number) for number in expression.atoms(sp.Float)):
        expression=sp.expand_mul(expression)
        if any(outside(number) for number in expression.atoms(sp.Float)):
            raise ValueError('Numerical coefficient remains outside binary64 range after balancing scalar products')
    return expression


def input_value(value):
    """JSON-safe real or complex physical input, without discarding its phase."""
    if isinstance(value,dict) and set(value)=={'real','imag'}:
        return input_value(value['real'])+sp.I*input_value(value['imag'])
    if type(value) not in (int,float) or not np.isfinite(value):
        raise ValueError('Physical inputs must be finite numbers or {real, imag}')
    return sp.sympify(value)


def boundary_value(real,direction):
    real,direction=np.broadcast_arrays(real,direction)
    result=np.array(real,dtype=complex,copy=True)
    result.imag=np.where(result.imag==0,np.copysign(0.,direction),result.imag)
    return result


def boundary_power(real,exponent,direction):
    return np.power(boundary_value(real,direction),exponent)


def numeric_bind(expression,bindings):
    """Bind real parameters without erasing a declared +/- i0 at a cut.

    Regulators explicitly bound to zero retain their approach direction in
    fractional powers and Bessel arguments. No regulator is invented.
    """
    values={s:input_value(bindings[s.name]) for s in expression.free_symbols if s.name in bindings}
    regulators=[s for s,value in values.items() if s.name in ('epsilon','i0') and value==0]
    if not regulators:return balance_numeric_products(expression.subs(values))

    def imaginary_direction(base):
        coefficient=sum((sp.diff(base,s).subs(values) for s in regulators),sp.S.Zero)
        # Numerical scalar inputs and integration coordinates are real. The
        # exact source imaginary unit still determines the sign of the limit.
        real={s:sp.Dummy(real=True) for s in coefficient.free_symbols}
        return sp.simplify(sp.im(coefficient.xreplace(real))).xreplace({v:k for k,v in real.items()})

    def keep_limit(node):
        if node.is_Pow and node.exp.is_integer is not True and node.base.has(*regulators):
            base=node.base.subs(values);exponent=node.exp.subs(values)
            direction=imaginary_direction(node.base)
            if not base.has(sp.I) and exponent.is_integer is not True and direction!=0:
                return sp.Function('BoundaryPower')(base,exponent,direction)
        if node.func in BESSEL_NODES and node.args[1].has(*regulators):
            order,argument=node.args
            bound=argument.subs(values);direction=imaginary_direction(argument)
            if not bound.has(sp.I) and direction!=0:
                return node.func(order.subs(values),sp.Function('BoundaryValue')(bound,direction))
        return node
    return balance_numeric_products(sp.bottom_up(expression,keep_limit).subs(values))


def promote_complex_powers(expression):
    """Preserve principal powers in Bessel arguments and algebraic prefactors.

    SymPy may rewrite J(v,-z) as (-z)**v/z**v*J(v,z). These prefactors need the
    same branch handling as the argument. Real evolution/DA/Max arguments and
    impact distances keep their declared real arithmetic.
    """
    def promote(node):
        if (node.is_Pow and node.exp.is_integer is not True
                and node.base.is_nonnegative is not True
                and not node.base.has(sp.I,*BESSEL_NODES)
                and not any(str(f.func) in ('BoundaryPower','BoundaryValue')
                            for f in node.base.atoms(sp.Function))):
            return sp.Function('BoundaryPower')(node.base,node.exp,sp.S.One)
        return node
    def walk(node):
        if node.func in BESSEL_NODES:
            argument=node.args[1]
            explicit=any(str(f.func) in ('BoundaryValue','BoundaryPower','BesselArgument')
                         for f in argument.atoms(sp.Function))
            def argument_powers(value):
                # Max/Min/Abs/step define real distances or orderings. Their
                # operands stay real even when the final argument is complex.
                if value.func in (sp.Max,sp.Min,sp.Abs,sp.Heaviside) or not value.args:return value
                return promote(value.func(*(argument_powers(arg) for arg in value.args)))
            argument=argument_powers(argument)
            # A signed zero created by ordinary complex arithmetic (e.g.
            # -sqrt(positive)) is not a declared lower-side analytic limit.
            if not explicit:argument=sp.Function('BesselArgument')(argument)
            return node.func(node.args[0],argument)
        if node.is_Function or not node.args:return node
        return promote(node.func(*(walk(arg) for arg in node.args)))
    return walk(expression)


def sincospi(v):
    """Reduce before multiplying by pi; integer/half-integer zeros are exact."""
    r=np.fmod(v,2.)
    r=np.where(r>1,r-2,np.where(r<-1,r+2,r))
    a=np.abs(r)
    return (np.copysign(np.sin(np.pi*np.where(a<=.5,a,1-a)),r),
            np.where(a<=.5,np.sin(np.pi*(.5-a)),-np.sin(np.pi*(a-.5))))


def bessel(name,order,argument):
    """SciPy reference with stable order reflection and signed-zero cuts."""
    order,argument=np.broadcast_arrays(order,np.asarray(argument,dtype=complex))
    functions=dict(besseli=special.iv,besselk=special.kv,besselj=special.jv,
                   bessely=special.yv,hankel1=special.hankel1,hankel2=special.hankel2)

    def positive(family,v,z):
        result=np.array(functions[family](v,z),dtype=complex,copy=True)
        cut=(z.real<0)&(z.imag==0)
        if np.any(cut):
            a=v[cut];x=-z.real[cut]
            side=np.where(np.signbit(z.imag[cut]),-1.,1.)
            sine,cosine=sincospi(a);phase=cosine+1j*side*sine
            if family in ('besseli','besselj'):
                value=phase*functions[family](a,x)
            elif family=='besselk':
                value=np.conjugate(phase)*special.kv(a,x)-side*1j*np.pi*special.iv(a,x)
            else:
                j=phase*special.jv(a,x)
                y=np.conjugate(phase)*special.yv(a,x)+side*2j*cosine*special.jv(a,x)
                value=y if family=='bessely' else j+(1j if family=='hankel1' else -1j)*y
            result[cut]=value
        return result

    v=np.abs(order);result=positive(name,v,argument)
    if name=='besselk':return result
    negative=order<0
    integer=negative&(v==np.floor(v))
    if np.any(integer) and name!='besseli':
        result[integer]*=sincospi(v[integer])[1]
    fractional=negative&~integer
    if np.any(fractional):
        a=v[fractional];z=argument[fractional]
        sine,cosine=sincospi(a);value=result[fractional]
        if name=='besseli':value=value+(2/np.pi)*sine*positive('besselk',a,z)
        elif name=='besselj':value=cosine*value-sine*positive('bessely',a,z)
        elif name=='bessely':
            reflected=sine*positive('besselj',a,z)
            active=cosine!=0
            reflected[active]+=cosine[active]*value[active]
            value=reflected
        else:value=(cosine+(1j if name=='hankel1' else -1j)*sine)*value
        result[fractional]=value
    return result


def numerical_functions():
    return {**{name:(lambda order,z,_name=name:bessel(_name,order,z))
                for name in ('besseli','besselk','besselj','bessely','hankel1','hankel2')},
            'BoundaryValue':boundary_value,'BoundaryPower':boundary_power,
            'BesselArgument':lambda z:boundary_value(z,1.)}
