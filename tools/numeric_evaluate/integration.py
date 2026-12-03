"""Lower definite integral expressions to one VEGAS unit-cube integrand.

Integral variables have lexical scope. Products use independent variables;
sums share a unit cube of the largest dimension, with unit-volume padding.
No upstream physics, Fourier transform or normalization is recomputed here.
"""
from itertools import product
import sympy as sp
from sympy.core.function import AppliedUndef
from .special_functions import numeric_bind


def impact_distances(expression):
    """Distances consumed by the declared perturbative evolution functions."""
    distances=set()
    for call in expression.atoms(AppliedUndef):
        if call.func.__name__=='SudakovS':distances.add(call.args[1])
        elif call.func.__name__=='QuarkRG':distances.add(call.args[0])
    return sorted(distances,key=str)


def impact_envelopes(distances, variables, upper):
    """Enclose declared distance domains in Cartesian boxes when provable.

    A diagonal positive sum of squared real integration coordinates bounds
    each coordinate. Other geometries retain their original coordinate map
    and the exact distance-domain guard; no guessed box is substituted.
    """
    boxes={}
    def keep(variable,lo,hi):
        old=boxes.get(variable,(-sp.oo,sp.oo))
        boxes[variable]=(sp.Max(old[0],lo),sp.Min(old[1],hi))
    for distance in distances:
        if distance in variables:
            keep(distance,sp.S.Zero,upper)
            continue
        norms=list(distance.args) if distance.func==sp.Max else [distance]
        for norm in norms:
            if not norm.is_Pow or norm.exp!=sp.Rational(1,2):continue
            polynomial=norm.base.as_poly(*variables) if variables else None
            if polynomial is None:continue
            terms=polynomial.terms()
            if any(coefficient.is_nonnegative is not True or
                   (sum(powers)!=0 and (sum(powers)!=2 or 2 not in powers))
                   for powers,coefficient in terms):continue
            for powers,coefficient in terms:
                if sum(powers)==2 and coefficient.is_positive:
                    variable=variables[powers.index(2)]
                    radius=upper/sp.sqrt(coefficient)
                    keep(variable,-radius,radius)
    return boxes


class IntegralTerms:
    def __init__(self, expression, reserved=()):
        self.used = {s.name for s in expression.atoms(sp.Symbol)} | set(reserved)
        self.counter = 0

    def fresh(self, original):
        while True:
            self.counter += 1
            name = 'quad_v' + str(self.counter)
            if name not in self.used:
                self.used.add(name)
                return sp.Symbol(name, **original.assumptions0)

    def read(self, node, scope=None):
        scope = scope or {}
        if isinstance(node, sp.Integral):
            local = dict(scope)
            limits = []
            # SymPy stores innermost first. Bind outer limits before inner ones.
            for limit in reversed(node.limits):
                if len(limit) != 3 or not isinstance(limit[0], sp.Symbol):
                    raise ValueError('VEGAS requires definite limits for ' + str(limit))
                original, lo, hi = limit
                lo, hi = lo.xreplace(local), hi.xreplace(local)
                if lo.has(sp.Integral) or hi.has(sp.Integral):
                    raise ValueError('Integral-valued integration bounds need evaluation: ' + str(limit))
                variable = self.fresh(original)
                limits.append((variable, lo, hi, original.name))
                local[original] = variable
            return [(body, limits + inner) for body, inner in self.read(node.function, local)]
        if not node.has(sp.Integral):
            return [(node.xreplace(scope), [])]
        if node.is_Add:
            return [term for item in node.args for term in self.read(item, scope)]
        if node.is_Mul:
            terms = [(sp.S.One, [])]
            for item in node.args:
                terms = [(a * b, left + right)
                         for (a, left), (b, right) in product(terms, self.read(item, scope))]
            return terms
        if node.is_Pow and node.exp.is_Integer and node.exp >= 0:
            terms = [(sp.S.One, [])]
            # Each copy gets its own bound variables, including (Integral f)^2.
            for _ in range(int(node.exp)):
                terms = [(a * b, left + right)
                         for (a, left), (b, right) in product(terms, self.read(node.base, scope))]
            return terms
        raise ValueError('Cannot combine an integral inside ' + str(node.func)
                         + ' into a joint VEGAS integrand: ' + str(node))


def lower(expression, config, radial):
    """Flatten linear nests/products and map dependent or infinite domains.

    Endpoint cuts retain the existing numerical policy. Perturbative evolution
    distances are restricted below 1/Lambda in either Cartesian or radial
    coordinates. Unrelated infinite domains retain their mathematical maps.
    The signed Jacobian preserves reversed finite limits.
    """
    lifter = IntegralTerms(expression, config['symbols'])
    terms = lifter.read(expression)
    dimension = max((len(limits) for _, limits in terms), default=0)
    unit = []
    for index in range(dimension):
        name = 'quad_u' + str(index + 1)
        while name in lifter.used:
            name += '_'
        lifter.used.add(name)
        unit.append(sp.Symbol(name, real=True))
    eps = sp.Float(config['integration']['endpoint_cut'])
    span = 1 - 2 * eps
    pieces = []
    records = []

    def bind(value):
        return numeric_bind(value,config['symbols'])

    for body, limits in terms:
        body=bind(body)
        distances=impact_distances(body)
        upper=sp.Float(config['integration']['bmax'])
        boxes=impact_envelopes(distances,[limit[0] for limit in limits],upper)
        replacements = {}
        jacobian = sp.S.One
        coordinates = []
        empty = False
        for index, (variable, source_lo, source_hi, original) in enumerate(limits):
            lo = bind(source_lo).xreplace(replacements)
            hi = bind(source_hi).xreplace(replacements)
            missing = (lo.free_symbols | hi.free_symbols) - set(unit[:index])
            if missing:
                raise ValueError('Unbound or non-outer symbols in limits for ' + original
                                 + ': ' + ', '.join(sorted(map(str, missing))))
            cutoff = hi == sp.oo and original in radial
            if cutoff:
                hi = sp.Float(config['integration']['bmax'])
            envelope=False
            if variable in boxes:
                boxlo,boxhi=boxes[variable]
                # Clip infinite endpoints only when the resulting orientation
                # is established. Finite domains use the exact support guard.
                candidate_lo=boxlo if lo == -sp.oo else lo
                candidate_hi=boxhi if hi == sp.oo else hi
                width=candidate_hi-candidate_lo
                if width.is_positive:
                    envelope=(candidate_lo!=lo or candidate_hi!=hi)
                    lo,hi=candidate_lo,candidate_hi
                elif width.is_nonpositive and (lo == -sp.oo or hi == sp.oo):
                    empty=True
                    break
            t = eps + span * unit[index]
            if lo == -sp.oo and hi == sp.oo:
                value = sp.tan(sp.pi * (t - sp.Rational(1, 2)))
                derivative = sp.pi * span / sp.cos(sp.pi * (t - sp.Rational(1, 2)))**2
            elif hi == sp.oo and not lo.has(sp.oo, -sp.oo):
                value = lo + t / (1 - t)
                derivative = span / (1 - t)**2
            elif lo == -sp.oo and not hi.has(sp.oo, -sp.oo):
                value = hi - (1 - t) / t
                derivative = span / t**2
            elif not lo.has(sp.oo, -sp.oo) and not hi.has(sp.oo, -sp.oo):
                if lo.is_extended_real is False or hi.is_extended_real is False:
                    raise ValueError('Non-real VEGAS integration bounds for ' + original)
                width = hi - lo
                if width == 0:
                    empty = True
                    break
                value = lo + width * t
                derivative = width * span
            else:
                raise ValueError('Undefined infinite integration bounds for ' + original)
            replacements[variable] = value
            jacobian *= derivative
            coordinates.append(dict(source_variable=original, scoped_variable=str(variable),
                                    lower=str(source_lo), upper=str(source_hi),
                                    unit_variable=str(unit[index]), value=str(value),
                                    effective_lower=str(lo),effective_upper=str(hi),
                                    jacobian=str(derivative), radial_cutoff=cutoff,
                                    impact_domain_envelope=envelope))
        raw = sp.S.Zero if empty else body.xreplace(replacements) * jacobian
        domain=[] if empty else [distance.xreplace(replacements) for distance in distances]
        condition=sp.And(*(sp.And(value>0,value<upper) for value in domain))
        mapped=sp.Piecewise((raw,condition),(0,True)) if domain else raw
        pieces.append(dict(body=raw,distances=domain,upper=upper,expression=mapped))
        records.append(dict(coordinates=coordinates, jacobian=str(jacobian),
                            dimension=len(limits), empty=empty,
                            impact_domains=[dict(distance=str(original),mapped_distance=str(value),
                                                 lower=0.,upper=float(upper),policy='perturbative b < 1/Lambda_QCD')
                                            for original,value in zip(distances,domain)]))
    return dict(body=sp.Add(*(piece['expression'] for piece in pieces)),pieces=pieces,variables=unit,
                bounds=[[v.name, 0.0, 1.0] for v in unit],
                terms=records, endpoint_cut=float(eps),
                method='joint_unit_cube', dimension=dimension)
