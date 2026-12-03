"""Library-declared auxiliary light rays bound to original external momenta.

The direction is inferred only when the declared momentum determines it.
Undetermined rays remain formal vectors; explicit YAML aliases are checked.
No state names, DA argument reflections or hard spectator projections enter.
"""
from symbolic.engine_api import scalar as sp, algebra


def validate_definition(value):
    if (not isinstance(value, dict) or value.get('kind') != 'lightlike_dual_pair'
            or value.get('along') != 'n' or value.get('opposite') != 'v'
            or value.get('normalization') != 'SP(n,v)=1'
            or not isinstance(value.get('source'), str)):
        raise ValueError('reference_vectors requires a sourced lightlike_dual_pair: n along momentum, v opposite, SP(n,v)=1')


def bind(context, projector):
    definition = projector.get('reference_vectors')
    if definition is None:
        return None
    validate_definition(definition)
    aliases = projector['symbol_aliases']
    momentum = context.vector(aliases['p'])
    zero = lambda value: sp.expand(value) == 0
    # Four-vector components are Cartesian at this boundary. A null momentum
    # on either longitudinal ray determines its orientation without guessing
    # signs of symbolic masses or energy fractions.
    direction = None
    if zero(momentum[1]) and zero(momentum[2]):
        if zero(momentum[0]-momentum[3]) and not zero(momentum[0]+momentum[3]):
            direction = 1
        elif zero(momentum[0]+momentum[3]) and not zero(momentum[0]-momentum[3]):
            direction = -1
        elif getattr(momentum[3], 'is_positive', None) is True:
            direction = 1
        elif getattr(momentum[3], 'is_negative', None) is True:
            direction = -1
    names = {role: aliases[role] for role in ('n', 'v')}
    explicit = {role: name in context.declared_auxiliary_vectors for role, name in names.items()}
    conditions=[]
    if direction is not None:
        expected = {'n': sp.ImmutableMatrix([1,0,0,direction])/sp.sqrt(2),
                    'v': sp.ImmutableMatrix([1,0,0,-direction])/sp.sqrt(2)}
        for role,name in names.items():
            if explicit[role]:
                vector=context.vector(name)
                # Permit a reciprocal rescaling of the null pair. Its n*v
                # projector is invariant; the ray orientation is compulsory.
                if any(not zero(vector[i]*expected[role][0]-vector[0]*expected[role][i]) for i in range(4)):
                    raise ValueError('LCDA reference direction conflicts with declared momentum: '+name)
                scale=sp.expand(vector[0]/expected[role][0])
                if scale == 0 or getattr(scale,'is_negative',None) is True:
                    raise ValueError('LCDA reference ray must point along its declared orientation: '+name)
                if getattr(scale,'is_positive',None) is not True:conditions.append(str(scale)+' > 0')
            else:
                context.vectors[name]=expected[role]
                context.vector_definitions.pop(name,None)
    if direction is not None or all(explicit.values()):
        n,v=(context.vector(names[role]) for role in ('n','v'))
        for value,target,label in ((algebra.MinkowskiDot(n,n),0,'n^2'),
                                   (algebra.MinkowskiDot(v,v),0,'v^2'),
                                   (algebra.MinkowskiDot(n,v),1,'n.v')):
            residual=sp.expand(value-target)
            if residual != 0:
                raise ValueError('LCDA reference pair violates '+label+': '+str(residual))
    else:
        for name in names.values():context.vector(name)
    if direction is None and all(explicit.values()):
        for role,sign in (('n',1),('v',-1)):
            ray=context.vector(names[role])
            cross=[sp.expand(ray[i]*momentum[j]-ray[j]*momentum[i]) for i,j in ((1,2),(1,3),(2,3))]
            if any(value != 0 and not value.free_symbols for value in cross):
                raise ValueError('Explicit LCDA '+role+' is not '+('along' if sign==1 else 'opposite')+' the declared external momentum')
            orientation=sp.expand(sign*sum(ray[i]*momentum[i] for i in (1,2,3)))
            if getattr(orientation,'is_negative',None) is True or orientation == 0:
                raise ValueError('Explicit LCDA '+role+' must point '+('along' if sign==1 else 'opposite')+' the declared external momentum')
            conditions.extend(str(value)+' = 0' for value in cross if value != 0)
            if getattr(orientation,'is_positive',None) is not True:conditions.append(str(orientation)+' > 0')
    return dict(state=projector['state'],source=definition['source'],momentum=aliases['p'],
        aliases=names,explicit=explicit,direction=direction,unresolved_direction_conditions=conditions,
        status='bound' if direction is not None else ('explicit_direction_unresolved' if conditions else 'bound_explicit') if all(explicit.values()) else 'symbolic_direction_unresolved',
        vectors={role:[str(x) for x in context.vector(name)] for role,name in names.items()})
