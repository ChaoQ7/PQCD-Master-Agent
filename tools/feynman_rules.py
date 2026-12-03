"""Built-in indexed Feynman rules for momentum-space amplitude construction.

External projectors are bound from LCDA; weak operators from the Hamiltonian.
Vertex/propagator tensors are consumed by the generic amplitude assembler.
Call get_rules() for an isolated registry copy.
"""
from copy import deepcopy

_REGISTRY = {'version': 'indexed_rules_v1',
 'status': 'draft_requires_convention_review',
 'conventions': {'sigma': 'i[gamma_mu,gamma_nu]/2',
                 'gauge': 'Feynman',
                 'denominator': '1/(ell^2-m^2+i0)'},
 'note': 'Generic indexed construction rules. Projectors and charge-flow conventions remain task '
         'inputs; no scalar coefficient is imported.',
 'rules': {'quark_gluon': {'kind': 'vertex',
                           'bindings': [],
                           'indices': {'si': 'spinor',
                                       'so': 'spinor',
                                       'ci': 'fundamental',
                                       'co': 'fundamental',
                                       'mu': 'lorentz',
                                       'a': 'adjoint'},
                           'expression': {'op': 'Times',
                                          'args': [{'op': 'Symbol', 'name': 'I'},
                                                   {'op': 'Symbol', 'name': 'gs'},
                                                   {'op': 'Gamma',
                                                    'args': [{'index': 'mu'},
                                                             {'index': 'so'},
                                                             {'index': 'si'}]},
                                                   {'op': 'Generator',
                                                    'args': [{'index': 'a'},
                                                             {'index': 'co'},
                                                             {'index': 'ci'}]}]}},
           'vector_current': {'kind': 'vertex',
                              'bindings': [],
                              'indices': {'si': 'spinor',
                                          'so': 'spinor',
                                          'ci': 'fundamental',
                                          'co': 'fundamental',
                                          'mu': 'lorentz'},
                              'expression': {'op': 'Times',
                                             'args': [{'op': 'Gamma',
                                                       'args': [{'index': 'mu'},
                                                                {'index': 'so'},
                                                                {'index': 'si'}]},
                                                      {'op': 'ColorDelta',
                                                       'args': [{'index': 'co'}, {'index': 'ci'}]}]}},
           'tensor_current': {'kind': 'vertex',
                              'bindings': [],
                              'indices': {'si': 'spinor',
                                          'so': 'spinor',
                                          'ci': 'fundamental',
                                          'co': 'fundamental',
                                          'mu': 'lorentz',
                                          'nu': 'lorentz'},
                              'expression': {'op': 'Times',
                                             'args': [{'op': 'Sigma',
                                                       'args': [{'index': 'mu'},
                                                                {'index': 'nu'},
                                                                {'index': 'so'},
                                                                {'index': 'si'}]},
                                                      {'op': 'ColorDelta',
                                                       'args': [{'index': 'co'}, {'index': 'ci'}]}]}},
           'baryon_projector': {'kind': 'vertex',
                                'bindings': ['projector'],
                                'indices': {'s0':'spinor','s1':'spinor','s2':'spinor',
                                            'c0':'fundamental','c1':'fundamental','c2':'fundamental'},
                                'expression': {'op':'BaryonProjector','args':[
                                    {'binding':'projector'}, {'index':'s0'}, {'index':'s1'}, {'index':'s2'},
                                    {'index':'c0'}, {'index':'c1'}, {'index':'c2'}]}},
           'external_projector': {'kind': 'vertex',
                                  'bindings': ['projector'],
                                  'indices': {'si': 'spinor',
                                              'so': 'spinor',
                                              'ci': 'fundamental',
                                              'co': 'fundamental'},
                                  'expression': {'op': 'ExternalProjector',
                                                 'args': [{'binding': 'projector'},
                                                          {'index': 'so'},
                                                          {'index': 'si'},
                                                          {'index': 'co'},
                                                          {'index': 'ci'}]}},
           'quark_propagator': {'kind': 'propagator',
                                'bindings': ['momentum', 'mass', 'i0'],
                                'indices': {'si': 'spinor',
                                            'so': 'spinor',
                                            'ci': 'fundamental',
                                            'co': 'fundamental'},
                                'expression': {'op': 'Times',
                                               'args': [{'op': 'Symbol', 'name': 'I'},
                                                        {'op': 'DiracNumerator',
                                                         'args': [{'binding': 'momentum'},
                                                                  {'binding': 'mass'},
                                                                  {'index': 'so'},
                                                                  {'index': 'si'}]},
                                                        {'op': 'ColorDelta',
                                                         'args': [{'index': 'co'}, {'index': 'ci'}]},
                                                        {'op': 'FeynmanDenominator',
                                                         'args': [{'binding': 'momentum'},
                                                                  {'binding': 'mass'},
                                                                  {'binding': 'i0'}]}]}},
           'gluon_propagator': {'kind': 'propagator',
                                'bindings': ['momentum', 'mass', 'i0'],
                                'indices': {'mu': 'lorentz',
                                            'nu': 'lorentz',
                                            'a': 'adjoint',
                                            'b': 'adjoint'},
                                'expression': {'op': 'Times',
                                               'args': [-1,
                                                        {'op': 'Symbol', 'name': 'I'},
                                                        {'op': 'Metric',
                                                         'args': [{'index': 'mu'}, {'index': 'nu'}]},
                                                        {'op': 'AdjointDelta',
                                                         'args': [{'index': 'a'}, {'index': 'b'}]},
                                                        {'op': 'FeynmanDenominator',
                                                         'args': [{'binding': 'momentum'},
                                                                  {'binding': 'mass'},
                                                                  {'binding': 'i0'}]}]}}}}


# Indexed tensors remain symbolic until the amplitude assembler contracts them.
def _op(name, *args): return {'op': name, 'args': list(args)}
def _idx(name): return {'index': name}
def _sym(name): return {'op': 'Symbol', 'name': name}
def _bind(name): return {'binding': name}
def _mul(*args): return _op('Times', *args)
def _add(*args): return _op('Plus', *args)
def _metric(a,b): return _op('Metric', _idx(a), _idx(b))
def _f(a,b,c): return _op('StructureConstant', _idx(a), _idx(b), _idx(c))
def _p(p,mu): return _op('MomentumComponent', _bind(p), _idx(mu))
def _diff(p,q,mu): return _add(_p(p,mu), _mul(-1,_p(q,mu)))
def _rule(kind, bindings, indices, expression, **metadata):
    return dict(kind=kind, bindings=bindings, indices=indices, expression=expression, **metadata)


def _extended_rules():
    I, gs, e = _sym('I'), _sym('gs'), _sym('e')
    spin = dict(si='spinor',so='spinor')
    color = dict(ci='fundamental',co='fundamental')
    gamma = _op('Gamma',_idx('mu'),_idx('so'),_idx('si'))
    delta = _op('ColorDelta',_idx('co'),_idx('ci'))
    triple = _mul(gs,_f('a','b','c'),_add(
        _mul(_metric('mu','nu'),_diff('p','q','rho')),
        _mul(_metric('nu','rho'),_diff('q','r','mu')),
        _mul(_metric('rho','mu'),_diff('r','p','nu'))))
    # e is an internal adjoint sum, local to this vertex.
    quartic = _mul(-1,I,gs,gs,_add(
        _mul(_f('a','b','e'),_f('c','d','e'),_add(_mul(_metric('mu','rho'),_metric('nu','sigma')),_mul(-1,_metric('mu','sigma'),_metric('nu','rho')))),
        _mul(_f('a','c','e'),_f('b','d','e'),_add(_mul(_metric('mu','nu'),_metric('rho','sigma')),_mul(-1,_metric('mu','sigma'),_metric('nu','rho')))),
        _mul(_f('a','d','e'),_f('b','c','e'),_add(_mul(_metric('mu','nu'),_metric('rho','sigma')),_mul(-1,_metric('mu','rho'),_metric('nu','sigma'))))))
    denominator = _op('FeynmanDenominator',_bind('momentum'),0,_bind('i0'))
    return {
        'dipole_derivative': _rule('vertex',['momentum','chirality'],dict(**spin,mu='lorentz'),
            _op('DipoleMatrix',_bind('momentum'),_idx('mu'),_idx('so'),_idx('si'),_bind('chirality'))),
        'dipole_contact': _rule('vertex',['chirality'],dict(**spin,mu='lorentz',nu='lorentz'),
            _op('ChiralSigma',_idx('mu'),_idx('nu'),_idx('so'),_idx('si'),_bind('chirality'))),
        'three_gluon': _rule('vertex',['p','q','r'],dict(a='adjoint',b='adjoint',c='adjoint',mu='lorentz',nu='lorentz',rho='lorentz'),triple),
        'four_gluon': _rule('vertex',[],dict(a='adjoint',b='adjoint',c='adjoint',d='adjoint',e='adjoint',mu='lorentz',nu='lorentz',rho='lorentz',sigma='lorentz'),quartic,local_indices=['e']),
        'quark_photon': _rule('vertex',['charge'],dict(**spin,**color,mu='lorentz'),_mul(I,e,_bind('charge'),gamma,delta)),
        'lepton_photon': _rule('vertex',['charge'],dict(**spin,mu='lorentz'),_mul(I,e,_bind('charge'),gamma)),
        'photon_propagator': _rule('propagator',['momentum','i0'],dict(mu='lorentz',nu='lorentz'),_mul(-1,I,_metric('mu','nu'),denominator)),
        'lepton_propagator': _rule('propagator',['momentum','mass','i0'],spin,_mul(I,_op('DiracNumerator',_bind('momentum'),_bind('mass'),_idx('so'),_idx('si')),_op('FeynmanDenominator',_bind('momentum'),_bind('mass'),_bind('i0')))),
        'ghost_propagator': _rule('propagator',['momentum','i0'],dict(a='adjoint',b='adjoint'),_mul(I,_op('AdjointDelta',_idx('a'),_idx('b')),denominator),statistics='anticommuting'),
        'ghost_gluon': _rule('vertex',['p_antighost'],dict(a='adjoint',b='adjoint',c='adjoint',mu='lorentz'),_mul(-1,gs,_f('a','b','c'),_p('p_antighost','mu')),port_order=['antighost','gluon','ghost']),
        'axial_current': _rule('vertex',[],dict(**spin,**color,mu='lorentz'),_mul(_op('AxialGamma',_idx('mu'),_idx('so'),_idx('si')),delta)),
        'scalar_current': _rule('vertex',[],dict(**spin,**color),_mul(_op('Identity',_idx('so'),_idx('si')),delta)),
        'pseudoscalar_current': _rule('vertex',[],dict(**spin,**color),_mul(_op('Gamma5',_idx('so'),_idx('si')),delta)),
        'pseudotensor_current': _rule('vertex',[],dict(**spin,**color,mu='lorentz',nu='lorentz'),
            _mul(_op('SigmaGamma5',_idx('mu'),_idx('nu'),_idx('so'),_idx('si')),delta)),
    }


def get_rules():
    """Return isolated built-in rules; no external rule files are read."""
    result = deepcopy(_REGISTRY)
    result['version'] = 'indexed_rules_v2'
    result['rules'].update(_extended_rules())
    result['conventions'].update({
        'metric': 'g=(1,-1,-1,-1)',
        'momenta': 'all vertex momenta incoming; p+q+r=0 at three_gluon',
        'fourier': 'fields expanded with exp(-i p.x)',
        'qed': 'vertex +i e Q gamma_mu, matching existing +i gs gamma_mu Ta',
        'ghost': 'Lghost=-partial_mu(antighost_a)(partial^mu ghost_a + gs f^{abc} A_b^mu ghost_c); minus per closed ghost loop',
        'local_indices': 'local_indices are vertex-local dummy sums, never graph endpoint bindings',
        'levi_civita': 'epsilon^{0123}=+1; EpsilonGamma(a,b,c)=epsilon^{mu nu rho sigma} gamma_mu a_nu b_rho c_sigma',
        'weak_insertion': 'amplitude insertion -i H_eff; Hamiltonian coefficients and chiral 1+/-gamma5 factors kept once',
        'dipole': 'F_mu_nu=-i(p_mu A_nu-p_nu A_mu), all momenta incoming; G adds +gs f^{abc} A_b_mu A_c_nu; functional derivatives include both antisymmetric terms',
    })
    return result


def four_fermion_vertex(record, bindings):
    """Compile ordered V±A bilinears without eval or invented flavor sums.

    q and f must be bound by the Hamiltonian resolver; CKM and Wilson remain
    symbolic. Unsupported dipole/derivative syntax fails explicitly.
    """
    import re
    pattern = re.compile(r'([a-z]+)bar\[(alpha|beta)\]\((GA(?:_lower)?\[mu\]\*\(1([+-])GA\[5\]\))\)([a-z]+)\[(alpha|beta)\]')
    text = record['operator']
    matches = list(pattern.finditer(text))
    residue = pattern.sub('', text).replace('sum[f in {u,d,s,c,b}]','').replace('(3/2)*e[f]*','')
    if len(matches)!=2 or re.sub(r'[()\s]','',residue):
        raise ValueError('Unsupported four-fermion operator syntax: '+record['name'])
    def flavor(name):
        if name in ('q','f','l'):
            if name not in bindings: raise ValueError('Unbound operator flavor: '+name)
            return bindings[name]
        return name
    ports=[]; chains=[]
    for i,m in enumerate(matches):
        ports.extend([dict(id=f'bar{i}',field=flavor(m[1]),bar=True,color=m[2]),dict(id=f'psi{i}',field=flavor(m[5]),bar=False,color=m[6])])
        chains.append(dict(bar=f'bar{i}',psi=f'psi{i}',lorentz='mu',index_position='lower' if '_lower' in m[3] else 'upper',chirality=1 if m[4]=='+' else -1))
    weight='1'
    if 'sum[f' in text: flavor('f')
    if '(3/2)*e[f]*' in text: weight='(3/2)*e_'+flavor('f')
    return dict(name=record['name'],kind='four_fermion_vertex',ports=ports,chains=chains,
                coefficient={k:record[k] for k in ('factor','ckm','wilson')},operator_weight=weight,insertion_factor='-I',
                convention='ordered bar Gamma(1+/-gamma5) psi products; no PL/PR factor 1/2')
