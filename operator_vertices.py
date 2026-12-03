"""Parse local operator fields into topology data, without amplitude rules."""
import re

DIPOLE=re.compile(r'(e|gs)/\(8\*pi\*\*2\)\*mb\*\(([a-z]+)bar\[alpha\]\(Sigma\[mu,nu\]\*\(1([+-])GA\[5\]\)\)(T\[a,alpha,beta\]\*)?([a-z]+)\[(alpha|beta)\]\)\*(F_lower\[mu,nu\]|G_lower\[a,mu,nu\])')


def dipole_definitions(record,bindings):
    m=DIPOLE.fullmatch(record['operator'])
    if not m:raise ValueError('Unsupported dipole field/Dirac expression: '+record['name'])
    coupling,bar,chi,generator,psi,color,strength=m.groups()
    gluonic=strength.startswith('G')
    if (coupling=='gs')!=gluonic or bool(generator)!=gluonic or color!=('beta' if gluonic else 'alpha'):
        raise ValueError('Inconsistent dipole colour or field strength')
    def flavor(f):
        if f=='q':
            if bindings.get('q') not in ('d','s'):raise ValueError('Dipole needs interaction.bindings.q: d/s')
            return bindings['q']
        return f
    fermions=[dict(id='f1',field=flavor(bar),kind='fermion',flow='out'),
              dict(id='f2',field=flavor(psi),kind='fermion',flow='in')]
    result=[]
    for contact in ([False,True] if gluonic else [False]):
        result.append(dict(ports=fermions+[dict(id='g'+str(i+1),field='gluon' if gluonic else 'photon',kind='boson',flow='none') for i in range(2 if contact else 1)],
            kind='dipole_contact' if contact else 'dipole_derivative',
            dirac=['Sigma[mu,nu]*(1'+chi+'GA[5])'],color=['alpha',color],
            chirality=1 if chi=='+' else -1,boson='gluon' if gluonic else 'photon',
            gs_power=(2 if contact else 1) if gluonic else 0,e_power=0 if gluonic else 1,
            operator_scalar=coupling+'/(8*pi**2)*mb'))
    return result
