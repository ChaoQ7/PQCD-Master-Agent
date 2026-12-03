"""Quadratic transverse Fourier transform, including dependent b coordinates.

H(b)=int prod d^2k/(2pi)^2 exp(+i k.b) prod 1/D_j.
Feynman parameters are integrated on a simplex. Null transverse directions
produce deltas, eliminated with their Jacobian before evolution is assembled.
No assumption of positive longitudinal virtuality: the saved +i0 yields -i0
in Q=-D and fixes the Bessel continuation.
"""
from symbolic.engine_api import scalar as sp, substitute
from tools.projection_checks import normal


def delta_function(x):
    return getattr(sp,'DiracDelta',sp.Function('DiracDelta'))(x)


def independent_rows(rows, width):
    selected=[]; echelon=[]; pivots=[]
    for original in rows:
        row=list(original)
        for pivot,old in zip(pivots,echelon):
            c=row[pivot]
            row=[normal(a-c*b) for a,b in zip(row,old)]
        pivot=next((i for i,x in enumerate(row) if normal(x)!=0),None)
        if pivot is None:continue
        divisor=row[pivot];row=[normal(x/divisor) for x in row]
        pivots.append(pivot);echelon.append(row);selected.append(list(original))
        if len(selected)==width:break
    return selected,pivots


def radial_transform(denominators, pairs, radii):
    """Exact angular integration of two independent rank-one propagators.

    The test is on the quadratic forms, not graph/channel labels. The scalar
    external wavefunctions must be rotationally invariant before this is used.
    Additional null momentum directions are integrated as delta constraints;
    dependent external radii must remain independent of the surviving angle.
    With l=T k, each 2D propagator transforms to -K0/(2*pi).
    Both angular integrals cancel (2*pi)^-2; |det T|^-2 remains.
    K0(sqrt(c)*|a b1+b b2|) averages to I0(sqrt(c)*rmin)K0(sqrt(c)*rmax).
    The original -i0 in c is retained, including timelike Hankel continuation.
    """
    m=len(pairs)
    if m<2 or len(denominators)!=2 or len(radii)!=m:return None
    flat=[v for pair in pairs for v in pair];zero=dict.fromkeys(flat,sp.S.Zero)
    rows=[];constants=[]
    for d in denominators:
        q=-d
        A=sp.Matrix(m,m,lambda i,j:normal(q.diff(pairs[i][0]).diff(pairs[j][0])/2))
        pivot=next((i for i in range(m) if A[i,i]!=0),None)
        if pivot is None:return None
        r=[normal(A[pivot,j]/sp.sqrt(A[pivot,pivot])) for j in range(m)]
        # Real, constant momentum routing only; otherwise use the general transform.
        if any(v.free_symbols for v in r):return None
        try:[float(v) for v in r]
        except (ValueError,TypeError):return None
        c=normal(substitute(q,zero))
        rebuilt=c+sum(sum(r[j]*pairs[j][axis] for j in range(m))**2 for axis in range(2))
        if normal(q-rebuilt)!=0:return None
        rows.append(r);constants.append(c)
    selected,_=independent_rows(rows,m)
    if len(selected)!=2:return None
    completed,_=independent_rows(selected+[[sp.Integer(i==j) for j in range(m)] for i in range(m)],m)
    T=sp.Matrix(completed)
    if normal(T.det())==0:return None
    dual=T.inv().T
    # Null transverse directions give delta constraints. Integrate them first,
    # including their two-dimensional Jacobian. Angular averaging is valid
    # only when each eliminated state's radius is zero or one surviving radius;
    # a sum of independent vectors would also couple the external wavefunctions.
    keep=list(range(m));dependent=[];delta_jac=sp.S.One
    effective=[{j:sp.S.One} for j in range(m)]
    if m>2:
        constraints=dual[2:,:]
        basis=[]
        for j in range(m):
            column=[constraints[i,j] for i in range(m-2)]
            new,_=independent_rows(basis+[column],m-2)
            if len(new)>len(basis):basis.append(column);dependent.append(j)
            if len(dependent)==m-2:break
        keep=[j for j in range(m) if j not in dependent]
        dep=sp.Matrix(m-2,m-2,lambda i,j:constraints[i,dependent[j]])
        rest=sp.Matrix(m-2,2,lambda i,j:constraints[i,keep[j]])
        solution=-dep.inv()*rest
        delta_jac=normal(1/dep.det()**2)
        for i,j in enumerate(dependent):
            effective[j]={k:normal(solution[i,h]) for h,k in enumerate(keep) if normal(solution[i,h])!=0}
            if len(effective[j])>1:return None
    routed=[[normal(sum(dual[i,j]*effective[j].get(k,sp.S.Zero) for j in range(m))) for k in keep] for i in range(2)]
    patterns=[[j for j in range(2) if routed[i][j]!=0] for i in range(2)]
    if sum(len(p)==2 for p in patterns)>1:return None
    kernel=delta_jac/T.det()**2
    for i,(c,pattern) in enumerate(zip(constants,patterns)):
        distances=[abs(routed[i][j])*radii[keep[j]] for j in pattern]
        root=sp.sqrt(c)
        if len(distances)==1:kernel*=sp.besselk(0,root*distances[0])
        elif len(distances)==2:
            a,b=distances
            kernel*=sp.besseli(0,-root*sp.Max(-a,-b))*sp.besselk(0,root*sp.Max(a,b))
        else:return None
    return dict(kernel=kernel,method='angular_bessel',closed_transverse_transform=True,
        transverse_rank=2,impact_substitutions={},independent_impacts=[],parameter_limits=[],
        longitudinal_virtualities=constants,normalization=(2*sp.pi)**(-2*m),
        delta_elimination_jacobian=delta_jac,routing_matrix=T,
        independent_radii=[radii[j] for j in keep],
        effective_radii=[sum((abs(c)*radii[j] for j,c in row.items()),sp.S.Zero) for row in effective],
        angular_integration_factor=(2*sp.pi)**2,radial_normalization=delta_jac/T.det()**2)


def transform(denominators, pairs, impacts, *, prefix='u'):
    """Return a scalar Bessel/parameter kernel or an explicit Fourier integral.

    pairs/impacts have identical ordering, each a Cartesian transverse pair.
    Contact/empty products are transformed to delta distributions as well.
    """
    m=len(pairs); flat=[v for pair in pairs for v in pair]
    zero=dict.fromkeys(flat,sp.S.Zero)
    longitudinal=[normal(-substitute(d,zero)) for d in denominators]
    phase=sum((k*b for ks,bs in zip(pairs,impacts) for k,b in zip(ks,bs)),sp.S.Zero)
    def explicit(reason):
        value=sp.exp(sp.I*phase)/sp.prod(denominators)/(2*sp.pi)**(2*m)
        limits=[(k,-sp.oo,sp.oo) for k in flat]
        return dict(kernel=sp.Integral(value,*limits) if limits else value,
            method='explicit_fourier_integral',reason=reason,closed_transverse_transform=False,
            impact_substitutions={},independent_impacts=impacts,parameter_limits=[],
            longitudinal_virtualities=longitudinal,normalization=(2*sp.pi)**(-2*m))
    matrices=[];linear_x=[];linear_y=[];constants=[]
    kx=sp.Matrix([k[0] for k in pairs]);ky=sp.Matrix([k[1] for k in pairs])
    for d in denominators:
        q=-d
        a=sp.Matrix(m,m,lambda i,j:normal(q.diff(pairs[i][0]).diff(pairs[j][0])/2))
        if any(x.free_symbols & set(flat) for x in a):return explicit('nonquadratic transverse denominator')
        lx=sp.Matrix([normal(substitute(q.diff(k[0]),zero)/2) for k in pairs])
        ly=sp.Matrix([normal(substitute(q.diff(k[1]),zero)/2) for k in pairs])
        c=normal(substitute(q,zero))
        rebuilt=(kx.T*a*kx)[0]+(ky.T*a*ky)[0]+2*(lx.T*kx)[0]+2*(ly.T*ky)[0]+c
        if normal(q-rebuilt)!=0:return explicit('anisotropic or mixed transverse quadratic form')
        matrices.append(a);linear_x.append(lx);linear_y.append(ly);constants.append(c)
    rows=[list(a[i,:]) for a in matrices for i in range(m)]
    selected,_=independent_rows(rows,m);rank=len(selected)
    completed,_=independent_rows(selected+[[sp.Integer(i==j) for j in range(m)] for i in range(m)],m)
    t=sp.Matrix(completed);inv=t.inv()
    ax=sp.Matrix([b[0] for b in impacts]);ay=sp.Matrix([b[1] for b in impacts])
    cx=inv.T*ax;cy=inv.T*ay
    constraints=list(cx[rank:]);substitutions={};jacobian=sp.S.One
    dependent=[]
    if rank<m:
        cmat=sp.Matrix(m-rank,m,lambda i,j:normal(constraints[i].diff(impacts[j][0])))
        chosen=[];basis=[]
        for j in range(m):
            candidate=[cmat[i,j] for i in range(m-rank)]
            new,_=independent_rows(basis+[candidate],m-rank)
            if len(new)>len(basis):basis.append(candidate);chosen.append(j)
            if len(chosen)==m-rank:break
        cdep=sp.Matrix(m-rank,m-rank,lambda i,j:cmat[i,chosen[j]])
        jacobian=normal(1/cdep.det()**2)
        for axis,c in enumerate((cx,cy)):
            vars=[impacts[j][axis] for j in chosen]
            rest=substitute(sp.Matrix(list(c[rank:])),dict.fromkeys(vars,sp.S.Zero))
            solution=-cdep.inv()*rest
            substitutions.update(zip(vars,list(solution)))
        dependent=chosen
    cx=substitute(cx,substitutions);cy=substitute(cy,substitutions)
    a_reduced=[];lxs=[];lys=[]
    for a,lx,ly in zip(matrices,linear_x,linear_y):
        transformed=inv.T*a*inv;xx=inv.T*lx;yy=inv.T*ly
        if any(normal(transformed[i,j])!=0 for i in range(m) for j in range(m) if i>=rank or j>=rank):
            return explicit('transverse rank changes under symbolic routing')
        if any(normal(x)!=0 for x in list(xx[rank:])+list(yy[rank:])):
            return explicit('linear dependence in a null quadratic direction')
        a_reduced.append(transformed[:rank,:rank]);lxs.append(xx[:rank,:]);lys.append(yy[:rank,:])
    prefactor=normal(jacobian/t.det()**2)
    parameter_limits=[];us=[];n=len(denominators)
    if rank==0:
        kernel=prefactor/sp.prod(denominators)
    else:
        # No mass-sign assumption. One independent simplex parameter per
        # denominator except the last. Coincident roots need no difference quotient.
        for i in range(n-1):
            u=sp.Symbol(prefix+str(i+1));us.append(u)
            parameter_limits.append((u,sp.S.Zero,1-sum(us[:-1],sp.S.Zero)))
        weights=us+[1-sum(us,sp.S.Zero)]
        a=sum((u*v for u,v in zip(weights,a_reduced)),sp.zeros(rank,rank))
        lx=sum((u*v for u,v in zip(weights,lxs)),sp.zeros(rank,1))
        ly=sum((u*v for u,v in zip(weights,lys)),sp.zeros(rank,1))
        ai=a.inv();bx=cx[:rank,:];by=cy[:rank,:]
        rho2=normal((bx.T*ai*bx)[0]+(by.T*ai*by)[0])
        mass2=normal(sum((u*c for u,c in zip(weights,constants)),sp.S.Zero)-(lx.T*ai*lx)[0]-(ly.T*ai*ly)[0])
        shift=normal((bx.T*ai*lx)[0]+(by.T*ai*ly)[0])
        nu=n-rank
        body=((-1)**n*prefactor*2/(4*sp.pi)**rank/a.det()*sp.exp(-sp.I*shift)
              *(rho2/(4*mass2))**sp.Rational(nu,2)*sp.besselk(nu,sp.sqrt(mass2*rho2)))
        kernel=sp.Integral(body,*reversed(parameter_limits)) if parameter_limits else body
    return dict(kernel=kernel,method='quadratic_feynman_bessel',closed_transverse_transform=True,
        transverse_rank=rank,impact_substitutions=substitutions,
        independent_impacts=[b for j,b in enumerate(impacts) if j not in dependent],
        parameter_limits=parameter_limits,longitudinal_virtualities=longitudinal,
        normalization=(2*sp.pi)**(-2*m),delta_elimination_jacobian=jacobian,
        routing_matrix=t)
