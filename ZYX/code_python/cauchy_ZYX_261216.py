"""Finite-regulator Cauchy data and independent coordinate-space bulk quadrature.

All entropy functions here return S/K for K=c(1+1/n)/12, with b(n)=1.
D denotes sqrt(gamma) n^mu partial_mu acting on one endpoint alone. The
additive cutoff constant is restored in *both* entropy and corner values.
No wave equation or Stokes reduction is used to evaluate a line or an area.
"""
from functools import lru_cache
from typing import NamedTuple
from mpmath import mp
from geometry_ZYX_261216 import ray, fields, curvature


class Point(NamedTuple):
    p: object
    m: object
    sig: object
    dp: object
    dm: object
    ds: object
    tp: object
    tm: object
    ts: object
    jp: object
    jm: object


def point(name,t,x,tol='1e-24'):
    p,jp,kp = ray(name,1,t,x,0,tol)
    m,jm,km = ray(name,-1,t,x,0,tol)
    if name == 'I':  # diagnostic only, labels at t=0 are not x
        p,jp,kp = p+mp.sin(p)/4, 1+mp.cos(p)/4, -mp.sin(p)/4
        m,jm,km = m+mp.cos(m)/5, 1-mp.sin(m)/5, -mp.cos(m)/5
    rho,rt,rx,v,vx,w,wx = fields(name,t,x)
    sig = rho-mp.log(jp*jm)/2
    sx = rx-(kp/jp+km/jm)/2
    st = rt-(vx+v*kp/jp-wx-w*km/jm)/2
    def D(ft,fx):
        return (2*ft+(w-v)*fx)/(v+w)
    tp,tm = v*jp,-w*jm
    return Point(p,m,sig,D(tp,jp),D(tm,jm),D(st,sx),tp,tm,st,jp,jm)


def entropy(a,b,beta,e,uv=0):
    """Separate analytic chiral logs, never the principal log of M_n."""
    k = mp.pi/beta
    return (a.sig+b.sig-uv-2*mp.log(k)
            +mp.log(mp.sinh(k*(b.p-a.p+mp.j*e)))
            +mp.log(mp.sinh(k*(b.m-a.m-mp.j*e))))


@lru_cache(None)
def rule(order,prec):
    xx,ww = mp.gauss_quadrature(order,'legendre')
    return tuple(zip(xx,ww))


def gl(l,r,order):
    mid,h = (l+r)/2,(r-l)/2
    for z,w in rule(order,mp.prec):
        yield mid+h*z,h*w


def panels(l,r,origin,e,order,extra=()):
    """Geometric panels resolve both sides of each finite-width pole."""
    d = abs(e)
    stops = {l,r,origin,*extra}
    while d < max(abs(l-origin),abs(r-origin)):
        stops.update((origin-d,origin+d))
        d *= mp.sqrt(10)
    stops = sorted(z for z in stops if l<=z<=r)
    for start,end in zip(stops,stops[1:]):
        if end>start:
            yield from gl(start,end,order)


def profile(name,t,l,r,degree=52):
    """Interpolate smooth ODE data only. Singular kernels are never fitted."""
    exact = lambda x: point(name,t,x)
    if not t or name not in ('II','IIIb'):
        return exact,mp.zero
    mid,h=(l+r)/2,(r-l)/2
    angles=[mp.pi*(2*i+1)/(2*degree) for i in range(degree)]
    samples=[exact(mid+h*mp.cos(theta)) for theta in angles]
    coeff=[]
    for j in reversed(range(degree)):
        weights=[mp.cos(j*theta)*(2 if j else 1)/degree for theta in angles]
        coeff.append([mp.fdot(weights,values) for values in zip(*samples)])
    def interpolated(x):
        z=(x-mid)/h
        def clenshaw(row):
            a=b=mp.zero
            for d in row[:-1]:
                a,b=d+2*z*a-b,a
            return row[-1]+z*a-b
        return Point(*(clenshaw(col) for col in zip(*coeff)))
    err=max(abs(y-z) for f in ('-1','-.517','0','.26','.825','1')
            for x in [mid+h*mp.mpf(f)] for y,z in zip(interpolated(x),exact(x)))
    if err > mp.mpf('1e-16'):
        raise ArithmeticError(('increase Chebyshev degree',err))
    return interpolated,err


def bounds(name,t,x,b,tol='1e-24'):
    return tuple(ray(name,s,t,x,b,tol)[0] for s in (-1,1))


def bulk(name,t,x,b,order=26,tol='1e-24'):
    """Tensor GL directly in (s,y) with moving edges and metric Christoffels."""
    area=integral=mt=mx=mp.zero
    for s,ws in gl(b,t,order):
        l,r=bounds(name,t,x,s,tol)
        for y,wy in gl(l,r,order):
            vol,R=curvature(name,s,y)
            dA=vol*ws*wy
            area+=dA
            integral+=R*dA
            mt+=s*dA
            mx+=y*dA
    return dict(area=area,integral=integral,centroid=(mt/area,mx/area),order=order)


def line_nodes(func,l,r,center,e,order):
    if r<l:  # advanced cap used solely for the time-centered curvature probe
        return [(-w,q) for w,q in line_nodes(func,r,l,center,e,order)]
    return [(wt,func(x)) for x,wt in panels(l,r,center,e,order)]


def flux(nodes,fixed,endpoint,k,e,wrong=False):
    """Integral of raw D_i S/K. Both endpoint derivatives keep e fixed."""
    total=mp.mpc(0)
    sign=1 if endpoint==1 else -1
    for wt,q in nodes:
        dp,dm,ds = q[6:9] if wrong else q[3:6]
        zp=k*(sign*(q.p-fixed.p)+mp.j*e)
        zm=k*(sign*(q.m-fixed.m)-mp.j*e)
        total+=wt*(ds+sign*k*(dp/mp.tanh(zp)+dm/mp.tanh(zm)))
    return total


def mixed(ab,cd,k,e,order):
    """Original D0 D1 S/K integral on C_{0+}.

    Per chirality set u=X0, z=X1-X0. D0X0 D1X1=J0 J1 from the point
    data, cancelling the ordinary variable-change Jacobian. At fixed z
    the integrand is independent of u. Its exact quadrature weight is the
    overlap length. No z antiderivative is used. This also treats I's
    nonidentity labels. See direct_rectangle for a Cartesian spot check.
    """
    total=mp.mpc(0)
    for i,sgn in enumerate((1,-1)):
        a,b = (pt[i] for pt in ab)
        c,d = (pt[i] for pt in cd)
        for z,wt in panels(c-b,d-a,mp.zero,e,order,(c-a,d-b)):
            width=min(b,d-z)-max(a,c-z)
            total+=wt*width*(k/mp.sinh(k*(z+sgn*mp.j*e)))**2
    return total


def direct_rectangle(name,lr0,lr1,beta,e,order=28,overlap=False):
    """Physical y0,y1 with no reduction, including a nested interval case."""
    k=mp.pi/beta
    grid=lambda lr:[(point(name,mp.zero,y),wt) for y,wt in gl(*lr,order)]
    if overlap:
        # Identity initial labels. Retain the physical velocity-dependent
        # derivatives at every inner node and resolve the pole at y1=y0.
        if name=='I' or not (lr1[0]<lr0[0]<lr0[1]<lr1[1]):
            raise ValueError('need identity initial labels and nested intervals')
        total=mp.mpc(0)
        for y0,u in gl(*lr0,order):
            a=point(name,mp.zero,y0)
            for y1,v in panels(*lr1,y0,e,order):
                b=point(name,mp.zero,y1)
                total+=u*v*k*k*(a.dp*b.dp/mp.sinh(k*(b.p-a.p+mp.j*e))**2+
                                a.dm*b.dm/mp.sinh(k*(b.m-a.m-mp.j*e))**2)
        return total
    g0,g1=grid(lr0),grid(lr1)
    return sum(u*v*k*k*(a.dp*b.dp/mp.sinh(k*(b.p-a.p+mp.j*e))**2+
                        a.dm*b.dm/mp.sinh(k*(b.m-a.m-mp.j*e))**2)
               for a,u in g0 for b,v in g1)


def single_data(name,coords,eps,betas,order=24,degree=52,wrong=False):
    t0,x0,t1,x1=coords
    a,b=point(name,t0,x0),point(name,t1,x1)
    l,r=bounds(name,t1,x1,t0)
    ends=point(name,t0,l),point(name,t0,r)
    base,err=profile(name,t0,l,r,degree)
    rows=[]
    for e in eps:
        nodes=line_nodes(base,l,r,x0,e,order)
        for beta in betas:
            f=flux(nodes,a,1,mp.pi/beta,e)
            corners=[entropy(a,q,beta,e) for q in ends]
            row=dict(e=e,beta=beta,S=entropy(a,b,beta,e),corners=corners,
                     fluxes=[f],C1=(sum(corners)+f)/2)
            if wrong:
                row['flat_flux']=flux(nodes,a,1,mp.pi/beta,e,True)
            rows.append(row)
    return dict(rows=rows,lr=(l,r),check_interpolation=err,
                points=[a._asdict(),b._asdict()],order=order)


def double_data(name,coords,eps,betas,order=24):
    t0,x0,t1,x1=coords
    ranges=[bounds(name,t,x,mp.zero) for t,x in ((t0,x0),(t1,x1))]
    at=lambda y:point(name,mp.zero,y)
    ab,cd=([at(y) for y in lr] for lr in ranges)
    rows=[]
    for e in eps:
        lines=[(line_nodes(at,*ranges[i],y,e,order),q,i)
               for i,other in [(0,cd),(1,ab)] for y,q in zip(ranges[1-i],other)]
        for beta in betas:
            k=mp.pi/beta
            corners=[entropy(a,b,beta,e) for a in ab for b in cd]
            fs=[flux(grid,q,i,k,e) for grid,q,i in lines]
            mix=mixed(ab,cd,k,e,order)
            rows.append(dict(e=e,beta=beta,corners=corners,fluxes=fs,mixed=mix,
                             C2=(sum(corners)+sum(fs)+mix)/4))
    return dict(rows=rows,ranges=ranges,order=order)
