"""Beltrami geometry on the universal cover. No entropy data enter curvature().
Use mp.dps >= 50. Times, lengths and inverse temperature in the same units.
"""
from functools import lru_cache
from mpmath import mp

@lru_cache(None)
def _gauss(n, prec):
    nodes, weights = mp.gauss_quadrature(n, "legendre")
    return tuple(zip(nodes, weights))

def gl(a,b,order):
    h = mp.mpf(b-a)/2
    for z, w in _gauss(order,mp.prec):
        yield a+h*(1+z), h*w

def quad(fun,a,b,n):
    return mp.fsum(w*fun(z) for z,w in gl(a,b,n))

def adaptive(fun,a,b,tol='1e-29',level=0):
    lo, hi = [quad(fun,a,b,n) for n in (12,24)]
    if abs(lo-hi) < mp.mpf(tol):
        return hi
    if level>=32:
        raise ArithmeticError((a,b,lo,hi))
    m=(a+b)/2
    return adaptive(fun,a,m,tol,level+1)+adaptive(fun,m,b,tol,level+1)

@lru_cache(None)
def _coeff(sign,index,prec):
    """Time-ordered evolution for dx/dt = A+B cos(kx)+C(t) sin(kx).
    Project (sin(kx/2),cos(kx/2)) by a traceless 2x2 generator. Expand
    the fundamental solution on half-unit panels from its ODE, not exp(int M).
    """
    t=mp.mpf(index)/2
    A,B=(-1,mp.mpf('.55')) if sign==1 else (1,-mp.mpf('.50'))
    q=mp.pi/4
    a,b=q*(A+B),q*(B-A)
    c=[-q*mp.sin(t)/10,-q*mp.cos(t)/10] if sign==1 else [-q*mp.cos(t)*2/25,q*mp.sin(t)*2/25]
    cols=[(mp.one,mp.zero,mp.zero,mp.one)]
    for n in range(mp.dps+14):
        if n>1: c.append(-c[-2]/(n*(n-1)))
        row=cols[n]
        mix=[mp.fdot(c[:n+1],(p[i] for p in reversed(cols))) for i in range(4)]
        cols.append(tuple(((mix[i]+a*row[i+2]) if i<2 else
                           (b*row[i-2]-mix[i]))/(n+1) for i in range(4)))
    return tuple(zip(*cols[::-1]))

@lru_cache(None)
def _mat(sign,index,dt,prec):
    # Second column has its own initial data. Coefficient recurrence uses
    # the complete matrix for both columns (see _coeff).
    return tuple(mp.polyval(p,dt) for p in _coeff(sign,index,prec))

def ray(sign,t,x,inverse=True):
    """Map x at t to label at 0 (or forward); return lifted point and Jacobian."""
    t,x=map(mp.mpf,(t,x))
    assert t>=0
    count=int(mp.ceil(2*t))
    J=mp.one
    for i in (reversed(range(count)) if inverse else range(count)):
        a,b,c,d=_mat(sign,i,min(mp.mpf('.5'), t-mp.mpf(i)/2),mp.prec)
        if inverse: a,b,c,d=d,-b,-c,a
        sn,cs=mp.sinpi(x/4),mp.cospi(x/4)
        s,h=a*sn+b*cs,c*sn+d*cs
        x+=4/mp.pi*mp.atan2(s*cs-h*sn,s*sn+h*cs)
        J*=(a*d-b*c)/(s*s+h*h)
    return x,J

@lru_cache(1024)
def _point(t,x,rho,prec):
    u,p=ray(1,t,x)
    v,q=ray(-1,t,x)
    r=mp.sin(13*t/10)*mp.exp(-x*x)/4 if rho=='line' else rho*mp.sin(11*t/10)*mp.cospi(x/2)/5
    return u,v,r-mp.log(p*q)/2

def point(t,x,rho=1):
    return _point(mp.mpf(t),mp.mpf(x),rho if rho=="line" else mp.mpf(rho),mp.prec)

def flux(y,rho=1):
    # C0 normal derivative of sigma times induced line density, J_pm=1
    s,c=mp.sinpi(y/2),mp.cospi(y/2)
    rt=13*mp.exp(-y*y)/40 if rho=='line' else rho*11*c/50
    return (rt-mp.pi/4*(s/20+2*c/25))/(1-21*c/40-s/25)

def density(t,x,rho=1):
    """Original chart R sqrt(-g) via orthonormal coframe connection.
    N=(v+bar v)/2, B=(v-bar v)/2, Q=(rho_t-B rho_x-B_x)/N.
    R sqrt(-g) = 2 [partial_t Q - partial_x(B Q+N_x+N rho_x)].
    """
    k=mp.pi/2
    sx,cx=mp.sin(k*x),mp.cos(k*x)
    st,ct=mp.sin(t),mp.cos(t)
    f,g=st/20-ct/25,st/20+ct/25
    ft,gt=ct/20+st/25,ct/20-st/25
    N=1-21*cx/40+f*sx
    B=-cx/40+g*sx
    Nx,Bx=k*(21*sx/40+f*cx), k*(sx/40+g*cx)
    Nt,Bt,Bxt=ft*sx,gt*sx,k*gt*cx
    Nxx,Bxx=-k*k*(N-1),-k*k*B
    if rho=='line':
        r=mp.sin(13*t/10)*mp.exp(-x*x)/4
        rt=13*mp.cos(13*t/10)*mp.exp(-x*x)/40
        rx,rtt,rtx,rxx=-2*x*r,-169*r/100,-2*x*rt,(4*x*x-2)*r
    else:
        w=11*mp.one/10
        sr,cr=rho*mp.sin(w*t)/5,rho*mp.cos(w*t)/5
        rt,rx,rtt,rtx,rxx=w*cr*cx,-k*sr*sx,-w*w*sr*cx,-w*k*cr*sx,-k*k*sr*cx
    Q=(rt-B*rx-Bx)/N
    Qt=(rtt-Bt*rx-B*rtx-Bxt-Nt*Q)/N
    Qx=(rtx-Bx*rx-B*rxx-Bxx-Nx*Q)/N
    return 2*(Qt-Bx*Q-B*Qx-Nxx-Nx*rx-N*rxx)

def bounds(t,u,v):
    return ray(-1,t,v,False)[0],ray(1,t,u,False)[0]

@lru_cache(512)
def _curv(t,x,rho,order,prec):
    u,v,_=point(t,x)
    def inner(tau):
        l,r=bounds(tau,u,v)
        panels=max(1,int(mp.ceil((r-l)*2)))
        h=(r-l)/panels
        return mp.fsum(quad(lambda y:density(tau,y,rho),l+j*h,l+(j+1)*h,order)
                       for j in range(panels))
    steps=max(1,int(mp.ceil(2*t)))
    return mp.fsum(quad(inner,i*t/steps,(i+1)*t/steps,order) for i in range(steps))

def curvature(t,x,rho=1,order=24):
    return _curv(mp.mpf(t),mp.mpf(x),rho if rho=="line" else mp.mpf(rho),order,mp.prec)

def audit():
    """Independent metric-jet Riemann component and direct null ODE spot tests."""
    t,x=mp.mpf('.71'),mp.mpf('.43')
    def speeds(t,x):
        s,c=mp.sinpi(x/2),mp.cospi(x/2)
        return 1-11*c/20+mp.sin(t)*s/10,1-c/2-2*mp.cos(t)*s/25
    def original(rho):
        def g(t,x):
            v,b=speeds(t,x)
            r=mp.sin(13*t/10)*mp.exp(-x*x)/4 if rho=='line' else rho*mp.sin(11*t/10)*mp.cospi(x/2)/5
            return mp.matrix([[-v*b,(v-b)/2],[(v-b)/2,1]])*mp.exp(2*r)
        D=lambda i,j,m,n:mp.diff(lambda a,b:g(a,b)[i,j],(t,x),(m,n))
        tt=mp.matrix([D(0,0,1,0)/2,D(0,1,1,0)-D(0,0,0,1)/2])
        tx=mp.matrix([D(0,0,0,1)/2,D(1,1,1,0)/2])
        xx=mp.matrix([D(0,1,0,1)-D(1,1,1,0)/2,D(1,1,0,1)/2])
        metric=g(t,x)
        R0101=D(0,1,1,1)-(D(0,0,0,2)+D(1,1,2,0))/2+mp.fdot(tx,metric**-1*tx)-mp.fdot(tt,metric**-1*xx)
        ref=-2*R0101/mp.sqrt(-mp.det(metric))
        return dict(rho=rho,riemann=ref,error=abs(ref-density(t,x,rho)))
    def direct(h):
        rhs=lambda s,y:h*speeds(t-s,y)[0 if h==1 else 1]
        z=mp.odefun(rhs,0,x,tol=mp.mpf('1e-36'),degree=40)(t)
        return dict(sign=h,ode=z,error=abs(z-ray(h,t,x)[0]))
    return dict(t=t,x=x,curvature=[original(r) for r in (0,1,'line')],null=[direct(h) for h in (1,-1)])
