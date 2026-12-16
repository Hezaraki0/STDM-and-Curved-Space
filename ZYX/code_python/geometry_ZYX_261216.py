"""Numerical geometry for the curved-quench tests in the original (t,x) chart.

The curvature evaluator uses only metric jets and the Levi-Civita connection.
It has no input from a conformal chart, a null-ray solution or the entropy.
All evaluations use mpmath at the calling script's working precision.
"""
from functools import lru_cache

from mpmath import mp


def _bump(z, p):
    """Return sech(z)^p and its first two derivatives for p=1,2."""
    e = mp.exp(z)
    den = 1 + e*e
    s, u = 2*e/den, 1-2/den
    a = s if p == 1 else s*s
    return a, -p*u*a, p*((p+1)*u*u-1)*a


def _speed(z, power, amp, rate):
    """Jet (u, u_t, u_x, u_tx, u_xx) for 1+amp(t) sech(z)^power."""
    a, d, dd = _bump(z, power)
    return 1+amp*a, rate*a, amp*d, rate*d, amp*dd


def _jets(name, t, x):
    """Right-hand jets at the quench. rho has order (0,t,x,tt,tx,xx)."""
    t, x = mp.mpf(t), mp.mpf(x)
    z, o = mp.zero, mp.one
    rho = (z,)*6
    v = w = (o, z, z, z, z)
    if name == 'II':
        v = _speed(x, 2, 7*o/20, z)
        w = _speed(x-3*o/10, 2, -o/4, z)
    elif name == 'IIIb':
        g = mp.exp(-x*x)/4
        r = g*mp.sin(13*t/10)
        rt = g*13/10*mp.cos(13*t/10)
        rho = r, rt, -2*x*r, -169*r/100, -2*x*rt, (4*x*x-2)*r
        v = _speed(x, 1, mp.cos(t)/5, -mp.sin(t)/5)
        w = _speed(x+o/5, 1, 3*mp.sin(4*t/5)/20, 3*mp.cos(4*t/5)/25)
    elif name == 'IIIa':
        h = 2*o/5
        a = h/(1+h*t)
        rho = -mp.log1p(h*t), -a, z, a*a, z, z
    elif name in ('I','Inorm'):
        # Literal labels f(x+t), g(x-t) give v=w=1.  The log of their
        # derivative product belongs in rho when sigma is prescribed.
        u, y = x+t, x-t
        su, cu, sy, cy = mp.sin(u), mp.cos(u), mp.sin(y), mp.cos(y)
        f, df, ddf, dddf = u+su/4, 1+cu/4, -su/4, -cu/4
        g, dg, ddg, dddg = y+cy/5, 1-sy/5, -cy/5, sy/5
        sf, cf, sg, cg = mp.sin(f), mp.cos(f), mp.sin(g), mp.cos(g)
        r = 3*sf/20-cg/10+mp.log(df*dg)/2
        a = 3*cf*df/20+ddf/(2*df)
        b = sg*dg/10+ddg/(2*dg)
        aa = 3*(cf*ddf-sf*df*df)/20+(dddf/df-(ddf/df)**2)/2
        bb = (sg*ddg+cg*dg*dg)/10+(dddg/dg-(ddg/dg)**2)/2
        rho = r, a-b, a+b, aa+bb, aa-bb, aa+bb
    elif name == 'Istar':
        # Additional asymmetric control with identity initial labels.
        p, q = 5*o/4, 9*o/10
        v, w = (p, z, z, z, z), (q, z, z, z, z)
        u, y = x+p*t, x-q*t
        a, b = 3*mp.sin(u)/20, -mp.cos(y)/10
        da, db = 3*mp.cos(u)/20, mp.sin(y)/10
        rho = a+b, p*da-q*db, da+db, -p*p*a-q*q*b, -p*a+q*b, -a-b
    elif name != 'flat':
        raise ValueError(f'unknown metric {name!r}')
    return rho, v, w


def fields(name, t, x):
    """(rho, rho_t, rho_x, v, v_x, bar_v, bar_v_x) at fixed chart coordinates."""
    r, v, w = _jets(name, t, x)
    return *r[:3], v[0], v[2], w[0], w[2]


def curvature(name, t, x):
    """Return (sqrt(-det g), R), positive R on de Sitter space.

    Compute the independent Riemann component in two dimensions using
    R_txtx = g_tx,tx - (g_tt,xx+g_xx,tt)/2
             + g^ij (Gamma_i,tx Gamma_j,tx - Gamma_i,tt Gamma_j,xx).
    """
    (r, rt, rx, rtt, rtx, rxx), (v, vt, vx, vtx, vxx), (w, wt, wx, wtx, wxx) = _jets(name, t, x)
    # A = g_tt, B = g_tx, C = g_xx
    C = mp.exp(2*r)
    Ct, Cx = 2*rt*C, 2*rx*C
    Ctt = 2*(rtt*C+rt*Ct)
    Ctx = 2*(rtx*C+rt*Cx)
    Cxx = 2*(rxx*C+rx*Cx)
    A, B = -C*v*w, C*(v-w)/2
    Ax = -Cx*v*w-C*(vx*w+v*wx)
    At = -Ct*v*w-C*(vt*w+v*wt)
    Axx = -Cxx*v*w-2*Cx*(vx*w+v*wx)-C*(vxx*w+2*vx*wx+v*wxx)
    Bt, Bx = (Ct*(v-w)+C*(vt-wt))/2, (Cx*(v-w)+C*(vx-wx))/2
    Btx = (Ctx*(v-w)+Ct*(vx-wx)+Cx*(vt-wt)+C*(vtx-wtx))/2
    det = A*C-B*B
    if det >= 0 or v+w <= 0:
        raise ValueError('invalid metric or time orientation')
    # Christoffels of the first kind with the lowered index free.
    tt, tx, xx = (At/2, Bt-Ax/2), (Ax/2, Ct/2), (Bx-Ct/2, Cx/2)

    def dot(u, v):
        return ((C*u[0]-B*u[1])*v[0]+(A*u[1]-B*u[0])*v[1])/det

    Rtxtx = Btx-(Axx+Ctt)/2+dot(tx, tx)-dot(tt, xx)
    return mp.sqrt(-det), 2*Rtxtx/det


@lru_cache(maxsize=16384)
def _amplitude(sign, s, precision):
    """Reuse the time-dependent factor on common RK grids at fixed precision."""
    return mp.cos(s)/5 if sign == 1 else 3*mp.sin(4*s/5)/20


def _midpoint(rhs, start, state, span, n):
    """One Gragg modified-midpoint Runge-Kutta step with n equal substeps."""
    h = span/n
    twoh = h*2
    prev = state
    a, b, d = rhs(start, *prev)
    cur = prev[0]+h*a, prev[1]+h*b, prev[2]+h*d
    for i in range(1, n):
        a, b, d = rhs(start+i*h, *cur)
        prev, cur = cur, (prev[0]+twoh*a, prev[1]+twoh*b, prev[2]+twoh*d)
    a, b, d = rhs(start+span, *cur)
    return ((prev[0]+cur[0]+h*a)/2, (prev[1]+cur[1]+h*b)/2, (prev[2]+cur[2]+h*d)/2)


def _integrate(rhs, start, state, span, tol, depth=0):
    """Extrapolate even-n midpoint solutions to h²=0, bisect on failure."""
    old = []
    for n in range(2, 34, 2):
        row = [_midpoint(rhs, start, state, span, n)]
        for j, coarse in enumerate(old, 1):
            m = n-2*j
            weight = mp.mpf(m*m)/(n*n-m*m)
            row.append(tuple(a+weight*(a-b) for a, b in zip(row[-1], coarse)))
        if n >= 8 and max(abs(a-b) for a, b in zip(row[-1], old[-1])) < tol:
            return row[-1]
        old = row
    if depth >= 16:
        raise ArithmeticError('null ray did not converge, raise mp.dps or relax tol')
    first = _integrate(rhs, start, state, span/2, tol/2, depth+1)
    return _integrate(rhs, start+span/2, first, span/2, tol/2, depth+1)


def ray(name, sign, t, x, b, tol='1e-24'):
    """Return (x_b, d x_b/dx, d² x_b/dx²) for rays starting at (t,x).

    sign=+1 follows dx/ds=-v and sign=-1 follows dx/ds=bar_v.
    Integrate from t to b (also forward for the centered check). Derivatives are with respect to the starting
    x at fixed t,b. These are geometric rays even for the relabelled case I.
    """
    t, x, b, tol = map(mp.mpf, (t, x, b, tol))
    if sign not in (-1, 1) or tol <= 0:
        raise ValueError('expected sign=±1 and tol>0')
    if name in ('flat', 'I', 'Inorm', 'Istar', 'IIIa'):
        speed = mp.one
        if name == 'Istar':
            speed = 5*mp.one/4 if sign == 1 else 9*mp.one/10
        return x+sign*speed*(t-b), mp.one, mp.zero
    if name not in ('II', 'IIIb'):
        raise ValueError(f'unknown ray {name!r}')
    state = (x, mp.one, mp.zero)
    if t == b:
        return state
    static = name == 'II'
    power = 2 if static else 1
    shift = mp.zero if sign == 1 else (-3*mp.one/10 if static else mp.one/5)
    constant = 7*mp.one/20 if sign == 1 else -mp.one/4

    def rhs(s, y, J, K):
        # X'=F, J'=F_x J, K'=F_x K + F_xx J².
        amp = constant if static else _amplitude(sign, s, mp.prec)
        a, d, dd = _bump(y+shift, power)
        return -sign*(1+amp*a), -sign*amp*d*J, -sign*amp*(d*K+dd*J*J)

    steps = max(1, int(mp.ceil(2*abs(t-b))))
    span = (b-t)/steps
    for k in range(steps):
        state = _integrate(rhs, t+k*span, state, span, tol/steps)
    if state[1] <= 0:
        raise ArithmeticError('loss of orientation in null-ray Jacobian')
    return state


def _raw_profile(name, t, x):
    """Independent value-only inputs for numerical differentiation in audit()."""
    one = mp.one
    if name == 'flat':
        return mp.zero, one, one
    if name in ('I','Inorm'):
        p, q = x+t, x-t
        r = (3*mp.sin(p+mp.sin(p)/4)/20-mp.cos(q+mp.cos(q)/5)/10
             + mp.log((1+mp.cos(p)/4)*(1-mp.sin(q)/5))/2)
        return r, one, one
    if name == 'Istar':
        return 3*mp.sin(x+5*t/4)/20-mp.cos(x-9*t/10)/10, 5*one/4, 9*one/10
    if name == 'II':
        return mp.zero, 1+7*mp.sech(x)**2/20, 1-mp.sech(x-3*one/10)**2/4
    if name == 'IIIa':
        return -mp.log(1+2*t/5), one, one
    if name == 'IIIb':
        return (mp.sin(13*t/10)*mp.exp(-x*x)/4,
                1+mp.cos(t)*mp.sech(x)/5, 1+3*mp.sin(4*t/5)*mp.sech(x+one/5)/20)
    raise ValueError(f'unknown metric {name!r}')


def _full_ricci(name, t, x):
    """Slow full tensor contraction with mp.diff as a check on the area integrand."""
    coords = (0, 1)

    def metric(a, b):
        rho, v, w = _raw_profile(name, a, b)
        return mp.exp(2*rho)*mp.matrix([[-v*w, (v-w)/2], [(v-w)/2, 1]])

    def partial(fun, a, b, k):
        if k == 0:
            return mp.diff(lambda y: fun(y, b), a)
        return mp.diff(lambda y: fun(a, y), b)

    def dg(j, k, i, a, b):
        return partial(lambda u, y: metric(u, y)[j, k], a, b, i)

    def gamma(i, j, k, a, b):
        gi = metric(a, b)**-1
        return sum(gi[i, m]*(dg(m, k, j, a, b)+dg(m, j, k, a, b)-dg(j, k, m, a, b))/2
                   for m in coords)

    def ricci(i, j):
        return sum(partial(lambda a, b: gamma(k, i, j, a, b), t, x, k)
                   - partial(lambda a, b: gamma(k, i, k, a, b), t, x, j)
                   + sum(gamma(k, k, l, t, x)*gamma(l, i, j, t, x)
                         - gamma(k, j, l, t, x)*gamma(l, k, i, t, x) for l in coords)
                   for k in coords)

    inverse = metric(t, x)**-1
    return sum(inverse[i, j]*ricci(i, j) for i in coords for j in coords)


def audit():
    """Spot-check the original-coordinate metric, both signs and both variations."""
    t, x, b, h = map(mp.mpf, ('.73', '.35', '.05', '1e-6'))
    probe = dict(t=t, x=x, b=b, dps=mp.dps, fd_step=h, finite_difference='5-point central',
                 rk_tol='1e-24', refined_rk_tol='1e-35', odefun_tol='1e-26', odefun_degree=32)
    tensors, rays = {}, []
    for name in ('flat', 'I', 'Istar', 'II', 'IIIa', 'IIIb'):
        r = curvature(name, t, x)[1]
        ref = _full_ricci(name, t, x)
        tensors[name] = dict(R=r, full_contraction=ref, abs_error=abs(r-ref))
    for name in ('II', 'IIIb'):
        for sign in (+1, -1):
            # Reverse time u=t-s to integrate forward with mpmath.odefun.
            def rhs(u, y):
                return sign*_raw_profile(name, t-u, y)[1 if sign == 1 else 2]

            y, J, K = ray(name, sign, t, x, b)
            ref = mp.odefun(rhs, mp.zero, x, tol=mp.mpf(probe['odefun_tol']),
                            degree=probe['odefun_degree'])(t-b)
            samples = [ray(name, sign, t, x+n*h, b, probe['refined_rk_tol'])
                       for n in (-2, -1, 0, 1, 2)]
            a, d, e, k, l = (u[0] for u in samples)
            jref = (a-8*d+8*k-l)/(12*h)
            kref = (-a+16*d-30*e+16*k-l)/(12*h*h)
            drift = max(abs(u-v) for u, v in zip((y, J, K), samples[2]))
            rays.append(dict(protocol=name, sign=sign, x_b=y, J=J, K=K, odefun=ref,
                             J_fd=jref, K_fd=kref, ray_error=abs(y-ref),
                             J_error=abs(J-jref), K_error=abs(K-kref), refine_error=drift))
    result = dict(probe=probe, curvature=tensors, rays=rays,
                  max_R_error=max(item['abs_error'] for item in tensors.values()))
    for key in ('ray_error', 'J_error', 'K_error', 'refine_error'):
        result['max_'+key] = max(item[key] for item in rays)
    limits = dict(max_R_error='1e-40', max_ray_error='1e-23', max_J_error='1e-21',
                  max_K_error='1e-21', max_refine_error='1e-23')
    result['thresholds'] = limits
    result['pass'] = all(result[key] < mp.mpf(limit) for key, limit in limits.items())
    return result
