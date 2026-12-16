"""Finite two-replica compact boson in the thermal line theory.

Conventions: CCT 0905.2069 (5),(8) for real equal cross ratios; MAP
2502.12240 (40) uses x=1-z, with the torus cycles exchanged.  Use the
momentum/winding lattice of one real boson. q(z)=exp(-pi K(1-z)/K(z)).
F = sum_{m,n} q(z)^[(m/sqrt(l)+n sqrt(l))^2/2]
                 q(w)^[(m/sqrt(l)-n sqrt(l))^2/2] / (theta3(z) theta3(w)),
where theta3(z) means theta3(0,q(z)). All powers use the continued *log*
nome. The F part adds log F to I_2, hence -log F to S_2. On the diagonal
at l=1 this equals the Dirac result, but independent variations move off
that diagonal. Cf. Headrick, Lawrence & Roberts 1209.2428 §5.1.1.

Independent paths:
- Cauchy: unrotated rectangular (m,n) sum, central differences applied to
  the whole -log F at the base, no analytic derivatives.
- Volume: 2D Gauss-Legendre on V <= v <= u <= U, Wronskian derivative of
  log q, then covariance of left/right conformal dimensions.
- Mutual information: Cauchy with analytic first moments on the reciprocal
  lattice and elliptic K,E for the oscillator terms.
"""
from functools import lru_cache
from mpmath import mp


def jobs():
    return [(b, c, r) for b in ('.1', '.5', '2')
            for c in ('spacelike', 'timelike') for r in ('1', '.5', '1.7', '2.5')]


def _ratio(y, s, a, b, k, shift):
    return mp.sinh(k*(b-a))*mp.sinh(k*(y-s))/(mp.sinh(k*(s-a+shift))*mp.sinh(k*(y-b+shift)))


def _logq(z):
    return -mp.pi*mp.ellipk(1-z)/mp.ellipk(z)


def _F(z, w, lam, margin=120):
    """Sum rectangular unrotated lattice, via adjacent n-weight ratios.

    exp[A m² + B n² + C mn], invariant under simultaneous sign reversal.
    min(-Re logq) bounds damping by exp[-h(m²/lambda + n² lambda)].
    """
    p, q = _logq(z), _logq(w)
    h = min(-p.real, -q.real)
    if h <= 0:
        raise ArithmeticError('non-convergent nome on compact-boson sheet')
    M, N = int(mp.sqrt(margin*lam/h)), int(mp.sqrt(margin/(lam*h)))
    A, B, C = (p+q)/(2*lam), (p+q)*lam/2, p-q
    fac = mp.exp(2*B)
    total = mp.mpc(0)
    for m in range(M+1):
        v = mp.exp(A*m*m+B*N*N-C*m*N)
        row = v
        step = mp.exp(B*(1-2*N)+C*m)
        for _ in range(2*N):
            v *= step
            row += v
            step *= fac
        total += row if m == 0 else 2*row
    return total/(mp.jtheta(3, 0, mp.exp(p))*mp.jtheta(3, 0, mp.exp(q)))


@lru_cache(maxsize=64)
def _charges(lam, h, prec):
    """Coefficients of log(q+,q-), folded only by (m,n) -> (-m,-n)."""
    coeff = []
    # Symmetric truncation under T-duality. Leave >40 digits for moments.
    h = mp.mpf(h)/10
    for m in range(int(mp.sqrt(115*lam/h))+1):
        N = int(mp.sqrt(115/(lam*h)))
        for n in range(-N if m else 1, N+1):
            t = (m*m/lam+n*n*lam)/2
            if 2*t*h <= 115:
                coeff.append((t+m*n, t-m*n))
    return coeff


def _moments(p, q, lam):
    """<L>, <R>, Cov(L,R) and Z with complex Boltzmann weights."""
    h = int(10*min(-p.real, -q.real))
    if h < 1:
        raise ArithmeticError('nome too near unit circle, change modular frame')
    total, a, b, c = mp.one, mp.zero, mp.zero, mp.zero
    for L, R in _charges(lam, h, mp.prec):
        term = 2*mp.exp(p*L+q*R)
        total += term
        a += term*L
        b += term*R
        c += term*(L*R)
    return a/total, b/total, (c-a*b/total)/total, total


def _leg(y, s, a, b, k, shift):
    # Independent cross-ratio path via thermal exponential coordinates.
    A, B, C, Y = (mp.exp(2*k*i) for i in (a, b, s+shift, y+shift))
    z = (B-A)*(Y-C)/((C-A)*(Y-B))
    dz = (B-A)*(C-B)*2*k*Y/((C-A)*(Y-B)**2)
    K = mp.ellipk(z)
    # On these samples only the minus ratio can exceed 1, and approaches
    # its cut from above. mpmath's real-axis value takes the opposite lip.
    if shift == 0 and z.real > 1:
        K = mp.conj(K)
    p = -mp.pi*mp.ellipk(1-z)/K
    dp = dz*(mp.pi/2)**2/(z*(1-z)*K*K)
    return p, dp, z


def _experiment(a, b, P, Q, U, V, beta, eps, lam, gl):
    """P,Q are the chiral coordinates of p3, U,V those of moving p4."""
    assert a < min(P, Q) <= max(P, Q) < V < U and V > b
    ie, k = mp.j*eps, mp.pi/beta

    def params(u,v):
        z, w = _ratio(u,P,a,b,k,ie), _ratio(v,Q,a,b,k,-ie)
        # With s3>a and y4>b the regulated ratios remain in the lower
        # and upper half-planes, respectively, including when w crosses 1.
        if not (z.imag < 0 < w.imag):
            raise ArithmeticError('unexpected winding of chiral cross ratio')
        return z, w

    def extra(u,v):
        F = _F(*params(u,v),lam)
        if F.real <= 0:
            raise ArithmeticError('need continuous lift of log F')
        return -mp.log(F)

    apex, left, right = extra(U,V), extra(V,V), extra(U,U)
    d = beta*mp.mpf('1e-14')
    flux = mp.fsum(wt*(extra(y+d,y-d)-extra(y-d,y+d))/(2*d)
                   for y,wt in gl(V,U,16))
    rec = apex-(left+right+flux)/2

    def mutual(u, v, derivative=False):
        p, dp, z = _leg(u,P,a,b,k,ie)
        q, dq, w = _leg(v,Q,a,b,k,-ie)
        L, R, _, Z = _moments(p,q,1/lam)
        K, H = mp.ellipk(z), mp.ellipk(w)
        if not derivative:
            return mp.log(mp.pi*Z/(2*mp.sqrt(K*H)))
        # d log theta3 / d log q follows from theta3^2 = 2K/pi.
        l = K*(mp.ellipe(z)-(1-z)*K)/mp.pi**2
        r = H*(mp.ellipe(w)-(1-w)*H)/mp.pi**2
        return dp*(L-l)-dq*(R-r)

    mi_flux = mp.fsum(wt*mutual(y,y,True) for y,wt in gl(V,U,15))
    mi_rec = mutual(U,V)-(mutual(V,V)+mutual(U,U)+mi_flux)/2

    def volume(order, shift=ie):
        def row(u):
            p, dp, _ = _leg(u,P,a,b,k,shift)
            result = mp.mpc(0)
            for v, wt in gl(V,u,order):
                q, dq, _ = _leg(v,Q,a,b,k,-shift)
                result += wt*dq*_moments(p,q,lam)[2]
            return result*dp
        return mp.fsum(wt*row(u) for u,wt in gl(V,U,order))

    coarse, fine = volume(8), volume(12)
    limiting = volume(12, mp.zero)
    near = volume(12, mp.j*beta*mp.mpf('1e-10'))
    z, w = params(U,V)
    F = mp.exp(-apex)
    dual = _F(z,w,1/lam,140)
    p, dp, _ = _leg(U,P,a,b,k,ie)
    q, dq, _ = _leg(V,Q,a,b,k,-ie)
    mixed = _moments(p,q,lam)[2]
    mixed *= (mp.pi/2)**4/(z*(1-z)*w*(1-w)*(mp.ellipk(z)*mp.ellipk(w))**2)
    result = dict(eta_plus=z, eta_minus=w, F=F, duality_error=abs(F-dual),
                  F_truncation_change=abs(F-_F(z,w,lam,150)),
                  mixed_logF=mixed, minus_logF_apex=apex, minus_logF_base=[left,right],
                  minus_logF_flux=flux, minus_logF_rec=rec, integral=fine,
                  logF_MI_flux=mi_flux, logF_MI_rec=mi_rec,
                  MI_source_abs_error=abs(mi_rec+fine),
                  integral_coarse=coarse, quadrature_drift=abs(coarse-fine),
                  normal_difference_step=d, line_order=16, volume_orders=[8,12],
                  integral_eps0plus=limiting, integral_small_eps=near,
                  small_eps=beta*mp.mpf('1e-10'), finite_shift_error=abs(fine-limiting),
                  small_shift_error=abs(near-limiting),
                  independent_abs_error=abs(rec-fine), independent_rel_error=abs((rec-fine)/fine))
    if lam == 1:
        theta = (mp.asin(mp.sqrt(z))-mp.asin(mp.sqrt(w)))/2
        ref = mp.cos(theta)
        result.update(duplication_error=abs(F-ref),
                      mixed_error=abs(mixed-1/(16*ref**2*mp.sqrt(z*(1-z))*mp.sqrt(w*(1-w)))),
                      diagonal_error=abs(_F(mp.mpf('.4'),mp.mpf('.4'),lam)-1))
    return result


def _sheet(a,b,p3,p4,P,Q,U,V,beta,eps,lam):
    """Track ordered continuation from initially disjoint intervals.

    Interpolate the four null labels from x3,x4 to their evolved values.
    No ratio passes through 0 or infinity: s31,s42 have positive real
    delays with identical signed shifts in each sector. Their argument
    sum lies in (0,pi) or (-pi,0), so z,w stay on opposite half-planes.
    A finite grid checks for excursions of F around its logarithm cut.
    """
    k = mp.pi/beta
    track = []
    for j in range(25):
        r = mp.mpf(j)/24
        z = _ratio(p4[1]*(1-r)+U*r,p3[1]*(1-r)+P*r,a,b,k,mp.j*eps)
        w = _ratio(p4[1]*(1-r)+V*r,p3[1]*(1-r)+Q*r,a,b,k,-mp.j*eps)
        F = _F(z,w,lam)
        if not (z.imag < 0 < w.imag and F.real > 0):
            raise ArithmeticError('branch-continuation check failed')
        track.append((F.real, abs(mp.arg(F)), -z.imag, w.imag))
    re, phase, left, right = zip(*track)
    return dict(samples=len(track), min_Re_F=min(re), max_abs_arg_F=max(phase),
                min_negative_Im_z=min(left), min_Im_w=min(right))


@lru_cache(maxsize=12)
def _base(a,b,p3,p4,beta,eps,amp,prec):
    from dirac_ZYX_261216 import baseline
    return baseline(a,b,p3,p4,beta,eps,n=2,amp=amp)


def run(job):
    """One finite-regulator diamond. No parallelism inside workers."""
    from circle_geometry_ZYX_261216 import gl, point
    if mp.dps < 50:
        raise ValueError('mp.dps >= 50 required')
    beta, causal, lam = job
    beta, lam = mp.mpf(beta), mp.mpf(lam)
    eps = beta/10000
    t, b = 44*beta/1000, mp.mpf('.12')
    a = b-22*beta/100
    p3 = (t,b+(10 if causal=='spacelike' else 1)*beta/100)
    p4 = (t,b+32*beta/100)
    P,Q,_ = point(*p3)
    U,V,_ = point(*p4)
    assert (P-b)*(Q-b) * (-1 if causal=='timelike' else 1) > 0
    data = _experiment(a,b,P,Q,U,V,beta,eps,lam,gl)
    data['continuation'] = _sheet(a,b,p3,p4,P,Q,U,V,beta,eps,lam)
    rows = []
    for amp in map(mp.mpf, ('0','1','2.5')):
        base = _base(a,b,p3,p4,beta,eps,amp,mp.prec)
        curv = base['curvature']
        raw = base['raw_rec']+data['minus_logF_rec']
        delta = raw-curv
        mut = base['I_rec']+data['logF_MI_rec']
        comp = raw+mut
        rows.append(dict(rho=amp, curvature=curv, raw=raw, MI_rec=mut, compensated=comp,
                         delta=delta, relerr=abs((delta-data['integral'])/data['integral']),
                         comp_relerr=abs((comp-curv)/curv)))
    drift = max(abs(r['delta']-rows[0]['delta']) for r in rows)
    return dict(beta=beta, lut=lam, causal=causal, eps=eps, timelike_pairs=[(2,3)] if causal=='timelike' else [],
                a=a,b=b,p3=p3,p4=p4,X3=[P,Q],X4=[U,V],rows=rows,drift=drift,**data)
