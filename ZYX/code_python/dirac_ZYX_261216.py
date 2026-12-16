"""Massless complex Dirac field, c=1, on the thermal line.

Casini & Huerta, arXiv:0905.2562 §3.1.5, (177)-(178), fix K_n.
The variable x in arXiv:2502.12240 (39) equals 1-eta here. We use the
ordered shifts of the specification and a proper cutoff at every endpoint.

The single-endpoint Cauchy experiment differentiates the regulated six
chords directly. The compensation uses independent plane cross ratios and
their rational derivatives. Both integrals resolve the contact region.
"""
from functools import lru_cache
from mpmath import mp

_EPS = ('1e-2', '1e-3', '1e-4', '1e-5')
_POINTS = {
    # Early endpoints -0.55 and 0.55. U3 < V4 keeps s43 away from zero
    # everywhere in the Cauchy triangle, including its initial edge.
    'spacelike': ('.05', '.76', '1.19'),
    'timelike': ('.21', '-.50', '.58'),
}
_UV = '0.001'


def _cross(a, b, x, y, k, shift):
    """Plane eta and d eta/d X4. Translate b to 0 before exponentiation."""
    z1 = mp.exp(2*k*(a-b))
    z3 = mp.exp(2*k*(x-b+shift))
    z4 = mp.exp(2*k*(y-b+shift))
    pref = (1-z1)/(z3-z1)
    r = pref*(z4-z3)/(z4-1)
    dr = pref*(2*k*z4)*(z3-1)/(z4-1)**2
    return r, dr


def _values(a, b, p, q, beta, eps):
    """Return S/K and I/K with diagnostics at a tip or Cauchy corner."""
    k = mp.pi/beta
    S = p[2]+q[2]-4*mp.log(mp.mpf(_UV))
    info = mp.zero
    etas = []
    err, logerr = mp.zero, mp.zero
    for x, y, sign in ((p[0], q[0], 1), (p[1], q[1], -1)):
        d = sign*mp.j*eps
        s21, s43, s41, s32, s31, s42 = (
            mp.sinh(k*z)/k for z in (b-a, y-x, y-a+d, x-b+d, x-a+d, y-b+d))
        logx = mp.log(s41)+mp.log(s32)-mp.log(s31)-mp.log(s42)
        S += mp.log(s21)+mp.log(s43)+logx
        eta, _ = _cross(a, b, x, y, k, d)
        # For eps>0, Arg(sinh(k*(x+i eps))) is strictly decreasing,
        # with range shorter than pi. The two interval angle differences
        # giving Arg x have opposite sign. Each chiral Log x is therefore
        # continuous on its principal sheet, even if Log(x+ x-) winds.
        lx = mp.log(1-eta)
        info -= lx
        etas.append(eta)
        err = max(err, abs(1-eta-s41*s32/(s31*s42))/abs(1-eta))
        logerr = max(logerr, abs(lx-logx))
    return S, info, etas, err, logerr


def _panels(V, U, a, b, p, eps):
    # Split dyadically at each contact. A nearby pole outside [V,U]
    # also needs resolving. Include both late labels in the refinement.
    stops = {V, U}
    for center, d in ((a, eps), (b, eps), (p[0], V-p[0]), (p[1], V-p[1])):
        if V < center < U:
            stops.add(center)
        while d < max(abs(V-center), abs(U-center)):
            for y in (center-d, center+d):
                if V < y < U:
                    stops.add(y)
            d *= 2
    return sorted(stops)


def _line(a, b, p, q, beta, eps, amp, order):
    """Numerical integrals of D4 S/K and D4 I/K at t=0+.

    Here D4=partial_U-partial_V on the quenched initial slice since the
    two null labels both reduce to y. No log primitives enter this routine.
    """
    from circle_geometry_ZYX_261216 import gl, flux
    k = mp.pi/beta
    cuts = _panels(q[1], q[0], a, b, p, eps)
    total, comp = mp.mpc(0), mp.mpc(0)
    for l, r in zip(cuts, cuts[1:]):
        for y, w in gl(l, r, order):
            ds, di = flux(y, amp), mp.zero
            for sign, x in ((1, p[0]), (-1, p[1])):
                d = sign*mp.j*eps
                ds += sign*k*(mp.coth(k*(y-x))+mp.coth(k*(y-a+d))-mp.coth(k*(y-b+d)))
                eta, deta = _cross(a, b, x, y, k, d)
                di += sign*deta/(1-eta)
            total += ds*w
            comp += di*w
    return total, comp, len(cuts)-1


@lru_cache(maxsize=256)
def _geometry(p3, p4, amp, precision):
    from circle_geometry_ZYX_261216 import point, curvature
    p, q = point(*p3, amp), point(*p4, amp)
    if not (p3[0] == p4[0] > 0 and max(p[:2]) < q[1] < q[0]):
        raise ValueError('Require equal late times and a diamond separated from p3')
    return p, q, curvature(*p4, amp)


@lru_cache(maxsize=256)
def _bare(a, b, p3, p4, beta, eps, amp, order, precision):
    p, q, R = _geometry(p3, p4, amp, precision)
    if not (a < b and 0 < eps < beta/2):
        raise ValueError('Expected a<b and 0<eps<beta/2')
    # Guard the raw subtraction 1-eta near eta=1. The log of the thermal
    # exponential spread is an upper scale for cancellation in our tests.
    width = max(q[0], b)-min(a, p[1])
    extra = 8+int(mp.ceil(2*mp.pi*width/beta/mp.log(10)))
    with mp.extradps(extra):
        tip, left, right = samples = [
            _values(a, b, p, r, beta, eps)
            for r in (q, (q[1], q[1], 0), (q[0], q[0], 0))]
        ds, di, panels = _line(a, b, p, q, beta, eps, amp, order)
        return dict(S=tip[0], I=tip[1], S_left=left[0], S_right=right[0],
                    I_left=left[1], I_right=right[1], flux_S=ds, flux_I=di,
                    integrated_R=R, U3=p[0], V3=p[1], U4=q[0], V4=q[1],
                    eta_plus=tip[2][0], eta_minus=tip[2][1],
                    cross_ratio_relative=max(z[3] for z in samples),
                    log_sheet_error=max(z[4] for z in samples),
                    order=order, panels=panels, line_dps=mp.dps)


def baseline(a, b, p3, p4, beta, eps, n=2, amp=1, order=24):
    """Single moving endpoint p4. p3, p4 are physical (t,x) pairs."""
    if mp.dps < 50:
        raise ValueError('mp.dps >= 50 required')
    a, b, beta, eps, amp = map(mp.mpf, (a, b, beta, eps, amp))
    p3, p4 = (tuple(map(mp.mpf, z)) for z in (p3, p4))
    z = _bare(a, b, p3, p4, beta, eps, amp, order, mp.prec).copy()
    K = (1+mp.one/n)/12
    for key in ('S', 'I', 'S_left', 'S_right', 'I_left', 'I_right', 'flux_S', 'flux_I'):
        z[key] *= K
    rec = z['S']-(z['S_left']+z['S_right']+z['flux_S'])/2
    mi = z['I']-(z['I_left']+z['I_right']+z['flux_I'])/2
    bulk = K*z['integrated_R']/4
    z.update(a=a, b=b, p3=p3, p4=p4, n=n, K=K, eps=eps, beta=beta, amp=amp,
             raw_rec=rec, I_rec=mi, compens_rec=rec+mi, curvature=bulk,
             abs_error=abs(rec-bulk), relative=abs(rec-bulk)/abs(bulk),
             imag_error=abs(rec.imag), comp_relative=abs(rec+mi-bulk)/abs(bulk))
    return z


def jobs():
    return [(kind, beta) for kind in _POINTS for beta in ('.1', '.5', '2')]


def _intercept(rows, key):
    """Cubic Lagrange extrapolation in the regulator to epsilon=0."""
    return mp.fsum(row[key]*mp.fprod(z['eps']/(z['eps']-row['eps'])
                                     for z in rows if z is not row) for row in rows)


def run(job):
    kind, beta = job
    t, x3, x4 = _POINTS[kind]
    rows, zero = [], []
    for n in (1, 2, 3):
        data = [baseline('-.55', '.55', (t, x3), (t, x4), beta, e, n) for e in _EPS]
        for z in data:
            z.update(case=kind)
        rows.extend(data)
        rec, corr, S = (_intercept(data, key) for key in ('raw_rec', 'compens_rec', 'S'))
        bulk = data[0]['curvature']
        zero.append(dict(case=kind, beta=mp.mpf(beta), n=n, raw_rec=rec, compens_rec=corr,
                         curvature=bulk, relative=abs(rec-bulk)/abs(bulk),
                         imag_error=abs(rec.imag), comp_relative=abs(corr-bulk)/abs(bulk),
                         S=S, phase_in_pi_K=S.imag/(mp.pi*data[0]['K'])))
    return dict(rows=rows, extrapolated=zero)


def _limits():
    """Equal-time translated intervals [0,l],[d,d+l]. No regulator here."""
    with mp.extradps(60):
        ell, beta = mp.mpf('.3'), mp.mpf('.5')
        k = mp.pi/beta
        sample = lambda d: _cross(mp.zero, ell, d, d+ell, k, mp.zero)[0]
        ds = [ell+mp.mpf('1e-25'), mp.mpf('.5'), mp.mpf(2), mp.mpf(10)]
        rows = [dict(d=d, eta=sample(d), one_minus_eta=1-sample(d)) for d in ds]
        small = [dict(d=d, eta=sample(d), scaled_error=abs(d**2*sample(d)-
                         (mp.sinh(k*ell)/k)**2)) for d in map(mp.mpf, ('.01', '1e-5', '1e-15'))]
        return dict(length=ell, beta=beta, disjoint=rows, overlapping=small,
                    disjoint_range=all(0<z['eta']<1 for z in rows),
                    far_error=abs(rows[-1]['eta']), adjacent_error=abs(rows[0]['one_minus_eta']),
                    coincidence_claim=bool(0<small[-1]['eta']<1),
                    coincidence_limit='eta ~ [sinh(pi*l/beta)*beta/(pi*d)]^2 -> infinity. '
                                      'eta -> 1 from below for d -> l from above.')


def _phase_scan():
    """Follow all four null crossings without taking Log of a product."""
    from circle_geometry_ZYX_261216 import point
    a, b, x3, x4, beta = map(mp.mpf, ('.68', '.93', '1.11', '1.27', '.5'))
    roots = []
    for j, x in ((3, x3), (4, x4)):
        for i, y in ((1, a), (2, b)):
            f = lambda t: point(t, x)[1]-y
            t = mp.findroot(f, (mp.mpf('.05'), mp.mpf('.75')), tol=mp.mpf('1e-30'))
            roots.append(dict(cone=f'{j}{i}', t=t, abs_error=abs(f(t))))
    roots.sort(key=lambda z: z['t'])
    edges = [mp.zero]+[z['t'] for z in roots]+[roots[-1]['t']+mp.mpf('.2')]

    def plateau(t, a, b, x3, x4):
        p, q = point(t, x3), point(t, x4)
        counts = {f'{j}{i}': int(r[1]<y<r[0]) for j, r in ((3, p), (4, q))
                  for i, y in ((1, a), (2, b))}
        predicted = counts['31']+counts['42']-counts['41']-counts['32']
        S, I, _, err, logerr = _values(a, b, p, q, beta, mp.mpf('1e-35'))
        return dict(t=t, a=a, b=b, x3=x3, x4=x4, timelike=counts, signed_count=predicted,
                    phase_in_pi_K=S.imag/mp.pi, I_phase_in_pi_K=I.imag/mp.pi,
                    abs_error=abs(S.imag/mp.pi-predicted), log_sheet_error=logerr,
                    cross_ratio_relative=err)

    rows = [plateau((l+r)/2, a, b, x3, x4) for l, r in zip(edges, edges[1:])]
    t, l, r = map(mp.mpf, _POINTS['timelike'])
    rows.append(plateau(t, mp.mpf('-.55'), mp.mpf('.55'), l, r))
    return dict(roots=roots, rows=rows, beta=beta, eps='1e-35',
                max_error=max(z['abs_error'] for z in rows),
                rule='Im S/(pi K) = T31 + T42 - T41 - T32. Tji=1 for future timelike ji. '
                     'Last row is the overlapping-interval configuration.')


def _double():
    """Direct C3 C4 evaluation on disjoint diamonds, including D3 D4.

    Differentiate the full two-variable entropy and mutual information
    with centered differences in the two initial normals. Each endpoint
    is displaced at most once in a mixed derivative, so the first jet of
    its conformal factor suffices. No univariate entropy residual enters.
    """
    from circle_geometry_ZYX_261216 import gl, flux, point, curvature
    t, l, r = map(mp.mpf, _POINTS['spacelike'])
    a, b, beta, eps = map(mp.mpf, ('-.55', '.55', '.5', '.001'))
    h, K = mp.mpf('1e-16'), mp.one/8
    p, q = point(t, l), point(t, r)
    if p[0] >= q[1]:
        raise ValueError('Double check requires disjoint diamonds')
    r3, r4 = curvature(t, l), curvature(t, r)
    bulk = K*(r3+r4)/4
    with mp.extradps(40):
        apex = _values(a, b, p, q, beta, eps)

        def grid(z, order):
            v, u = z[1], z[0]
            pts = [((y, y, 0), mp.one, 0) for y in (v, u)]
            for y, w in gl(v, u, order):
                ds = flux(y)
                for d in (-h, h):
                    pts.append(((y+d, y-d, d*ds), w/(2*d), 1))
            return pts

        def reconstruct(order):
            left, right = grid(p, order), grid(q, order)
            # indices 0=corner sum, 1=D3, 2=D4, 3=D3 D4 (volume on C0²).
            terms = [[mp.zero]*4 for _ in range(2)]
            for x, u, i in left:
                for y, v, j in right:
                    values = _values(a, b, x, y, beta, eps)
                    for m in range(2):
                        terms[m][i+2*j] += u*v*values[m]
            raw, mi = [K*(apex[i]-mp.fsum(s)/4) for i, s in enumerate(terms)]
            return dict(order=order, S_terms_over_K=terms[0], I_terms_over_K=terms[1],
                        raw_rec=raw, I_rec=mi, compens_rec=raw+mi, curvature=bulk,
                        relative=abs((raw-bulk)/bulk), imag_error=abs(raw.imag),
                        comp_relative=abs((raw+mi-bulk)/bulk))

        fine, coarse = reconstruct(16), reconstruct(10)
    return dict(p3=(t,l), p4=(t,r), a=a, b=b, n=2, beta=beta, eps=eps, K=K,
                central_step=h, integral_R3=r3, integral_R4=r4, S=K*apex[0], I=K*apex[1],
                term_order=['corners','D3','D4','D3D4'], coarse=coarse,
                quadrature_drift=abs(fine['raw_rec']-coarse['raw_rec']), **fine)


def summarize(rows):
    finite = [r for result in rows for r in result['rows']]
    zero = [r for result in rows for r in result['extrapolated']]
    double = _double()
    tested = finite+zero+[double]
    return dict(rows=finite, extrapolated=zero, extrapolation='degree 3 in eps, intercept at 0',
                uv=_UV, limits=_limits(), phase_scan=_phase_scan(), double=double,
                max_relative=max(r['relative'] for r in tested),
                max_imag=max(r['imag_error'] for r in tested),
                max_comp_relative=max(r['comp_relative'] for r in tested),
                max_cross_ratio_relative=max(r['cross_ratio_relative'] for r in finite),
                max_log_sheet_error=max(r['log_sheet_error'] for r in finite),
                references=['https://arxiv.org/pdf/0905.2562#page=24',
                            'https://arxiv.org/pdf/2502.12240#page=7'])
