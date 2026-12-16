"""Finite-circle diagnostics in S/c units. This is a fixed-lift trial
saddle model for Lorentzian data. Equal-time RT homology is tested
separately, using Ben-Ami, Carmi & Sonnenschein, arXiv:1409.6305 (4.3).
"""
from mpmath import mp
from circle_geometry_ZYX_261216 import point

_PAIRS = {'s': ('12', '34'), '13_24': ('13', '24'), '14_23': ('14', '23')}


def _branches(i, j, points, k, shift, uv):
    """Fixed direct and oriented complementary lift; one horizon per wrap."""
    pi, pj = points[i-1], points[j-1]
    u, v = pj[0]-pi[0], pj[1]-pi[1]
    cost = pi[2]+pj[2]-2*mp.log(k*uv)
    def candidate(m):
        z = mp.sinh(k*(u-4*m+shift))
        w = mp.sinh(k*(v-4*m-shift))
        if not shift:
            # Opposite chiral i0 signs cancel at spacelike separation.
            assert (z*w).real>0 and (z*w).imag==0
            return (cost+mp.log(z*w)+8*k*abs(m))/6
        return (cost+mp.log(z)+mp.log(w)+8*k*abs(m))/6
    return candidate(0), candidate(1)


def _costs(a,b,c,d,t,beta,eps,uv):
    k = mp.pi/beta
    pts = [(a,a,0), (b,b,0), point(t,c), point(t,d)]
    tab = {}
    for pair in _PAIRS.values():
        for label in pair:
            i,j = map(int,label)
            # Each physical cross displacement lies strictly within (0,L)
            # at t=0 for these fixed lifts. Preserve this choice as t grows.
            tab[label] = _branches(i,j,pts,k,mp.j*eps if i<=2<j else mp.zero,uv)
    costs={f'{key}:{i}{j}':tab[p][i]+tab[q][j]
           for key,(p,q) in _PAIRS.items() for i in (0,1) for j in (0,1)}
    # Continue the four global, noncrossing homology classes for this
    # initially disjoint ordering. H cancels opposite signed windings.
    costs.update({'global:A': costs['s:00'], 'global:B': costs['14_23:00'],
                  'global:G': costs['14_23:10'], 'global:H': costs['14_23:11']-8*k/3})
    return costs


def _winner(costs, cross):
    allowed=('global:',) if cross=='global' else ('s:',cross+':')
    labels = [z for z in costs if z.startswith(allowed)]
    return min(labels,key=lambda z:costs[z].real)


def _code(label):
    family, wraps = label.split(':')
    if family=='global':return 'ABGH'.index(wraps)
    return 2*int(family!='s')+int('1' in wraps)


def _static(ell,gap,beta,uv):
    """Lengths around the circle: ell,gap,ell,outer. No crossing pairs."""
    outer = 4-2*ell-gap
    assert min(ell,gap,outer)>0
    k = mp.pi/beta
    def S(length):
        return mp.log(mp.sinh(k*length)/(k*uv))/3
    rt = dict(A=2*S(ell), B=S(gap)+S(4-outer),
              G=S(gap)+S(outer)+4*k/3, H=S(4-gap)+S(outer))
    winner = min(rt,key=rt.get)
    tab = _costs(mp.zero,ell,ell+gap,2*ell+gap,mp.zero,beta,mp.zero,uv)
    naive = _winner(tab,'14_23')
    # A,B,G have identical costs. H replaces both long arcs by complements
    # without a horizon, because their signed winding numbers cancel.
    errors = {name:abs(rt[name]-tab[key]+h*4*k/3)
              for name,key,h in [('A','s:00',0),('B','14_23:00',0),
                                 ('G','14_23:10',0),('H','14_23:11',2)]}
    return dict(ell=ell,gap=gap,outer=outer,beta=beta,RT=rt,winner=winner,
                pairwise=naive,pairwise_value=tab[naive].real,
                discrepancy=tab[naive].real-rt[winner],normalization_errors=errors)


def _transition(eval_costs,lo,hi,label0,label1,cross,t):
    """Refine a detected horizontal crossing; keep only envelope roots."""
    def difference(x):
        scores = eval_costs(x)
        return (scores[label0]-scores[label1]).real
    x = mp.findroot(difference,(lo,hi),solver='illinois',maxsteps=150,
                    tol=mp.mpf('1e-47'),verify=False)
    vals = eval_costs(x)
    winner = _winner(vals,cross)
    gap = abs(vals[label0].real-vals[label1].real)
    if not lo<=x<=hi or gap>mp.mpf('1e-38'):
        raise ArithmeticError(('Unresolved BTZ transition',x,gap))
    if vals[label0].real-vals[winner].real>mp.mpf('1e-35'):
        return None  # a third phase lies between the grid samples
    return dict(t=t,x4=x,cross=cross,left=label0,right=label1,
                bracket=[lo,hi],error=gap,S_left=vals[label0],S_right=vals[label1],
                imag_change=(vals[label1]-vals[label0]).imag)


def _grid(a,b,c,lo,hi,start,stop,beta,eps,uv,nx,nt):
    assert a<b<c<lo<hi<a+4 and 0<start<stop and 0<eps<beta/2
    xs = list(mp.linspace(lo,hi,nx))
    ts = list(mp.linspace(start,stop,nt))
    maps = {'13_24':[], '14_23':[], 'global':[]}
    examples, transitions = {}, []
    counts = {k:[0]*4 for k in maps}
    hidden = 0
    for i,t in enumerate(ts):
        def evaluate(d):
            return _costs(a,b,c,d,t,beta,eps,uv)
        vals = [evaluate(d) for d in xs]
        for cross,arr in maps.items():
            names = [_winner(scores,cross) for scores in vals]
            codes = [_code(name) for name in names]
            arr.append(codes)
            for x,code,name,scores in zip(xs,codes,names,vals):
                counts[cross][code] += 1
                token = cross+'/'+name
                if token not in examples:
                    alt = _costs(a,b,c,x,t,beta,eps/100,uv)
                    examples[token] = dict(t=t,x4=x,costs=scores,channel=cross,
                                           winner=name,code=code,winner_smaller_eps=_winner(alt,cross),
                                           S_smaller_eps=alt[name])
            # Refine selected rows. A finite grid can miss narrow reentrant phases.
            if i%max(1,(nt-1)//8)==0:
                for j,(left,right) in enumerate(zip(names,names[1:])):
                    if left!=right:
                        tr = _transition(evaluate,xs[j],xs[j+1],left,right,cross,t)
                        if tr is not None:
                            transitions.append(tr)
                        else:
                            hidden += 1
    return dict(a=a,b=b,x3=c,x4=xs,t=ts,beta=beta,eps=eps,uv=uv,counts=counts,
                codes_13_24=maps['13_24'],codes_14_23=maps['14_23'],codes_global=maps['global'],
                examples=list(examples.values()),transitions=transitions,
                skipped_brackets_with_intervening_phase=hidden)


def scan():
    """Ascending uniform axes; array row is t, column x4, digits label wraps."""
    if mp.dps<50:
        raise ValueError('mp.dps >= 50 required')
    eps, uv = mp.mpf('1e-8'),mp.mpf('1e-10')
    cases = [('-.55','-.50','-.49','3.25','3.449','.001','.95','.9'),
             ('-.55','.55','.552','3.425','3.4498','.0001','.035','.05')]
    grids = [_grid(*map(mp.mpf,args),eps,uv,65,57) for args in cases]
    rt = [_static(mp.mpf(ell),mp.mpf(gap),mp.mpf('.9'),uv)
          for ell,gap in [('1.1','.9'),('1.1','.02'),('1.95','.05'),('1.1','1.78')]]
    return dict(grids=grids,equal_time=rt,
        max_static_cost_error=max(max(z['normalization_errors'].values()) for z in rt),
        max_transition_error=max(z['error'] for g in grids for z in g['transitions']),
        global_codebook=['A: direct','B: connected via inner gap','G: gaps plus horizon','H: connected via outer gap'],
        global_scope='Continuation of four equal-time homology classes along fixed lifts for initially disjoint intervals. '
                     'The dominance of these saddles at unequal times is an extra assumption.',
        codebook=['s direct','s with horizon','cross direct','cross with horizon'],
        phases='S/c. Digits ij following each colon label wraps on ordered pairs 12|34, 13|24 or 14|23.',
        model='Two independent lifted chords with m=0,1. Each m=1 chord pays one horizon. '
              'The two cross pairings compete with 12|34 in separate trials. The 13|24 pairing '
              'is crossing on the disjoint initial slice. No Lorentzian homology or block dominance is inferred.',
        domain='L=4, C0 at t=0. Hold lifts fixed. Equal proper UV cutoffs cancel in every cost difference. '
               'Opposite i epsilon shifts only on cross pairs. Examples repeat at eps/100. '
               'No minimization over other winding sectors. A finite mesh and selected row roots '
               'do not exclude additional narrow phases near null lines.',
        static_source='https://arxiv.org/pdf/1409.6305#page=17 (4.3), equal interval lengths only',
        static_homology='A intervals, B connected through the inner gap, G both gaps plus one horizon, '
                        'H connected through the outer gap. H has complementary arcs on both 14 and 23 '
                        'whose oriented windings cancel. Charging two horizons misses this phase.')
