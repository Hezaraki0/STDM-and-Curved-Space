"""Reproduce the v2 thermal STDM gates from the project root.

MPLCONFIGDIR=/tmp/mpl_cache /Users/yuxuanzhang/Desktop/CodexNote/.venv/bin/python src/stdm_curved_2dcft/verify_quench_stdm.py

Run derive_quench_stdm.wl first. The symbolic result is read for reporting
only. No symbolic expression is used in the quadrature. See cauchy.py and
geometry.py for the original integrands and the coupled null-ray equations.
"""
import json
import os
import hashlib
import sys
from pathlib import Path
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import mpmath
from mpmath import mp
mp.dps=50
import geometry_ZYX_261216 as geometry
from cauchy_ZYX_261216 import (point, entropy, bounds, single_data, double_data, bulk,
                    direct_rectangle, flux)

SRC=Path(__file__).resolve().parent
DATA=SRC.parents[1]/'data'/SRC.name
FIG=SRC.parents[1]/'figures'/SRC.name
M=mp.mpf
P=tuple(map(M,('.25','.05','1.15','.19')))
SPACE=P[:3]+(M('2.13'),)
BETA=tuple(map(M,('.05','.1','.2','.5','2')))
EPS=tuple(map(M,('1e-2','1e-3','1e-4','1e-5')))
CUT=tuple(map(M,('1e-3','1e-1')))
NAMES=('flat','I','Istar','II','IIIa','IIIb')
CURVED=('II','IIIa','IIIb')
DRAW=('Istar','II','IIIb')


def serial(x):
    if isinstance(x,mp.mpf):
        if not mp.isfinite(x):
            raise ArithmeticError(x)
        return mp.nstr(x,50)
    if isinstance(x,mp.mpc):
        return {'re':serial(x.real),'im':serial(x.imag)}
    raise TypeError(type(x))


def extrapolate(values,eps=EPS):
    """Polynomial interpolation at zero, no prescribed residual or phase."""
    return sum(v*mp.fprod(y/(y-x) for y in eps if y!=x) for x,v in zip(eps,values,strict=True))


def caps(name,coords,order,tol):
    t0,x0,t1,x1=coords
    return [bulk(name,t,x,b,order,tol)
            for t,x,b in [(t1,x1,t0),(t0,x0,mp.zero),(t1,x1,mp.zero)]]


def extract(one,two):
    """Bare finite-e integrals. Each pair is indexed by (beta,|epsilon|)."""
    return {(r['beta'],abs(r['e'])):(r,s) for r,s in zip(one['rows'],two['rows'],strict=True)}


def entropy_triplet(pair,uv,K):
    """Apply K and proper cutoff convention before taking any difference."""
    r,s=pair
    return (K*(r['S']-uv),
            (sum(K*(v-uv) for v in r['corners'])+K*sum(r['fluxes']))/2,
            (sum(K*(v-uv) for v in s['corners'])+K*(sum(s['fluxes'])+s['mixed']))/4)


def limit_row(grid,beta,aa,ab,c,n,integrals,inside,branch=1):
    uv=mp.log(aa*ab)
    K=M(c)*(1+mp.one/n)/12
    seq=[entropy_triplet(grid[beta,e],uv,K) for e in EPS]
    S,H,G=(extrapolate(col) for col in zip(*seq))
    diffs=[(u-h,u-g) for u,h,g in seq]
    rec=[extrapolate(col) for col in zip(*diffs)]
    predicted=[K*v/4 for v in integrals]
    phase=-branch*mp.pi*K if inside else mp.zero
    return dict(beta=beta,a0=aa,a1=ab,c=c,n=n,S=S,C1=H,C2=G,rec=rec,
                phase_error=max(abs(z.imag-phase) for z in (S,H,G)),
                max_finite_imag_rec=max(abs(v.imag) for row in diffs for v in row),
                max_finite_abs_error=max(abs(v-p) for row in diffs for v,p in zip(row,predicted)),
                bulk=predicted,abs_error=[abs(v-p) for v,p in zip(rec,predicted)])


def case(name,inside=True):
    coords=P if inside else SPACE
    t0,x0,t1,x1=coords
    order=46 if name=='flat' else 28
    betas=BETA
    wrong=name in ('I','Istar') and inside
    one=single_data(name,coords,EPS,betas,order,wrong=wrong)
    two=double_data(name,coords,EPS,betas,order)
    a,b=one['points']
    assert (b['p']>a['p'] and b['m']<a['m'])==inside
    # Fresh integrations with the opposite Wightman regulator.
    neg=tuple(-e for e in EPS)
    od=single_data(name,coords,neg,betas,order)
    td=double_data(name,coords,neg,betas,order)
    raw=extract(one,two)
    dag=extract(od,td)
    domains=caps(name,coords,32,'1e-24')
    integrals=[domains[0]['integral'],domains[1]['integral']+domains[2]['integral']]
    variations=list(product(CUT,CUT,(1,12),(1,2,3)))
    scan=[limit_row(raw,beta,*v,integrals,inside) for v in variations for beta in betas]
    dagscan=[limit_row(dag,beta,*v,integrals,inside,-1) for v in variations for beta in betas]
    conj=max(abs(x.conjugate()-y) for index in raw
             for x,y in zip(entropy_triplet(raw[index],0,1),entropy_triplet(dag[index],0,1)))
    rect=None
    if not inside or name=='IIIb':
        lr0,lr1=two['ranges']
        if not inside:
            assert lr1[0]>lr0[1]
        cart=direct_rectangle(name,lr0,lr1,BETA[-1],EPS[0],26 if inside else 32,inside)
        zval=raw[BETA[-1],EPS[0]][1]['mixed']
        rect=dict(direct=cart,transformed=zval,error=abs(cart-zval),nested=inside,
                  beta=BETA[-1],e=EPS[0])
    control={}
    if wrong:
        for beta in betas:
            seq=[raw[beta,e][0] for e in EPS]
            fake=[(r['S']-(sum(r['corners'])+r['flat_flux'])/2)/6 for r in seq]
            control[str(beta)]=dict(flat_derivative_residual=extrapolate(fake),
                                    change=extrapolate([(r['fluxes'][0]-r['flat_flux'])/12 for r in seq]))
    totals=scan+dagscan
    summary=dict(max_imaginary_residual=max(abs(v.imag) for r in totals for v in r['rec']),
                 max_finite_imaginary_residual=max(r['max_finite_imag_rec'] for r in totals),
                 max_finite_absolute_error=max(r['max_finite_abs_error'] for r in totals),
                 max_phase_error=max(r['phase_error'] for r in totals),
                 max_conjugacy_error=conj,
                 max_absolute_error=[max(r['abs_error'][j] for r in totals) for j in (0,1)])
    if name in CURVED:
        summary['max_relative_error']=[max(r['abs_error'][j]/abs(r['bulk'][j]) for r in totals) for j in (0,1)]
    for key in ('beta','cutoffs'):
        groups={}
        for channel,results in enumerate((scan,dagscan)):
            for r in results:
                group=(channel,r['c'],r['n'],*((r['a0'],r['a1']) if key=='beta' else (r['beta'],)))
                groups.setdefault(group,[]).append(r)
        summary[key+'_spread']=max(abs(x-y) for rows in groups.values() for a,b in product(rows,repeat=2)
                                   for x,y in zip(a['rec'],b['rec']))
    refine={}
    if inside and name in CURVED:
        # Change the number of nodes and ODE tolerance separately from the main grid.
        coarse=caps(name,coords,20,'1e-21')
        os=single_data(name,coords,[EPS[-1]],[BETA[0]],36,64)
        ts=double_data(name,coords,[EPS[-1]],[BETA[0]],36)
        refine=dict(coarse=coarse,max_delta_integral=max(abs(u['integral']-v['integral'])
                    for u,v in zip(domains,coarse)),fine_single=os,fine_double=ts,
                    delta_C1=abs(os['rows'][0]['C1']-raw[BETA[0],EPS[-1]][0]['C1']),
                    delta_C2=abs(ts['rows'][0]['C2']-raw[BETA[0],EPS[-1]][1]['C2']))
    result=dict(coords=coords,inside=inside,summary=summary,domains=domains,
                single=one,double=two,adjoint_single=od,adjoint_double=td,grid=scan,
                adjoint_grid=dagscan,wrong_flux=control,cartesian_mixed_check=rect,refinement=refine)
    print(name,'timelike' if inside else 'spacelike','max abs',mp.nstr(summary['max_absolute_error'],5),
          'phase',mp.nstr(summary['max_phase_error'],5),flush=True)
    return result


def extra_checks():
    """Initial right limits and physical-coordinate derivatives at nonzero t."""
    at_zero={}
    fd={}
    for name in ('Inorm','Istar','II','IIIb'):
        t,x,t1,x1=P
        first=single_data(name,(mp.zero,x,t1,x1),EPS,[BETA[0]],28,wrong=True)
        cap=bulk(name,t1,x1,mp.zero,32)
        diff=extrapolate([(r['S']-r['C1'])/6 for r in first['rows']])
        defect=extrapolate([(r['fluxes'][0]-r['flat_flux'])/12 for r in first['rows']])
        init=point(name,mp.zero,x)
        assert init.p==init.m==x
        at_zero[name]=dict(data=first,cap=cap,rec=diff,wrong_flux_change=defect,
                           abs_error=abs(diff-cap['integral']/24))
        # Check the derivative before any line integrations. Sample near the
        # regularized contact with h much smaller than its finite width.
        h=M('1e-7')
        y=x+M('.03')
        a=point(name,t,x,'1e-32')
        q=point(name,t,y,'1e-32')
        def observable(dt,dx):
            return entropy(a,point(name,t+dt,y+dx,'1e-32'),BETA[0],EPS[0])
        def fd5(dt,dx):
            return sum(c*observable(j*dt,j*dx) for j,c in
                       [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*h)
        v,w=geometry.fields(name,t,y)[3::2]
        direct=(2*fd5(h,0)+(w-v)*fd5(0,h))/(v+w)
        analytic=flux([(mp.one,q)],a,1,mp.pi/BETA[0],EPS[0])
        fd[name]=dict(at=[t,y],h=h,e=EPS[0],beta=BETA[0],direct=direct,
                      analytic=analytic,error=abs(direct-analytic))
    return dict(initial=at_zero,flux=fd,
                max_initial_error=max(u['abs_error'] for u in at_zero.values()),
                max_flux_error=max(u['error'] for u in fd.values()))


def shrinking():
    t,x=P[:2]
    baseR=geometry.curvature('IIIb',t,x)[1]/24
    rows=[]
    for h in map(M,('.1','.05','.025','.0125')):
        pair=[]
        for direction in (1,-1):
            top=t+direction*h
            vals=single_data('IIIb',(t,x,top,x),EPS,[BETA[0]],28,24)
            cap=bulk('IIIb',top,x,t,18)
            diff=extrapolate([(r['S']-r['C1'])/6 for r in vals['rows']])
            pair.append(dict(data=vals,cap=cap,rec=diff,ratio=diff.real/cap['area'],
                             bulk_error=abs(diff-cap['integral']/24)))
        # Equal proper-area weighting of two caps reflected about the common base.
        f,r=pair
        centered=(f['rec']+r['rec']).real/(f['cap']['area']+r['cap']['area'])
        centR=geometry.curvature('IIIb',*f['cap']['centroid'])[1]/24
        rows.append(dict(h=h,forward=f,reverse=r,ratio=f['ratio'],R0_over24=baseR,
                         centroid_R_over24=centR,centered=centered,
                         base_error=abs(f['ratio']-baseR),centroid_error=abs(f['ratio']-centR),
                         centered_error=abs(centered-baseR)))
    orders={k:[mp.log(a[k]/b[k],2) for a,b in zip(rows,rows[1:])]
            for k in ('base_error','centroid_error','centered_error')}
    return dict(rows=rows,orders=orders)


def profiles():
    t0,x0,t1,x1=P
    # Forward propagation gives the later coordinate of each light-front.
    xl,xr=sorted(bounds('IIIb',t0,x0,t1))
    a=point('IIIb',t0,x0)
    grid=set(mp.linspace(xl-M('.85'),xr+M('.85'),101))
    for edge in (xl,xr):
        grid.add(edge)
        for delta in map(M,('.02','.006','.001','1e-4','2e-5','5e-6')):
            grid.update((edge+delta,edge-delta))
    cone=[]
    for x in sorted(grid):
        b=point('IIIb',t1,x)
        v=entropy(a,b,BETA[0],EPS[-1],2*mp.log(CUT[0]))/6
        cone.append([x,v.real,v.imag])
    diamonds={name:[[s,*bounds(name,t1,x1,s)] for s in mp.linspace(0,t1,39)] for name in DRAW}
    return dict(points=P,cutoffs=[CUT[0]]*2,cone_eps=EPS[-1],cone=cone,bounds=[xl,xr],diamonds=diamonds)


def thermal_checks():
    """Plane primary correlator and analytic n derivative, independent of entropy()."""
    t,x0,x1=M('.7'),M('-.56'),M('.83')
    a,b=point('II',t,x0),point('II',t,x1)
    uv=2*mp.log(CUT[0])
    rows=[]
    for beta in BETA:
        L=2*mp.pi/beta
        # The plane two-point function has two chiral powers 2h each.
        # Evaluate the integer moment factors and differentiate at n=1.
        def moment(n):
            h=(n-mp.one/n)/24
            ans=mp.exp(2*h*uv)
            for i,j0,j1 in ((0,a.jp,b.jp),(1,a.jm,b.jm)):
                z0,z1=mp.exp(L*a[i]),mp.exp(L*b[i])
                ans*=(j0*j1*L*L*z0*z1)**h/(z1-z0)**(2*h)
            return ans
        vN=-mp.diff(moment,mp.one)
        analytic=entropy(a,b,beta,mp.zero,uv)/6
        lead=mp.pi*((b.p+b.m)-(a.p+a.m))/(6*beta)
        offset=(2*mp.log(beta/(2*mp.pi))-uv)/6-mp.log(a.jp*a.jm*b.jp*b.jm)/12
        rows.append(dict(beta=beta,plane_vN=vN,CFT=analytic,abs_error=abs(vN-analytic),
                         integer_errors=[abs(moment(n)/mp.exp((1-n)*(1+mp.one/n)*analytic/2)-1)
                                         for n in (2,3)],leading=lead,offset=offset,
                         beyond_offset=vN-lead-offset,leading_relative=abs(vN/lead-1)))
    flat=[]
    for t0,x0,t1,x1 in (P,SPACE):
        a,b=point('flat',t0,x0),point('flat',t1,x1)
        for beta,e in product(BETA,EPS):
            u,v=t0-x0,t0+x0
            up,vp=t1-x1,t1+x1
            W=(beta/(mp.pi*CUT[0]))**2*mp.sinh(mp.pi*(v-vp-mp.j*e)/beta)*mp.sinh(mp.pi*(up-u+mp.j*e)/beta)
            direct=mp.log(W)/6
            S=entropy(a,b,beta,e,uv)/6
            flat.append(dict(x1=x1,beta=beta,e=e,S=S,eq19=direct,error=abs(direct-S)))
    high=[]
    for coords,inside in ((P,True),(SPACE,False)):
        a,b=point('IIIb',*coords[:2]),point('IIIb',*coords[2:])
        dp,dm=b.p-a.p,b.m-a.m
        length=(dp-dm)/2 if inside else abs(dp+dm)/2
        for beta in BETA:
            S=entropy(a,b,beta,M('1e-45'),uv)/6
            approx=(mp.pi*length/(3*beta)+(a.sig+b.sig-uv+2*mp.log(beta/(2*mp.pi)))/6
                    - (mp.j*mp.pi/6 if inside else 0))
            high.append(dict(timelike=inside,beta=beta,dp=dp,dm=dm,S=S,
                             high_T_including_log=approx,error=abs(S-approx)))
    # An explicit example of noncommutation of the principal log and powering.
    a,b=point('IIIb',*P[:2]),point('IIIb',*P[2:])
    replica=[]
    for n in (2,3):
        Sn=(1+mp.one/n)*entropy(a,b,BETA[-1],EPS[-1],uv)
        moment=mp.exp((1-n)*Sn)
        replica.append(dict(c=12,n=n,continued=Sn,M=moment,principal=mp.log(moment)/(1-n)))
    return dict(equal_time_coords=[t,M('-.56'),M('.83')],equal_time=rows,GHZ=flat,
                max_equal_time_error=max(z['abs_error'] for z in rows),
                max_integer_relative=max(max(z['integer_errors']) for z in rows),
                max_flat_error=max(z['error'] for z in flat),IIIb_high_T=high,
                max_high_T_error_at_beta005=max(z['error'] for z in high if z['beta']==BETA[0]),
                replica_sheet_examples=replica)


def measured_grid(item):
    return [r for r in item['grid'] if r['a0']==r['a1']==CUT[0] and r['c']==r['n']==1]


def plot_inputs(raw,small,pd):
    pd['temperature']=[[r['beta'],r['S'].real,*(x.real for x in r['rec']),*r['bulk']]
                       for r in measured_grid(raw['IIIb'])]
    pd['phase']={}
    for name in DRAW:
        val=raw[name]
        ref=val['domains'][0]['integral']/24
        pd['phase'][name]=[]
        for r in val['single']['rows']:
            if r['beta']==BETA[-1]:
                ds=(r['S']-r['C1'])/6
                pd['phase'][name].append([r['e'],abs(r['S'].imag+mp.pi)/6,
                          abs(r['C1'].imag+mp.pi)/6,abs(ds.real-ref),abs(ds.imag)])
    pd['small']=[[v['h'],v['ratio'],v['R0_over24'],v['centroid_R_over24']] for v in small['rows']]
    return pd


def evaluate(raw,space,small,thermal,audit,symbolic,extra):
    combined=[v for dataset in (raw,space) for v in dataset.values()]
    flat=max(v['summary']['max_finite_absolute_error'] for v in (raw['flat'],space['flat']))
    flatlim=max(max(v['summary']['max_absolute_error']) for v in (raw['flat'],space['flat']))
    eq=thermal['max_equal_time_error']
    eq19=thermal['max_flat_error']
    high=thermal['max_high_T_error_at_beta005']
    mnz=abs(thermal['equal_time'][0]['beyond_offset'])
    g1=dict(equal_time=eq,integer_moments=thermal['max_integer_relative'],flat_19=eq19,
            max_finite_reconstruction_error=flat,max_limit_reconstruction_error=flatlim,
            high_T_IIIb=high,high_T_MNZ=mnz,limit='1e-35 for flat reconstruction',
            passed=max(eq,eq19,flat,flatlim,thermal['max_integer_relative'])<M('1e-35')
                   and max(high,mnz)<M('1e-20'))
    def blind(name):
        data=raw[name]
        err=max(max(abs(z) for z in v['rec']) for v in data['grid'])
        defect=data['wrong_flux'][str(BETA[0])]['change']
        return dict(max_abs_rec=err,wrong_flux_change=defect,zero_curvature_pass=err<M('1e-12'),
                    wrong_flux_order_one=abs(defect)>M('.1'),raw_S=measured_grid(data)[0]['S'])
    lit,star=blind('I'),blind('Istar')
    g2=dict(literal=lit,supplement=star,limit='1e-12 zero residual, wrong-flux magnitude > 0.1',
            passed=lit['zero_curvature_pass'] and lit['wrong_flux_order_one'],
            supplementary_passed=star['zero_curvature_pass'] and star['wrong_flux_order_one'],
            reason='I forces v=w=1, initial labels differ from x. Istar is a separate test, v=5/4, w=9/10.')
    db,du=(max(data[name]['summary'][key+'_spread'] for data in (raw,space) for name in CURVED)
           for key in ('beta','cutoffs'))
    g3=dict(beta_spread=db,cutoff_spread=du,limit='1e-12',passed=max(db,du)<M('1e-12'))
    phase=max(v['summary']['max_phase_error'] for v in combined)
    im=max(v['summary']['max_imaginary_residual'] for v in combined)
    imf=max(v['summary']['max_finite_imaginary_residual'] for v in combined)
    conj=max(v['summary']['max_conjugacy_error'] for v in combined)
    g4=dict(max_phase_error=phase,max_abs_Im_rec=im,max_finite_Im_rec=imf,
            max_dagger_difference_per_K=conj,limit='1e-12',passed=max(phase,im,imf,conj)<M('1e-12'))
    rel=[max(d[name]['summary']['max_relative_error'][j] for d in (raw,space) for name in CURVED)
         for j in (0,1)]
    H=M('.4')
    dS=[]
    for t,b,cap in zip((P[2],P[0],P[2]),(P[0],0,0),raw['IIIa']['domains']):
        r=(1+H*t)/(1+H*b)
        exact=4*(r-1-mp.log(r))
        dS.append(dict(r=r,exact_integral=exact,numeric=cap['integral'],
                       abs_error=abs(exact-cap['integral']),area_error=abs(exact/(2*H*H)-cap['area'])))
    cart=max(v['cartesian_mixed_check']['error'] for v in combined if v['cartesian_mixed_check'])
    aux=max(extra['max_initial_error'],extra['max_flux_error'])
    refine=max(max(raw[name]['refinement'][key] for key in ('delta_C1','delta_C2','max_delta_integral'))
               for name in CURVED)
    g5=dict(max_relative_single_double=rel,dS=dS,max_cartesian_mixed_difference=cart,
            max_quadrature_change_per_unit=refine,max_base_or_flux_error=aux,
            limit='1e-10 relative, 1e-12 auxiliary absolute',
            passed=max(rel)<M('1e-10') and audit['pass'] and max(cart,refine,aux)<M('1e-12')
                   and max(max(v['abs_error'],v['area_error']) for v in dS)<M('1e-35'))
    rates=small['orders']
    localerr=max(r[key]['bulk_error'] for r in small['rows'] for key in ('forward','reverse'))
    g6=dict(orders=rates,max_abs_cap_error=localerr,finest=small['rows'][-1]['ratio'],
            target=small['rows'][0]['R0_over24'],limit='finest orders within 0.15 of 1,2,2 and decreasing errors',
            passed=all(min(seq)>0 and abs(seq[-1]-(1 if k=='base_error' else 2))<M('.15')
                       for k,seq in rates.items()) and localerr<M('1e-12'))
    gates={str(i):row for i,row in enumerate([g1,g2,g3,g4,g5,g6],1)}
    return dict(gates=gates,as_specified=all(g['passed'] for g in gates.values()) and symbolic['all_passed'],
                consistent_tests_passed=all(g['passed'] for i,g in gates.items() if i!='2')
                and symbolic['all_passed'] and g2['supplementary_passed'] and lit['zero_curvature_pass']
                and lit['wrong_flux_change']==0)


def main():
    DATA.mkdir(parents=True,exist_ok=True)
    symbolic=json.loads((DATA/'symbolic.json').read_text())
    with ProcessPoolExecutor(max_workers=min(8,os.cpu_count() or 2)) as pool:
        future=[{name:pool.submit(case,name,kind) for name in NAMES} for kind in (True,False)]
        local=pool.submit(shrinking)
        pro=pool.submit(profiles)
        check=pool.submit(geometry.audit)
        extra_future=pool.submit(extra_checks)
        thermal=thermal_checks()
        raw,space=({name:f.result() for name,f in d.items()} for d in future)
        small,pd,audit=local.result(),pro.result(),check.result()
        extra=extra_future.result()
    result=evaluate(raw,space,small,thermal,audit,symbolic,extra)
    sources=[*SRC.glob('*.py'),*SRC.glob('*.wl')]
    result.update(
        problem='stdm_curved_2dcft v2',route='analytic-plus-numeric',
        metadata=dict(python=sys.version,mpmath=mpmath.__version__,mp_dps=mp.dps,
            sources_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sources},
            commands=['/usr/local/bin/wolframscript -file src/stdm_curved_2dcft/derive_quench_stdm.wl',
                      'MPLCONFIGDIR=/tmp/mpl_cache /Users/yuxuanzhang/Desktop/CodexNote/.venv/bin/python src/stdm_curved_2dcft/verify_quench_stdm.py']),
        settings=dict(timelike=P,spacelike=SPACE,coordinates='t0,x0,t1,x1',
                      betas=BETA,eps=EPS,cutoffs=CUT,central_charge=[1,12],renyi=[1,2,3],H='0.4',
                      finite_grid_per_protocol_per_causal_sector_per_ordering=len(raw['II']['grid'])*len(EPS),
                      protocol_I='original labels f(x+t),g(x-t), rho=sigma+log(J+ J-)/2, v=w=1',
                      Inorm='I metric, physical thermal labels x+t,x-t, sigma=rho. See extra.initial.Inorm.',
                      Istar='X+=x+1.25t, X-=x-0.9t, rho=.15sin(X+)-.1cos(X-)',
                      other_metrics='II, IIIa, IIIb as v2, explicit profiles in geometry.py'),
        conventions=[
          'Strings store 50 significant digits or exact short decimals. Complex numbers have re and im fields. Precision is not an error bound.',
          'K=c(1+1/n)/12. Proper UV lengths fixed when differentiating. Universal b(n)=1. Nonuniversal position-independent offsets cancel.',
          'Finite regulator records single, double and adjoint are per unit K, before subtraction of log(a0 a1). Grid rows restore both factors before differences.',
          'Separate thermal chiral logs at fixed e, n to 1 before e to 0. Dagger is evaluated independently at negative e. Extrapolation uses all four e by cubic interpolation at zero.',
          'Timelike and spacelike full Cartesian scans in both orderings. Cone profiles are finite e=1e-5.',
          'Domains ordered D(p1;t0), D(p0;0+), D(p1;0+). Each is the past cone clipped at its base. Double counts overlap. Integrate post-quench right limits only.',
          'Bare D0D1 mixed term uses linear overlap weight in chiral labels and direct finite-e kernel. Separate physical Cartesian spot checks use disjoint intervals and nested IIIb intervals.',
          'Original-coordinate tensor Gauss-Legendre bulk. ODE tolerance 1e-24. Chebyshev interpolation only on smooth profiles at t0>0. More nodes for refinement. Independent full Christoffel and odefun spot checks.',
          'Shrinking caps have fixed x1=x0. Centered estimate sums signed-time forward and reverse residuals and divides by total positive area. Centroid is the proper-area weighted coordinate mean.',
          'Cutoffs up to 0.1 are formal tests of the continuum normalization. No finite-lattice or resolved-shell model is included.',
          'MNZ v1 https://arxiv.org/pdf/2612.12873v1 (3.56-57), connected infinite-line limit of (3.62), (3.64-66). GHZ v2 https://arxiv.org/pdf/2402.00268v2 (19).'],
        symbolic=symbolic,geometry_audit=audit,thermal_checks=thermal,extra=extra,
        timelike=raw,spacelike=space,small=small,plot_data=plot_inputs(raw,small,pd))
    payload=json.dumps(result,default=serial,indent=2,ensure_ascii=False,allow_nan=False)
    tmp=DATA/'results.json.tmp'
    tmp.write_text(payload+'\n')
    tmp.replace(DATA/'results.json')
    print(json.dumps(result['gates'],default=serial,indent=2),flush=True)
    from plot_quench_ZYX_261216 import make_plots
    make_plots(result['plot_data'],FIG)
    print('Saved results.json and both PDFs. Literal specification:',result['as_specified'],
          'All consistent checks:',result['consistent_tests_passed'])
    if not result['consistent_tests_passed']:
        raise SystemExit('One or more feasible gates failed. Inspect results.json.')


if __name__=='__main__':
    main()
