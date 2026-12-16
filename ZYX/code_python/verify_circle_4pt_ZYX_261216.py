"""Rebuild all numerical data and both PDFs. Run the sibling .wl first.
Use --plot-only to redraw saved data. No Stage-I import or artifact writes.
An unsuccessful conjecture is recorded as such; distinguish computation_ok.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import sys
import mpmath
from mpmath import mp
import boson_ZYX_261216 as boson, btz, circle_geometry, dirac, holography, phase_map

HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/'data'/HERE.name
FIG=HERE.parents[1]/'figures'/HERE.name
DPS=55

def init():
    mp.dps=DPS

def encode(x):
    if isinstance(x,mp.mpf):
        if not mp.isfinite(x):
            raise ArithmeticError(x)
        # Some panel endpoints are exponentially close to contact poles.
        return mp.nstr(x,215 if x._mpf_[3]>400 else DPS)
    if isinstance(x,mp.mpc):
        return dict(re=encode(x.real),im=encode(x.imag))
    raise TypeError(type(x))

def check(tag,tests,metrics,scope,**other):
    return {'name':tag,'pass':all(tests.values()),'tests':tests,
            'metrics':metrics,'scope':scope,**other}

def assess(data):
    bench=data['limits']; A=data['A']; B=data['B']; D=data['Dirac']; C=data['boson']
    eps=mp.mpf
    get=lambda rows,key:max(z[key] for z in rows)
    geom=data['geometry_audit']
    a1={k:bench[k] for k in ('max_periodic','max_equal','max_image_error')}
    a1.update(ray=get(geom['null'],'error'),riemann=get(geom['curvature'],'error'))
    g1=check('Lift and equal-time branches',
             {k:v<(eps('1e-36') if k=='ray' else eps('1e-45')) for k,v in a1.items()},
             a1,'Single-time formula with an oriented interval. Images checked with translated reference winding.')
    a=A['samples']; n=A['smoothing']
    err=get(a,'line_error'); pot=get(a,'endpoint_error')
    convergence=all(u['bias']>v['bias'] and u['tie_bias']>v['tie_bias'] for u,v in zip(n,n[1:]))
    g2=check('BTZ seam and real smoothing',
        dict(transverse=bool(any(z['segments'] for z in a) and any(not z['segments'] for z in a)),
             coarea=err<eps('1e-18'),potential=pot<eps('1e-18'),
             complex_contact=A['regulated'][-1]['phase_error']<eps('1e-18'),
             kernel=get(n,'error')<eps('1e-18'),
             convergence=convergence and get(n,'scaled_bias')<mp.log(2) and
             abs(n[-1]['scaled_tie_bias']-mp.log(2))<eps('1e-12')),
        dict(max_line_abs=err,max_endpoint_abs=pot,max_relative=get(a,'relative'),
             max_line_vs_potential=get(a,'line_vs_potential'),max_kernel_abs=get(n,'error'),
             tie_N_bias=n[-1]['scaled_tie_bias'],finite_eps_contact=A['regulated'][-1]['phase_error']),
        'Sharp real and phase-jump cases. The smoothing test assumes equal phases. '
        'Complex ungauged log-sums have zeros and need not approach the selected jump.',
        unrestricted_complex_smoothing=not any(r['relative_sum_magnitude']<eps('1e-40') for r in A['complex_sum']['rows']))
    b=B['samples']
    phase=max(abs(z['phase_change']-mp.pi/3) for z in B['scans'])
    c3=get(b,'comp_relative')
    g3=check('High-temperature four-point switching',
        dict(coarea=get(B['coarea'],'error')<eps('1e-18'),raw=get(b,'error')<eps('1e-18'),compensation=c3<eps('1e-20'),
             phase=phase<eps('1e-18'),selected_MI=get(b,'max_MI_check')<eps('1e-35'),
             switches=all(z['residual']<eps('1e-40') and z['before']['cross'].real<z['before']['s'].real
                          and z['after']['cross'].real>z['after']['s'].real for z in B['scans'])),
        dict(max_line_vs_potential=get(B['coarea'],'error'),max_abs=get(b,'error'),max_relative=get(b,'relative'),phase_error=phase,
             max_comp_abs=get(b,'comp_error'),max_comp_relative=c3,
             max_root_error=max(e['residual'] for r in b for e in r['events']),
             max_MI_check=get(b,'max_MI_check')),
        'Conditional on min Re, each pairing evaluated separately on the stated times. '
        'The two pairings do not define the same MI. Cross-ratio t channel is 14|23.',
        pairing_equivalence=all(z['pairing_discrepancy_at_switch']<eps('1e-18') for z in B['scans']))
    g4=check('Dirac single and double endpoint',
        dict(raw=D['max_relative']<eps('1e-15'),phase=D['max_imag']<eps('1e-18'),
             signed_plateaus=D['phase_scan']['max_error']<eps('1e-18'),
             chords=D['max_cross_ratio_relative']<eps('1e-30') and D['max_log_sheet_error']<eps('1e-30')),
        {k:v for k,v in D.items() if k.startswith('max_')},
        'Ungauged Dirac, six logs on the specified Wightman sheet. Positive phases occur.')
    sd=[z for z in C if z['lut']==1]
    gc=[z for z in C if z['lut']!=1]
    selfdual=max(abs(z['integral']) for z in sd)
    rel=lambda rows:max(q['relerr'] for z in rows for q in z['rows'])
    c5=max(q['comp_relerr'] for z in C for q in z['rows'])
    g5=check('Compact boson n=2',
        dict(selfdual_zero=selfdual<eps('1e-18'),generic=rel(gc)<eps('1e-14'),
             independent_integral=rel(C)<eps('1e-14'),Weyl=get(C,'drift')<eps('1e-16'),
             duality=get(C,'duality_error')<eps('1e-36'),
             diagonal=get(sd,'diagonal_error')<eps('1e-36'),
             nonzero_generic=all(abs(z['integral'])>eps('1e-18') for z in gc)),
        dict(selfdual_max=selfdual,selfdual_eps0=max(abs(z['integral_eps0plus']) for z in sd),
             selfdual_min=min(abs(z['integral']) for z in sd),max_relative=rel(C),generic_relative=rel(gc),
             max_drift=get(C,'drift'),max_duality_error=get(C,'duality_error'),
             max_selfdual_formula_error=get(sd,'duplication_error'),max_comp_relative=c5,
             min_generic=min(abs(z['integral']) for z in gc),max_GL_drift=get(C,'quadrature_drift')),
        'F2(x,x;1)=1, but partial_x partial_y log F2 at y=x equals 1/[16x(1-x)].')
    marginal=B['marginal']
    local=dict(Dirac=D['max_comp_relative'],boson=c5,holography=c3)
    g6=check('Compensated reconstruction',
        dict(**{k:v<eps('1e-15') for k,v in local.items()},
             arbitrary_circle_marginal=abs(marginal['excess']/marginal['bulk'])<eps('1e-15')),
        dict(**local,marginal_excess=abs(marginal['excess']),marginal_error=marginal['check']),
        'Sum of marginals exactly. Pure curvature for chiral smooth marginals, '
        'not for a marginal with its own seam. The separate circle test uses a late interval on one slice.',
        smooth_marginal_tests_pass=all(v<eps('1e-15') for v in local.values()))
    return dict(zip('123456',(g1,g2,g3,g4,g5,g6)))

def compute(workers):
    init()
    sym=json.loads((DATA/'symbolic.json').read_text())
    data=dict(format_version=1,dps=mp.dps,root_dps=235,
              reproduce=['/usr/local/bin/wolframscript -file src/stdm_circle_4pt/derive_circle_4pt.wl',
                         'MPLCONFIGDIR=/tmp/mpl_cache '+sys.executable+' -B src/stdm_circle_4pt/verify_circle_4pt.py'],
              python=sys.version,mpmath=mpmath.__version__,
              conventions=dict(L=4,uv='0.001 unless specified',K='c(1+1/n)/12',holography='S/c',
                null='u=X+, v=X-, ds^2=exp(2 sigma) du dv, V<=v<=u<=U, t0=0+',
                shifts='later minus earlier (+i eps,-i eps). Auxiliary p4 earlier than fixed p3 on B base.',
                geometry='Periodic quench per specification. In B line runs replace rho by exp(-x^2) sin(1.3t)/4.',
                complex='mpmath decimal strings. Complex pairs use re,im. Extra digits for resolved crossings only.'),
              symbolic=dict(version=sym['version'],passed=sym['pass'],count=sym['test_count']),
              sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                      [*sorted(HERE.glob('*.py')),*sorted(HERE.glob('*.wl')),DATA/'symbolic.json']})
    with ProcessPoolExecutor(max_workers=workers,initializer=init) as pool:
        def dispatch(fn,seq):
            return [pool.submit(fn,x) for x in seq]
        def gather(seq):
            return [z.result() for z in seq]
        grid=pool.submit(phase_map.scan)
        geometry=pool.submit(circle_geometry.audit)
        tracks=dispatch(holography.coarea,['13','14'])
        holo=dispatch(holography.run,holography.jobs())
        scalar=dispatch(boson.run,boson.jobs())
        fermion=dispatch(dirac.run,dirac.jobs())
        samples=dispatch(btz.calc,btz.jobs())
        smooth=dispatch(btz.smooth,[20,40,80,160])
        print('Computing independent Cauchy, curvature and lattice integrals...',flush=True)
        data['limits']=btz.benchmarks()
        data['B']=dict(scans=[holography.scan(m) for m in ['13','14']],
                       marginal=holography.marginal_test(),beta='.05',A0=['-.55','.55'],
                       samples=gather(holo),coarea=gather(tracks))
        for tr in data['B']['coarea']:
            ref=next(r for r in data['B']['samples'] if r['model']==tr['model']
                     and r['offset']==tr['offset'] and r['geometry']=='circle')
            tr['error']=abs(tr['line']-ref['crease'].real)
            tr['cauchy_error']=abs(tr['line']+ref['bulk']-ref['raw'].real)
        print('Holographic Cauchy tests complete.',flush=True)
        data['geometry_audit']=geometry.result()
        data['phase_map']=grid.result()
        data['A']=dict(complex_sum=btz.complex_sum(),samples=gather(samples),smoothing=gather(smooth),regulated=btz.regulated())
        data['Dirac']=dirac.summarize(gather(fermion))
        data['boson']=gather(scalar)
    data['gates']=g=assess(data)
    data['all_gates_pass']=all(row['pass'] for row in g.values())
    data['computation_ok']=bool(sym['pass'] and all(row['pass'] for k,row in g.items() if k in '1234')
        and all(v for k,v in g['5']['tests'].items() if k!='selfdual_zero')
        and g['6']['smooth_marginal_tests_pass'] and data['B']['marginal']['check']<mp.mpf('1e-18')
        and data['phase_map']['max_transition_error']<mp.mpf('1e-30'))
    return data

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=min(os.cpu_count() or 1,7))
    parser.add_argument('--plot-only',action='store_true')
    parser.add_argument('--no-plots',action='store_true')
    args=parser.parse_args()
    file=DATA/'results.json'
    if not args.plot_only:
        data=compute(args.workers)
        out=file.with_suffix('.json.tmp')
        out.write_text(json.dumps(data,default=encode,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
        out.replace(file)
    js=json.loads(file.read_text())
    for k,g in js['gates'].items():
        print('Gate',k,g['pass'],g['metrics'],flush=True)
    if not args.no_plots:
        os.environ.setdefault('MPLCONFIGDIR','/tmp/mpl_cache')
        from plot_circle_ZYX_261216 import render
        FIG.mkdir(parents=True,exist_ok=True)
        render(js,FIG)
    if not js['computation_ok']:
        raise SystemExit('Numerical or symbolic validation error. Inspect gates in results.json.')
    if not js['all_gates_pass']:
        print('Computations completed. Failed physical conjectures are recorded in results.json.')

if __name__=='__main__':
    main()
