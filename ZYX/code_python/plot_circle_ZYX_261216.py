"""Vector figures drawn only from the saved numerical results."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FixedLocator, MaxNLocator
from matplotlib.patches import Patch
import numpy as np

ink='#152f49'
blue='#215b97'
aqua='#008579'
rust='#c64b27'
gray='#53697b'
light='#dce4eb'

def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'axes.titlesize':11,
        'text.color':ink,'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,
        'axes.edgecolor':'#8fa2b2','axes.spines.right':False,'axes.spines.top':False,
        'axes.linewidth':.8,'xtick.labelsize':8.6,'ytick.labelsize':8.6,
        'legend.fontsize':8.3,'legend.frameon':False,'pdf.fonttype':42,
        'mathtext.fontset':'dejavusans','lines.linewidth':1.9,'axes.axisbelow':True,
        'axes.formatter.useoffset':False,'axes.unicode_minus':True,'savefig.facecolor':'white'})

def val(z):
    return complex(float(z['re']),float(z['im'])) if isinstance(z,dict) else complex(z)

def heading(ax,tag,title,grid=True):
    ax.set_title('('+tag+')  '+title,loc='left',pad=12,weight='bold')
    if grid: ax.grid(axis='y',color=light,lw=.6)
    ax.tick_params(length=3,pad=4)

def header(fig,title,sub,y1,y2):
    fig.text(.046,y1,title,fontsize=15,weight='bold',va='top')
    fig.text(.046,y2,sub,fontsize=9.6,color=gray,va='top')

def first(data,out):
    d=data['A']
    z=next(q for q in d['samples'] if 'trace' in q)
    fig,axes=plt.subplots(1,3,figsize=(12.2,4.52))
    fig.subplots_adjust(left=.072,right=.978,bottom=.205,top=.737,wspace=.37)
    header(fig,'A BTZ saddle switch inside the causal diamond',
        r'$L=4$,  $\beta=0.9$,  $p_0=(0,0)$,  $p_1=(0.10,3.90)$.   The two branches share the same local Weyl factor.',.96,.882)
    a,b,c=axes
    heading(a,'a','Characteristic boundaries',False)
    t,x,y=np.asarray(z['diamond'],float).T
    h,s,_,_=np.asarray(z['trace'],float).T
    a.fill_betweenx(t,x,y,color='#dfeef7')
    a.fill_betweenx(np.r_[h[-1],t[t>h[-1]]],np.r_[s[-1],x[t>h[-1]]],np.interp(np.r_[h[-1],t[t>h[-1]]],t,y),color='#fbe5da')
    a.fill(np.r_[s,np.interp(h,t,y)[::-1]],np.r_[h,h[::-1]],color='#fbe5da')
    for line in (x,y):a.plot(line,t,color=ink,lw=1.5)
    a.plot([x[0],y[0]],[0,0],color=ink,lw=1.6)
    a.plot(s,h,color=rust,lw=2.2)
    a.scatter([s[0],s[-1],float(z['x'])],[0,h[-1],t[-1]],s=27,c=[rust,rust,ink],ec='white',lw=.8,zorder=4)
    a.text(3.873,.017,'direct',ha='center',color=blue,weight='bold',fontsize=8.5)
    a.text(3.919,.017,'wrap',ha='center',color=rust,weight='bold',fontsize=8.5)
    a.annotate(r'$\gamma_{\rm PT}$',(s[30],h[30]),(3.858,.073),arrowprops=dict(arrowstyle='->',color=rust,lw=.9),color=rust)
    a.text(3.906,.096,r'$p_1$',color=ink)
    a.set(xlim=(3.841,3.951),ylim=(-.003,.106),xlabel='Lifted position  $x$',ylabel='Time  $t$')
    a.xaxis.set_major_locator(MaxNLocator(5))
    heading(b,'b','Reconstruction per unit charge',False)
    keys=('bulk','normal','potential','raw')
    names=('Curvature','Normal integral','Endpoint potential','Cauchy residual')
    b.axvline(0,color=gray,lw=.8)
    for i,(key,name,col) in enumerate(zip(keys,names,[aqua,rust,rust,ink])):
        y=3-i; v=val(z[key]).real
        b.plot([0,v],[y,y],color=col,lw=4,solid_capstyle='butt')
        b.scatter([v],[y],s=31,c=col,zorder=3)
        b.text(.003,y+.20,name,fontsize=8.4)
        b.text(.112,y+.20,f'{v:+.7f}',ha='right',fontsize=8.4,color=col)
    b.set(xlim=(-.006,.115),ylim=(-.4,3.78),yticks=[],xlabel=r'Contribution to $\Delta S^{\rm rec}/c$')
    b.spines['left'].set_visible(False)
    b.set_xticks([0,.025,.05,.075,.1])
    heading(c,'c','Real log-sum convergence')
    n=np.array([r['N'] for r in d['smoothing']])
    for key,label,col,marker in [('bias','Fixed tip',blue,'o'),('tie_bias','Tip on seam',rust,'s')]:
        c.loglog(n,[float(r[key]) for r in d['smoothing']],marker+'-',color=col,label=label,ms=5)
    c.loglog(n,np.log(2)/n,'--',color=ink,label=r'$\log 2\,/\,N_c$',lw=1.2)
    c.set_xticks(n,labels=[str(i) for i in n]); c.xaxis.set_minor_locator(FixedLocator([]))
    c.set(xlim=(17,187),ylim=(1.5e-4,.06),xlabel=r'$N_c=c(n-1)$',ylabel='Absolute error in crease term')
    c.legend(loc='lower left')
    fig.text(.047,.031,'The curvature term and seam term add to the Cauchy residual. The smoothing test uses real saddles with a common phase.',fontsize=8.6,color=gray)
    fig.savefig(out/'circle_btz_crease.pdf')
    plt.close(fig)

def second(d,out):
    fig,axes=plt.subplots(2,3,figsize=(13.15,8.35))
    fig.subplots_adjust(left=.068,right=.976,bottom=.133,top=.822,hspace=.61,wspace=.36)
    scan=d['B']['scans'][1]
    header(fig,'Four-point entropy, phase jumps and curvature recovery',
         r'Panels a–b use $14\,|\,23$ versus $12\,|\,34$ at $\beta=0.05$, with $A_0=[-0.55,0.55]$ and $A_1=[-0.2277,0.32]$.   The switch occurs at $t_*=$'+f"{float(scan['t_star']):.6f}.",.965,.918)
    a,b,c,f,g,h=axes.flat
    sub=[z for z in scan['samples'] if 1.567<=float(z['t'])<=1.581]
    t=np.array([float(z['t']) for z in sub])
    tc=float(scan['t_star'])
    heading(a,'a','Real saddle competition')
    heading(b,'b','Ordered imaginary part')
    for ax in (a,b):
        ax.axvline(tc,color=gray,linestyle=':',lw=1.1)
        ax.set(xlim=(1.567,1.581),xlabel=r'Late time  $t_1$')
        ax.set_xticks([1.568,1.572,1.576,1.580])
    for key,col,label in [('s',blue,r'$12\,|\,34$'),('cross',rust,r'$14\,|\,23$')]:
        a.plot(t,[val(z[key]).real for z in sub],color=col,lw=1.4,ls='--',label=label)
    a.plot(t,[val(z['selected']).real for z in sub],color=ink,lw=2.45,label='Selected')
    a.set_ylabel(r'$\mathrm{Re}\,S/c$')
    a.legend(loc='upper left',handlelength=1.65)
    a.text(.62,.10,r'$\Delta\dot S/c=$'+f"{float(scan['slope_jump']):.2f}",fontsize=8.2,transform=a.transAxes,ha='center')
    im=np.array([val(z['selected']).imag for z in sub])*3/np.pi
    b.step(t,im,where='mid',color=rust,label=r'$S_4$',lw=2.4)
    b.plot(t,[val(z['s']).imag*3/np.pi for z in sub],ls='--',color=aqua,label=r'$S_4+I$',lw=1.9)
    b.set(ylim=(-1.19,.33),yticks=[-1,-.5,0],ylabel=r'$3\,\mathrm{Im}\, S/(\pi c)$')
    b.legend(loc='lower right')
    b.text(.23,.48,r'$+\pi c/3$',color=rust,transform=b.transAxes,ha='center')
    heading(c,'c','Circle trial saddles',False)
    grid=d['phase_map']['grids'][1]
    colors=['#d7e7f4',blue,rust,'#d59416']
    xs,ys=np.array(grid['x4'],float),np.array(grid['t'],float)
    z=np.array(grid['codes_global'])
    c.pcolormesh(xs,ys,z,cmap=ListedColormap(colors),shading='nearest',vmin=-.5,vmax=3.5,
                 linewidth=0,edgecolors='face',rasterized=False)
    c.set(xlabel=r'Right endpoint  $x_{1R}$',ylabel=r'$t_1$',xlim=(xs[0],xs[-1]),ylim=(ys[0],ys[-1]))
    c.set_yticks([.005,.010,.015,.020,.025,.030,.035])
    c.set_xticks([3.425,3.430,3.435,3.440,3.445,3.450])
    c.legend(handles=[Patch(fc=col,label=text) for col,text in zip(colors,['A   direct','B   inner gap','G   horizon','H   outer gap'])],
             frameon=True,framealpha=.95,edgecolor='none',loc='upper right',ncol=2,columnspacing=.8,handlelength=1)
    heading(f,'d','Dirac light-cone crossings')
    phases=d['Dirac']['phase_scan']
    times=[0]+[float(z['t']) for z in phases['roots']]+[.83]
    heights=[float(z['phase_in_pi_K']) for z in phases['rows'][:-1]]
    f.stairs(heights,times,baseline=None,color=blue,lw=2.4)
    for r in phases['roots']:
        xx=float(r['t'])
        f.axvline(xx,lw=.9,color=gray,ls=':')
        f.text(xx,1.22,r['cone'],ha='center',va='bottom',fontsize=8.3,backgroundcolor='white')
    f.set(xlim=(0,.83),ylim=(-1.32,1.58),yticks=[-1,0,1],xlabel=r'Late time  $t_1$',ylabel=r'$\mathrm{Im}\, S_4/(\pi K_n)$')
    heading(g,'e','Mixed source and Weyl shifts')
    for i,(key,col,label) in enumerate([('spacelike',blue,'Spacelike'),('timelike',rust,'Timelike')]):
        group=sorted([z for z in d['boson'] if float(z['beta'])==.5 and z['causal']==key],key=lambda z:float(z['lut']))
        x=[float(z['lut']) for z in group]
        g.plot(x,[1e6*abs(val(z['integral'])) for z in group],color=col,lw=1.3,label=label)
        for j,marker,sz in [(0,'o',8),(1,'+',6),(2,'.',3)]:
            g.plot(x,[1e6*abs(val(z['rows'][j]['delta'])) for z in group],marker,
                   color=col,ms=sz,mfc='none' if j==0 else col)
    noise=max(abs(val(row['raw_rec'])-val(row['curvature'])) for row in d['Dirac']['rows'] if row['n']==2)
    g.axhline(noise*1e6,color=aqua,ls='--',label='Dirac',lw=1.4)
    g.set(ylim=(-4,66),xticks=x,xlabel=r'Compactification parameter  $\eta_{\rm Lut}$',ylabel=r'$10^6 |\Delta_\times^{(2)}|$')
    g.legend(loc='upper right',handlelength=1.4,borderaxespad=.25,fontsize=7.6)
    heading(h,'f','Smooth marginal recovery')
    h.set(xscale='log',yscale='log',xlim=(2e-7,.4),ylim=(2e-7,.4),
          xlabel=r'$|K_n\int R\,dA_g/4|$',ylabel=r'$|\Delta^{\rm rec}(S_4+I)|$')
    h.plot([2e-7,.4],[2e-7,.4],color=gray,lw=1.3,ls='--')
    for rows,xkey,ykey,label,col,marker in [
        (d['B']['samples'],'bulk','compensated','Holographic',rust,'s'),
        (d['Dirac']['extrapolated'],'curvature','compens_rec','Dirac',blue,'D'),
        ([u for z in d['boson'] for u in z['rows']],'curvature','compensated','Boson',aqua,'o')]:
        h.scatter([abs(val(z[xkey])) for z in rows],[abs(val(z[ykey])) for z in rows],
                  label=label,s=28,color=col,marker=marker,edgecolor='white',lw=.5,zorder=3)
    h.legend(loc='upper left',handlelength=1.05)
    h.set_xticks([1e-6,1e-4,1e-2]);h.set_yticks([1e-6,1e-4,1e-2])
    fig.text(.047,.054,r'(c) Fixed lifts, $L=4$, $\beta=0.05$, $A_0=[-0.55,0.55]$, $x_{1L}=0.552$.   (d) Numbers identify null pairs.   (e) Circles, crosses and dots show $0,1,2.5$ times the Weyl profile at $\beta=0.5$.',color=gray,fontsize=8.6)
    fig.text(.047,.024,r'(f) The holographic data are per unit $c$. The equality holds for smooth chiral marginal entropies. A marginal saddle switch retains its own crease.',color=gray,fontsize=8.6)
    fig.savefig(out/'four_point_dichotomy_and_recovery.pdf')
    plt.close(fig)

def render(data,out):
    style()
    first(data,out)
    second(data,out)
