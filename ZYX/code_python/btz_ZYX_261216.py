"""Leading saddle model, all holographic entropies PER c. L=4, a_i=10^-3.
Use k=pi/beta. Ordinary and continued-lift examples are distinguished.
"""
from mpmath import mp
from circle_geometry_ZYX_261216 import point,ray,flux,bounds,curvature,adaptive,quad,gl

def chord(z,k,side):
    return mp.log(abs(mp.sinh(k*z))/k)+(side*mp.j*mp.pi if z<0 else 0)

def branches(u,v,sigma,k):
    cut=-2*mp.log(mp.mpf('.001'))
    return tuple((sigma+cut+chord(u-4*m,k,1)+chord(v-4*m,k,-1)+8*k*abs(m))/6
                 for m in (0,1))

def image_test(u,v,k,ref=0,penalty=True):
    """Integer m in this convention subtracts mL from both chiral differences.
    With |m-ref| horizons this is a trial extension only. Outside the tested
    window each |sinh| and the optional penalty increase toward infinity.
    """
    lo=int(mp.floor(min(u,v)/4))
    hi=int(mp.ceil(max(u,v)/4))
    table=[]
    for m in range(min(lo,ref)-1,max(hi,ref)+2):
        s=(chord(u-4*m,k,1)+chord(v-4*m,k,-1)+8*k*abs(m-ref)*penalty)/6
        table.append(dict(m=m,S=s))
    return dict(rows=table,winner=min(table,key=lambda z:z['S'].real))

def benchmarks():
    errors=[]; lift=[]; wind=[]
    for t,x,y,beta in [('0','0','3.97','.9'),('.2','.15','2.1','.9'),
                       ('1.13','-.72','3.24','.9'),('1.71','-.55','.55','.05')]:
        t,x,y,beta=map(mp.mpf,(t,x,y,beta))
        p,q=point(t,x,0),point(t,y,0)
        u,v=q[0]-p[0],q[1]-p[1]
        k=mp.pi/beta
        vals=branches(u,v,p[2]+q[2],k)
        # Compare to the Euclidean sin product (3.56) and real lengths (3.62).
        # Jacobian in this path by independent differentiation of both flows.
        jac=mp.fprod(mp.diff(lambda a:ray(h,t,a)[0],z) for z in (x,y) for h in (1,-1))
        common=-mp.log(jac)/12+mp.log(1000/k)/3
        for m in (0,1):
            e=common+mp.log(mp.sin(mp.j*k*(u-4*m))*mp.sin(-mp.j*k*(v-4*m)))/6+4*k*m/3
            r=common+mp.log(mp.sinh(k*abs(u-4*m))*mp.sinh(k*abs(v-4*m)))/6+4*k*m/3
            errors.append(dict(t=t,x=x,y=y,beta=beta,m=m,S=vals[m],sin_product=e,
                               sinh_product=r,error=max(abs(vals[m]-e),abs(vals[m]-r))))
    for t,x in [('.41','-.33'),('1.72','1.4'),('5.8','.8'),('11.1','-.78')]:
        t,x=map(mp.mpf,(t,x))
        u,v,s=point(t,x); h,j,b=point(t,x+4)
        l,r=bounds(t,u,v)
        lift.append(dict(t=t,x=x,u=u,v=v,plus=h-u-4,minus=j-v-4,sigma=b-s,
                         inverse=max(abs(l-x),abs(r-x))))
        k=mp.pi/mp.mpf('.9')
        for penalty in (True,False):
            a=image_test(u,v,k,0,penalty)
            b=image_test(h,j,k,1,penalty)
            wind.append(dict(t=t,x=x,trial_horizons=penalty,**a,
                             translated_winner=b['winner'],error=abs(a['winner']['S']-b['winner']['S'])))
    u=mp.mpf('3.8')
    return dict(equal_time=errors,lift=lift,images=wind,
                unrestricted_equal_time_example=dict(length=u,with_homology=image_test(u,u,k),
                    free_images=image_test(u,u,k,penalty=False)),
                max_equal=max(z['error'] for z in errors),
                max_periodic=max(max(abs(z['plus']),abs(z['minus']),abs(z['sigma']),z['inverse']) for z in lift),
                max_image_error=max(z['error'] for z in wind),
                image_scope='Free images are a diagnostic. Homology of the oriented cut is needed. '
                'Trial |m-ref| horizon costs are not fixed by the two single-time branches.')

def calc(job):
    t,x,beta=map(mp.mpf,job)
    k=mp.pi/beta
    U,V,sig=point(t,x)
    assert 0<V<U and V<4
    def f(z):
        return (mp.log(abs(mp.sinh(k*(z-4))/mp.sinh(k*z)))+4*k)/6
    def df(z):
        return k*mp.sinh(4*k)/(6*mp.sinh(k*(z-4))*mp.sinh(k*z))
    def inv(q,right=False):
        # inverse of f on 0<z<4 and, for q<0, on z>4
        b=(-1 if right else 1)*mp.exp(6*q)
        return mp.log((mp.exp(8*k)+b)/(1+b))/(2*k)
    def D(u,v):
        b=branches(u,v,0,k)
        return (b[1]-b[0]).real
    def get(u,v,s):
        b=branches(u,v,s,k)
        return min(b,key=lambda z:z.real)
    tip,left,right=get(U,V,sig),get(V,V,0),get(U,U,0)
    root=mp.findroot(lambda y:D(y,y),4-mp.log(2)/(2*k),solver='newton')
    cuts=sorted([U,V]+[z for z in (root,mp.mpf(4)) if V<z<U])
    # Differentiate both log factors before taking the C0 trace. Their real
    # coth terms coincide here. The ordered pole has a nonzero delta part.
    panels=[]
    for a,b in zip(cuts,cuts[1:]):
        m=int(D((a+b)/2,(a+b)/2)<0)
        def normal(y):
            z=y-4*m
            return (flux(y)+k*mp.coth(k*z)-k*mp.coth(k*z))/6
        panels.append(dict(a=a,b=b,m=m,flux=adaptive(normal,a,b)))
    contact=-2*mp.j*mp.pi/6 if V<4<U else 0
    line=mp.fsum(p['flux'] for p in panels)+contact
    raw=tip-(left+right+line)/2
    bulk=curvature(t,x)/24
    pot=mp.zero; coarea=mp.zero; records=[]; trace=[]
    if V<root<U:
        last=inv(-f(V))
        end=(U,inv(-f(U))) if U<last else (last,V)
        # Physical t trace. In (t,x) the coefficient is
        # sqrt(-g) g^ab D_a D_b / (2 |D_x|). Locate each zero independently.
        def intersect(u,v):
            return mp.findroot(lambda h:ray(1,h,u,False)[0]-ray(-1,h,v,False)[0],(mp.zero,t))
        stop=intersect(*end)
        def line_node(tau):
            def condition(y):
                return D(*point(tau,y)[:2])
            # Predictor from the midpoint of the two null rays through root.
            lo,hi=bounds(tau,root,root)
            start=(lo+hi)/2
            def values(y):
                u,p=ray(1,tau,y)
                v,q=ray(-1,tau,y)
                return u,v,df(u)*p,df(v)*q
            for _ in range(24):
                u,v,h,j=values(start)
                if u>=4:
                    start=(start+hi)/2
                    continue
                residual=condition(start)
                if abs(residual)<mp.mpf('1e-43'): break
                step=residual/(h+j)
                start-=step
            else:
                raise ArithmeticError(('seam Newton failed',tau,start))
            sx,cx=mp.sinpi(start/2),mp.cospi(start/2)
            v_sum=2-21*cx/20+(mp.sin(tau)/10-2*mp.cos(tau)/25)*sx
            return start,u,v,v_sum*h*j/abs(h+j),residual
        data=[(w,line_node(z)) for z,w in gl(0,stop,40)]
        coarea=mp.fsum(w*row[3] for w,row in data)
        pot=f(root)-f(end[0])
        records.append(dict(start=[root,root],end=end,normal=coarea,potential=pot,
                            max_root_error=max(abs(row[4]) for w,row in data),t_exit=stop))
        trace=[(tau,*line_node(tau)[:3]) for tau in (stop*i/50 for i in range(51))]
        if U>4 and D(U,V)>0:
            # Continued cut across the wrap light cone. D_u>0,D_v<0.
            lo=inv(-f(V),True)
            hi=inv(-f(U))
            def node(u):
                v=mp.findroot(lambda y:D(u,y), inv(-f(u)),solver='newton')
                return df(u)*mp.sign(df(v))
            val=adaptive(node,lo,U)
            jump=-mp.pi/6
            phase=mp.j*jump*(-mp.sign(df(lo))+mp.sign(df(hi)))/2
            change=f(lo)-f(U)
            coarea+=val+phase; pot+=change+phase
            records.append(dict(start=[lo,V],end=[U,hi],normal=val,potential=change,
                             phase=phase,jump=jump,continued_lift=True))
    result=dict(t=t,x=x,beta=beta,U=U,V=V,sigma=sig,gap=D(U,V),base_root=root,
                S=tip,left=left,right=right,base_flux=line,contact=contact,panels=panels,
                raw=raw,bulk=bulk,normal=coarea,potential=pot,segments=records,
                line_error=abs(raw-bulk-coarea),endpoint_error=abs(raw-bulk-pot),
                relative=max(abs(raw-bulk-pot),abs(raw-bulk-coarea))/abs(raw),line_vs_potential=abs(coarea-pot))
    if job==main_case:
        result['trace']=trace
        result['diamond']=[(h,*bounds(h,U,V)) for h in (i*t/80 for i in range(81))]
        result['bulk_coarse']=curvature(t,x,order=16)/24
    return result

main_case=('.1','3.90','.9')
def jobs():
    return [('.18','1.17','.9'),main_case,('.08','3.88','.9'),('.044','3.955','.4'),
            ('.16','3.98','.9'),('.38','3.98','.9')]

def smooth(N):
    """Independent 2D quadrature of the real log-sum Hessian, same physical tip.
    p=f(u), q=f(v); a<=p<=q<=b. Integrate along z=p+q to resolve the layer.
    No thin-layer approximation or ad hoc removal of tails.
    """
    t,x,beta=map(mp.mpf,main_case)
    U,V,sig=point(t,x)
    k=mp.pi/beta
    def f(z):
        return (mp.log(mp.sinh(k*(4-z))/mp.sinh(k*z))+4*k)/6
    def df(z):
        return k*mp.sinh(4*k)/(6*mp.sinh(k*(z-4))*mp.sinh(k*z))
    def inverse(p):
        b=mp.exp(6*p)
        y=mp.log((mp.exp(8*k)+b)/(1+b))/(2*k)
        jac=3*b*(1-mp.exp(8*k))/k/((mp.exp(8*k)+b)*(1+b))
        return y,jac
    def soft(u,v,sigma):
        l,r=branches(u,v,sigma,k)
        return -mp.log(mp.exp(-N*l)+mp.exp(-N*r))/N
    a,b=f(U),f(V)
    def row(z):
        def integrand(p):
            u,ju=inverse(p)
            v,jv=inverse(z-p)
            return ju*jv*df(u)*df(v)*N*mp.sech(N*(f(u)+f(v))/2)**2/4
        return quad(integrand,max(a,z-b),z/2,4)
    breaks=sorted({2*a,2*b,a+b}|{mp.mpf(i)/N for i in range(-48,49,3) if 2*a*N<i<2*b*N})
    kernel=mp.fsum(quad(row,l,r,24) for l,r in zip(breaks,breaks[1:]))
    # Real ds/dy terms cancel in the time-normal flux at C0, for either branch.
    rec=soft(U,V,sig)-(soft(V,V,0)+soft(U,U,0)+adaptive(flux,V,U)/6)/2
    from_line=rec-curvature(t,x)/24
    sharp=min(b,-a)
    # A tip exactly on D=0 has the leading 1/N correction. At fixed nonzero
    # gaps convergence is generally faster. Keep the two regimes separate.
    ue=inverse(-b)[0]
    tie=soft(ue,V,0)-(soft(ue,ue,0)+soft(V,V,0))/2
    return dict(N=N,kernel=kernel,cauchy=from_line,error=abs(kernel-from_line),
                sharp=sharp,bias=abs(kernel-sharp),scaled_bias=N*abs(kernel-sharp),
                tie_value=tie,tie_sharp=b,tie_bias=abs(tie-b),scaled_tie_bias=N*abs(tie-b),
                normalization='S/c, N=c(n-1) in this model only')

def regulated():
    """Direct complex derivative on every base panel at positive epsilon.
    Re-find the moving seam and resolve both sides of the wrap pole.
    """
    t,x,beta=map(mp.mpf,jobs()[-1])
    U,V,sig=point(t,x)
    k=mp.pi/beta
    def test(eps):
        def pair(u,v,s,m):
            return (s-2*mp.log(k/1000)+8*k*m+mp.log(mp.sinh(k*(u-4*m+mp.j*eps)))+
                    mp.log(mp.sinh(k*(v-4*m-mp.j*eps))))/6
        def least(u,v,s=0):
            return min((pair(u,v,s,m) for m in (0,1)),key=lambda z:z.real)
        gap=lambda y:(pair(y,y,0,1)-pair(y,y,0,0)).real
        seam=mp.findroot(gap,4-mp.log(2)/(2*k),solver='newton')
        mesh=[V,seam,mp.mpf(4),U]
        h=eps
        while h<max(4-seam,U-4):
            mesh.extend(y for y in (4-h,4+h) if seam<y<U)
            h*=3
        mesh.sort()
        def integrate(a,b):
            m=int(gap((a+b)/2)<0)
            def derivative(y):
                return (flux(y)+k*mp.coth(k*(y-4*m+mp.j*eps))-
                        k*mp.coth(k*(y-4*m-mp.j*eps)))/6
            return quad(derivative,a,b,28)
        normal=mp.fsum(integrate(a,b) for a,b in zip(mesh,mesh[1:]))
        raw=least(U,V,sig)-(least(V,V)+least(U,U)+normal)/2
        return dict(eps=eps,mesh_intervals=len(mesh)-1,root=seam,flux=normal,raw=raw,
                    phase_error=abs(raw.imag-mp.pi/6))
    return [test(mp.mpf(e)) for e in ('1e-4','1e-12','1e-24')]

def complex_sum():
    """Single wrap-vs-direct phase jump on the continued-lift seam, per c.
    At equal real costs the common exponential factors out. N=6 mod 12
    gives exact destructive interference, not a regularized minimum.
    """
    t,x,beta=map(mp.mpf,jobs()[-1])
    U,V,_=point(t,x)
    k=mp.pi/beta
    def gap(z):
        d,w=branches(z,V,0,k)
        return w-d
    z=mp.findroot(lambda y:gap(y).real,(mp.mpf('4.01'),U),solver='illinois')
    jump=gap(z)
    rows=[dict(N=n,relative_sum_magnitude=abs(1+mp.exp(-n*jump)),expected_zero=n%12==6)
          for n in (6,18,20,30,40,80,160)]
    return dict(u=z,v=V,gap=jump,rows=rows,
                note='For J=-pi/6 the factored saddle sum vanishes at D=0 and N=6 mod 12. '
                     'No unconditional complex log-sum convergence.')
