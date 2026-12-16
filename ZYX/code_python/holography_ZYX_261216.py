"""Piecewise Cauchy and endpoint Stokes tests for two distinct pairing models.

No claim of dominance of any Lorentzian saddle follows from the minimum
rule alone. Fixed p3, varying p4. The a_3=a_4 time-slice i0 prescription
is needed only off that slice, at an internal s43 pole. We put p4 just
earlier than p3 in the continued configuration. At the physical tip it
is spacelike to p3. All S and I here are divided by c.
"""
from functools import lru_cache
from mpmath import mp
from circle_geometry_ZYX_261216 import point,curvature,flux,quad
from btz_ZYX_261216 import chord

def params(model):
    # l for the 14|23 run brings both opposite-end light cones close to the PT.
    return (mp.mpf('-.35' if model=='13wide' else '-.2277'),mp.mpf('.32'),
            mp.mpf('.55')*(1 if model.startswith('13') else -1),20*mp.pi)

def saddles(model,t,rho):
    l,r,a,k=params(model)
    P,Q,p=point(t,l,rho); U,V,q=point(t,r,rho)
    # a partners p4, -a partners p3.
    pair=lambda u,v: chord(u,k,1)+chord(v,k,-1)
    fixed_s=pair(abs(2*a),abs(2*a))
    fixed_t=pair(P+a,Q+a)
    def bare(u,v):
        return ((fixed_s+chord(u-P,k,-1)+chord(v-Q,k,1))/6,
                (fixed_t+pair(u-a,v-a))/6)
    return (P,Q,p,U,V,q),bare

def sweep_point(model,t,rho=1):
    geo,bare=saddles(model,t,rho)
    P,Q,p,U,V,q=geo
    s,two=bare(U,V)
    common=(p+q-4*mp.log(mp.mpf('.001')))/6
    return s+common,two+common

@lru_cache(None)
def switch(model):
    def gap(t):
        s,b=sweep_point(model,t)
        return (b-s).real
    start=mp.mpf('1.69' if model=='13' else '1.58')
    return mp.findroot(gap,(start,start+mp.mpf('.001')),tol=mp.mpf('1e-42'))

def roots(P,Q,U,V,a,k,constant,bare):
    """Solve both signed ratio equations. With z=exp[2k(y-a)] the
    base is quadratic, null sides linear. Discard out-of-domain roots
    and test against the original branch values at guard precision.
    """
    expo=lambda x:mp.exp(2*k*(x-a))
    p,q=expo(P),expo(Q)
    h0=mp.exp(-6*constant-k*(P+Q-2*a))
    out=[]
    def add(edge,z):
        if z<=0:return
        y=a+mp.log(z)/(2*k)
        if not V<y<U:return
        u,v={'base':(y,y),'lower':(y,V),'right':(U,y)}[edge]
        s,t=bare(u,v)
        if abs((t-s).real)>mp.mpf('1e-40'):
            raise ArithmeticError(('inaccurate root',edge,y,(t-s).real))
        # Differentiate *real* gap stably when both coths tend to 1.
        df=lambda z,c:k*mp.sinh(k*(a-c))/(6*mp.sinh(k*(z-a))*mp.sinh(k*(z-c)))
        fu,gv=df(u,P),df(v,Q)
        f=mp.log(abs(mp.sinh(k*(u-a))/mp.sinh(k*(u-P))))/6
        J=(t-s).imag
        if edge=='lower':
            orient=mp.sign(fu); coeff=-orient
        elif edge=='right':
            orient=mp.sign(gv); coeff=orient
        else:
            orient=-mp.sign(fu+gv); coeff=(fu-gv)/abs(fu+gv)
        # Directed imaginary potential (j-k)/2 as well as jump impulse.
        # Constant chiral terms from the fixed pair sum to zero on the loop.
        j=mp.pi*((u<a)+(u<P))/6
        im_primitive=orient*(j-J/2)
        out.append(dict(im_primitive=im_primitive,edge=edge,y=y,u=u,v=v,F=f,J=J,sign=orient,
                        normal_ratio=coeff,phase=J*coeff/2,real=orient*f,
                        residual=abs((t-s).real)))
    for h in (h0,-h0):
        A,B,C=1-h,h*(p+q)-2,1-h*p*q
        discr=B*B-4*A*C
        if discr>=0:
            w=-(B+mp.sign(B)*mp.sqrt(discr))/2
            add('base',w/A)
            add('base',C/w)
        for tag,z,r,d in [('lower',expo(V),q,p),('right',expo(U),p,q)]:
            j=h*(z-r)/(z-1)
            add(tag,(1-j*d)/(1-j))
    return out

def _normal_s(l,r,P,Q,k):
    """C0 integral for the p4-p3 pair. Resolve PV poles by subtracting
    1/(y-b) locally, integrate the smooth remainder by GL, then restore
    PV and ordered contact terms. No entropy data enter the quadrature.
    """
    def leg(z,side):
        b=r-z; a=l-z
        # subtract over every panel to avoid loss when the seam is near a pole
        add=mp.log(abs(b/a))-mp.j*side*mp.pi*(a<0<b)
        def reg(y):
            return k*mp.coth(k*y)-1/y if y else mp.zero
        # narrow thermal boundary layer
        m=int(mp.ceil(4*k*(b-a))) or 1
        w=(b-a)/m
        return add+mp.fsum(quad(reg,a+j*w,a+(j+1)*w,12) for j in range(m))
    return (leg(P,-1)-leg(Q,1))/6

def _normal_mi(l,r,P,Q,a,k):
    """Independent plane derivative d log(eta) or d log(eta/(1-eta)).
    Only on cross-channel base intervals. The two derivatives of the same
    early anchor cancel away from their contact. Subtract the rational PV
    before GL. Use a distinct grid from the direct chord computation.
    """
    def regular(z):
        return -2*k/mp.expm1(-2*k*z)-1/z if z else k
    m=max(1,int(mp.ceil(2*k*(r-l))))
    h=(r-l)/m
    value=mp.fsum(quad(lambda y:regular(y-P)-regular(y-Q),
                       l+j*h,l+(j+1)*h,18) for j in range(m))
    pv=mp.log(abs((r-P)*(l-Q)/((l-P)*(r-Q))))
    contact=mp.j*mp.pi*((l<P<r)+(l<Q<r)+2*(l<a<r))
    return (value+pv+contact)/6

def run(job):
    model,rho,offset=job
    t=switch(model)+mp.mpf(offset)
    # Extra digits resolve exponentially close crossings. Store coordinates
    # with enough digits to reproduce the tiny offsets from thermal poles.
    with mp.workdps(235):
        l,r,a,k=params(model)
        X,bare=saddles(model,t,rho)
        P,Q,p,U,V,q=X
        common=(p-4*mp.log(mp.mpf('.001')))/6
        constant=(chord(P+a,k,1)+chord(Q+a,k,-1)-2*chord(abs(2*a),k,1))/6
        events=roots(P,Q,U,V,a,k,constant.real,bare)
        cuts=[V]+sorted(e['y'] for e in events if e['edge']=='base')+[U]
        pairs=[]
        for left,right in zip(cuts,cuts[1:]):
            middle=(left+right)/2
            s,b=bare(middle,middle)
            pairs.append((left,right,b.real<s.real))
        def measure(u,v,sigma):
            s,b=bare(u,v)
            # independent MI from thermal Z coordinates, with the argument
            # fixed by the signed negative chords, not log of the product
            def ratio(x,y):
                z=lambda arg:mp.exp(2*k*arg)
                cr=(z(abs(a))-z(-abs(a)))*(z(y)-z(x))/((z(x)-z(-abs(a)))*(z(y)-z(abs(a))))
                return cr if model.startswith('13') else cr/(1-cr)
            mag=mp.log(abs(ratio(P,u)*ratio(Q,v)))/6
            count_s=-(u<P)+(v<Q)
            count_t=(P<-a)-(Q<-a)+(u<a)-(v<a)
            info=mag+mp.j*mp.pi*(count_s-count_t)/6 if mag>0 else mp.zero
            return dict(S=min(s,b,key=lambda h:h.real)+common+sigma/6,
                        gap=b-s,I=info,MI_check=abs(info-(s-b if s.real>b.real else 0)))
        top,left,right=measure(U,V,q),measure(V,V,0),measure(U,U,0)
        potential=mp.fsum(e['real']+mp.j*(e['phase']+e['im_primitive']) for e in events)
        jumps=-mp.j*mp.fsum(e['J']*e['normal_ratio'] for e in events if e['edge']=='base')
    # Evaluate normal data at 55+ digits, using guard digits for PV distances.
    lines=[]
    for y,z,is_t in pairs:
        m=int(mp.ceil(3*(z-y))) or 1
        w=(z-y)/m
        geom=mp.fsum(quad(lambda h:flux(h,rho),y+i*w,y+(i+1)*w,26) for i in range(m))/6
        # For a C0 p4-p{1,2} pair only the -2i pi delta contact survives.
        ft=-mp.j*mp.pi/3*(y<a<z)
        fs=_normal_s(y,z,P,Q,k) if not is_t else mp.zero
        lines.append(dict(l=y,r=z,channel='t' if is_t else 's',geometry=geom,
                          S_flux=geom+(ft if is_t else fs),I_flux=_normal_mi(y,z,P,Q,a,k) if is_t else mp.zero))
    def rec(key,contact):
        line=mp.fsum(b[key+'_flux'] for b in lines)+contact
        return top[key]-(left[key]+right[key]+line)/2
    raw,MI=rec('S',jumps),rec('I',-jumps)
    bulk=curvature(t,r,rho,order=22)/24
    # For all (u,v) in the Cauchy triangle every direct displacement is
    # bounded by max_span. At this bound either oriented wrapped image
    # loses separately in each chirality, by monotonicity of the gap.
    span=max(U,P,abs(a))-min(V,Q,-abs(a))
    margin=(4*k+mp.log(mp.sinh(k*(4-span))/mp.sinh(k*span)))/6 if span<4 else None
    if rho==1 and not (span<4 and margin>0):
        raise ArithmeticError('circle branch not certified')
    return dict(span=span,wrap_gap_lower_bound_per_chirality=margin,model=model,geometry='line' if rho=='line' else 'circle',t=t,offset=offset,
                x3=l,x4=r,X3=[P,Q],X4=[U,V],top=top,left=left,right=right,
                events=events,panels=lines,base_seam_flux=jumps,raw=raw,I_rec=MI,
                bulk=bulk,crease=potential,compensated=raw+MI,
                error=abs(raw-bulk-potential),relative=abs(raw-bulk-potential)/abs(raw),
                comp_error=abs(raw+MI-bulk),comp_relative=abs(raw+MI-bulk)/abs(bulk),
                max_MI_check=max(h['MI_check'] for h in (top,left,right)))

def jobs():
    return [(model,rho,h) for model in ('13','14') for rho in (1,'line')
            for h in ('-.16','-.02','-.0001','.0001','.02','.065')]+[('13wide','line',z) for z in ('-.02','.0001','.02')]

def scan(model):
    t0=switch(model)
    l,r,a,k=params(model)
    def gap(t):
        s,b=sweep_point(model,t)
        return (b-s).real
    def node(t):
        s,b=sweep_point(model,t)
        other='13' if model=='14' else '14'
        same=sweep_point(other,t)[1]
        return dict(t=t,s=s,cross=b,selected=min(s,b,key=lambda z:z.real),other_cross=same)
    records=[node(t0+mp.mpf(i)/4000) for i in range(-80,101) if i]
    # Avoid finite differences across a cusp or a null ray.
    h=mp.mpf('1e-14')
    slope=(gap(t0+h)-gap(t0-h))/(2*h)
    before,after=node(t0-h),node(t0+h)
    return dict(model=model,t_star=t0,x3=l,x4=r,residual=abs(gap(t0)),slope_jump=-slope,
                before=before,after=after,phase_change=(after['selected']-before['selected']).imag,
                pairing_discrepancy_at_switch=abs(before['cross']-before['other_cross']),
                samples=records)

def marginal_test():
    """Counterexample to unconditional pure curvature on the circle.
    Evaluate the RHS of S4 + I = S12 + S34 directly. Endpoint 3 fixed
    at the same late time as the apex, not on C0. No light cones in D.
    """
    from btz_ZYX_261216 import branches
    from circle_geometry_ZYX_261216 import adaptive
    t,l,r,beta=map(mp.mpf,('.045','0','3.90','.9'))
    P,Q,p=point(t,l); U,V,q=point(t,r)
    k=mp.pi/beta
    def pair(u,v,sig):
        return branches(u-P,v-Q,p+sig,k)
    def gap(u,v):
        x,y=pair(u,v,0)
        return (y-x).real
    def marginal(u,v,sig=0):
        return min(pair(u,v,sig),key=lambda z:z.real)
    assert 0<V-P<U-Q<4 and gap(V,V)>0>gap(U,U)
    base=mp.findroot(lambda x:gap(x,x),(V,U))
    def normal(y,m):
        return (flux(y)+k*mp.coth(k*(y-P-4*m))-k*mp.coth(k*(y-Q-4*m)))/6
    integral=adaptive(lambda y:normal(y,0),V,base)+adaptive(lambda y:normal(y,1),base,U)
    comp=marginal(U,V,q)-(marginal(V,V)+marginal(U,U)+integral)/2
    bulk=curvature(t,r)/24
    f=lambda y:(mp.log(mp.sinh(k*(4-y))/mp.sinh(k*y))+4*k)/6
    exit_u=mp.findroot(lambda u:gap(u,V),(base,U)) if gap(U,V)<0 else U
    pred=f(base-P)-f(exit_u-P)
    return dict(t=t,x3=l,x4=r,beta=beta,U=U,V=V,P=P,Q=Q,base=base,
                tip_gap=gap(U,V),compensated=comp,bulk=bulk,excess=comp-bulk,
                marginal_potential=pred,check=abs(comp-bulk-pred),
                scope='S4+I is exactly S12+S34. A fixed early interval is annihilated. '
                'S34 here changes its own homology saddle inside D4.')

def coarea(model,offset='.0001'):
    """Direct real seam integral on the p4 triangle.

    For fixed u, solve |sinh k(v-a)/sinh k(v-Q)|=exp(-6(C+f(u))).
    Both v roots count with the signed Jacobian Dv/|Dv|. A pole near
    the boundary can be within 10^-60 of a root, so introduce log-distance
    coordinates to integrate the normal slope, rather than evaluating
    differences of its primitive. Split at base and v=V crossings only.
    """
    from circle_geometry_ZYX_261216 import gl
    time=switch(model)+mp.mpf(offset)
    with mp.workdps(160):
        l,r,a,k=params(model)
        X,bare=saddles(model,time,1)
        P,Q,_,U,V,_=X
        assert Q<V
        C=(chord(P+a,k,1)+chord(Q+a,k,-1)-2*chord(abs(2*a),k,1)).real/6
        events=roots(P,Q,U,V,a,k,C,bare)
        stops={V,U}|{z for z in (a,P) if V<z<U}|{e['u'] for e in events}
        cuts=sorted(stops)
        factor=mp.exp(2*k*(Q-a))
        def track(u):
            w=mp.exp(-6*C-k*(Q-a))*abs(mp.sinh(k*(u-P))/mp.sinh(k*(u-a)))
            out=[]
            for h in (w,-w):
                z=(1-h*factor)/(1-h)
                if z>0:
                    v=a+mp.log(z)/(2*k)
                    if V<v<u:out.append(v)
            return out
        def slope(y,c):
            return k*mp.sinh(k*(a-c))/(6*mp.sinh(k*(y-a))*mp.sinh(k*(y-c)))
        def signs(vs):
            return sum(int(mp.sign(slope(v,Q))) for v in vs)
        # Within each panel the root count is fixed. Two opposite roots
        # at one u cancel pointwise, including at the internal cut crossing.
        records=[]; err=mp.zero
        for L,R in zip(cuts,cuts[1:]):
            middle=(L+R)/2
            mid_roots=track(middle)
            multiplicity=signs(mid_roots)
            item=dict(interval=[L,R],mid_roots=mid_roots,signed_count=multiplicity)
            if not multiplicity:
                item.update(value=mp.zero,nodes=0)
            else:
                value=mp.zero
                nodes=0
                for left,right in ((L,middle),(middle,R)):
                    pole=min((a,P),key=lambda p:min(abs(left-p),abs(right-p)))
                    sg=mp.sign(left-pole)
                    xl,xr=mp.log(abs(left-pole)),mp.log(abs(right-pole))
                    count=max(1,int(mp.ceil(abs(xr-xl)/2)))
                    width=(xr-xl)/count
                    for i in range(count):
                        for z,weight in gl(xl+i*width,xl+(i+1)*width,28):
                            du=sg*mp.exp(z); u=pole+du
                            vs=track(u)
                            assert signs(vs)==multiplicity
                            for v in vs:
                                fv=slope(v,Q)
                                value+=weight*du*slope(u,P)*fv/abs(fv)
                                s,b=bare(u,v)
                                err=max(err,abs((s-b).real))
                            nodes+=1
                item.update(value=value,nodes=nodes)
            records.append(item)
        line=mp.fsum(e['value'] for e in records)
        return dict(model=model,t=time,offset=offset,segments=records,line=line,
                    max_root_error=err,precision=mp.dps,order=28)
