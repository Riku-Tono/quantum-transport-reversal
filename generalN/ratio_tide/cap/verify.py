"""Positive dual certificates for the continuum at b=229/1000. See README.md.
Only the proposal of a witness uses floating-point linear algebra.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from pathlib import Path
import csv
import sys
# Keep the peak cut, tangent and first-cell routines unchanged.
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_peak"/"positive"))
import refine
import tangent
import margin,extra
import shift as cutshift
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"positive"))
import triangle
import rowref
import boost
import cutloss as inner

import numpy as np

L=1024
F=1280                         # amplitude scale
S=100000                       # scalar k and final integrands
U=10**8                        # dual weights
P=10**9                        # cut inequalities
Z=1000                         # slope pivots
cuts=np.unique(np.r_[1,2,4,8,12,16,24,np.arange(32,L-24,16),L-20,L-12,L-6,L-3,L-1]).astype('int64')
pivots=[Q(1,L),Q(17,32)]
BASE=Path(__file__).resolve().parent

def need(ok, why):
    if not ok: raise ArithmeticError(why)

def ceil(a,b=1):return -((-a)//b)

@lru_cache(None)
def root(x,ex,d):
    """Exact floor d*x**ex for rational x >= 0."""
    if x==0 and ex>0:return 0
    if ex<0:return root(1/x,-ex,d)
    p,q=ex.numerator,ex.denominator
    num=x.numerator**p * d**q
    den=x.denominator**p
    m=int(d*float(x)**float(ex))
    while m**q*den>num:m-=1
    while (m+1)**q*den<=num:m+=1
    return m

def arr(xs):return np.array(xs,dtype=np.int64)

def prepare(exponent=Q(229,1000)):
    global xw,sel,kl,ku,table
    global schedule
    triangle.configure(exponent)
    schedule=rowref.SCHEDULE
    need(exponent==triangle.b and triangle.gamma==320000,"triangle constants")
    table=triangle.load()
    global red,units,b,s,a,r,c,n0,kk,cm0,xx,lofac,hfac,slabs,Tail,coefs,shift
    matrix.cache_clear(); ampf.cache_clear(); cd.cache_clear()
    b=exponent;s=2*b;a=1-s;r=1-2*s;n0=2**24
    # Retain the stricter grid checks from the preceding volume. The actual continuum shift is zero below.
    hh=Q(1,n0)
    mu=Q(root(hh,a,P)+1,P)
    need(mu<Q(1,7000),"lambda")
    need((Q(root(Q(2),b,P)+1,P)/(1-b)**2)**2 * s**2 < 49*a*a*r,"row norm")
    shift=Q(1,700)
    need(7*mu+(2*mu+2*hh)/(1-b)**2<shift,"shift")
    rel=Q(1,30000)
    need(2*rel+mu<=Q(2,10000),"common shift")
    need(b*L*hh<=rel,"grid shift")
    need(s*2*Q(root(Q(2),s,P)+1,P)<2,"v")
    # Linear interpolation of the second cut, ratio_threshold/alternative §2.
    delta=Q(1,L)
    err1=Q(root(hh,1+a,10**18)+1,10**18)/(2*a*delta*(1-delta))
    err2=s*hh**2/(2*Q(root(delta/2-hh,1+s,10**18),10**18))
    err3=s*hh**2/(4*delta*Q(root(Q(1,4)-hh,1+s,10**18),10**18))
    stretch=1+s*hh/pivots[1]
    need(stretch*(1+max(err1,err2,err3)) < 1+Q(1,25000),"interpolation")
    need(b ==Q(229,1000) and n0>=65536 and pivots==[delta,Q(17,32)],"row parameters")
    grid=[Q(i,L) for i in range(1,L+1)]
    # Scalar grid. 2048 equal cells per dyadic band; 2^-20 tail explicit.
    B=2048
    slabs=[]
    sm=[]; xx=[]
    for j in range(1,21):
        den=B*2**j
        sm.append(den)
        for p in range(B,2*B):
            xx.append(Q(p,den))
    slabs=(B,sm)
    idx=arr([int(v*L) for v in xx])
    sel=(idx>=1)&(idx<L//8)
    # slabs are in descending bands
    ix=np.where(sel)[0]
    sel=ix[np.argsort([xx[t] for t in ix])]
    xw=arr([2**(20-h) for h in range(1,21) for _ in range(B)])[sel]
    xx=idx
    hfac=arr([root(x,-s,10**8)+1 for x in pivots])
    lofac=arr([root(x,-s,10**8) for x in grid])
    # Each band starts at 2^-j. d(q)=q^{-s}. Relative factor along it.
    scale=10**10
    band=arr([root(Q(B,i),s,scale)+1 for i in range(B,2*B)])
    mult=arr([root(Q(2**j),s,S*100)+1 for j in range(1,21)])
    # use two-stage fixed point, band downscaled before product
    band=ceil(band,100)
    need(int(max(mult))*int(max(band))<2**63,"band product")
    kk=ceil((mult[:,None]*band).ravel(),10**10)
    need(kk.max()<600*S,"endpoint bound")
    ku=kk[sel]
    kl=arr([root(Q(B,i+1),s,10**8) for i in range(B,2*B)])
    kl=((mult[:,None]-1)*kl).ravel()//10**10
    kl=kl[sel]*(n0-L)//n0
    need(0<kl.min() and (kl<=ku).all() and ku.max()<30*S, 'switch interval')
    Tail=Q(root(Q(1,2**20),r,P)+1,P)/r
    # M_*(x,y) computed on the knots. Upper bounds scaled by P.
    m=arr([root(Q(i,L),1+a,10**13) for i in range(L+1)])
    i=np.arange(1,L,dtype=np.int64)[:,None]; j=cuts
    raw=m[-1]+1-m[L-np.minimum(i,j)]-m[np.maximum(i,j)]+m[abs(i-j)]+1
    factor=(1+Q(1,25000))*P/(a*(1+a)*10**13)
    # Exact rounding of the fraction
    tab={int(v):ceil(int(v)*factor) for v in np.unique(raw)}
    cm0=arr([tab[int(v)] for v in raw.ravel()]).reshape(raw.shape)
    need(cm0.min()>0 and cm0.max()<P,"kernel")
    # Lower bounds for disjoint bands of distances up to Y, for the continuous majorant.
    red=[];units=[]
    left=np.minimum(i,j)
    right=np.maximum(i,j)
    last=np.zeros_like(cm0)
    for k in range(17,33):
        Y=Q(k,32)
        def primitive(u):
            y=min(u,Y)
            return root(y,a,10**13)*(u/a-y/(a+1))//10**4
        tab=arr([primitive(Q(k,L)) for k in range(L+1)])
        residue=tab[-1]-tab[L-left]-tab[right]+tab[right-left]
        red.append(np.maximum(0,residue-last-24))
        need(red[-1].max()<P, "band entries")
        last=residue
        units.append(root(Y/pivots[1],s,10**6)+1 if k>17 else 10**6)
    # A_i / x_i upper step, on a cell with left endpoint x.
    K=s*s/(a*r)
    def at(q):
        return s*((1-Q(root(q,r,P),P))/r-(1-Q(root(q,a,P)+1,P))/a)
    full=arr([ceil(P*K*(1-Q(root(Q(i,L),r,P),P))) for i in range(L)])
    def large_side(y):
        return arr([int(P*s/a*(Q(root(x,-s,P),P)-1)*Q(root(y,a,P),P))
                    for x in grid[:-1]])
    coefs=(full,[(ceil(P*at(y)),int(y*L),large_side(y)) for y in pivots],0)

    global midfac,epochs,default_pivot,zmin
    midfac=arr([root(Q(2*i+1,2*L),-s,10**8) for i in range(L)])
    epochs=arr([[root(Q(j,k),s,10**6)+1 if j>k else 10**6 for j in range(17,33)] for k in range(17,33)])
    zmin=[root(Q(i,32),s,Z) for i in range(17,33)]
    default_pivot=[17+min(range(16),key=lambda i:abs(u-zmin[i])) for u in range(Z+1)]
    inner.prepare(b,root,lofac,cuts)
    boost.prepare(b,root)
    shift=Q(0)
    refine.prepare(b,root,xx,lofac)
    setup_tail()
    cutshift.prepare(b,L,F,P,Z,n0,pivots[1])

@lru_cache(maxsize=12)
def matrix(hi2,w3,hi3):
    cm=cm0.copy()
    for red0,unit,unit3 in zip(red,units,epochs[w3-17]):
        w=Z*10**6-min(hi2*unit,hi3*unit3)
        if w<=0:break
        cm-=red0*w//(Z*10**6)
    need(cm.min()>0,"corrected kernel")
    return cm

@lru_cache(None)
def ampf(index,l):
    f=lofac[index-1]
    def one(k):
        v=np.minimum(k,f)*l*F**2//(Z*10**8)
        z=np.sqrt(v).astype("int64")
        need(((z>=0)&(z*z<=v)&((z+1)**2>v)).all(),"root")
        return z
    return one(lofac),one(midfac)

@lru_cache(None)
def cd(i):
    m=int(pivots[i]*L)
    return np.maximum(kk,ceil(int(hfac[i])*S,10**8))
def data(lo,hi):
    # F_j is the lower bound at the right endpoint of cell j.
    amp=np.full(L,F,dtype=np.int64)
    upper=kk.copy()
    bound,points,pad=coefs
    cf=bound.copy()
    for j,(l,u) in enumerate(zip(lo[:2],hi[:2])):
        m=int(pivots[j]*L)
        zz=np.minimum(lofac,lofac[m-1])
        aq=ampf(m,l)[0]
        amp=np.maximum(amp,aq)
        upper=np.minimum(upper,ceil(cd(j)*int(u),Z))
        tail,m,minus=points[j]
        cf[:m]=np.minimum(cf[:m],ceil(bound[:m]*int(u)+tail*(Z-int(u)),Z))
        cf[m:]=np.minimum(cf[m:],bound[m:]-minus[m-1:]*(Z-int(u))//Z)
    return amp,upper,np.minimum.accumulate(cf)+pad

def gains(amp,cf,mid):
    i=np.arange(1,L+1,dtype=np.int64)
    f=mid
    need(amp.min()>=F and (amp<=f).all() and f.max()<=5*F and (amp*i).max()<=L*F,"amplitude")
    need(int(f.sum())*10<=13*L*F, "mass")
    df=np.r_[0,(4*i[:-1]-1)*amp[1:]]
    def e(q):
        out=q*np.convolve(df,q[::-1])[:L][::-1]
        inc=q*np.convolve(df,q)[:L]
        return np.cumsum(out-inc)
    j=e(f)
    jr=e(f[::-1])
    need(min(j)>=0 and min(jr)>=0 and j[-1]==jr[-1]==0,"linear sums")
    # d=L-i+1; sum j<=L-d, using (2j+d-3) as the weight.
    val=np.correlate(i*amp,f,"full")[L-1:]+np.correlate(amp,(i-3)*f,"full")[L-1:]
    row=np.r_[0,(amp[:-1]*val[1:])[::-1]]
    tt=np.cumsum(row)
    need(row.min()>=0 and tt.max()<=2*F**3*L**3,"T")
    N=F**3*L**3
    g=arr([(2*int(j1)+int(j2)+4*int(q))*P//(4*N) for j1,j2,q in zip(j,jr,tt)])
    cf=cf.copy()
    cf[0]=cf[1]
    R=g-ceil(c*cf*i,1000*L)
    B=Q(int(amp@amp[::-1])+2*int((f-amp)[:544]@amp[::-1][:544]),2*L*F**2)
    return R,B

def propose(R,cm):
    M=cm/P;r=R[:-1]/P
    x=np.linalg.solve(M[cuts-1],r[cuts-1])
    for j in np.nonzero(x<0)[0]:
        if x[j]>=0:continue
        t=x[j]
        x[j]=0
        for d in range(1,40):
            n=j-d;m=j+d
            if n<0 or m>=len(x):break
            p=min(x[n],x[m])
            if p<=0:continue
            w=np.max(M[:,j]/(M[:,n]+M[:,m]))
            red=min(-t,p/w)
            t+=red;x[n]-=w*red;x[m]-=w*red
            if t>=-1e-12:break
    x=x.clip(min=0)
    for j in range(len(x)):
        if x[j]==0:continue
        q=(M[cuts[j]-1]@x-r[cuts[j]-1])/M[cuts[j]-1,j]
        z=q
        if z>0:x[j]=max(0,x[j]-z)
    x*=max(0,min(1,np.min(r/(M@x))))*.999999
    return np.floor(x*U).astype('int64')
def dual(R,v,cm):
    need(v.min()>=0 and int(v.max())<2000*U and len(v)==len(cuts),"dual amplitudes")
    need(sum(map(int,v))<2000*U,"dual mass")
    # split into two base-10000 pieces; accumulate products without overflow
    need(int(cm.max())*(2000*U//10000+len(cuts)*10000)<2**63,"matmul")
    need(R.min()>=0 and R.max()<10*P,"cut signs")
    value=(cm@(v//10000))+ceil(cm@(v%10000),10000)
    need((value<=R[:-1]*(U//10000)).all(),"dual inequality")
    diff=np.zeros(L,dtype="int64")
    diff[cuts-1]=v
    V=(np.cumsum(diff[::-1])[::-1]*L-int(cuts@v))//(U*L//S)
    need(np.abs(V).max()<=2000*S,"V")
    return V

def select(lo,hi,A,cref):
    # Round the triangle coefficient with the T=1/4 discount upward.
    ci=min((v*1000-max(0,21000-105*(u-l))*(u-hi[2])
            for u,l,v in table if u>=hi[1] and l<=lo[0]),default=10**9)
    cb=ceil(ci,10**6)
    return (cb,True) if cb<cref and 320*A<=cb*S else (cref,False)

CAP=10000
def tail_bound(params,c,A,top,v,g):
    T=refine.T
    # k ranges from low0 to top*x^{-s}.
    kap,K,B,zeta,eta=params
    e=c/A-Q(zeta,T)
    f=Q(kap,T)
    y=Q(K,S)
    t=Q(B,S)
    m=2*c+v+g-f*t-Q(eta,T)
    const=(c+g)*A-f*t*y
    h1=Q(1,2**20)
    # Positive curvature on k>=4 (K<=k).
    need(2*e>f/2 and e>0,"convexity")
    if m<0 or e*top*refine.powdown(h1,-s)<f*refine.powup(top,Q(1,2))*refine.powup(h1,-b)+m:
        return None
    cp=top/(CAP*CAP)
    saving=(e*top**2*2*s*refine.powdown(cp,(1-2*s)/s)/(1-2*s)
            -f*refine.powup(top,Q(3,2))*3*b*refine.powup(cp,(1-3*b)/s)/(1-3*b)
            -m*top*s*refine.powup(cp,a/s)/a)
    return (-saving+e*top**2*refine.powup(h1,1-2*s)/(1-2*s)
           -f*refine.powdown(top,Q(3,2))*refine.powdown(h1,1-3*b)/(1-3*b)
           -m*top*refine.powdown(h1,a)/a+f*y*refine.powup(top,Q(1,2))*refine.powup(h1,1-b)/(1-b)
           +const*h1)

T=10**6
def setup_tail():
    global tdmin,tdmax,tdcap,tdmoment,tdshift,tdweight
    n=64
    distances=[(Q(i,n*2**k),Q(i+1,n*2**k)) for k in range(5,21) for i in range(n,2*n)]
    tdmin=arr([root(y,-s,T) for x,y in distances])
    tdmax=arr([root(x,-s,T)+1 for x,y in distances])
    tdcap=arr([ceil(T*refine.powup(y,a)/a) for x,y in distances])
    tdmoment=arr([int(T*3*x/4) for x,y in distances])
    tdshift=arr([int(T*y) for x,y in distances])
    tdweight=arr([int((y-x)*2**26) for x,y in distances])
    need(tdweight.min()>=0 and tdmax.max()<600*T,"tail grid")
def finer(par,c,A,top,v,g,lo,hi,fit,w3,lofac):
    base=tail_bound(par,c,A,top,v,g)
    if base is None or lo[0]<600:return base
    bound=tail_bound(par,c,A,Q(97,100)*top,v,g)
    if bound is None:return base
    mass,mom,d0,K=refine.caps(hi,w3,lofac)
    m=max(500,int(hi[2]))
    clow=int(c*T)-(91*(hi[1]-lo[0]) if fit else 0)
    w=tdmin*int(97*top*10000)//T
    w[tdmin<=refine.prvals[0]]=np.maximum(w[tdmin<=refine.prvals[0]],tdmin[tdmin<=refine.prvals[0]]*lo[0]//Z)
    r=np.maximum(0,(clow*w-(int(mom*T)-tdmoment)*(refine.sqroot(T*w)+1))//T)
    den=int(mass*T)+ceil(tdcap*m,Z)-tdshift
    gs=(r*T//den)*T//den
    X=ceil(m*tdmax,Z)
    z=np.maximum(0,T-ceil(X,2000))
    p=(2*T-z)*z//T
    q=ceil(2*X*(2000*T-X),2000*T)
    need(gs.max()<400*T and q.min()>=0 and q.max()<=1000*T,"quadratic maxima")
    zeta=int(((gs*p//T)@tdweight))//(2**26)
    eta=ceil(int(ceil(gs*q,T)@tdweight),2**26)
    alt=tail_bound((*par[:3],zeta,eta),c,A,top,v,g)
    if alt is None:return base
    return min(base,max(bound,alt))

def finish(amp,upper,V,B,hi,lo,cref,old,w3):
    # lower and upper envelopes for the piecewise constant k, scale S
    low=amp**2*(S*9999)//(10000*F**2)
    low=np.maximum(low,S)
    A=int(old.sum())//L
    need(S<=A<=2*S and V[0]>=0,"mean, first interval")
    coarse=low
    Vx=V[xx];low=low[xx]
    if (low>upper).any():return None

    # Only needed in the case H <= 1/1000. The integral over x<2^-20
    # may be dropped in D since V[0]>=0 and k>0.
    size,den=slabs
    prod=Vx*np.where(Vx>0,low,upper)
    need(int(np.max(np.abs(prod)))*size<2**63,"linear integral sum")
    linear=sum(Q(int(t),q*S*S) for t,q in zip(prod.reshape(-1,size).sum(axis=1),den))
    D=B-shift+linear-Q(1,1000)
    c,fit=select(lo,hi,A,cref)
    gain=max(0,int(D*S*S*c/(A*cref)))
    need(0<=gain<=5*S,"gain")
    off=(xx>=544)&fit
    coef=np.where(off,0,gain)
    extra=off*(old[xx]-A)*gain
    need(int(np.max(np.abs(extra)))*size<2**63,"tail compensation")
    adjust=sum(Q(int(t),q*S*S) for t,q in zip(extra.reshape(-1,size).sum(axis=1),den))
    V,add=refine.slack(V,coarse,hi[1],lofac,fit,D,cref,hi[2],w3,hi[3])
    Vx=V[xx]
    a0,fee=tangent.tail(amp)
    V=V+a0
    Vx=V[xx]
    adjust+=add-fee
    par=refine.coeff(lo[0],hi[1],amp,c,fit,int(coarse[0]),int(V[0]),gain,hi,w3,lofac)
    if par:
        tail=finer(par,Q(c,1000),Q(A,S),Q(hi[0],Z),Q(int(V[0]),S),Q(gain,S),lo,hi,fit,w3,lofac)
        if tail is None:par=None
    def cost(k):
        v=ceil(c*(k-A)**2,1000*A)-Vx*k//S-coef*(k-A)//S
        if par:v[refine.first]-=refine.reward(k[refine.first],par)
        return v
    m=np.maximum(cost(low),cost(upper))
    need(int(np.max(np.abs(m)))*size<2**63,"cost sum")
    # One switch suffices in the integral of the convex secant bound.
    def phi(z):
        return np.maximum(cost2(z*kl//Z),cost2(ceil(z*ku,Z)))
    def cost2(k):
        return ceil(c*(k-A)**2,1000*A)-Vx[sel]*k//S-gain*(k-A)//S
    lowcost=phi(lo[0])
    highcost=phi(hi[2])
    peak=max(int(np.max(np.abs(x))) for x in (lowcost,highcost,m[sel]))
    need(2*peak*int(xw.sum()) < 2**63, "weighted prefix")
    delta=(lowcost-highcost)*xw
    best=max(0,int(np.max(np.cumsum(delta))))
    savings=max(0,int((m[sel]-highcost)@xw)-best)
    band=m.reshape(-1,size).sum(axis=1)
    result=sum(Q(int(t),q*S) for t,q in zip(band,den))
    result-=Q(savings,S*2**31)
    if par:return B-result-shift+adjust-tail
    result+=Q(c,1000)*(Q(S,A)*Q(int(hi[0]),Z)**2*Tail+Q(A,S*2**20))
    last=Q(int(hi[0]),Z)
    cp=last/Q(CAP**2)
    result-=Q(c,1000)*Q(S,A)*last**2*(1-r)*refine.powdown(cp,r/s)/r
    need(2*c*S+1000*(int(V[0])+gain)>=0,"nonnegative linear cost")
    if Q(c,1000)*last*Q(root(Q(2**20),s,P),P) >= Q(A,S)*(Q(2*c,1000)+Q(int(V[0])+gain,S)):
        result-=(Q(2*c,1000)+Q(int(V[0])+gain,S))*last*(Q(root(Q(1,2**20),a,P),P)-s*refine.powup(cp,a/s))/a
    return B-result-shift+adjust-Q(gain*A,S*S*2**20)

def check(lo,hi,v=None,w3=None):
    global c
    lo,hi=list(map(int,lo)),list(map(int,hi))
    c=next(c for y,c in schedule if y>=hi[1])
    amp,upper,cf=data(lo,hi)
    cf=cutshift.improve(cf,amp,hi[1],coefs)
    if w3 is None:w3=default_pivot[hi[1]]
    cm=matrix(hi[1],w3,hi[3])
    amp,upper,cf,cm=inner.apply(amp,upper,cf,cm,kk,lo[2],hi[2],hi[1])
    cf=inner.more(cf,lo,hi,w3,lofac,amp)
    old=np.maximum(S,amp**2*(S*9999)//(10000*F**2))
    med=np.maximum.reduce([ampf(i,l)[1] for i,l in zip((1,544,256,w3*32),lo)])
    med=np.maximum(med,F)
    amp=np.maximum(amp,ampf(w3*32,lo[3])[0])
    upper=np.minimum(upper,ceil(np.maximum(kk,ceil(int(lofac[w3*32-1])+1,1000))*hi[3],Z))
    up=margin.upper(hi,w3,lofac)
    mean=int(old.sum())//L
    cb,fit=select(lo,hi,mean,c)
    if fit:
        penalty=extra.cap(hi,w3,old,lofac)
        if cb+penalty<c:c=cb+max(penalty,1)
    R,B=gains(amp,cf,med)
    B-=Q(c,1000)*Q(hi[0],Z)*Q(hi[1],Z)*(s*s/a+cutshift.EXTRA*r)/(a*(a+r))*Q(1,1-Q(1,L))*Q(root(Q(1,L),a+r,P)+1,P)
    mean=int(old.sum())//L
    cb,fit=select(lo,hi,mean,c)
    R,B=tangent.improve(R,B,amp,cb*1000-(91*(hi[1]-lo[0]) if fit else 0),up)
    if fit:R+=boost.flow(amp,up,lo,hi,cb,penalty,c)
    if min(R)<0:return Q(-1),None
    if (np.maximum(S,amp**2*(S*9999)//(10000*F**2))[xx]>upper).any():return None,None
    if v is None:v=propose(R,cm)
    V=dual(R,v,cm)
    return finish(amp,upper,V,B,hi,lo,c,old,w3),v

# Each file covers a whole interval of Z(Y). Empty interiors are skipped
# only when they violate the order of the true pivot values.
edges=[0,750,770,790,800,810,820,830,840,850,860,870,880,890,900,910,920,930,940,960,980,1000]
def prove(index,generate=False):
    import time,gzip
    start=time.monotonic()
    name=BASE/("weights/witness_%02d.csv.gz"%index)
    need(0<=index<len(edges)-1,"part")
    if generate:name.parent.mkdir(exist_ok=True)
    counter,empty,tried,floor=0,0,0,10**9
    with gzip.open(name,"wt" if generate else "rt",encoding="ascii",newline="") as fp:
        if generate:
            out=csv.writer(fp,lineterminator="\n")
        else:
            data=iter(csv.reader(fp))
            pending=next(data,None)
        def visit(lo,hi,w3=0,test=True):
            nonlocal counter,empty,tried,floor,pending
            lo[2]=max(lo[0],lo[2])
            lo[1]=max(lo[1],lo[2])
            hi[2]=min(hi[1],hi[2])
            hi[0]=min(hi[0],hi[2])
            if w3:
                lo[3]=max(lo[1],lo[3])
                hi[3]=min(hi[3],ceil(hi[1]*int(epochs[0][w3-17]),10**6))
                hi[1]=min(hi[1],hi[3])
                hi[2]=min(hi[1],hi[2])
                hi[0]=min(hi[0],hi[2])
            else:
                lo[3]=lo[1]
                hi[3]=hi[1]
            if any(x>y for x,y in zip(lo,hi)):return
            key=lo+hi+[w3]
            row=None if generate else pending
            if (generate and test) or (row and list(map(int,row[:9]))==key):
                v=None if generate or row[9]=="empty" else arr(list(map(int,row[10:])))
                score,v=check(lo,hi,v,w3 or 17)
                tried+=1
                if score is None or score>Q(1,1000):
                    value="empty" if score is None else str(int(score*10**8))
                    if generate:out.writerow(key+[value]+([] if score is None else list(v)))
                    else:
                        need(value==pending[9],"saved score")
                        pending=next(data,None)
                    counter+=1
                    if score is None:empty+=1
                    else:floor=min(floor,int(value))
                    if generate and counter%500==0:
                        print(index,counter,tried,key,floor,round(time.monotonic()-start,1),flush=True)
                    return
                need(generate,("failed",key,float(score)))
            # Keep the outer point fixed in both children once selected.
            wt=w3 or default_pivot[hi[1]]
            a3=max(lo[1],zmin[wt-17])
            b3=min(1000,ceil(hi[1]*int(epochs[0][wt-17]),10**6))
            sizes=[hi[t]-lo[t] for t in range(4)]
            if not w3:sizes[3]=b3-a3 if wt>17 else 0
            weights=[22,11,4,4]
            opt=[s*w if s>1 else -1 for s,w in zip(sizes,weights)]
            axis=max(range(4),key=opt.__getitem__)
            need(opt[axis]>0,("exhausted",key,float(score) if generate else "missing"))
            if axis==3 and not w3:
                w3=wt
                lo[3],hi[3]=a3,b3
            center=(lo[axis]+hi[axis])//2
            if axis==1 and sizes[axis]>=8:
                mid=((center+2)//5)*5
                if lo[axis]<mid<hi[axis]:center=mid
            ll,uu=lo.copy(),hi.copy()
            ll[axis]=uu[axis]=center
            visit(lo.copy(),uu,w3)
            visit(ll,hi.copy(),w3)
        visit([0,edges[index],0,0],[1000,edges[index+1],1000,1000])
        if not generate:need(pending is None,"trailing rows")
    print("PASS",index,edges[index:index+2],"boxes",counter,"empty",empty,"floor/1e8",floor,
          "tried",tried,"seconds",round(time.monotonic()-start,2),flush=True)
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate",action="store_true")
    parser.add_argument("parts",nargs="*",type=int)
    args=parser.parse_args()
    prepare()
    print('Continuum cap',CAP,'b',b,flush=True)
    for i in args.parts or range(len(edges)-1):prove(i,args.generate)
