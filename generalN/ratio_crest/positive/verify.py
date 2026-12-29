"""Positive dual certificates for all n >= n0. See README.md.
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
import refine
import tangent
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'row'))
import triangle
import rowref
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_wave"/"positive"))
import shift as cutshift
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

def prepare(exponent=Q(227,1000)):
    global xw,sel,kl,ku,table
    global schedule
    triangle.configure(exponent)
    schedule=rowref.SCHEDULE
    need(exponent==triangle.b and triangle.gamma==320000,"triangle constants")
    table=triangle.load()
    global red,units,b,s,a,r,c,n0,kk,cm0,xx,lofac,hfac,slabs,Tail,coefs,shift
    matrix.cache_clear()
    b=exponent;s=2*b;a=1-s;r=1-2*s;n0=2**24
    # Error reserved for lambda, Q(F,Dv) and the linear term through Dv.
    hh=Q(1,n0)
    mu=Q(root(hh,a,P)+1,P)
    need(mu<Q(1,8300),"lambda")
    need((Q(root(Q(2),b,P)+1,P)/(1-b)**2)**2 * s**2 < 36*a*a*r,"row norm")
    shift=Q(1,900)
    need(6*mu+(2*mu+2*hh)/(1-b)**2<shift,"shift")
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
    need(b in (Q(227,1000),Q(47,207)) and n0>=65536 and pivots==[delta,Q(17,32)],"row parameters")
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
    need(kk.max()<550*S,"endpoint bound")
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

    refine.prepare(b,root,xx,lofac)
    cutshift.prepare(b,L,F,P,Z,n0,pivots[1])

@lru_cache(maxsize=12)
def matrix(hi2):
    cm=cm0.copy()
    for red0,unit in zip(red,units):
        w=Z*10**6-hi2*unit
        if w<=0:break
        cm-=red0*w//(Z*10**6)
    need(cm.min()>0,"corrected kernel")
    return cm

def data(lo,hi):
    # F_j is the lower bound at the right endpoint of cell j.
    amp=np.full(L,F,dtype=np.int64)
    upper=kk.copy()
    bound,points,pad=coefs
    cf=bound.copy()
    for j,(l,u) in enumerate(zip(lo,hi)):
        m=int(pivots[j]*L)
        zz=np.minimum(lofac,lofac[m-1])
        aq=arr([isqrt(int(v)*int(l)*F**2//(Z*10**8)) for v in zz])
        amp=np.maximum(amp,aq)
        upper=np.minimum(upper,ceil(np.maximum(kk,ceil(int(hfac[j])*S,10**8))*int(u),Z))
        tail,m,minus=points[j]
        cf[:m]=np.minimum(cf[:m],ceil(bound[:m]*int(u)+tail*(Z-int(u)),Z))
        cf[m:]=np.minimum(cf[m:],bound[m:]-minus[m-1:]*(Z-int(u))//Z)
    return amp,upper,np.minimum.accumulate(cf)+pad

def gains(amp,cf):
    # Positive block sums; the last cell is omitted from T.
    i=np.arange(1,L+1,dtype=np.int64)
    f=amp
    need(amp.min()>=F and amp.max()<=5*F and (amp*i).max()<=L*F,"amplitude")
    need(int(amp.sum())*10<=13*L*F, "mass")
    # sum_{q>p} d a_d a_p a_q, omit the reverse half of each cut
    df=np.r_[0,(i[:-1]-1)*f[:-1]]
    def e(q):
        out=q*np.convolve(df,q[::-1])[:L][::-1]
        inc=q*np.convolve(df,q)[:L]
        return out-inc
    # Compute J and J_ref as cumulative sums. Positive part is used twice.
    j=np.cumsum(e(f))
    jr=np.cumsum(e(f[::-1]))
    need(min(j)>=0 and min(jr)>=0 and j[-1]==jr[-1]==0,"linear sums")
    # r=L-i+1.  j=1..L-r-1, coefficient 2j+r-4
    val=np.correlate(i*f,f,"full")[L-1:]+np.correlate(f,i*f,"full")[L-1:]-4*np.correlate(f,f,"full")[L-1:]
    val-=(2*L-(i-1)-4)*f[-1]*f[::-1]
    row=np.r_[0,(f[:-1]*val[1:])[::-1]]
    row[-1]=0
    tt=np.cumsum(np.maximum(row,0))
    N=F**3*L**3
    # Each amplitude loses at most 1/30000 in relative terms, and lambda
    # at most 1/8300. The distance factor may lose at most L*h0.
    fac=Q(1)-Q(2,10000)-Q(L,n0)
    g=arr([(2*int(j1)+int(j2)+int(q))*fac.numerator*P//(fac.denominator*N)
           for j1,j2,q in zip(j,jr,tt)])
    cf=cf.copy()
    # The integrated compensation is charged to B in check().
    cf[0]=cf[1]
    R=g-ceil(c*cf*i,1000*L)
    # B = (h/2) sum_{p<n} a_p a_{n-p}. Discard the last partial cell.
    B=Q(9998,10000)*Q(int(f@f[::-1]),2*L*F**2)-Q(int(f[0])**2,2*n0*F**2)
    return R,B

def propose(R,cm):
    """Compute a candidate by collocation. No accuracy assumption is used."""
    v=np.linalg.solve(cm[cuts-1,:].astype(float)/P,R[cuts-1]/P).clip(min=0)
    for j in range(35):
        upto=cuts[j]
        x=cm[:upto,:]@v-R[:upto]
        if x.max()>0:
            v[j]=max(0.,v[j]-np.max(x/cm[:upto,j]))
    v*=max(0,min(1,np.min(R[:-1]/(cm@v))))*.999999
    return np.floor(v*U).astype('int64')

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
    # Round upward by at least 10^-6 to pay for Delta-Delta_h.
    ci=min((v for u,l,v in table if u>=hi[1] and l<=lo[0]),default=10**6)
    cb=(ci+1000)//1000
    return (cb,True) if cb<cref and 320*A<=cb*S else (cref,False)

def finish(amp,upper,V,B,hi,lo,cref):
    # lower and upper envelopes for the piecewise constant k, scale S
    low=amp**2*(S*9999)//(10000*F**2)
    low=np.maximum(low,S)
    A=int(low.sum())//L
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
    extra=off*(low-A)*gain
    need(int(np.max(np.abs(extra)))*size<2**63,"tail compensation")
    adjust=sum(Q(int(t),q*S*S) for t,q in zip(extra.reshape(-1,size).sum(axis=1),den))
    V,add=refine.slack(V,coarse,hi[1],lofac,fit,D,cref)
    Vx=V[xx]
    a0,fee=tangent.tail(amp)
    V=V+a0
    Vx=V[xx]
    adjust+=add-fee
    par=refine.coeff(lo[0],hi[1],amp,c,fit,int(coarse[0]),int(V[0]),gain)
    if par:
        tail=refine.tail_bound(par,Q(c,1000),Q(A,S),Q(hi[0],Z),Q(int(V[0]),S),Q(gain,S))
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
    highcost=phi(hi[1])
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
    if Q(c,1000)*last*Q(root(Q(2**20),s,P),P) >= Q(A,S)*(Q(2*c,1000)+Q(int(V[0])+gain,S)):
        result-=(Q(2*c,1000)+Q(int(V[0])+gain,S))*last*Q(root(Q(1,2**20),a,P),P)/a
    return B-result-shift+adjust-Q(gain*A,S*S*2**20)

def check(lo,hi,v=None):
    global c
    c=next(c for y,c in schedule if y>=hi[1])
    amp,upper,cf=data(lo,hi)
    cf=cutshift.improve(cf,amp,hi[1],coefs)
    R,B=gains(amp,cf)
    B-=Q(c,1000)*Q(hi[0],Z)*Q(hi[1],Z)*(s*s/a+cutshift.EXTRA*r)/(a*(a+r))*Q(1,1-Q(1,L))*Q(root(Q(1,L),a+r,P)+1,P)
    mean=int(np.maximum(S,amp**2*(S*9999)//(10000*F**2)).sum())//L
    cb,fit=select(lo,hi,mean,c)
    R,B=tangent.improve(R,B,amp,cb*1000-(91*(hi[1]-lo[0]) if fit else 0))
    if min(R)<0:return Q(-1),None
    cm=matrix(hi[1])
    if v is None:v=propose(R,cm)
    V=dual(R,v,cm)
    return finish(amp,upper,V,B,hi,lo,c),v

def prove(filename, generate=False):
    directory=BASE/filename
    out=[]
    if not generate:
        with directory.open("r", encoding="ascii") as fp:
            data=list(csv.reader(fp))
            need(data[0]==["lo1","hi1","lo2","hi2","lower_1e6"]+["v"+str(i) for i in cuts],"header")
            rows={tuple(map(int,line[:4])):line[4:] for line in data[1:]}
            need(len(rows)==len(data)-1,"duplicate boxes")
    def visit(l,m,p,q):
        m=min(m,q)
        p=max(l,p)
        if l>m or p>q:return
        key=(l,m,p,q)
        if generate or key in rows:
            row=None if generate else rows.pop(key)
            v=None if generate else arr([int(t) for t in row[1:]])
            score,v=check([l,p],[m,q],v)
            if score is None or score>Q(1,1000):
                value="empty" if score is None else int(score*10**6)
                need(generate or str(value)==row[0],("reported floor",key,value))
                out.append([*key,value,*v])
                return
            need(generate,("certificate failed",key,score))
        need(max(m-l,q-p)>1,("uncovered",key,float(score) if generate else "missing row"))
        if 2*(m-l)>=q-p and m-l>1 or q-p<=1:
            s1=(l+m)//2
            visit(l,s1,p,q)
            visit(s1,m,p,q)
        else:
            s2=(p+q)//2
            visit(l,m,p,s2)
            visit(l,m,s2,q)
    visit(0,Z,0,Z)
    if generate:
        with directory.open("w", encoding="ascii", newline="") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(["lo1","hi1","lo2","hi2","lower_1e6"]+["v"+str(i) for i in cuts])
            writer.writerows(out)
    else:need(not rows,"unexpected boxes")
    vals=[row[4] for row in out if row[4]!="empty"]
    print("b",b,"n >=",n0,"boxes",len(out),"empty",len(out)-len(vals),"smallest conditional floor/1e6",min(vals))
    print("PASS H > 1/1000")

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    parser.add_argument("--plus",action="store_true")
    args=parser.parse_args()
    prepare(Q(47,207) if args.plus else Q(227,1000))
    prove("witness_plus.csv" if args.plus else "witness227.csv",args.generate)
