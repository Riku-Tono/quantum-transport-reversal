"""Extra pivot and upper bound for the continuous cut loss. See README.md."""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from math import isqrt

L,F,Z,P,D = 1024,1280,1000,10**9,10**6
T,Y,d = Q(1,4), Q(17,32), Q(1,2)
def require(ok,why):
    if not ok: raise ArithmeticError(why)
def ceil(x,y=1):return -((-x)//y)
def arr(data):return np.array(data,dtype=np.int64)

def prepare(b,root,lofac,cuts):
    global s,a,r,down,up,red,fac,hfac,disc,old,tail0,early,earlyz,late,smear
    s=2*b; a=1-s;r=1-2*s
    require(Q(227,1000)<=b<=Q(23,100),"exponent")
    down=lambda x,e:Q(root(x,e,10**14),10**14)
    up=lambda x,e:down(x,e)+Q(1,10**14)
    _cached.cache_clear()
    _amp.cache_clear()
    fac=np.minimum(lofac,lofac[255])
    hfac=int(lofac[255])+1
    # Double primitive of x^-s restricted to (0,T).
    def prim(x):
        z=min(x,T)
        return int(P*down(z,a)*(x/a-z/(a+1)))
    tab=arr([prim(Q(i,L)) for i in range(L+1)])
    i=np.arange(1,L,dtype=np.int64)[:,None]
    red=np.maximum(0,tab[-1]-tab[L-np.minimum(i,cuts)]-tab[np.maximum(i,cuts)]+tab[abs(i-cuts)]-4)
    require(red.max()<P,"inner band")
    # Same shift as in the previous chapter, without interpolation losses.
    c0=a/2*(s/(2-s)+Q(1,2))+a*s*s/6*(1/(3-s)+1/(1+2*s))
    require(c0<=Q(6,25) and up(T,s)*(1-Q(65,200))<Q(4,5)/(1+a),"nonnegative")
    require(Q(95,100)/(1+a)>(1-Q(65,200))*up(d,s),"nonnegative 2")
    require(up(a,1/s)<Y,"tail derivative")
    def X(H,x):return s*(down(H,r)/r-up(x,r)*(1/r-1/a))
    def W(H,x):return c0*down(x,r)-a*up(H,-2*s)*x/4-a*s*s*up(H,-1-2*s)*x*x/(6*(1+2*s))
    def Zeta(H,x):return up(x,a)/(2-s)-down(H,-s)*x/2
    grid=[Q(i,L) for i in range(L//2)]
    disc=tuple(arr([(P*z)//1 for z in row]) for row in
        ([X(d,x) for x in grid],[W(d,x) for x in grid],[-Zeta(d,x) for x in grid]))
    old=arr([ceil(P*s*s/(a*r)*(1-down(x,r))) for x in grid])
    tail0=int(P*s*((1-up(Y,r))/r-(1-down(Y,a))/a))
    early=[];earlyz=[];late=[]
    for x in grid:
        low=x if x>Q(1,L) else Q(0); high=x+Q(2,L)
        if high<=T:
            # Lower bounds over an entire two-cell neighborhood.
            early.append(int(P*max(0,X(T,high)-c0*up(high,r)+a*down(T,-2*s)*low/4+
                         a*s*s*down(T,-1-2*s)*low*low/(6*(1+2*s)))))
            earlyz.append(int(P*max(0,down(low,a)/(2-s)-up(T,-s)*high/2)))
        else: early.append(0);earlyz.append(0)
        # t up to min(x,T) only, kernel from the shifted expression.
        m=min(low,T)
        if m:
            v=s*down(m,a)/a*(Q(95,100)*down(high,-s)-1)
            v-=a*s*up(m,2-s)*(up(low,a)/low**2)/(2*(2-s))
            v+=Q(65,100)*s*down(m,2-s)/(2*(2-s)*high)
            v-=a*s*s*up(m,3-s)*(up(low,a)/low**3)/(6*(3-s))
            late.append(int(P*max(0,v)))
        else:late.append(0)
    early,earlyz,late=map(arr,(early,earlyz,late))
    smear=arr([int(D*(1-((x+Q(1,L))/d)**3)) for x in grid])
    require(max(int(np.abs(v).max()) for v in (*disc,old,early,earlyz,late))<7*P,"scales")
    global wrange,order
    # On 1/4 <= t <= 1/2 use the two endpoints of the concave formula in w.
    # On 1/2 <= t <= Y use t^a-t.
    kmin=min([min(Q(95,100)*down(v,a)-v,Q(95,100)*down(v,a)/(1+a)-Q(27,40)*v)
        for v in (T,d)]+[down(Y,a)-Y])
    require(kmin>0,"K min")
    order=arr([int(P*max(0,kmin)*down(Y,-s)*min(1,T/(x+Q(2,L)))) for x in grid])
    wrange=arr([max(0,2*i+1-L) for i in range(L)])
    require(smear[-1]==0 and smear.min()>=0,"taper")

@lru_cache(None)
def _amp(l):
    return arr([isqrt(int(k)*l*F*F//(10**8*Z)) for k in fac])

@lru_cache(None)
def _cached(hi2):
    u=Q(hi2,Z)
    lam=ceil(D*max(Q(95,100),u/(a+s*down(u,1/s)))) if u>=up(Y,s) else D
    t=max(Y,min(1,up(u,1/s)))
    tail=ceil(P*u*s*((up(t,r)-down(Y,r))/r-(down(t,a)-up(Y,a))/a))
    return lam,tail,ceil(P*s*up(T,a)/a)

def apply(amp,upper,cf,cm,kk,lo_inner,hi_inner,hi2):
    l,m,u=map(int,(lo_inner,hi_inner,hi2))
    require(0<=l<=m<=u<=Z,"ordered inner endpoint")
    amp=np.maximum(amp,_amp(l))
    upper=np.minimum(upper,ceil(np.maximum(kk,ceil(hfac,1000))*m,Z))
    if m<u:
        cm=cm-red*(u-m)//Z
        require(cm.min()>0,"inner corrected kernel")
    # Invalid Y upper bound means the region is empty; leave the old loss untouched.
    if u<740 or Q(u,Z)<up(Y,s):return amp,upper,cf,cm
    A=Q(int(amp@amp),L*F*F)
    lam,tail,cost=_cached(u)
    beta=min(D,ceil(D*max(Q(65,100),Q(10,9)/A)))
    mu=min(lam,ceil(D*max(Q(4,5),Q(m,Z)/(a*A))))
    X,W,nZ=disc
    require(800000<=mu<=lam<=D and 650000<=beta<=D,"shift range")
    bonus=((D-lam)*X+lam*W+beta*nZ)//D
    baseline=ceil(u*(old-tail0-bonus),Z)+tail
    loss=np.maximum(late,(lam*early+beta*earlyz)//D-cost)
    ramp=np.maximum(0,256-np.arange(1,513,dtype=np.int64))
    bonus2=((u-m)*loss + m*((lam-mu)*early//D*ramp**2//65536))//Z
    z=baseline-bonus2
    out=cf.copy()
    out[:512]-=np.maximum(0,out[:512]-z)*smear//D
    require(out.min()>=0 and (out<=cf).all(),"cut bound")
    return amp,upper,out,cm


def more(cf,lo,hi,w3,lofac,amp):
    # Repeat apply's loss with sharper bounds on C(q) and D(p).
    from margin import upper
    m,u=int(hi[2]),int(hi[1])
    if u<740 or Q(u,Z)<up(Y,s) or m<500:return cf
    lam,tail,cost=_cached(u)
    lower=lofac*0+10**11
    for j,loc in ((0,1),(2,256),(1,544),(3,32*w3)):
        lower=np.maximum(lower,lo[j]*np.minimum(lofac,int(lofac[loc-1])))
    def coeff(h,small):
        # a * mass of max(h*x^-s,L), first cell exact h*x^-s if above L.
        v=np.maximum(lower,h*lofac)
        mass=Q(int(v[1:].sum()),10**11*L)+Q(h,Z)*down(Q(1,L),a)/a
        return ceil(D*max(small,Q(h,Z)/(a*mass)))
    lam=min(lam,coeff(u,Q(95,100)))
    mu=min(lam,coeff(m,Q(4,5)))
    # D(p) integrated to w. Its ratio to w^2 is largest at 1/2.
    low=Q(int(lower.sum()),L*10**11)
    beta=min(D,ceil(D*max(Q(65,100),min(Q(10,9),Q(int(wrange@upper(hi,w3,lofac))*4,10**5*L*L))/low)))
    require(800000<=mu<=lam<=D and 650000<=beta<=D,"new shift")
    X,W,nZ=disc
    bonus=((D-lam)*X+lam*W+beta*nZ)//D
    baseline=ceil(u*(old-tail0-bonus),Z)+tail
    loss=np.maximum(late,(lam*early+beta*earlyz)//D-cost)
    ramp=np.maximum(0,256-np.arange(1,513,dtype=np.int64))
    bonus2=((u-m)*loss+m*((lam-mu)*early//D*ramp//256)+max(0,lo[1]-m)*order)//Z
    z=baseline-bonus2
    out=cf.copy()
    out[:512]-=np.maximum(0,out[:512]-z)*smear//D
    require(out.min()>=0,"extra loss")
    return out
