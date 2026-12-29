"""Directed integer estimates of the three improvements in README.md."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
import numpy as np

CAP=180
T=10**6
R=10**8
L=1024
S=10**5
F=1280
Z=1000
Y=Q(17,32)
h=Q(1,2**24)

def need(cond,msg):
    if not cond: raise ArithmeticError(msg)
def up(a,d=1):
    return -((-a)//d)
def ivec(v):
    return np.array(v,dtype="int64")
def prepare(exp,root,xx,lofac):
    global b,s,a,powdown,powup,first,wei,dmin,dmax,dcap,dweight,band
    global credit_shape,endpoints,earlier,grid
    b=exp;s=2*b;a=1-s
    powdown=lambda x,e:Q(root(x,e,10**12),10**12)
    powup=lambda x,e:powdown(x,e)+Q(1,10**12)
    caps.cache_clear()
    need(1/a+Q(1,16)<2 and 2*powup(Q(1,2),a)/a<Q(64,25),"degree")
    x=Q(5,32)
    need(((powup(Y,1+a)-powdown(x,1+a))/(1+a)-x*(powdown(Y,a)-powup(x,a))/a)/2<Q(65,1000),"max credit")
    first=np.nonzero(xx==0)[0]
    wei=np.maximum(0,np.arange(L,dtype='int64')-2)
    wei[:L//16]=0
    # x in [i/L,(i+1)/L]. dyadic groups of distances 2^-16 to 2^-4.
    n=64
    distances=[(Q(i,n*2**k),Q(i+1,n*2**k)) for k in range(5,17) for i in range(n,2*n)]
    dmin=ivec([root(max(y,Q(1,L)),-s,T) for x,y in distances])
    dmax=ivec([root(x,-s,T)+1 for x,y in distances])
    dcap=ivec([up(T*powup(y,a)/a) for x,y in distances])
    dweight=ivec([int((y-x-h)*2**24) for x,y in distances])
    need(dweight.min()>=0 and dmin.max()<25*T and dmax.max()<165*T,"bands")
    # Denominator for matrix slack. Distances restricted to bands [j/32,(j+1)/32].
    band=np.arange(1,31,dtype="int64")[:,None]*(L//32)
    earlier=np.arange(L,dtype="int64")[None,:]
    endpoints=np.minimum(band+earlier,L-1)
    grid=np.r_[lofac[0],lofac[:-1]]
    i=np.arange(L,dtype="int64")
    credit_shape=np.where(i<544,np.maximum(0,i-160),0)
    need(16*h*2<1 and 32*h<1/Q(100000),"grid")
    need(max(lofac)<25*R,"profile")

@lru_cache(None)
def caps(hi):
    u=Q(hi,Z)
    # Upper envelope U equals u x^-s on [0,Y], u Y^-s to z, then x^-s.
    # For infeasible u below Y^s skip all new corrections.
    if u<powup(Y,s):return None
    z=min(Q(1),powdown(u,-1/s)*Y)
    zz=min(Q(1),powup(u,-1/s)*Y)
    c=u*powup(Y,-s)
    mass=u*powup(Y,a)/a+c*(zz-Y)+(1-powdown(z,a))/a
    mom=2*u*powup(Y,1+a)/(1+a)+c*(zz**2-Y**2)+2*(1-powdown(z,1+a))/(1+a)
    mass=Q(up(mass*T),T)
    mom=Q(up((mom+2*h*mass)*T),T)
    need(1<=mass<=2 and 1<=mom<=Q(3,2),"moments")
    den=[mass+u*powup(x,a)/a for x in (Q(1,L),Q(1,512),Q(1,128),Q(1,32),Q(1,16))]
    rates=[1/d for d in den]+[Q(0)]
    cap=sum((v-w)*u*powup(x,-s) for x,v,w in zip(
        (Q(1,L),Q(1,512),Q(1,128),Q(1,32),Q(1,16)),rates,rates[1:]))/rates[0]
    return mass,mom,den[0],cap

def sqroot(v):
    t=np.sqrt(v).astype("int64")
    need(t.min()>=0 and (t*t<=v).all() and ((t+1)*(t+1)>v).all(),"sqrt")
    return t

def quadratic(lo,hi,cb,fit,mass,mom):
    # Lower all active short-edge slacks by (clow*w - mom*sqrt(w))_+.
    clow=cb*1000-(91*(hi-lo) if fit else 0)
    need(500000<=clow<=620000,"row lower")
    w=dmin*lo//Z
    r=np.maximum(0,(clow*w-int(mom*T)*(sqroot(T*w)+1))//T)
    den=int(mass*T)+up(dcap*hi,Z)
    gs=(r*T//den)*T//den
    # Tangent to (1-X/k)_+^2 at 1/k=1/120.
    X=up(hi*dmax,Z)
    z=np.maximum(0,T-up(X,120))
    p=(2*T-z)*z//T
    # Exact upper linear coefficient 2 X max(0,1-X/120), scaled by T.
    q=up(2*X*np.maximum(0,120*T-X),120*T)
    need(gs.max()<14*T and q.max()<=61*T,"quadratic maxima")
    zeta=int(((gs*p//T)@dweight))//(2**24//1)
    eta=up(int(up(gs*q,T)@dweight),2**24)
    return zeta,eta

def coeff(lo,hi,amp,cb,fit,low0,v0,g):
    detail=caps(hi)
    if detail is None or lo<300:return None
    mass,mom,d0,K=detail
    # Positive incoming gain from p in first coarse cell, q>=1/16.
    B=Q(int(wei@(amp*amp)),L*L*F*F)
    kap=int(T*2*Q(9997,10000)*B/d0)
    # Also reserve 0.49 from the positive B term.
    cap=up(S*(K-Q(49,100)*T/kap))
    base=up(int(amp[0])*S,F)
    zeta,eta=quadratic(lo,hi,cb,fit,mass,mom)
    if not 0<=cap<=low0 or low0<4*S:return None
    need(0<kap<T and base<=5*S and 0<=zeta<=T//20 and 0<=eta<3*T,"bounds")
    return kap,cap,base,zeta,eta

def reward(w,params):
    kap,K,B,zeta,eta=params
    need(w.max()<600*S and w.min()>=K,"scalar")
    # Output at scale S, one downward rounding per multiplication.
    j=(kap*(sqroot(S*w)-B)//T)*(w-K)//S
    q=((zeta*w//T)-up(eta*S,T))*w//S
    return j+q

def tail_bound(params,c,A,top,v,g):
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
    if m<0 or e*top*powdown(h1,-s)<f*powup(top,Q(1,2))*powup(h1,-b)+m:
        return None
    cp=top/(CAP*CAP)
    saving=(e*top**2*2*s*powdown(cp,(1-2*s)/s)/(1-2*s)
            -f*powup(top,Q(3,2))*3*b*powup(cp,(1-3*b)/s)/(1-3*b)
            -m*top*s*powup(cp,a/s)/a)
    return (-saving+e*top**2*powup(h1,1-2*s)/(1-2*s)
           -f*powdown(top,Q(3,2))*powdown(h1,1-3*b)/(1-3*b)
           -m*top*powdown(h1,a)/a+f*y*powup(top,Q(1,2))*powup(h1,1-b)/(1-b)
           +const*h1)


def slack(V,w,hi,lofac,fit,D,cref):
    # Exact profile on the left gives an upper bound on k_q.
    upper=np.minimum(grid+1,up(np.maximum(grid+1,int(lofac[543])+1)*hi,Z))
    upper=up(upper,R//S)
    vgap=np.maximum(0,V[None,:]-V[endpoints]-1)
    kgap=np.maximum(0,w[None,:]-upper[endpoints])
    last=(earlier+band+32<L)
    vals=((vgap*kgap)*last).sum(axis=1)
    T0=np.repeat(np.r_[0,(vals//S)*25//(64*L),0],32)
    credit=np.zeros(L,dtype="int64")
    if fit:
        pay=max(0,int(D*S*1000/cref))
        need(pay<8*S,"credit")
        credit=pay*credit_shape*7//(10*L)
    cap=np.minimum(lofac,np.maximum(lofac,int(lofac[543]))*hi//Z)
    M=cap*(2**24-32)//(2**24*(R//S))
    need(T0.min()>=0 and T0.max()<100*S,"slack")
    adj=int((T0+credit)@M)
    return V-T0-credit,Q(adj,L*S*S)
