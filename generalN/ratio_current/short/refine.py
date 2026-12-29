"""Directed integer estimates of the three improvements in README.md."""
from fractions import Fraction as Q
from math import isqrt
import numpy as np
import margin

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
    global steps,prcaps,prvals,upper0,dmoment,dshift,outer_weight
    steps=ivec([2**i for i in range(7)])
    rr=[Q(int(i),L) for i in steps]
    prcaps=ivec([up(T*powup(x,a)/a) for x in rr])
    prvals=ivec([up(T*powup(x,-s)) for x in rr])
    outer_weight=2*np.arange(256,L,dtype='int64')+1
    upper0=(up(T*powup(Q(1,4),a)/a),up(T*2*powup(Q(1,4),1+a)/(1+a)))
    need(powup(Q(1,16),a)/(2*a)<Q(1,4) and powup(Q(1,16),s)<Q(1,2),"tail loss")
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
    dmoment=ivec([int(T*3*x/4) for x,y in distances])
    dshift=ivec([int(T*y) for x,y in distances])
    dweight=ivec([int((y-x-h)*2**24) for x,y in distances])
    need(dweight.min()>=0 and dmin.max()<25*T and dmax.max()<165*T,"bands")
    setup_tail(root)
    global point,segment,bandweight
    point=np.arange(1,513,dtype="int64")
    # Lower mass up to y-delta, using only Z(delta) and monotonicity.
    segment=ivec([max(0,int(T*(powdown(Q(k,L),a)-s*powup(Q(1,L),a))/a)) for k in range(512)])
    bandweight=ivec([int(T*powdown(Q(2*i+1,128*2**k),-s)) for k in range(5,21) for i in range(64,128)])
    # Denominator for matrix slack. Distances restricted to bands [j/32,(j+1)/32].
    band=np.arange(1,31,dtype="int64")[:,None]*(L//32)
    earlier=np.arange(L,dtype="int64")[None,:]
    endpoints=np.minimum(band+earlier,L-1)
    grid=np.r_[lofac[0],lofac[:-1]]
    i=np.arange(L,dtype="int64")
    credit_shape=np.where(i<544,np.maximum(0,i-160),0)
    need(16*h*2<1 and 32*h<1/Q(100000),"grid")
    need(max(lofac)<25*R,"profile")

def caps(hi,w3,lofac):
    m=max(500,int(hi[2]))
    upper=margin.upper(hi,w3,lofac)[256:]
    mass=up(upper0[0]*m,Z)+up(int(upper.sum())*10,L)
    mom=up(upper0[1]*m,Z)+up(int(outer_weight@upper)*10,L*L)
    # Invalid regions may have inconsistent lower and upper bounds.
    if mass<T or mom<T:return None
    need(mass<=2*T and mom<=3*T//2,'integrals')
    den=mass+up(prcaps*m,Z)-steps*T//L
    rate=T*T//den
    need((np.diff(rate)<=0).all() and rate[0]>400000,'rates')
    # telescope lower bounds on the cumulative decrease.
    charge=int((rate-np.r_[rate[1:],0])@up(prvals*m,Z))
    return Q(mass,T),Q(mom,T),Q(T,int(rate[0])),Q(charge,int(rate[0])*T)

def sqroot(v):
    t=np.sqrt(v).astype("int64")
    need(t.min()>=0 and (t*t<=v).all() and ((t+1)*(t+1)>v).all(),"sqrt")
    return t

def quadratic(lo,hi,cb,fit,mass,mom,m):
    # Lower all active short-edge slacks by (clow*w - mom*sqrt(w))_+.
    clow=cb*1000-(91*(hi-lo) if fit else 0)
    need(500000<=clow<=620000,"row lower")
    w=dmin*lo//Z
    r=np.maximum(0,(clow*w-(int(mom*T)-dmoment)*(sqroot(T*w)+1))//T)
    den=int(mass*T)+up(dcap*m,Z)-dshift
    gs=(r*T//den)*T//den
    # Tangent to (1-X/k)_+^2 at 1/k=1/120.
    X=up(m*dmax,Z)
    z=np.maximum(0,T-up(X,120))
    p=(2*T-z)*z//T
    # Exact upper linear coefficient 2 X max(0,1-X/120), scaled by T.
    q=up(2*X*np.maximum(0,120*T-X),120*T)
    need(gs.max()<14*T and q.max()<=61*T,"quadratic maxima")
    zeta=int(((gs*p//T)@dweight))//(2**24//1)
    eta=up(int(up(gs*q,T)@dweight),2**24)
    return zeta,eta

def coeff(lo,hi,amp,cb,fit,low0,v0,g,levels,w3,lofac):
    detail=caps(levels,w3,lofac)
    if detail is None or lo<300:return None
    mass,mom,d0,K=detail
    # Positive incoming gain from p in first coarse cell, q>=1/16.
    B=Q(int(wei@(amp*amp)),L*L*F*F)
    kap=int(T*2*Q(9997,10000)*B/mass)
    # Also reserve 0.49 from the positive B term.
    # Integrate the difference of the two cumulative distributions.
    left=np.maximum(T,lo*lofac[:512]//100000)
    right=up(levels[2]*(np.maximum(lofac[:512],lofac[255])+1),100000)
    extra=np.maximum(0,lo*segment//Z-up(int(T*mass)*np.maximum(0,point-64),960))
    cdrop=np.diff(np.r_[0,np.minimum(extra[1:],extra[:-1]),0])
    improvement=max(0,Q(25*int(cdrop@np.where(cdrop>0,left,right)),64*T*T))
    cap=up(S*(mass-improvement-Q(49,100)*T/kap))
    base=up(int(amp[0])*S,F)
    zeta,eta=quadratic(lo,hi,cb,fit,mass,mom,max(500,int(levels[2])))
    cap=max(0,cap)
    if not 0<=cap<=low0 or low0<4*S:return None
    if kap>=T or zeta>T//20 or eta>=3*T:return None
    need(0<kap and base<=5*S and 0<=zeta and 0<=eta,"bounds")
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
    return (e*top**2*powup(h1,1-2*s)/(1-2*s)
           -f*powdown(top,Q(3,2))*powdown(h1,1-3*b)/(1-3*b)
           -m*top*powdown(h1,a)/a+f*y*powup(top,Q(1,2))*powup(h1,1-b)/(1-b)
           +const*h1)


def slack(V,w,hi,lofac,fit,D,cref,m,w3,hi3):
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
    adj=int(credit@M)
    M=np.minimum(M,np.maximum(lofac,int(lofac[255]))*m//10**6)
    M=np.minimum(M,np.maximum(lofac,int(lofac[w3-1]))*hi3//10**6)
    adj+=int(T0@M)
    return V-T0-credit,Q(adj,L*S*S)

def setup_tail(root):
    global tdmin,tdmax,tdcap,tdmoment,tdshift,tdweight
    n=64
    distances=[(Q(i,n*2**k),Q(i+1,n*2**k)) for k in range(5,21) for i in range(n,2*n)]
    tdmin=ivec([root(y,-s,T) for x,y in distances])
    tdmax=ivec([root(x,-s,T)+1 for x,y in distances])
    tdcap=ivec([up(T*powup(y,a)/a) for x,y in distances])
    tdmoment=ivec([int(T*3*x/4) for x,y in distances])
    tdshift=ivec([int(T*y) for x,y in distances])
    tdweight=ivec([int((y-x)*2**26) for x,y in distances])
    need(tdweight.min()>=0 and tdmax.max()<600*T,"tail grid")
def finer(par,c,A,top,v,g,lo,hi,fit,w3,lofac):
    base=tail_bound(par,c,A,top,v,g)
    if base is None or lo[0]<500:return base
    bound=tail_bound(par,c,A,Q(97,100)*top,v,g)
    if bound is None:return base
    mass,mom,d0,K=caps(hi,w3,lofac)
    m=max(500,int(hi[2]))
    clow=int(c*T)-(91*(hi[1]-lo[0]) if fit else 0)
    w=tdmin*int(97*top*10000)//T
    w[tdmin<=prvals[0]]=np.maximum(w[tdmin<=prvals[0]],tdmin[tdmin<=prvals[0]]*lo[0]//Z)
    r=np.maximum(0,(clow*w-(int(mom*T)-tdmoment)*(sqroot(T*w)+1))//T)
    den=int(mass*T)+up(tdcap*m,Z)-tdshift
    gs=(r*T//den)*T//den
    X=up(m*tdmax,Z)
    z=np.maximum(0,T-up(X,2000))
    p=(2*T-z)*z//T
    q=up(2*X*(2000*T-X),2000*T)
    need(gs.max()<400*T and q.min()>=0 and q.max()<=1000*T,"quadratic maxima")
    zeta=int(((gs*p//T)@tdweight))//(2**26)
    eta=up(sum(int(u)*int(vv) for u,vv in zip(up(gs*q,T).reshape(16,64).sum(axis=1),tdweight[::64])),2**26)
    alt=tail_bound((*par[:3],zeta,eta),c,A,top,v,g)
    if alt is None:return base
    # Split once according to Z(2^-20) for the entire tail.
    return min(base,max(alt,bound))


def credit(lo,hi,w3,lofac,cb,penalty,cref,d0,K):
    # Transfer the suffix slack to increments beyond d=1/16, for p<=delta.
    import triangle
    margin_table=triangle.at_grid(lo[0],hi[1],hi[2],cb)
    # q in [j/128,(j+1)/128], (q-p)/(1-p) in [q-delta,q].
    e=np.minimum.reduce([margin_table[32*9+i:32*128+i:32] for i in range(-4,32)])
    e=np.maximum(0,e-2000*max(0,cb+penalty-cref))
    x=np.arange(9,129,dtype="int64")*8
    lb=np.full_like(x,T)
    ub=up(lofac[x-1]+1,100)
    for j,p in enumerate((1,544,256,w3)):
        lb=np.maximum(lb,lo[j]*lofac[np.maximum(x,p)-1]//100000)
        ub=np.minimum(ub,up(hi[j]*(lofac[np.minimum(x,p)-1]+1),100000))
    # Telescoping the weighted drop of k.
    co=np.diff(np.r_[0,e,0])
    mass=int(co@np.where(co>=0,lb,ub))
    floor=Q(lo[0]*int(lofac[0]),Z*R)
    if floor<=K or mass<=0:return 0
    return max(0,int(Q(2*mass,T)*Q(25,64)*Q(L-1,L)**3*(1-K/floor)/d0))

def alternative(par,c,A,top,v,g,lo,hi,fit,w3,lofac,penalty=0,cref=600):
    if lo[0]<500:return []
    rate=Q(991,1000)
    red=tail_bound(par,c,A,rate*top,v,g)
    if red is None:return []
    mass,mom,d0,K=caps(hi,w3,lofac)
    m=max(500,int(hi[2]))
    clow=int(c*T)-(91*(hi[1]-lo[0]) if fit else 0)
    ec=credit(lo,hi,w3,lofac,int(c*1000),penalty,cref,d0,K) if fit else 0
    need(ec<T,"E credit")
    # In the second case, Z(x) is large from xi onward. Use the whole interval.
    w=bandweight*int(rate*top*T)//T
    above=tdmin<prvals[0]-1
    w[above]=np.maximum(w[above],bandweight[above]*lo[0]//Z)
    r=np.maximum(0,(clow*w-(int(mom*T)-tdmoment)*(sqroot(T*w)+1))//T)
    den=int(mass*T)+up(tdcap*m,Z)-tdshift
    # Also require the pointwise sign on every retained interval.
    end=tdmin*max(int(rate*top*T),lo[0]*1000)//T
    r[above & (clow*end < (int(mom*T)-tdmoment)*(sqroot(T*end)+1))]=0
    # Accumulate normalized k losses in order of increasing distance.
    idx=np.arange(len(tdmin)).reshape(-1,64)[::-1].ravel()
    D=np.maximum.accumulate(den[idx])
    X=up(tdmax[idx]*m,Z)
    inverse=T*T//D
    need(0<inverse.min() and X.max()<=600*T and r.max()<380*T,"rate")
    def at(i,contact):
        inv=int(inverse[i])
        rates=inverse.clip(max=inv)
        charge=np.cumsum((np.r_[inv,rates[:-1]]-rates)*X)+rates*X
        Y=up(charge,inv)
        # Convex tangent in 1/k to (1-Y/k)_+^2.
        h=np.maximum(0,T-up(Y,contact))
        p=(2*T-h)*h//T
        q=up(2*Y*np.maximum(0,contact*T-Y),contact*T)
        need(Y.max()<=600*T and q.max()<=1000*T,"contact")
        rr=(r[idx]*inv//T)*inv//T
        zeta=int((rr*p//T)@tdweight[idx])//(2**26)
        # Scale back before integrating to keep dot products in int64.
        eta=up(int(up(rr*q,T*100)@tdweight[idx])*100,2**26)-ec
        return (*par[:3],zeta,eta)
    small=at(0,3400)
    regular=at(64*10-1,95)
    if max(small[3],regular[3])>T//20:return []
    high=tail_bound(small,c,A,top,v,g)
    if high is None:return []
    return [(red,par),(high,regular)]
