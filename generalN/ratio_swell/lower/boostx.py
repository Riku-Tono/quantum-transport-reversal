from fractions import Fraction as Q
import numpy as np
import triangle
L=1024;F=1280;S=10**5;T=10**6
def ceil(x,d):return -((-x)//d)
def need(x,m):
    if not x:raise ArithmeticError(m)
def arr(x):return np.array(x,dtype=np.int64)
# x knots from delta to 1
kn=np.r_[np.arange(1,32),np.arange(32,128,2),np.arange(128,512,4),np.arange(512,1024,8),1024]
K=len(kn)
aa=kn[:-1];bb=kn[1:];ww=bb-aa
a=aa[:,None];b=bb[:,None]
# Contribution of derivative at y in i-th interval to slope in j-th interval.
dx=np.maximum(b-aa,bb-a)
onleft=(bb<=a);onright=(aa>=b)
p0=aa[None,:];p=bb[None,:]
q0=kn[:,None]
q=np.r_[kn[1:],1024][:,None]

valid=p<q0
left=np.clip(4096*(q0-p)//np.maximum(1,L-p),0,4095)
right=np.clip(4096*(q-p0)//(L-p0),left,4095)
levels=np.array([j.bit_length()-1 for j in range(1,4097)])[right-left]
aidx=4096*levels+left;bidx=4096*levels+right+1-(1<<levels)
idx0=np.searchsorted(kn,np.arange(1,L+1)-1,side='right')-1
idx0=np.maximum(idx0,0)
def prepare(b0,root):
    global hpow,sing
    hpow=arr([root(1-Q(int(t),L),3-3*b0,T) for t in bb])
    sing=ceil(root(Q(1,L),1-2*b0,T)+1,1-2*b0)
    need(hpow.max()<=T and sing<=T,'h')
def records(amp,up,hi):
    A=ceil(sing*hi[2],1000)
    prim=A+np.r_[0,ceil(np.cumsum(up[1:])*10,L)]
    denom=np.minimum(2560000,prim[-1]+prim[:512]-np.arange(1,513)*T//L)
    denom=np.maximum.accumulate(denom)
    inv=T*T//np.maximum(T,denom[np.minimum(bb,512)-1])
    low=amp*amp*T//(F*F)
    # up[j] upper at j/L, j>=1, and value at 1 exactly 1
    top=np.r_[up*10,T]
    prior=np.maximum(0,low[aa-1]-top[bb])*inv//T
    # kernel from y entirely to one side of derivative location
    W=np.maximum(0,np.where(onleft,low[dx-1]-top[a],np.where(onright,low[dx-1]-top[L-b],0)))
    W=(W*inv[:,None]//T)*ww[:,None]//L
    need((W>=0).all() and W.max()<25*T and np.max(prior)<25*T,"derivative")
    J=W*inv[None,:]//T
    dif=np.diff(J,axis=1,prepend=0,append=0)
    initial=np.maximum(W@prior//T,(np.maximum(dif,0)@low[kn-1]+np.minimum(dif,0)@top[kn])//T)
    # A second application after the first cellwise lower bound.
    need(int(initial.sum())<100*T,'mass')
    mass=initial+W@initial//T
    curv=np.r_[0,np.cumsum(mass)]
    # inv is nonincreasing. Telescoping weighted drops of k using right endpoint upper bounds.
    loss=np.r_[0,(inv[:-1]-inv[1:])*top[bb[:-1]],0]
    cum=np.cumsum(loss)
    src=np.r_[inv,inv[-1]]
    fin=np.r_[inv[0],inv]
    leftv=(src*low[kn-1]+cum)
    rightv=(fin*top[kn]+np.r_[0,cum[:-1]])
    # z(p)-z(q) >= sum_{i=p}^{q-1} inv[i](k_i-k_{i+1})+ curv[q]-curv[p]
    # = inv[p]k_p-inv[q-1]k_q - sum_{i=p+1}^{q-1}(inv[i-1]-inv[i])k_i + ...
    return curv,leftv,rightv,low,top
def flow(amp,up,lo,hi,cb,penalty,c):
    sl=triangle.at_grid(lo[0],hi[1],hi[2],cb)
    lev=[sl]
    for i in range(int(levels.max())):
        z=lev[-1].copy()
        z[:-(1<<i)]=np.minimum(z[:-(1<<i)],z[1<<i:])
        lev.append(z)
    tab=np.concatenate(lev)
    e=np.minimum(tab[aidx],tab[bidx])
    loss=max(0,cb+penalty-c)
    if loss:e=np.maximum(0,e-2000*loss)
    need(e.max()<=300000 and e.min()>=0,"E")
    weights=(e*hpow)//T
    curv,l,r,low,top=records(amp,up,hi)
    diff=np.maximum(0,(l[None,1:]-r[:,None])//T+curv[:,None]-curv[1:])*valid
    need(diff.max()<=50*T,"difference")
    vals=((diff*weights)@ww)//(500*L)
    # nodal minimum across neighboring cells
    val=np.minimum(vals[idx0],vals[np.maximum(0,np.searchsorted(kn,np.arange(1,L+1),side='right')-1)])
    return val
