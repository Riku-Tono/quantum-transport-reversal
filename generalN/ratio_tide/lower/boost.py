"""Integrate a certified row slack using a bound on the degree near p."""
import numpy as np
import triangle
from fractions import Fraction as Q
L=1024; F=1280; S=100000; T=10**6
def need(ok,msg):
    if not ok:raise ArithmeticError(msg)
def ceil(x,y):return -((-x)//y)
def vec(x):return np.array(x,dtype=np.int64)
p_grid=np.r_[np.arange(1,16),np.arange(16,48,2),np.arange(48,96,4),np.arange(96,256,8),np.arange(256,512,16),np.arange(512,896,32),896]
q_grid=np.r_[np.arange(1,16),np.arange(16,96,2),np.arange(96,256,4),np.arange(256,512,8),np.arange(512,1024,8),1025]
qind=np.searchsorted(q_grid[1:],np.arange(1,1025),side='right')
p0=p_grid[:-1][None,:];p=p_grid[1:][None,:]
w=np.diff(p_grid)
q0=(q_grid[:-1]-1)[:,None];q=np.minimum(q_grid[1:],L)[:,None]
left=np.clip(4096*(q0-p)//(L-p),0,4095)
right=np.clip(4096*(q-p0)//(L-p0),left,4095)
n=right-left+1
levels=np.array([k.bit_length()-1 for k in range(1,4097)])[n-1]
aind=4096*levels+left;bind=4096*levels+right+1-(1<<levels)
def prepare(b,root):
    global hpower,sing,short
    hpower=vec([root(1-Q(int(j),L),3-3*b,T) for j in p_grid[1:]])
    sing=ceil(root(Q(1,L),1-2*b,T)+1,1-2*b)
    short=vec([root(Q(i,L),1-2*b,T)//(1-2*b) for i in range(1,L+1)])
    need(int(hpower.max())<=T and short.max()<2*T,"constants")
def flow(amp,up,lo,hi,cb,penalty,c):
    sl=triangle.at_grid(lo[0],hi[1],hi[2],cb)
    lev=[sl]
    for i in range(int(levels.max())):
        z=lev[-1].copy()
        z[:-(1<<i)]=np.minimum(z[:-(1<<i)],z[1<<i:])
        lev.append(z)
    tab=np.concatenate(lev)
    e=np.minimum(tab[aind],tab[bind])
    # A possible truncation of c_triangle at c costs at most (cb+penalty-c)*int_z^1 k.
    loss=max(0,cb+penalty-c)
    if loss:e=np.maximum(0,e-2000*loss)
    need(e.max()<=300000 and e.min()>=0,"E")
    weights=(e*hpower)//T
    # D(x) <= integral up to min(q,1/2) + rho - min(q,1/2).
    A=ceil(sing*hi[2],1000)
    prim=A+np.r_[0,ceil(np.cumsum(up[1:])*10,L)]
    denom=np.minimum(2560000,prim[-1]+prim[:512]-np.arange(1,513)*T//L)
    denom=np.maximum.accumulate(denom)
    rates=T*T//np.maximum(T,denom[np.minimum(q,512)-1])
    k=amp[p-1]**2*S//F**2
    diff=np.maximum(0,k-up[q0])
    need(diff.max()<=25*S and rates.max()<=T,"flow")
    vals=(diff*rates//T)*weights
    return (vals@w//(50*L))[qind]
