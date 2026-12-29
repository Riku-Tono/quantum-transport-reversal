"""Recovery of the suffix margin along the first positive term of W."""
import numpy as np
L=1024
F=1280
S=10**5
P=10**9
def need(ok,msg):
    if not ok:raise ArithmeticError(msg)
# p in cells ending at x, y cut around q with cell radius 1.
ends=np.r_[np.arange(1,16),np.arange(16,64,2),np.arange(64,128,4),np.arange(128,512,8),np.arange(512,1024,16)]
p=ends[1:][None,:]
w=np.diff(ends)[None,:]
q=np.arange(1,L+1,dtype='int64')[:,None]
# (1-p)^3 min{.19 (z-.065)+, .065, .24(1-z)}, z=(q-p)/(1-p).
# The final factor (1-p)^2 times the minimum of three affine functions.
rem=np.minimum.reduce([np.maximum(0,190000*(q-1-p)-12350*(L-p)),
                       np.broadcast_to(65000*(L-p),(L,len(ends)-1)),
                       np.broadcast_to(np.maximum(0,240000*(L-q-1)),(L,len(ends)-1))])
weights=((rem*(L-p)**2)//(L**3))*w
def upper(hi,w3,lofac):
    # Bounds at the left edge of each coarse cell, except the first.
    f=np.r_[lofac[0],lofac[:-1]]+1
    M=f*1000
    for u,t in zip(hi[1:],(544,256,32*w3)):
        M=np.minimum(M,u*np.maximum(f,lofac[t-1]+1))
    return (M+10**6-1)//10**6
def flow(amp,up):
    # q=1 is unused because rem vanishes near zero.
    k=amp[ends[1:]-1]**2*S//F**2
    a=np.maximum(0,k[None,:]-up[:,None])
    need(a.max()<=25*S and a.min()>=0,'gap')
    # factor 2 / 2.56, 10**6 and S to P, p integral in units 1/L
    return np.sum(weights*a,axis=1)//(128*L)
