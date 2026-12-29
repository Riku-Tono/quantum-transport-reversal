import numpy as np
from fractions import Fraction as Q
L=1024
F=1280
T=10**6
S=10**5
def ceil(x,d):return -((-x)//d)
def gain(amp,hi,lo,w3,lofac):
    i=np.arange(1,L+1,dtype=np.int64)
    top=ceil(int(hi[1])*(int(lofac[543])+1),10**5)
    inc=(np.maximum(0,amp*amp*T//(F*F)-top)*amp//F)
    p=np.r_[0,np.cumsum(inc)]
    s=np.r_[0,np.cumsum(inc*i)]
    pre=i-1
    # positions q in cell i, distances d in cell i
    k=(pre*p[pre]-s[pre]+pre*p[L-i])
    # 2 / 2.56 * 1/(2*1.2)
    a=k*125//(384*10*L*L)
    a[:544]=0
    upper=amp*0+S
    for pos,h in zip((1,544,256,w3),lo):
        f=np.minimum(lofac[pos-1]+1,np.r_[lofac[0],lofac[:-1]]+1)
        upper=np.maximum(upper,ceil(h*f,10**6))
    return a,Q(int(a@upper),L*S*S)
