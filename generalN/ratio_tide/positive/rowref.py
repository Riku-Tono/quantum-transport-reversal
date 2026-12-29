"""Continuous weighted-square certificate at b=229/1000. See rows.md."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_threshold"/"finite"))
from row import D, root, require

EXPONENT=Q(229,1000)
K=8192
PIVOTS=(950,1000,1025)
Y=17*K//32
SD=10**6
CAPS=list(range(749,1001))
# Last upper pivot at which each coefficient 559..600 is certified.
SCHEDULE=list(zip([
    750, 753, 756, 759, 762, 765, 768, 771, 774, 778,
    781, 785, 788, 792, 796, 800, 804, 808, 813, 817,
    822, 827, 832, 837, 843, 849, 855, 861, 867, 874,
    882, 889, 897, 906, 915, 924, 934, 945, 957, 970,
    984, 1000,
],range(559,601)))


def up(a,b):
    return -((-a)//b)


def grid():
    """Power floors and outward bounds for two families of cell masses."""
    x=[root(Q(j,K),EXPONENT) for j in range(K+1)]
    require(0<x[1]<=x[-1]==D==10**9,"endpoint powers")
    def increments(r):
        # Primitive x**(1-r*b) = x / (x**b)**r
        lower=[0]+[j*D**(r+1)//(K*(x[j]+1)**r) for j in range(1,K+1)]
        upper=[0]+[up(j*D**(r+1),K*x[j]**r) for j in range(1,K+1)]
        lower[-1]=upper[-1]=D
        L=np.array(lower,dtype=np.int64)
        U=np.array(upper,dtype=np.int64)
        small=L[1:]-U[:-1]
        large=U[1:]-L[:-1]
        require(0<small.min() and int(large.sum())<1001*D//1000,"cell masses")
        return small,large,U
    _,dy,top=increments(1)
    left,right,_=increments(2)
    return np.array(x,dtype=np.int64),dy,top,left,right


def verify(grid_values,pivot):
    power,dy,G,dx,Dx=grid_values
    # Two majorants of B_u. Both are valid up to the common sqrt(u)
    # multiplier on the second one. Its linear branch starts at Y.
    H=G.copy()
    H[Y:]=up(up(np.arange(Y,K+1,dtype=np.int64)*D,K)*D,int(power[Y]))
    require(0<=G.min() and G.max()<=D and H.max()<=12*D//10,"distance cap")
    # The last diagonal has x+y<=1.
    H=np.r_[H,H[-1]]
    G=np.r_[G,G[-1]]
    qs=np.array([isqrt(u*10**9)+1 if u<1000 else SD for u in CAPS],dtype=np.int64)
    # Any split between H and G works. Locate the crossing by integer comparison.
    switches=np.array([Y+int(np.count_nonzero(v*H[Y:]<=SD*G[Y:]))-1 for v in qs],dtype=np.int64)
    j=np.arange(1,K+1,dtype=np.int64)
    V=power[j.clip(max=pivot)]+1
    table=np.empty((len(CAPS),K),dtype=np.int64)
    for i in range(1,K+1):
        x=i-1
        count=K-x
        y=j[:count]
        a=up(2*D*(x+2*y),3*(x+y))
        b=up(3*D*(x+y),2*(2*x+y))
        ratio=up(D*V[:count],max(1,int(power[min(x,pivot)])))
        r=np.where(y<x,np.maximum(a,ratio),np.minimum(b,ratio))
        require(r.min()>0 and r.max()<=3*D//2,"multiplier")
        if not x:
            require((r==3*D//2).all(),"first cell")
        mass=up(dy[:count]*r,D)
        require(mass.sum()<16*D//10,"weighted mass")
        # Prefix integrals in y give bounds for all 252 caps at once.
        lower=np.r_[0,np.cumsum(mass*H[i+1:])]
        upper=np.r_[0,np.cumsum(mass*G[i+1:])]
        idx=(switches-i).clip(0,count)
        val=up(qs*up(lower[idx],D),SD)+up(upper[-1]-upper[idx],D)
        require(val.min()>=0 and val.max()<=2*D,"sum")
        table[:,i-1]=up(3000*up(val*(power[i]+1),D),2*771)
    require(table.min()>=0 and table.max()<4*D,"T")
    sums=np.cumsum((table*Dx)[:,::-1],axis=1)
    units=np.cumsum(dx[::-1])
    maximum=(up(sums,units)).max(axis=1)
    return list(map(int,maximum))


def check():
    require(EXPONENT==Q(229,1000) and K==8192 and D==10**9 and SD==10**6,"parameters")
    values=grid()
    candidates=[verify(values,p) for p in PIVOTS]
    schedule=[]
    print("b K pivot 1000*u 1000*c ceil(1e9*bound)")
    for u,estimates in zip(CAPS,zip(*candidates)):
        val,p=min(zip(estimates,PIVOTS))
        c=up(val,10**6)
        if schedule and schedule[-1][1]>=c:
            require(schedule[-1][1]==c,"cap order")
            schedule.pop()
        schedule.append((u,c))
        if (u,c) in SCHEDULE:
            print(EXPONENT,K,p,u,c,val)
    require(schedule==SCHEDULE and schedule[-1][0]==1000,"stored schedule")
    print("PASS rows for all continuum suffixes with Y = 17/32")


if __name__=="__main__":
    check()
