"""Upper bound on the extra row coefficient used with the cut loss."""
import numpy as np

def cap(hi,w3,old,lofac):
    # Upper bound on 320 times the integral of (U-w) on [17/32,1].
    # Integer units: lofac 10^8, old 10^5, pivot amplitudes squared 10^3.
    if not (17<=w3<=32 and 0<=hi[1]<=hi[3]<=1000 and len(old)==len(lofac)==1024):
        raise ArithmeticError("cap pivots")
    v=lofac[543:1023]+1
    top=np.minimum(1000*v, np.minimum(int(hi[1])*np.maximum(v,v[0]),
                                      int(hi[3])*np.maximum(v,int(lofac[w3*32-1])+1)))
    diff=np.maximum(0,top-old[544:]*10**6)
    if top.max()>2*10**11 or old.max()>25*10**5:
        raise ArithmeticError("cap units")
    return -((-320*int(diff.sum()))//(1024*10**11))
