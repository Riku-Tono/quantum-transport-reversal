from fractions import Fraction as Q
import numpy as np
L=1024;F=1280;S=10**5;P=10**9;T=10**6
def ceil(x,d=1):return -((-x)//d)
def need(x,msg):
    if not x: raise ArithmeticError(msg)
def prepare(b,root):
    global prim,intpow,ramp
    a=1-2*b
    prim=np.array([ceil((root(Q(i,L),a,10**12)+1)/a) for i in range(L+1)],dtype=np.int64)
    intpow=np.diff(prim)+4
    need(intpow.min()>0 and intpow.sum()<2*10**12,"power mass")
    ramp=np.arange(1,L+1,dtype=np.int64)
def stronger(cf,amp,up,lo,hi):
    if lo[0]<300:return cf
    # Upper bound for mass.
    upper=up.copy()
    upper[0]=ceil(int(intpow[0])*L*int(hi[0]),10**10)
    vals=np.minimum(ceil(intpow[:544]*hi[1]*L,10**10),upper[:544])
    vals[:256]=np.minimum(vals[:256],ceil(intpow[:256]*hi[2]*L,10**10))
    mass=ceil(int(vals.sum()+upper[544:].sum())*10,L)
    if mass<T:return cf
    low=amp*amp*S//(F*F)
    if low[0]*10<mass:return cf
    # Signed upper bound for 1-k(d)/rho, integer T.
    w=T-(low*10*T)//mass
    w[0]=0
    need(max(int(low.sum()),int(upper.sum()))<=3*L*S and int(abs(w).sum())<=4*L*T,"sum limits")
    # Since L0 and k are decreasing, sum of w from any positive index is nonnegative.
    if w[1:].sum()<0:return cf
    # In the integral of cell 1, the coefficient of k(p) has nonnegative sign.
    low[0]=upper[0]
    def cross(w,f,g):
        # incoming sum at right endpoint is (w*f)_i - g_i*sum(w).
        pre=np.cumsum(w)
        return np.cumsum(f*pre[::-1]+g*pre-np.convolve(w,g[::-1])[:L][::-1]-np.convolve(w,f)[:L])
    pos=np.maximum(w,0);neg=np.minimum(w,0)
    acc=cross(pos,upper,low)+cross(neg,low,upper)
    need(acc[-1]==0 and upper.max()<50*S and low.max()<50*S and abs(w).max()<=25*T,"cut convolution")
    coef=ceil(acc,100*L*ramp)
    old=cf.copy();old[0]=old[1]
    # Preserve the old first-cell bound. On any other cell take one of the two upper chords.
    # adjacent cells may select old if both endpoints are close
    both=coef*ramp+np.roll(coef*ramp,-1)<old*ramp+np.roll(old*ramp,-1)
    both[:2]=False
    both[-1]=both[-2]
    right=np.where(both,coef,old)
    left=np.where(np.roll(both,1),coef,old);left[0]=old[0]
    out=np.maximum(right,left)
    if np.min(out)<0:out=np.maximum(out,0)
    out[:2]=old[:2]
    return out
