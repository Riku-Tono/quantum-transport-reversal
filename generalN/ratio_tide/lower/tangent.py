"""Surplus on all rows after the first cell. All returned values are lower bounds."""
from fractions import Fraction as Q
import numpy as np
L=1024
S=10**5
T=10**6
F=1280
P=10**9
H=2**24

def need(value,msg):
    if not value: raise ArithmeticError(msg)

# Larger pairs use intervals of size 8/L, smaller pairs a graded mesh.
knots=np.r_[np.arange(0,16),np.arange(16,64,2),np.arange(64,128,4),np.arange(128,1025,8)]
left=knots[:-1]
right=knots[1:]
width=right-left
i,j=np.triu_indices(len(left),1)
i,j=i[i>0],j[i>0]
di=right[j]-left[i]
deficit=Q(0)
def weight(t):
    x=Q(int(t),L)-deficit
    return min(Q(24,25),x+x*(1-x)*(Q(31,100)+x/10))
ratio=np.array([max(0,int(T*weight(t))) for t in left],dtype="int64")
# G_d(p-1) >= ((p-1)h)(qh) a_p a_q
area=(left[i]*(H//L)-1)*left[j]*T//(L*H)
mult=width[i]*width[j]
slot=np.arange(1,L+1)
block=np.searchsorted(right,slot)
num=slot-left[block]
den=width[block]

dist=np.maximum(0,left[j]-right[i])
slot0=dist*L//np.maximum(1,L-right[i])
def improve(R,B,amp,cmin,up):
    need(500000<=cmin<=620000,"row comparison")
    # All F-scaled factors A are lower bounds after a uniform shift.
    f=(amp[right-1]*29999*T)//(30000*F)
    d=(amp[di-1]*29999*T)//(30000*F)
    k=f*f//T
    g=area*f[i]//T*f[j]//T*d//T
    so=np.r_[0,np.cumsum(amp)]
    st=np.r_[0,np.cumsum(amp*np.arange(1,2*L,2,dtype="int64"))]
    # G term, integrate only to the left edge of the earlier interval.
    g1=(st[left[i]]+dist*so[left[i]])*T//(L*L*F)
    g=np.maximum(g,g1*f[j]//T*d//T)
    # Correction for k(d)-k(d/(1-p)); use (1-p)^2 instead of (1-p)^(2-3b).
    km=np.maximum(0,d*d//T-10*up[slot0])
    km[slot0==0]=0
    g+=km*cmin//T*(L-right[i])**2//(L*L)
    p=ratio[i]*cmin//T
    need(p.min()>=0 and g.max()<130*T,"nonnegative pair")
    w=(g+(p*(d*d//T))//T)//10  # units S
    # Choice of tangent, units 1000. The proof works with any such slope.
    t=(7*(k[i]-k[j])//10 + (left[j]-left[i])*(T//4)//L)//1000
    need(w.min()>=0 and w.max()<=145*S and t.min()>=0 and t.max()<=20000,"pair bounds")
    flow=2*w*t*mult
    # Sum linear terms exactly, round the negative constant upward.
    need(int(flow.max())*len(flow)<2**63,"flow bound")
    step=np.zeros(len(left),dtype="int64")
    np.add.at(step,i,flow)
    np.add.at(step,j,-flow)
    cut=np.r_[0,np.cumsum(step)]
    need(cut.min()>=0 and cut[-1]==0,"prefix")
    need(int(cut.max())*10*8<2**63,"interpolation")
    value=(cut[block]*(den-num)+cut[block+1]*num)*10//(L*L*den)
    # Ceiling after division by 1000 prevents a large sum in int64.
    loss=((flow//2)*t+999)//1000
    need(int(loss.max())*len(loss)<2**63,"loss")
    return R+value,B-Q(int(loss.sum()),S*1000*L**2)

def tail(amp):
    # Both orders of the reflected B-product, keeping the leading-cell gain.
    a=amp[::-1]*40000//F
    a[:544]=0
    floor=(S*amp**2+F**2-1)//F**2
    need(amp[544:].max()*5<=6*F and a.max()<=2*S,"B product")
    return a,Q(int(a@floor),L*S*S)
