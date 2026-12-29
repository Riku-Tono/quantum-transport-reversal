"""Triangle estimate with a slope-dependent tail. See README.md."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
import numpy as np
import csv
from pathlib import Path
import argparse
BASE=Path(__file__).resolve().parent
b=Q(57,250)
s=2*b
t=1-b
def configure(exponent):
    global b,s,t
    if exponent != Q(57,250):
        raise ValueError(exponent)
    b,s,t=exponent,2*exponent,1-exponent

def table_name():
    return "coefficients.csv"
N=4096
D=50000
S=10**6
Y=17*N//32
Z=1000
gamma=320000

def need(v,msg):
    if not v:raise ArithmeticError(msg)
def up(a,b):
    return -((-a)//b)
def arr(v):
    return np.array(v,dtype="int64")
@lru_cache(None)
def root(x,ex,scale):
    n,r=ex.numerator,ex.denominator
    a=x.numerator**n*scale**r
    b=x.denominator**n
    y=int(scale*(float(x)**float(ex)))
    while y**r*b>a:y-=1
    while (y+1)**r*b<=a:y+=1
    return y
def setup():
    global i,pow_a,pow_k,unit,rat
    i=arr(range(N))
    sc=10**12
    p=arr([root(Q(j,N),t,sc) for j in range(N+1)])
    pow_a=arr([0]+[root(Q(N,j),b,10**8) for j in range(1,N+1)])
    pow_k=arr([0]+[root(Q(N,j),s,S) for j in range(1,N+1)])
    r=arr([root(Q(max(j,Y),Y),b,10**8) for j in range(N+1)])
    rat=r
    unit=[(np.diff(p)-1)*N*t.denominator//(sc//10**8*t.numerator),up((np.diff(p)+1)*N*t.denominator,sc//10**8*t.numerator)]
def arrays(k):
    h=isqrt(k*10**13)
    zlo=np.minimum(10**8,rat*h//10**8)
    zhi=np.minimum(10**8,up((rat+1)*(h+1),10**8))
    a=unit[0]*zlo[:-1]//(10**16//D)
    A=up(unit[1]*zhi[1:],10**16//D)
    f=pow_a*zlo//(10**16//D)
    F=up((pow_a+1)*zhi,10**16//D)
    need(np.all(A>=a) and a.min()>0 and A.max()<10*D and F.max()<10*D and np.all(f<=F),"profile")
    need(sum(int(x)**2 for x in A)<2*N*D**2 and sum(int(x)**2 for x in F)<2*N*D**2, "Cauchy")
    return a,A,f,F

def corr(dist,q):
    return np.correlate(dist,q,"full")[len(q)-1:len(q)-1+N]
def pick(q,t):
    return np.convolve(q,t)[:N]
def rows(k):
    a,A,f,F=arrays(k)
    dst=np.r_[F[2:],D]
    # Upper bound on the cell mean, valid on every right subinterval as well.
    g=(i+3)*corr(dst,A)+2*corr(dst,i*A)
    I=arr([up(int(v)*int(q)*S*S,N*N*D**3) for v,q in zip(g,A)])
    dl=np.r_[f[2:],0]
    h=corr(dl,a);j=corr(dl,i*a)
    g1=i*h+2*j
    g2=2*i*h+j
    w=np.r_[0,f[2:]]
    g3=(2*i-1)*pick(w,a)-pick(w,i*a)
    FF=F[:-1].copy()
    FF[0]=10*D
    last=0
    for stop in [8,16,24,32,40,48,56,64,80,96,112,128,144,160,176,192,208,224,240,256,288,320,352,384,448,512,640,768,1024,1280,1536,2048,2560,3072]:
        stop=stop*N//4096
        if stop<=last:continue
        q=a[last:stop]
        ia=i[last:stop]*q
        r=np.r_[dl[last:],np.zeros(last,dtype=np.int64)]
        g2-=2*i*corr(r,q)+corr(r,ia)
        g3[last:]-=((2*i[last:]-1)*pick(w,q)[:N-last]-pick(w,ia)[:N-last])
        need(g2.min()>=0 and g3.min()>=0,"negative correction")
        g0=(g1+g2+g3)//(N*N)
        need(g0.min()>=0 and g0.max()<=16*D*D, "gradient numerator")
        grad=g0*S//(D*FF)
        need(grad.max()<20*S and I.max()<200*S*S,"profile maxima")
        yield max(last,N//1024),stop,grad,(g2//(N*N))*S//(D*FF),I
        last=stop


def test(k,levels,known=None):
    need(760<=k<=1000 and root(Q(Y,N),s,S)+1<=k*1000,"pivot")
    need(all(600<=l<k for l in levels),"levels")
    ret={}
    idx=i.clip(min=1)
    lowU=np.minimum(pow_k[1:],k*pow_k[1:].clip(min=pow_k[Y])//Z)
    upU=np.minimum(pow_k[idx]+1,up(k*(pow_k[idx].clip(min=pow_k[Y])+1),Z))
    highL=np.maximum(S,up(k*(pow_k[idx]+1),Z))
    tail=i>=Y
    # Base mass for z <= Y. The actual denominator can fall short by
    # deficits from U on [z,Y] and from L+ on the long interval only.
    baseL=np.where(tail,np.maximum(S,k*pow_k[1:]//Z),lowU)
    eps=up(gamma*int(np.maximum(0,upU-baseL)[Y:].sum()),S*N)
    need(0<=eps<S//10 and upU.max()<46*S,"mass range")
    for l in levels:
        ll=np.maximum(S,l*pow_k[1:]//Z)
        # Lower bound on k/U, then a cell-dependent secant of q^(3/2).
        base=np.where(i<Y,l*S//k,np.maximum(S*S//upU,l*S//Z))
        sq=np.sqrt(base*S).astype(np.int64)
        need(((sq*sq<=base*S)&(sq>=0)&(sq<=S)).all(),"sqrt")
        co=(sq+S*S//(S+sq))//3
        big2=np.maximum(0,lowU-np.maximum(S,up(l*(pow_k[idx]+1),Z)))
        positive=np.maximum(0,highL-ll)
        ret[l]=[0,co,np.maximum(0,upU-ll),np.maximum(0,lowU-highL),
                np.r_[np.cumsum(ll[::-1])[::-1],0],big2,positive]
    phi=up(np.where(tail,0,np.maximum(0,i+1-5*N//32))*(7*S//10),N)
    first=N//1024
    def prefix(v):
        # S^2-scaled upper bound for the signed coefficient times x^(-s).
        need(v.min()>=-20*S and v.max()<=2*S,"signed bound")
        a=np.where(v>=0,v*(pow_k[idx]+1),v*pow_k[1:])
        return np.r_[0,np.cumsum(a[first:Y])]
    for lo,hi,grad,grad0,I in rows(k):
        mass=up(int(upU[lo:].sum()),N)
        charge=up(mass*phi,S)
        j=np.minimum(np.arange(lo,hi+1),Y)-first
        need(0<=grad0.min() and grad0.max()<=20*S and mass<2*S and charge.max()<=S,"gradient")
        for l in levels:
            best,co,big,small,lsum,big2,positive=ret[l]
            g=grad*co//S-charge
            below=prefix(charge-grad0*co//S)
            left=below[j]
            bestleft=np.maximum.accumulate(below)[j]
            gm=gamma*int(baseL[hi:].sum() if hi<=Y else lsum[hi])//(S*N)
            def excess(c):
                z=c-g
                pen=np.maximum(z,-gm)*np.where(z>=0,big,small)
                if hi<=Y:
                    pen=np.maximum(pen,z*np.where(z>=0,big,big2)+eps*positive)
                term=I-c*lowU+pen*tail
                t=prefix(z+eps if hi<=Y else z)
                # Maximum prefix over the junction of two lists.
                am=np.maximum(bestleft,left+np.maximum.accumulate(t[::-1])[::-1][j]-t[j])
                need(am.max()<=4*N*S*S and am.min()>=0,"prefix")
                combined=np.cumsum(term[lo:][::-1])[::-1][:hi-lo+1]+up(am*(k-l),Z)
                h1=Y//17*8-first
                right=left+np.maximum.accumulate(t[::-1])[::-1][np.maximum(j,h1)]-t[j]
                right=np.where(j>=h1,np.maximum(right,np.maximum.accumulate(below[h1:])[np.maximum(0,j-h1)]),right)
                tau=max(0,21000-105*(k-l))
                req=np.maximum(0,right-am+tau*mass*N)
                # One-cell upper bound on the margin. Handles non-grid kinks.
                q0=np.arange(lo,hi+1,dtype=np.int64)
                ez=np.minimum(np.minimum(65000*N,np.maximum(0,190000*(q0+1)-12350*N)),240000*(N-q0+1))
                value=combined+up(req*(k-l),Z)+S*ez
                return int(value.max())+1
            if known is not None:
                c=known[l]
                need(540000<=c<=760000 and excess(c)<0,("integral",k,l,c,lo,hi))
                continue
            if best and excess(best)<0:continue
            lower=max(best,540000)
            upper=760000
            need(excess(upper)<0,('failed',k,l,hi))
            while upper-lower>5:
                mid=(lower+upper)//2
                if excess(mid)<0:upper=mid
                else:lower=mid
            ret[l][0]=upper
    return [(k,l,v[0]) for l,v in ret.items()]

def load():
    with (BASE/table_name()).open(encoding="ascii") as fp:
        data=list(csv.reader(fp))
    need(data[0]==["u_1000","l_1000","C_1e6"],"columns")
    entries=[tuple(map(int,row)) for row in data[1:]]
    need([(k,l) for k,l,c in entries]==[(k,l) for k in range(760,1001,5)
        for l in range(600,min(k,901),50)],"table")
    need(all(500000<=c<=760000 for k,l,c in entries),"range")
    return entries

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate",action="store_true")

    args=parser.parse_args()

    setup()
    need(3/(t*(1-s))<8 and root(Q(1024),s,S)+1<25*S and Q(33,2**23)<Q(4,S),"grid")
    need(Q(3,5)*root(1/(Q(1,1024)+Q(1,2**23)),s,S)>4*S/t**2,"short")
    need(2*(root(Q(1,4),t,S)+1)<t*S and 2*(root(Q(1,2),2*t,S)+1)<t*S,"ends")
    need(Q(76,100)+Q(gamma,S)*(1-Q(Y,N))*(Q(root(Q(N,Y),s,S)+1,S)-1)<1,"coefficient")
    x=Q(5,32)
    y=Q(17,32)
    a=1-s
    pay=Q(7,10)*((root(y,1+a,S)+1-root(x,1+a,S))/(1+a)-x*(root(y,a,S)-root(x,a,S)-1)/a)/S
    need(pay<Q(91,1000),"maximum credit")
    out=[]
    if not args.generate: entries=load()
    for k in range(760,1001,5):
        levels=list(range(600,min(k,901),50))
        given=None if args.generate else {l:c for u,l,c in entries if u==k}
        out.extend(test(k,levels,given))
    if args.generate:
        with (BASE/table_name()).open("w",encoding="ascii",newline="") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(["u_1000","l_1000","C_1e6"])
            writer.writerows(out)
        entries=load()
    for u,l,c in entries:
        need(c>=540000 and (Q(u-l,Z)*Q(91,1000)<Q(4,100)), "base coefficient")
    print("b",b,"grid",N,"gamma",Q(gamma,S),"entries",len(entries))
    print("range / 1e6",min(row[2] for row in entries),max(row[2] for row in entries))
    print("Generated; run again without --generate." if args.generate else "PASS all suffix bounds")
