"""Triangle estimate with a slope-dependent tail. See triangle.md."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
import numpy as np
import csv
from pathlib import Path
import argparse
BASE=Path(__file__).resolve().parent
b=Q(113,500)
s=2*b
t=1-b
def configure(exponent):
    global b,s,t
    if exponent not in (Q(113,500),Q(31,137)):
        raise ValueError(exponent)
    b,s,t=exponent,2*exponent,1-exponent

def table_name():
    return "coefficients_plus.csv" if b==Q(31,137) else "coefficients.csv"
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
        yield max(last,N//1024),stop,grad,I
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
    for l in levels:
        ll=np.maximum(S,l*pow_k[1:]//Z)
        sl=Q(isqrt(l*10**9),10**6)
        # a_d^2 / Kupper >= l
        co=int(S*(sl+1/(1+sl))/3)
        ret[l]=[0,0,co,np.maximum(0,upU-ll),np.maximum(0,lowU-highL),np.r_[np.cumsum(ll[::-1])[::-1],0]]
    # Reserve a discount on [5/32,Y]. Upper bound for int_z^1 U on each bin.
    phi=np.where(tail,0,np.maximum(0,(i+1-5*N//32)))*(S//2)
    phi=up(phi,N)
    for lo,hi,grad,I in rows(k):
        mass=up(int(sum(upU[lo:])),N)
        charge=up(mass*phi,S)

        for l in levels:
            best,place,co,big,small,lsum=ret[l]
            # Include i<z separately. The error for the first partial
            # interval is controlled by interpolation of the two endpoints.
            g=grad*co//S-charge
            below=np.r_[0,np.cumsum((charge*big)[:hi])][lo:]
            need(mass<2*S and g.min()>=-S and charge.max()<=S,"mass")
            gm=gamma*int(lsum[hi])//(S*N)
            # evaluate suffix integral
            def excess(c):
                z=c-g
                term=I-c*lowU+np.where(z>=0,z*big,np.maximum(z,-gm)*small*tail)
                return int((np.cumsum(term[lo:][::-1])[::-1][:hi-lo+1]+below).max())+4*S*N
            if known is not None:
                c=known[l]
                need(500000<=c<=760000 and excess(c)<0,("integral",k,l,c,lo,hi))
                continue
            if best and excess(best)<0:continue
            left=max(best,500000)
            right=760000
            need(excess(right)<0,('failed',k,l,hi))
            while right-left>50:
                mid=(left+right)//2
                if excess(mid)<0:right=mid
                else:left=mid
            ret[l][0]=right
            ret[l][1]=hi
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
    parser.add_argument("--plus",action="store_true")
    args=parser.parse_args()
    if args.plus:configure(Q(31,137))
    setup()
    need(3/(t*(1-s))<8 and root(Q(1024),s,S)+1<24*S and Q(32,2**23)<Q(4,S),"grid")
    need(Q(3,5)*root(1/(Q(1,1024)+Q(1,2**23)),s,S)>4*S/t**2,"short")
    need(2*(root(Q(1,4),t,S)+1)<t*S and 2*(root(Q(1,2),2*t,S)+1)<t*S,"ends")
    need(Q(76,100)+Q(gamma,S)*(1-Q(Y,N))*(Q(root(Q(N,Y),s,S)+1,S)-1)<1,"coefficient")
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
        need(c>=540000 and (Q(u-l,Z)*Q(3,8)**2/4*Q(root(Q(32,5),s,S)+1,S)<Q(4,100)), "base coefficient")
    print("b",b,"grid",N,"gamma",Q(gamma,S),"entries",len(entries))
    print("range / 1e6",min(row[2] for row in entries),max(row[2] for row in entries))
    print("Generated; run again without --generate." if args.generate else "PASS all suffix bounds")
