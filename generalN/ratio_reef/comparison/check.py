
"""Exact dual estimates for the two probability measures of a layer interval."""
from pathlib import Path

import csv, sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'.codex_math_dependencies'))
from flint import arb as R,ctx
ctx.prec=140
N=2048
K=8
S=10**6
M=10**9
def need(test,*args):
    if not test:raise ArithmeticError(*args)
def floor(x):
    return int(x.lower().floor().unique_fmpz())
def ceil(x):
    return int(x.upper().ceil().unique_fmpz())
def up(a,b):
    return (a+b-1)//b
u=R("0.6661972917565505",R("1e-15"))
beta=R("0.229634852894990735",R("6e-18"))
b=R(".229")
t=R(1)/1024
def load():
    bands=[]; j=1
    while j<N:
        k=min(N,2*j if j<K else j+K)
        bands.append((j,k));j=k
    i=1364
    need(i<u*N<i+1,"break")
    left=[(0,0)]+[(a,d) for a,d in bands if a<=i]
    right=[(a,d) for a,d in bands if d>i]+[(N,N)]
    file=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"pairs.txt"
    table=np.loadtxt(file,dtype=np.int64)
    need(table[:,:4].tolist()==[list(a+d) for a in left for d in right],"coverage")
    rows=table[:,4:].reshape(len(left),len(right),5)
    x,c,d,e,f=np.moveaxis(rows,-1,0)
    need((0<x.min() and x.max()<20*S) and abs(rows[:,:,1:3]).max()<S and
         abs(rows[:,:,3:]).max()<3*S and np.all(c<=d) and np.all(e<=f),"magnitudes")
    # Cover all trial and exponent errors.
    x=x+10;c=c-1;d=d+1;e=e-1;f=f+1
    a=np.maximum(abs(c),abs(d));p=np.maximum(abs(e),abs(f))
    # Young with q=1/10.
    y=up(np.maximum(abs(10*c-f),abs(10*d-e))**2,40*S)
    w=up(346*p,1000)+up(p*p+100*a*a,20*S)
    # Norm of nonlinear part of R, in units 1e-6.
    h=5120000+up(292*(318600+2*a),90)
    # Max of second order penalty over all amplitudes m<=.1.
    def cost(k):
        return (2800000+y+up(k*w,10000-k)
                +up((x+up(k*h,10000))**2*10000,(10000-k)*4*S))
    return left,right,cost

def side_weights(bands,left):
    with (HERE.parents[1]/'ratio_crest'/'sensitivity'/'density.csv').open(encoding='ascii') as inp:
        rows=list(csv.DictReader(inp))
    need([int(r['cell']) for r in rows]==list(range(2,8192-3)),"mesh")
    a=[0]*8192
    for r in rows:
        a[int(r['cell'])]=int(r['lower'])
    c=5457
    need(c<u*8192<c+1 and a[c]>0,"central cell")
    acc=[0]*8193
    for j in range(c-1,1,-1):acc[j]=acc[j+1]+a[j]
    for j in range(c+1,8192-3):acc[j+1]=acc[j]+a[j]
    s=[]; w=[]; W=[]
    for i,j in bands:
        x,y=R(i)/N,R(j)/N
        if left:x=x.max(t);y=y.min(u)
        else:x=x.max(u);y=y.min(R(".998"))
        if y<=x:s.append(0);w.append(0);W.append(0);continue
        need(x<y,"positive length")
        v=min(acc[floor(x*8192):ceil(y*8192)+1])
        s.append(max(0,floor((R(v)/2**31-R(".00003"))*S/R("1.324"))))
        l=(y/x).log()
        w.append(floor((beta-b)*l*10**12))
        W.append(ceil(beta*l*10**12))
    return tuple(np.array(x,dtype=np.int64) for x in (s,w,W))

def greedy(price,lower,upper,cumul=None):
    order=np.argsort(price); cap=(upper-lower)[order]
    room=M-int(lower.sum())
    need(room>=0 and room<=int(cap.sum()),'probability range')
    take=np.minimum(cap,np.maximum(0,room-np.cumsum(cap)+cap))
    if cumul is not None:
        active=np.zeros((len(cap),len(cap)),dtype=np.int64)
        active[np.arange(len(cap)),order]=cap
        active=np.cumsum(active,axis=0)
        rem=active.sum(axis=1)[:,None]-np.cumsum(active,axis=1)
        x=(rem+cumul[None,:]-np.cumsum(lower)[None,:]).min(axis=1)
        if x[-1]<room or min(x)<0:return 10**19, None
        take=np.diff(np.r_[0,np.minimum(np.cumsum(take),x)])
    result=lower.copy()
    result[order]+=take
    need(result.sum()==M and np.all(result>=lower) and np.all(result<=upper),"greedy")
    return int(price@result),result

def dual(T,l,L,Rmax,a):
    # T measured in units 1e-14. Reduce to units 1e-9 before multiplying.
    T=T//100000
    idx=np.where(L>0)[0];idy=np.where(Rmax>0)[0]
    T=T[idx,:][:,idy];l=l[idx];L=L[idx];Rmax=Rmax[idy]
    need(np.max(abs(T))<900000000,"payoff")
    zero=Rmax*0
    best=-10**18
    bestp=bestq=None
    for start in (T[:,0],T[:,-1],T.min(axis=1)):
        p=start
        for _ in range(3):
            q=(T-p[:,None]).min(axis=0)
            p=(T-q[None,:]).min(axis=1)
            need(np.all(p[:,None]+q[None,:]<=T) and max(abs(q).max(),abs(p).max())<4*M,"dual")
            z,xx=greedy(p,l,L);y,yy=greedy(q,zero,Rmax)
            if z+y>best:best,bestp,bestq=z+y,p,q
            p=(p*3+(T@yy)//M)//4
    u1=np.minimum(M,(lcap[idx]*(10000+a)+2000*a-1)//(2000*a))
    u2=np.minimum(M,(rcap[idy]*(10000+a)+2000*a-1)//(2000*a))
    z,_=greedy(bestp[::-1],l[::-1],L[::-1],u1[::-1])
    y,_=greedy(bestq,zero,Rmax,u2)
    return (z+y)//M

def prefix(k):
    # m<=k/10000, d=atanh m
    m=R(k)/10000; d=((1+m)/(1-m)).log()/2
    v=(u/t)**beta*(-d).exp()
    c1=-R("3.4")/R(".77")
    c3=-R("3.9")/R(".31")
    A=R(".852");D=1+A+R(".052");I=R(".5")+R(".525")*A
    c2=-(4*I+R("4.72")*(R(".052")+A*(1-1/D)))/R(".54")
    c2-=R("12.2")
    c4=4*I/(1+A)**2*(1/R(".0816")-1/R(".54"))+R("1.27")
    coeff=[0,c1,c2,c3,c4]
    need(v>4 and sum(coeff[j]*v**(j-4) for j in range(1,5))-170*t.sqrt()>2,"prefix sign")
    value=t*(beta-b)*(sum(coeff[j]*v**j/(1-j*b) for j in range(1,5))-170*t.sqrt()*v**4/(R("1.5")-4*b))
    return floor(M*value*(1+m-R(".0001"))**R("1.5"))

def run():
    left,right,cost=load()
    global lcap,rcap
    lcap=np.array([ceil((1-((R(i)/N)/u)**(2*beta))*10**12) for i,j in left],dtype=np.int64)
    rcap=np.array([ceil((1-(u/(R(j)/N))**(2*beta))*10**12) if i<N else 10**12 for i,j in right],dtype=np.int64)
    sl,w,W=side_weights(left,True)
    sr,_,Y=side_weights(right,False)
    need(int(cost(1000).max())<28*S,'penalty')
    print('pairs',len(left)*len(right),'max penalty at m=.1',int(cost(1000).max())/S)
    # Tranches of m and limits on the absolute difference of the log ratios.
    table=[[(800,101),(850,50),(900,35),(930,25),(940,20),(950,15),(960,11),(970,7),(973,5)],
           [(850,101),(880,35),(900,25),(923,18)]]
    def limits():
        tmax=-b*R(".998").log()
        pmax=b*(R(".998")/u).log()
        def tanh(v):
            e=(2*v).exp()
            return (e-1)/(e+1)
        q=u**(2*beta)*t**(-2*(beta-b))
        need(tanh((beta-b)*(u/t).log())>R(".004"),"minimal oscillation")
        need(tanh(pmax)<R(".0923") and tanh(pmax+R(".005"))<R(".0973"),"right angle")
        need(q*(-R(".010")+2*tmax).exp()<R(".830") and q*R(".036").exp()>R(".867"),"two-point corollary")
        need(R(".00060")/R("1.1")**R("1.5")>R(".0005"),"transfer")
    limits()
    for side,tbl in enumerate(table):
        print("left larger" if side==0 else "right larger")
        first=40
        for stop,delta in tbl:
            least=M
            eta=R(delta)/1000
            for k in range(first+1,stop+1):
                a=k-1
                lo=w*(10000-k)//(1000*k)
                hi=up(W*(10000+a),1000*a)
                hr=up(Y*(10000+a),1000*a)
                T=10000*a*(sl[:,None]+sr[None,:])-k*k*cost(k)
                cap=min(M,ceil(M*(10000-a)*((2*eta).exp()-1)/(2*a)))
                if side:hi[0]=cap
                else:hr[-1]=cap
                if hi.sum()<M or hr.sum()<M or lo.sum()>M:continue
                expo=(R(a)/10000-(0 if side else eta)).max(R(0))
                val=floor(prefix(k)*expo.exp())+dual(T,lo,hi,hr,a)
                least=min(least,val)
            print(first,stop,delta,"min (1e-9)",least)
            need(least>600000,"dual floor",first,stop,delta)
            first=stop
    print('PASS')
if __name__=="__main__":
    run()
