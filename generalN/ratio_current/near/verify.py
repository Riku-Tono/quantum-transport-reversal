"""Interval checks for signed tail perturbations at the critical one-breakpoint."""
import os
for env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[env]="1"
import sys,gzip,subprocess as sp
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
previous=here.parents[1]/"ratio_reef"/"comparison"
sys.path.insert(0,str(previous))
from check import side_weights,need,N,beta, u as ustar, R as arb
from balanced import density
need(N==2048)

# All interval endpoints are finite binary64 numbers.
def down(x):
    return x-np.abs(x)*1e-14-1e-250
def up(x):
    return x+np.abs(x)*1e-14+1e-250
def sqrt_up(x):
    y=up(np.sqrt(np.maximum(x,0)))
    need(np.all((x<=0)|(down(y*y)>=x)),"sqrt upper")
    return y
class I:
    __array_priority__=1000
    def __init__(self,a,b=None):
        self.l=np.asarray(a,float)
        self.h=self.l if b is None else np.asarray(b,float)
    def __neg__(self):
        return I(-self.h,-self.l)
    def __add__(self,o):
        o=iv(o)
        return I(down(self.l+o.l),up(self.h+o.h))
    __radd__=__add__
    def __sub__(self,o):
        return self+(-iv(o))
    def __rsub__(self,o):
        return (-self)+o
    def __mul__(self,o):
        o=iv(o)
        p=self.l*o.l
        if (self.l>=0).all() and (o.l>=0).all():
            return I(down(p),up(self.h*o.h))
        q,r,s=self.l*o.h,self.h*o.l,self.h*o.h
        return I(down(np.minimum(np.minimum(p,q),np.minimum(r,s))),
                 up(np.maximum(np.maximum(p,q),np.maximum(r,s))))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=iv(o)
        need((o.l>0).all(),"division")
        return self*I(down(1/o.h),up(1/o.l))
    def __rtruediv__(self,o):
        return iv(o)/self
    def __getitem__(self,k):
        return I(self.l[k],self.h[k])
    @property
    def T(self):
        return I(self.l.T,self.h.T)
    def mag(self):
        return np.maximum(abs(self.l),abs(self.h))
    def mid(self):
        return (self.l+self.h)*.5
    def sum(self,axis):
        need(self.h.shape[axis]<=2**18)
        r=up(1e-10*np.sum(self.mag(),axis)+1e-240)
        return I(down(np.sum(self.l,axis)-r),up(np.sum(self.h,axis)+r))
def iv(x):
    return x if isinstance(x,I) else I(x)
def across(cond,a,b):
    a=iv(a);b=iv(b)
    return I(np.where(cond,a.l,b.l),np.where(cond,a.h,b.h))
def dot(a,b):
    # Point operands. Include the rounding error of the positive majorant.
    need(a.shape[1]==b.shape[0]<=2048)
    p=a@b
    r=up(1e-10*(np.abs(a)@np.abs(b))+1e-240)
    return I(down(p-r),up(p+r))
def dot_left(a,b):
    # Interval on the left, point on the right.
    m=a.mid()
    r=dot((a-I(m)).mag(),np.abs(b)).h
    return dot(m,b)+I(-r,r)
def decode(data):
    need((np.abs(data)<2**53).all())
    need((data[...,0]<=data[...,1]).all())
    return I(data[...,0],data[...,1])
def grid():
    global u,b,H,A,V1,vc,M1,M2,M3,M4,av,af,ap,v,f,g,pw
    lines=sp.check_output([sys.executable,"-B",previous/"meshprep.py",str(N)],
                           creationflags=getattr(sp,"CREATE_NO_WINDOW",0)).splitlines()
    need(int(lines[0])==N)
    def pairs(line):
        return np.array([int(k) for k in line.split()]).reshape(-1,2)
    def data(i):
        return decode(pairs(lines[i]))*2**-38
    u,b,H,A,_,_,V1=data(1)
    vc,_,_=data(2)
    M1,M2,M3,M4=data(3)
    av,_,_,af,ap=data(4)
    v,_,f,g,pw=decode(np.array([pairs(k) for k in lines[5:]]).transpose(1,0,2))*2**-38
    need(1364/N<u.l<=u.h<1365/N)
    return b"\n".join(lines)+b"\n"
def rows():
    inp=grid()
    if len(sys.argv)>1:
        raw=sp.check_output([sys.argv[1],"8"],input=inp,creationflags=getattr(sp,"CREATE_NO_WINDOW",0))
    else:
        raw=gzip.decompress((here/"rows.txt.gz").read_bytes())
    vals=np.fromstring(raw.decode("ascii"),dtype=np.int64,sep=" ").reshape(-1,6+4*N+16)
    bands=[tuple(map(int,p)) for p in vals[:,:2]]
    need(bands[0][0]==2 and bands[-1][-1]>=N-4 and all(0<a<d<=N-3 for a,d in bands))
    need(all(bands[j][1]==bands[j+1][0] for j in range(len(bands)-1)))
    def scaled(m):
        return decode(m.reshape(len(m),-1,2).transpose(1,0,2))/10**8
    c,d=scaled(vals[:,2:6])
    y=scaled(np.hstack((vals[:,6:10],vals[:,18:-8])))
    D,R=y[::2],y[1::2]
    edge=scaled(np.hstack((vals[:,10:18],vals[:,-8:])))
    return bands,c+I(-1e-6,1e-6),d+I(-1e-6,1e-6),D,R,edge

def M(i):
    x=i/N
    return across(i<=1364,x*f[i]*f[i]/(1-2*b),x+2*b*u/(1-2*b))
def G(d,x):
    y=x+d
    q=1-b
    z=b*H*pw[d]/((2-b)*q)
    return across(y<=1364,g[x]*g[y]/q,z+across(x<=1364,
        g[x]*(2*(x/N)/(2-b)+(d/N)/q),
        (x/N)*(y/N)+b*u*u/(2-b)+b*u*(d/N)/q))
def Lkernel():
    mm=M(np.arange(N+1))
    lower=mm[1:]-mm[:-1]
    # Within the same cell only the row sum and the singular term will matter.
    upper=np.r_[2*ap.h/N,lower.h[:-1]]
    idx=np.abs(np.subtract.outer(np.arange(N),np.arange(N)))
    ker=I(lower.l[idx],upper[idx])
    row=I(A.l,(A+mm[1]).h)
    # Estimate the convolution with the centered X^2 on cell zero.
    basis=np.empty(N)
    var=M4-M2*M2
    basis[:2]=sqrt_up((N*9*var).h)/N
    basis[2:]=((f[1:N-1]*f[1:N-1]-f[3:N+1]*f[3:N+1])*M2/N).h
    return ker,row,basis
def Ukernel():
    lo=np.empty((N,N))
    hi=np.empty_like(lo)
    y=np.arange(N)[None,:]
    for i in range(0,N,64):
        x=np.arange(i,i+64)[:,None]
        dist=np.abs(x-y)
        a=np.minimum(x,y)
        c=N-1-np.maximum(x,y)
        l=np.maximum(0,dist-1)
        h=dist+1
        W=I((G(l,c)-G(h,a+1)).l,(G(h,c+1)-G(l,a)).h)
        ff=I(f[h].l,np.where(dist<=1,2*af.h,f[l].h))
        k=ff*W/N
        lo[i:i+64],hi[i:i+64]=k.l,k.h
    ker=I(lo,hi)
    row=ker[0].sum(0)
    basis=np.empty(N)
    var=M4-M2*M2
    basis[:2]=(I(sqrt_up((2*ap*var).h))/(1-b)/N).h
    basis[2:]=(I(up(hi[2:,0]-lo[2:,0]))*M2).h
    return ker,row,basis
def action(ker,row,basis,w,t):
    # Nonnegative radius, diagonal removed since the step is constant on a cell.
    k=ker.mid()
    rad=(ker-I(k)).mag()
    np.fill_diagonal(rad,0)
    x=I(k).sum(1)[:,None]*w-dot(k,w)
    # For the square term use a slightly enlarged sum via interval arithmetic.
    r=I(rad).sum(1)[:,None]
    z=r*(dot(rad,up(w*w))+r*(I(w)*w)-2*I(w)*dot(rad,w))
    y=up(sqrt_up(z.h)+(I(basis[:,None])*abs(t)[None,:]).h)
    return x+I(-y,y),row*t
def norm(y,s0,s1,c0,c1):
    # First/last cells have two additional singular coefficients.
    def square(a,b,c):
        return a*a+2*a*b*M1+(b*b+2*a*c)*M2+2*b*c*M3+c*c*M4
    v=I(y[1:-1].mag())
    total=(v*v).sum(0)+square(y[0],s0,c0)+square(y[-1],s1,c1)
    return sqrt_up((total/N).h)
def center(y,t):
    y=I(y.l.copy(),y.h.copy())
    z=y[0]-t*M2
    y.l[0],y.h[0]=z.l,z.h
    return y
def validate(D,R,edge):
    b0,c0,r0,q0,b1,c1,r1,q1=edge
    ker,row,basis=Lkernel()
    K=ker.mid()
    rhs=D.mid()
    rhs[0]+=(b0*M1+c0*M2).mid()
    rhs[-1]+=(b1*M1+c1*M2).mid()
    # Free trial values. No error assumption about the dense solve.
    raw=np.linalg.solve(np.diag(K.sum(1))+1/N-K,rhs)
    w=np.rint(raw*2**24)/2**24
    t=np.rint((c0/A).mid()*2**24)/2**24
    need(np.all(np.abs(w)<128) and np.all(np.abs(t)<1))
    w-=w.mean(0)
    need((w.sum(0)==0).all())
    del K,raw
    x,j=action(ker,row,basis,w,t)
    eps=up(norm(D-center(x,j),b0,b1,c0-j,c1)+1e-7)
    dn=up(norm(D,b0,b1,c0,c1)+1e-7)
    ww=sqrt_up((((I(w)*w).sum(0)+I(t)*t*(M4-M2*M2))/N).h)
    energy=sqrt_up((I(ww)*(I(dn)+eps)).h)
    del ker
    x,j=action(*Ukernel(),w,t)
    y=center(x,j)
    rem=up(norm(R-2*y,r0,r1,q0-2*j,q1)+2e-6)
    # Integrate the signed first quadratic term; retain all endpoint correlations.
    z=R-y
    p=q0-j
    cross=dot_left(z[1:-1].T,w[1:-1])
    cross+=(z[-1]+r1*M1+q1*M2)[:,None]*w[-1]
    cross+=(z[0]+r0*M1+p*M2)[:,None]*w[0]
    # Here the z,r0,p intervals may vary pointwise. Use monotone moments for
    # X^2 and for the subtracted constant separately.
    cross+=(z[0]*M2+r0*M3+p*M4-(z[0]+r0*M1+p*M2)*M2)[:,None]*t
    cross=cross/N+I(-2e-6,2e-6)*ww
    return eps,rem,energy,cross

def charges(bands):
    # Upper bound on the positive direct mass crossed by each threshold.
    # Use grid data on the 2048 cells and merge four to bound each triangle box.
    k=4
    n=N//k
    z=np.maximum((v[:N]-V1).h,0.)
    z[0]=0
    neg=I(3.24)/N+((np.arange(1,N+1)/N)*I(z)*z).sum(0)/N
    neg=1.18*neg+1e-6
    need(neg.h<.08)
    z[0]=(av-V1).h
    ff=f.h[:N].copy()
    ff[0]=af.h
    fz=(I(ff)*z).h
    need(v.l[0]>V1.h and vc.l>0)
    fz[0]=(H*((v[0]-V1)*M1+vc*M3)+1e-6).h
    def merge(y):
        yy=y.reshape(n,k).max(1)
        yy[0]=(I(y[:k]).sum(0)/k).h
        return I(yy)
    Z,F,FZ=map(merge,(z,ff,fz))
    d=np.arange(n)[:,None]
    t=np.arange(n)[None,:]
    w=d+t
    # Z(1-w) may hit zero on the last two antidiagonals. Integrate Z first.
    reflected=across(w>=n-2,Z[0]+Z[1],Z[np.maximum(n-2-w,0)])
    need(np.all(np.diff(Z.h[1:])<=0),'reflected upper bounds')
    weight=F[np.minimum(w,n-1)]*F[d]*(
        ((2*t+d+3)/n)*F[t]*Z[n-1-d]+((d+1)/n)*(2*FZ[t]+F[t]*reflected))
    out=[]
    for a,j in bands:
        if a<N//2 or j>1664:
            out.append(2.691)
            continue
        use=(np.maximum(d,t)*k<j)&((w+2)*k>a)&(w<n)
        # No singular cell in the reflected first argument of Z, and never
        # two singular factors when w reaches the last two antidiagonals.
        need(not np.any(use&((w<2)|(d>=n-1)|((w>=n-2)&((t==0)|(d==0))))))
        direct=weight[use].sum(0)/(n*n)
        border=(j/N-.5)*f[N-j]*f[N//2]
        out.append((direct+border+neg+1e-6).h)
    return np.array(out)



def rates(bands,c,d,eps,rem,energy,cross,charge):
    lo,_,L=side_weights(bands,True)
    hi,_,R=side_weights(bands,False)
    bad=np.array([a<N//2 for a,j in bands],float)
    far=np.array([a/N<.63 or j/N>.70 for a,j in bands],float)
    eta=np.array([1. if a<N//2 else min(1.,1.71*(1-a/N)*f.h[a]**2+1e-6) for a,j in bands])
    area=np.array([min(1.,(1-a/N)*f.h[a]**2/1.56+1e-6) for a,j in bands])
    switched=c[:,None]*d[None,:]+cross
    def price(top,cap,M,stationary):
        # s <= top/10000 <= .066, both side probabilities <= M.
        need(.5<=M<=1 and 0<top<=660 and (not stationary or top<=70))
        S=I(top)/10000
        V=S*M
        kap=I(.135)*(M*M)+.5*bad
        B=7.41*kap+2.92*((1+V)*.532*kap+M*c.mag())/(1-V)
        perturb=I(M)*energy if M<=.6875 else (I(eta)*eta*1.25+I(energy)*energy/1.25)/2
        err=(eps+S*perturb)/(1-V)
        endpoint=(I(area)*area*.5+I(c.mag())*c.mag()*2)/2
        cost=S*(endpoint+.532*kap)[:,None]*d.mag()/(1-V)
        cost+=S*B[:,None]*energy+1.12*V*energy[:,None]*energy
        cost+=(rem+S*B+2.24*V*energy)[:,None]*err+.8*err[:,None]*err
        cost+=I(np.array([2.02 if a<768 else .75 if a<1024 else 0. for a,j in bands]))[:,None]+I(.044 if stationary else 0)*far[:,None]
        if stationary:
            # Bound on |q'|, including the derivative of w.
            bp=7.41*1.1+2.92*((1.07*.586+.532*.635)/.93+(.532*.635*1.07+I(c.mag()))/(.93**2))
            norm=energy+err
            residual=rem+S*B+2.24*V*energy+1.6*err
            deriv=5.38*(I(.16)*(M*M)+1.3*bad[:,None])
            deriv+=((.532*kap+S*.586)/(1-V)+M*(c.mag()+S*.532*kap)/((1-V)*(1-V)))[:,None]*d.mag()
            deriv+=(B+S*bp)[:,None]*norm+1.25*M*norm[:,None]*norm
            deriv+=residual[:,None]*norm*M/(1-V)
        out=[]
        for i,j,sg in [(L,R,-1),(L,L,1),(R,R,1)]:
            ui=lo if i is L else hi
            uj=lo if j is L else hi
            def rebate(z):
                peak=cap[0] if z is lo else cap[1]
                return np.maximum(0,((I(z)/10**6/S-peak)*.5).l)
            loss=cost+1e-8-sg*(switched+(.022 if stationary else 0))
            if sg>0:
                loss+=.135*charge[:,None]
            if stationary:
                rho=I(2,(2+1.5*S/(1-.5*S)).h)
                loss=rho*loss+S*(1+S)/(1-.5*S)*deriv
            loss=(loss+loss.T)*.5
            loss-=.5*(I(rebate(ui))[:,None]+rebate(uj))
            out.append(loss.h[np.ix_(i>0,j>0)].max())
        return np.array(out)
    return price

def test(pr,a,s,cap,stationary):
    n=2048
    h=I(a)/10000
    S=I(s)/10000
    need(a>=15 and a<s<=660 and cap[0]*s<=2000 and cap[1]*s<=1000)
    z=I(np.arange(n))/n
    left=1.45*z/(1+S*I(np.array([1,.5]))[:,None])*(1-.59*S*z)
    right=1.45*z/(1+S*I(np.array([1,.5]))[:,None])*(1+1.58*h*z/(1+S))
    def primitive(x,cap):
        p=np.maximum(0,np.minimum(cap,x.l))
        return down(np.hstack((np.zeros((2,1)),np.cumsum(p,axis=1)))*(1-1e-10)/(2*n))
    x=primitive(1.67*left+4*h*left*left-.000023/h,cap[0])
    y=primitive(1.67*right-5*S*right*right-.000023/h,cap[1])
    gains=I(np.where(np.arange(n)>=n//2,x[0,:-1],x[1,:-1]))+np.where(np.arange(n)>=n//2,y[0,-2::-1],y[1,-2::-1])
    k=np.arange(n)
    l=I(k/n,(k+1)/n)
    r=I(1-(k+1)/n,1-k/n)
    m=np.maximum(l.h,r.h)
    out=[]
    for low,M in zip(np.arange(16,32)/32,np.arange(17,33)/32):
        a0,a1,a2=pr(s,cap,M,stationary)
        loss=2*l*r*a0+l*l*a1+r*r*a2
        out.append([(gains-loss).l[(low<m)&(m<=M)&(l.h>.5)].min(),(gains-loss).l[(low<m)&(m<=M)&(l.h<=.5)].min()])
    return np.array(out)

def constants():
    density()
    R=arb
    need(ustar-R(".1")<R(1160)/N and side_weights([(2,1160)],True)[0][0]>200000)
    need((ustar*1024)**beta*(-R(".10")).exp()>4)
    need((R(".0638").exp()-1)<R(".066") and R(".00696").exp()-1<R(".007"))
    need(R(".0015")/(2*(1-R(".0015")))<R(".001"))
    need(2*ustar**(4*beta)*(R(2)*N)**(-1+4*beta)/(1-4*beta)<R("8.59"))
    need(1/(2*beta)>R("2.17") and 1/(2*beta)<R("2.18"))
    h=R(1)/128
    A=1+ustar*2*beta/(1-2*beta)
    P=(ustar/h)**(2*beta)
    lower=h*P**2*(1/(1-4*beta)-2/(1-2*beta)+1)/(A+h*P/(1-2*beta))**2
    area=(R(".56")**2-R(".28")**2)/2
    need(A>R("1.56") and (ustar/R(".49"))**(2*beta)>R("1.1"))
    need(R("1.1")*R("1.05")*area*lower>R(".19"))
    need(R(".19")/(8*R("1.07"))>R(".022"))
    need((ustar/R(".375"))**(2*beta)<R("1.35"))
    print("reference, density, distance conversion, negative direct term PASS")

def run():
    constants()
    bands,c,d,D,R,edge=rows()
    eps,rem,energy,cross=validate(D,R,edge)
    charge=charges(bands)
    need(np.isfinite(eps+rem+energy+charge).all() and np.isfinite(cross.mag()).all())
    i=next(i for i,(a,j) in enumerate(bands) if a<=1364<j)
    print("bands",len(bands),"operator grid",N,"central band",*bands[i])
    print("central eps, rem, energy, charge, cross lo hi")
    print(*(f"{x:.8f}" for x in (eps[i],rem[i],energy[i],charge[i],cross.l[i,i],cross.h[i,i])))
    pr=rates(bands,c,d,eps,rem,energy,cross,charge)
    print("quantity s_lo s_hi (1e-4), lower bounds for left >= half and left <= half (1e-6)")
    for stationary,stops in [(False,[15,200,400,500,580,620,640,650,660]),
                             (True,[15,30,45,55,60,65,70])]:
        cap=(2.5,2.5) if stationary else (1.75,1.5)
        for a,s in zip(stops,stops[1:]):
            value=test(pr,a,s,cap,stationary).min(0)
            lower=np.floor(down(value*1e6)).astype(int)
            print("stationary" if stationary else "H",a,s,*lower)
            need(lower.min()>(3000 if stationary else 8000),"positive lower bound")
    print("PASS")
if __name__=="__main__":
    run()
