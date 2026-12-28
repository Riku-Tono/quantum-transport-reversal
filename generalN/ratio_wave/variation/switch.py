"""First variation with respect to the local slope, numerical survey only.
Read README.md for the adjoint and singular correction. Python, NumPy.
"""
import sys, json
from pathlib import Path
from functools import lru_cache
import csv
here=Path(__file__).resolve().parent
previous=here.parents[1]/"ratio_break"/"upper"
sys.path.insert(0,str(previous))
from choose import grid,np

b=.229634852896
u=.6661973
s=2*b
q=1-b
a=1-s
C=u**(-b)
A=C**2*(1-u+u/a)
D=np.array([1-u,2*u-1,1-u])
L=np.array([0,1-u,u])
j0=C**2*((1-u*u)/2+u*u/(2-s))
def f(x):
    return np.minimum(x,u)**(-b)
def G(d,p):
    t=p+d
    clip=C*b/(q*(2-b))*np.maximum(u-d,0.)**(2-b)
    return np.where(t<=u,(p*t)**q/q,np.where(p<=u,
            clip+C*p**q*(2*p/(2-b)+d/q),clip+C**2*(p*t+b*u*u/(2-b)+b*u*d/q)))
def T(x,c):
    return f(c)*G(c,x)
def mass():
    t,r,w=grid(240,.2)
    X=L[:,None]+D[:,None]*t
    R=L[::-1,None]+D[:,None]*r
    return D@(T(X,R)@w)
I=mass()
cv=np.array(json.loads((previous/"trial0.json").read_text("ascii")))/1e16
z1=cv[2,0]+sum(cv[2,j:j+6].sum() for j in [13,19,25,31])+cv[2,1:13].sum()

def singular(i,x,y):
    if i==0:
        return -2*I/A**2*x**(-s)+2*j0/A*x**(-b)
    if i==2:
        return -I/A**2*y**(-s)+j0/A*y**(-b)
    return 0.

def basis(t,r,power=12,count=6,adj=False):
    # Same basis as the supplied trial, extra powers for the adjoint.
    seq=[np.ones_like(t)]
    for j in range(power):seq.append(seq[-1]*t)
    for x in [t,r]:
        for ex in [a,2*a-1,3*a-1,4*a-1]+([1-b,1-3*b,2-5*b] if adj else []):
            seq.append(x**ex)
            for j in range(count-1):
                seq.append(seq[-1]*x)
    return np.array(seq)
def fit(n=86,h=.205,k=195,q0=.262):
    t,r,w=grid(n,h)
    ay,by,wy=grid(k,q0)
    P=len(basis(t,r,adj=True))
    M=np.zeros((3*len(t),3*P))
    rhs=np.zeros((3,len(t)))
    def m(x):
        return np.minimum(x,u)**a/a+C**2*np.maximum(x-u,0.)
    for i in range(3):
        X=L[i]+D[i]*t
        R=L[2-i]+D[i]*r
        v=cv[i]@basis(t,r)+(X**(-s)/A if i==0 else 0)
        diag=m(X)+m(R)
        rhs[i]=T(X,R)-I/A*f(R)**2-diag*singular(i,X,R)
        for ix,(t1,t2,x,c) in enumerate(zip(t,r,X,R)):
            row=i*len(t)+ix
            M[row,i*P:(i+1)*P]=diag[ix]*basis(t1,t2,adj=True)
            for sign in [1,-1]:
                if sign>0: y1,y2,dt,weights=t1+t2*ay,t2*by,t2*ay,t2*wy
                else: y1,y2,dt,weights=t1*by,t2+t1*ay,t1*ay,t1*wy
                base=basis(y1,y2)
                mat=basis(y1,y2,adj=True)
                for j in range(3):
                    y=L[j]+D[j]*y1
                    cy=L[2-j]+D[j]*y2
                    if i==j:d=D[i]*dt
                    elif i<j:d=D[i]*t2+D[j]*y1+(D[1] if j-i==2 else 0)
                    else:d=D[i]*t1+D[j]*y2+(D[1] if i-j==2 else 0)
                    if (i<j or (i==j and sign>0)):
                        wg=G(d,cy)-G(d,x)
                        jg=d
                    else:
                        wg=G(d,c)-G(d,y)
                        jg=-d
                    z=cv[j]@base+(y**(-s)/A if j==0 else 0)
                    wb=weights*D[j]*f(d)
                    M[row,j*P:(j+1)*P]-=mat@(wb*f(d))
                    rhs[i,ix]+=wb@(f(d)*singular(j,y,cy)-2*wg*(v[ix]-z)+jg*(2*f(x)*f(y)+f(c)*f(cy)))
    rhs=rhs.ravel()
    W=np.concatenate([di*w for di in D])
    cf=np.linalg.lstsq(M,rhs,rcond=1e-12)[0]
    print("adjoint fit, weighted RMS", np.sqrt(W@(M@cf-rhs)**2),"max",abs(M@cf-rhs).max())
    cf=cf.reshape(3,P)
    t,r,w=grid(250,.2)
    mean=sum(di*((cf[i]@basis(t,r,adj=True)+singular(i,L[i]+di*t,L[2-i]+di*r))@w) for i,di in enumerate(D))
    cf[:,0]-=mean
    return cf

def eval_both(x,rx,ca):
    shape=x.shape
    x=x.ravel()
    rx=rx.ravel()
    v=np.zeros_like(x)
    la=np.zeros_like(x)
    cell=(x>1-u).astype(int)+(x>u).astype(int)
    for i in range(3):
        mask=cell==i
        if not np.any(mask):continue
        t=np.maximum((x[mask]-L[i])/D[i],0.)
        r=np.maximum((rx[mask]-L[2-i])/D[i],0.)
        v[mask]=cv[i]@basis(t,r)+(x[mask]**(-s)/A if i==0 else 0)
        la[mask]=ca[i]@basis(t,r,adj=True)+singular(i,x[mask],rx[mask])
    return v.reshape(shape),la.reshape(shape)

@lru_cache(None)
def nodes(n):
    x,w=np.polynomial.legendre.leggauss(n)
    p=(x+1)*.5
    z=.5*p**7
    wt=1.75*p**6*w
    return np.r_[z,1-z[::-1]],np.r_[1-z,z[::-1]],np.r_[wt,wt[::-1]]
def mesh(cuts,n):
    x,w=np.polynomial.legendre.leggauss(n)
    p=(x+1)*.5
    z=.5*p**12
    wt=3*p**11*w
    t,r,w=np.r_[z,1-z[::-1]],np.r_[1-z,z[::-1]],np.r_[wt,wt[::-1]]
    dz=np.diff(cuts)
    x=(cuts[:-1,None]+dz[:,None]*t).ravel()
    y=(1-cuts[1:,None]+dz[:,None]*r).ravel()
    return x,y,(w*dz[:,None]).ravel()

def evaluate(ca,r,n=14):
    """S(r) is the effect of log F -> log F + eps * 1_{x<r}, divided by C^3."""
    # Work with the complementary tail. The total variation of H is 3H.
    curves=np.unique([u,r,1-u,1-r,1.])
    tr=np.unique([u,r,abs(u-r),0.])
    cuts=sorted(set([0.,*curves,*[v-d for v in curves for d in tr if 0<v-d<1]]))
    cuts=np.array([cuts[0]]+[b1 for a1,b1 in zip(cuts,cuts[1:]) if b1-a1>1e-13])
    x,c,w=mesh(cuts,n)
    z,l=eval_both(x,c,ca)
    zr,_=eval_both(c,x,ca)
    g=2*z-zr
    def Gd(d,p):
        return 2*G(d,p)-G(d,np.minimum(p,r))-G(d,np.minimum(p,np.maximum(r-d,0.)))
    tg=T(x,c)
    td=tg*(c>r)+f(c)*Gd(c,x)
    atomB=C/2*w@(f(x)*f(c))
    hd=atomB+w@(td*(z-z1))
    hd+=w@((x>r)*(C*f(x)*f(c)+2*l*f(x)**2-2*I/A*f(x)**2*(zr-1-z1)))
    hd-=2*I/A*C**2
    # d = y-x. Split where y or d meets a threshold.
    all_x=np.repeat(np.arange(len(x)),len(curves)+len(tr)-1)
    dp=np.clip(np.column_stack((curves-x[:,None],np.broadcast_to(tr,(len(x),len(tr))))),0,c[:,None])
    dp[:,:len(curves)]=np.minimum(c[:,None],np.maximum(0,c[:,None]-(1-curves)))
    dp.sort(axis=1)
    delta=np.diff(dp,axis=1).ravel()
    de=dp[:,:-1].ravel()
    du=dp[:,1:].ravel()
    mask=delta>1e-18
    ix=all_x[mask]
    delta=delta[mask]
    de=de[mask]
    du=du[mask]
    t,t1,wt=nodes(n)
    d=de[:,None]+delta[:,None]*t
    cy=np.maximum(0,c[ix]-du)[:,None]+delta[:,None]*t1
    y=x[ix,None]+d
    zy,ly=eval_both(y,cy,ca)
    yr,_=eval_both(cy,y,ca)
    fx=f(x[ix,None])
    fd=f(d)
    dy=(d>r).astype(float)
    E=fd*fx*f(y)*d*(g[ix,None]-2*zy+yr)*(dy+(x[ix,None]>r)+(y>r))
    Wd=fd*(dy*(G(d,cy)-G(d,x[ix,None]))+Gd(d,cy)-Gd(d,x[ix,None]))
    dz=z[ix,None]-zy
    row=E-Wd*dz*dz-2*dy*fd**2*dz*(l[ix,None]-ly)
    hd+=(w[ix]*delta)@(row@wt)
    # Exact integral of the leading singularity at x=0.
    factor=(-w@td+4*I/A*(w@(f(x)**2*(x>r))))/A**2
    hd+=factor*(1/(1-2*s)-w@x**(-2*s))
    return (3*(-1.4294879371248865e-10)-hd)/C**3

if __name__=="__main__":
    print("b",b,"u",u)
    print("I",I,"j0",j0,"A",A,"endpoint",z1)
    c1=fit()
    data=[]
    locations=sorted(set([.01*i for i in range(1,100)]+[.00001,.0001,.001,.005,.655,.665,.666,.6661,.66619,u,.6662,.6663,.6664,.6665,2/3,.667,.668,.669,.995,.999,.9999,.99999]))
    for r in locations:
        n1,n2=((42,56) if r==u else ((20,26) if abs(r-u)<.0002 or r<.001 else (10,16)))
        v1,v2=[float(evaluate(c1,r,n)) for n in (n1,n2)]
        data.append([r,n1,n2,v1,v2,v2-v1])
        if abs(u-r)<.0002:print(data[-1],flush=True)
    with (here/"survey.csv").open("w",newline="",encoding="ascii") as f1:
        out=csv.writer(f1,lineterminator="\n")
        out.writerow(["r","n_coarse","n_fine","coarse_S","fine_S","change"])
        out.writerows(data)
    print("number of points",len(data))
    print("inconsistent signs outside u",sum((v[0]-u)*v[4]<0 for v in data))
    print("largest change",max(abs(v[5]) for v in data))
