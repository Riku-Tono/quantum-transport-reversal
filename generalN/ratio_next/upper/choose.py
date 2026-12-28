import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
import sys
b=.22963486 if "--sharp" in sys.argv[1:] else .229635
s=2*b
a=1-s
u=2/3
C=u**(-s)
A=C*(u/a+1-u)
def sig(t):
    return 1/(1+np.exp(-t))
def grid(n,q):
    x=np.arange(-n,n+1)*q
    return sig(x),sig(-x),q*sig(x)*sig(-x)
def basis(x,r,d,jj):
    a1=[np.ones_like(x)]
    for j in range(1,d+1):a1.append(a1[-1]*x)
    for t in [x,r]:
        for j in range(1,jj+1):
            p=t**(j*a-(j>=2))
            a1.append(p)
            for k in range(d//3):
                p=p*t
                a1.append(p)
    return np.array(a1)
def matrix(n,q,d,jj,nh,qh):
    z,r,w=grid(n,q)
    P=len(basis(z,r,d,jj))
    N=3*len(z)
    X=np.zeros((N,3*P))
    rhs=np.zeros(N)
    t,v,wt=grid(nh,qh)
    for i in range(3):
        for l,(x,c) in enumerate(zip(z,r)):
            row=i*len(z)+l
            def h(t):return min(t,u)**a/a+C*max(t-u,0)
            diag=h((i+x)/3)+h((2-i+c)/3)
            X[row,i*P:(i+1)*P]=diag*basis(x,c,d,jj)
            f=min((i+x)/3,u)**(-s)
            rhs[row]=f-A
            if i==0:
                rhs[row]=-A-((x/3)**a/a-C*x/3)*f/A
            for j in range(3):
                for S in [1,-1]:
                    if S==1:y,cy,dt,wt1=x+c*t,c*v,c*t,c*wt
                    else:y,cy,dt,wt1=x*v,c+x*t,x*t,x*wt
                    delta=(j-i)*S
                    dist=np.minimum(dt if delta==0 else (delta+dt if delta>0 else -delta-1+v+t*(x if S==1 else c)),2)/3
                    ww=dist**(-s)*wt1/3
                    X[row,j*P:(j+1)*P]-=basis(y,cy,d,jj)@ww
                    if j==0:rhs[row]+=ww@(y/3)**(-s)/A
    return X,rhs,np.tile(w,3)/3
def fit():
    X,rhs,w=matrix(75,.21,6,3,270,.23)
    coef=np.linalg.lstsq(X,rhs,rcond=1e-9)[0]
    return np.rint(coef.reshape(3,-1)*1e12).astype('int64').tolist()
if __name__=="__main__":
    print(fit())
