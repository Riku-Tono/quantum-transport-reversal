"""Optional numerical trial generator. Only integer coefficients enter the proof."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
def sig(t):
    return 1/(1+np.exp(-t))
def grid(n,q):
    x=np.arange(-n,n+1)*q
    return sig(x),sig(-x),q*sig(x)*sig(-x)

class Clip:
    def __init__(self,b,u,deg,depth,nfrac):
        self.b=b
        self.u=u
        self.L=np.array([0,1-u,u])
        self.D=np.array([1-u,2*u-1,1-u])
        self.s=2*b
        self.a=1-2*b
        self.C=u**(-2*b)
        self.A=self.C*(u/self.a+1-u)
        self.deg,self.depth,self.nfrac=deg,depth,nfrac
    def basis(self,x,r):
        result=[np.ones_like(x)]
        for j in range(self.deg):result.append(result[-1]*x)
        for t in [x,r]:
            for j in range(1,self.depth+1):
                p=t**(j*self.a-(j>=2))
                result.append(p)
                for k in range(self.nfrac-1):
                    p=p*t
                    result.append(p)
        return np.array(result)
    def matrix(self,n,q,nh,qh):
        z,r,w=grid(n,q)
        P=len(self.basis(z,r))
        N=3*len(z)
        X=np.zeros((N,3*P))
        rhs=np.zeros(N)
        t,v,wt=grid(nh,qh)
        L,D=self.L,self.D
        a,s,u,C,A=self.a,self.s,self.u,self.C,self.A
        for i in range(3):
            for l,(x,c) in enumerate(zip(z,r)):
                row=i*len(z)+l
                def h(t):return min(t,u)**a/a+C*max(t-u,0)
                xp=L[i]+D[i]*x
                diag=h(xp)+h(L[2-i]+D[i]*c)
                X[row,i*P:(i+1)*P]=diag*self.basis(x,c)
                f=min(xp,u)**(-s)
                rhs[row]=f-A
                if i==0:
                    rhs[row]=-A-(xp**a/a-C*xp)*f/A
                for j in range(3):
                    for S in [1,-1]:
                        if S==1:y,cy,dt,wt1=x+c*t,c*v,c*t,c*wt
                        else:y,cy,dt,wt1=x*v,c+x*t,x*t,x*wt
                        dist=D[i]*dt if i==j else (
                           D[i]*c+D[j]*y+(D[1] if j-i==2 else 0) if i<j else
                           D[i]*x+D[j]*cy+(D[1] if i-j==2 else 0))
                        ww=np.minimum(dist,u)**(-s)*wt1*D[j]
                        X[row,j*P:(j+1)*P]-=self.basis(y,cy)@ww
                        if j==0:rhs[row]+=ww@(D[0]*y)**(-s)/A
        return X,rhs,np.concatenate([w*d for d in D])
    def fit(self,rcond,n=90,q=.21,nh=340,qh=.21):
        X,rhs,w=self.matrix(n,q,nh,qh)
        coef=np.linalg.lstsq(X,rhs,rcond=rcond)[0]
        return np.rint(coef.reshape(3,-1)*1e16).astype('int64').tolist()
if __name__=="__main__":
    import json
    candidates={}
    for i,u in enumerate([.6661973,2/3,.666179,.666216]):
        p=Clip(.229634852896,u,12,4,6)
        candidates["trial%d.json"%i]=p.fit(1e-15)
    # Keep the certified tables intact even if a different BLAS changes the fit.
    print(json.dumps(candidates,indent=2))
