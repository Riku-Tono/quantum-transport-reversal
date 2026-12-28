"""Small matrix identity checks, independent of the interval certificates."""
import numpy as np


def comm(x,y):
    return x@y-y@x


def inspect(m):
    i=np.arange(1.,m+1)
    X=np.diag(i)
    diff=i[:,None]-i
    C=1/np.where(diff==0,np.inf,abs(diff))
    G=np.sign(diff)
    L=m-1
    F=np.diag((m-i)/L)
    t=1/i
    R=t@t
    alpha=1/(2*R)
    e=np.eye(m)[0]
    one=np.ones(m)
    zeta2=np.pi**2/6
    h=zeta2-np.r_[0.,np.cumsum(t[:-1]**2)]
    Srow=alpha*np.r_[2*zeta2,2*h-t*t]
    S=Srow[np.abs(diff).astype(int)]
    eig,P=np.linalg.eigh(C)
    P*=np.sign(P[0])
    eig_gap=eig[:,None]-eig
    adj=2*F-np.eye(m)
    err=[]
    def same(x,y):
        err.append(float(np.max(abs(x-y))))
    def rev(x):
        return x[::-1,::-1]

    A,B=[],[]
    for b in (True,False):
        H=np.outer(e,e) if b else np.outer(t,t)/R
        Ug=(P.T@(H-rev(H))@P)/np.where(eig_gap==0,np.inf,eig_gap)
        U=P@((Ug-Ug.T)/2)@P.T
        same(comm(C,U),H-rev(H))
        W=U-alpha*G*C**2
        ell=-alpha*h+(0 if b else t/R)
        K=-G@U+(0 if b else np.outer(one,(t+t[::-1])/R))
        delta=W.T@one-ell+ell[::-1]
        same(delta,U.T@one+(0 if b else (t[::-1]-t)/R))
        eta=-adj@delta
        col=-G*delta[None,:]
        same(col.sum(axis=0),L*eta)
        same((col*col).sum(),L*(delta@delta))
        theta=np.empty_like(S)
        for j in range(m):
            for a in range(m):
                if a<j:
                    x=2*sum(W[:a,j])+W[a,j]-2*ell[j]
                elif a>j:
                    x=-2*sum(W[a+1:,j])-W[a,j]-2*ell[m-1-j]
                else:
                    x=S[a,j]-K[a,j]
                theta[a,j]=x
        same(theta,S-K+col)
        def dd(y):
            return (y[:,None]-y[None,:])/np.where(diff==0,np.inf,diff)
        E=dd(ell)
        # The diagonal is removed in the interior residual.
        def off(x):
            return x-np.diag(np.diag(x))
        T=F@W@F
        D2=dd((i-1)**2*ell)
        rhs=(S-K)@F+F@(S-K).T+2*dd((i-1)*ell)-(D2-rev(D2))/L
        same(off(L*(E+comm(C,T))),off(rhs))
        V=comm(X,W)
        same(comm(X,T),F@V@F)
        kdiag=K.diagonal()
        same(comm(V,C).diagonal(1),kdiag[:-1]-kdiag[1:])
        A.append(rhs)
        B.append(comm(X,T))

    b,d=A
    y,z=B
    v=d+b/2
    u=z+y/2
    dot=lambda a,b:np.sum(a*b)/m
    same(-2*dot(d,u)-2*dot(v,z)+dot(b,z)+dot(d,y),-4*dot(d,z))
    print('m',m,'max abs error',format(max(err),'.3g'))
    if not max(err)<1e-8:
        raise ArithmeticError(err)


if __name__=='__main__':
    for m in (4,7,13,32,65,128):
        inspect(m)
    print('PASS (identity checks only)')
