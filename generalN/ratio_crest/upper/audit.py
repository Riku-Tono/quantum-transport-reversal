"""Direct interval sums and a small-grid floating-point consistency check."""
from certify import z,totals,require,R,Q,quad
import check as other
def recheck():
    # The multipliers in target.py remain at quad.b.
    rule=list(z.mesh(7,R(".5")))
    for t,r,p in z.mesh(5,R(".5")):
        X=z.point(t,r)
        for i,w in enumerate(z.width):
            x=sum(z.width[:i])+w*t
            require(abs(z.adjoint(t,r,X)[i]-other.multiplier(x,i,t,r))<R("1e-45"),"adjoint")
    for key in ("b","s","a","q","C","A","outer_n","outer_step"):
        setattr(other,key,getattr(z,key))
    other.totals=totals
    reps=0
    for t,r,_ in z.mesh(5,R(".5")):
        f=z.inner(t,r,z.point(t,r),rule)
        g=z.inner(r,t,z.point(r,t),rule)
        for i,w in enumerate(z.width):
            x=sum(z.width[:i])+w*t
            dr=other.direct(x,other.value(x,i,t,r),t,rule)
            for a,b,c in zip(f,g,dr[:3]):
                require((a[i]+b[i+3]).overlaps(c) and abs(a[i]+b[i+3]-c)<R("1e-45"),"integral")
                reps+=1
    print("PASS",reps,"folded rows and 33 frozen adjoint values")
    other.outer()
def discrete(n):
    import numpy as np
    h=1/n
    x=np.arange(1,n+1)/n
    d=np.abs(x[:,None]-x[None,:])
    f=np.minimum(x,float(z.u))**(-float(z.b))
    a=np.r_[0,f][np.abs(np.subtract.outer(np.arange(n),np.arange(n)))]
    g=f**2
    A=g.mean()
    k=a**2
    L=np.diag(k.sum(axis=1)*h)-h*k+1/n
    rhs=np.zeros(n)
    rhs[-1]=n
    rhs-=1
    bh=np.r_[g[-2::-1],g[-1]]
    v,u,w=np.linalg.solve(L,np.column_stack((g-A,A*rhs,bh-g[::-1]))).T
    J=(x[None,:]-x[:,None])*a*f[:,None]*f[None,:]
    W=a*h*(2*(a*x[None,:])@a-(x[None,:]+x[:,None])*(a@a))
    def E(y):return h*h*(J*(y[:,None]-y[None,:])).sum()/2
    def Q(y,t):return h*h*(W*(y[:,None]-y[None,:])*(t[:,None]-t[None,:])).sum()/2
    lhs=E(2*v-u)-Q(v,v-u)
    B=f[-1]*h*(f[:-1]@f[-2::-1])/2
    T=-W[:,-1]
    rhs=B+h*T@(v-v[-1])+E(2*v-v[::-1])-Q(v,v)+Q(v,w)-E(w)
    require(abs(lhs-rhs)<2e-10,"endpoint")
    return lhs
if __name__=="__main__":
    from sizes import deficit
    r=1-4*float(z.b)
    for n in (4,5,10,16,32,64,128,256,512,1024):
        v=discrete(n)
        print("n",n,"H_h",v,"n^r H_h",n**r*v)
    print("PASS direct vs decomposed finite expressions (numerical check)")
    p=4*z.b
    require(deficit(p,32).contains(deficit(p,1024)),"tail")
    print("PASS overlapping deficit checks")
    recheck()
