"""Optional fit. No floating point optimizer output is trusted in the proof."""
from pathlib import Path
import sys, os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[1]/'ratio_break'/'upper'))
from choose import Clip, grid

def fit(U, degree=8, depth=4, nf=4, cutoff=5e-7, n=56, m=122):
    u=U/1e6
    b=.22963485289499074
    p=Clip(b,u,degree,depth,nf)
    p.L=np.unique(np.array([0,U,1000000-U,1000000])) / 1e6
    p.D=np.diff(p.L)
    size=len(p.D)
    s,a=p.s,p.a
    q=1-b
    A=1+s*u/a
    j0=.5+u*u*s/(2*(2-s))
    t,r,w=grid(n,.28)
    f,g,h=grid(m,.33)
    width=len(p.basis(t,r))
    M=size*len(t)
    X=np.zeros((M,size*width))
    y=np.zeros(M)
    ell=np.zeros(M)
    weights=np.zeros_like(y)
    def P(x):
        return np.maximum(1,(u/x)**s)
    def F(x):
        return np.sqrt(P(x))
    def G(d,x):
        y=d+x
        c=b*u**b*np.maximum(0,u-d)**(2-b)/((2-b)*q)
        return np.where(y<=u,x*F(x)*y*F(y)/q,c+np.where(x<=u,x*F(x)*(2*x/(2-b)+d/q),x*y+b*u*(u/(2-b)+d/q)))
    def mass(x):
        return min(x,u)**a*u**s/a+max(0,x-u)
    def T(x,r):
        return F(r)*G(r,x)
    I=0.
    for l,d in zip(p.L,p.D):
        I+=d*(h@T(l+d*f,1-l-d+d*g))
    def base(x,r):
        return j0*(2*F(x)+F(r))/A-I*(2*P(x)+P(r))/A**2
    for opt in range(2):
      if opt:
        Z=coef.reshape(size,-1)
        def z(i,x,t,r):
            return P(x)/A+Z[i]@p.basis(t,r)
      for i,(l,d) in enumerate(zip(p.L,p.D)):
        for k,(T0,R) in enumerate(zip(t,r)):
            idx=i*len(t)+k
            xp=l+d*T0
            xr=1-(l+d)+d*R
            weights[idx]=w[k]*d
            diag = mass(xp)+mass(xr)
            if not opt:
                X[idx, width*i:width*(i+1)] = diag*p.basis(T0,R)
                y[idx]=-A-(diag-A)*P(xp)/A
            else:
                zx=z(i,xp,T0,R)
                ell[idx]=T(xp,xr)-I/A*P(xr)-diag*base(xp,xr)
            for j,(l2,d2) in enumerate(zip(p.L,p.D)):
                cuts=[0.,1.]
                if j==i: cuts.append(T0)
                for xx in (xp-u,xp+u):
                    if l2 < xx < l2+d2: cuts.append((xx-l2)/d2)
                cuts=sorted(set(cuts))
                for c1,c2 in zip(cuts,cuts[1:]):
                    if c2<=c1: continue
                    v=c1*g+c2*f
                    vr=(1-c1)*g+(1-c2)*f
                    yy=l2+v*d2; rr=1-l2-d2+vr*d2
                    gap=abs(xp-yy)
                    if j==i: gap=d2*(abs(T0-c1)*g+abs(T0-c2)*f)
                    if j==i+1: gap=d*R+v*d2
                    if j==i-1: gap=d*T0+vr*d2
                    w0=h*d2*(c2-c1)
                    ww=w0*P(gap)
                    if not opt:
                        X[idx,j*width:(j+1)*width]-=p.basis(v,vr)@ww
                        y[idx]+=ww@P(yy)/A
                    else:
                        pos=1 if j>i or (j==i and c1>=T0) else -1
                        W=G(gap,np.minimum(xr,rr))-G(gap,np.minimum(xp,yy))
                        ell[idx]+=ww@base(yy,rr)+(w0*F(gap))@(pos*gap*(2*F(xp)*F(yy)+F(xr)*F(rr))-2*W*(zx-z(j,yy,v,vr)))
      mask=weights**.2
      rhs=ell if opt else y
      coef=np.linalg.lstsq(X*mask[:,None],rhs*mask,rcond=cutoff)[0]
      err=(weights@(X@coef-rhs)**2)**.5
      co=coef.reshape(size,-1)
      if not opt: zerr=err
    return U,I,Z,co,zerr,err

def row(i):
    U=int((i/1000)**(1/.4592697057899815)*1.e6)
    d,k,l,cut=(7,3,3,2e-6) if i<=969 else (8,4,4,5e-7)
    U,I,Z,c,e,f=fit(U,d,k,l,cut)
    print(i,U,I,np.max(abs(Z).sum(axis=1)),np.max(abs(c).sum(axis=1)),e,f,file=sys.stderr,flush=True)
    print(int(i),int(U),d,k,l,round(I*1.e15),*np.rint(np.r_[Z.ravel(),c.ravel()]*1.e15).astype(np.int64),flush=True)
if __name__=='__main__':
    from run import ids
    for i in list(map(int,sys.argv[1:])) or ids:
        row(i)
