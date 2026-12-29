"""Optional numerical trial construction. The rigorous check uses only saved integers."""
from pathlib import Path
import os
import sys
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[1]/'ratio_break'/'upper'))
from choose import Clip, grid

BETA = .22963485289499074
M = 300000000

def fit(U, degree=6, depth=3, nf=3, cutoff=1.4e-4, n=34, m=96):
    u = U/M
    p = Clip(BETA,u,degree,depth,nf)
    # Single interval at u=1, two at u=1/2.
    p.L=np.unique(np.array([0,min(U,M-U),max(U,M-U),M])) / M
    p.D=np.diff(p.L)
    size=len(p.D)
    s,a=p.s,p.a
    A=1+s*u/a
    t,r,w=grid(n,.38)
    f,g,h=grid(m,.4)
    width=len(p.basis(t,r))
    X=np.zeros((size*len(t),size*width))
    y=np.zeros(size*len(t))
    weights=np.zeros_like(y)
    def P(x):
        return np.maximum(1,(u/x)**s)
    def mass(x):
        return min(x,u)**a*u**s/a+max(0,x-u)
    c=2*(1-u)/A
    B=np.zeros_like(X)
    w0=np.zeros_like(y)
    for i,(l,d) in enumerate(zip(p.L,p.D)):
        for k,(T,R) in enumerate(zip(t,r)):
            idx=i*len(t)+k
            xp=l+d*T
            xr=1-(l+d)+d*R
            weights[idx]=w[k]*d
            diag = mass(xp)+mass(xr)
            X[idx, width*i:width*(i+1)] = diag*p.basis(T,R)
            y[idx]=-A-(diag-A)*P(xp)/A
            mp=max(0,xp-u)+max(0,xr-u)
            B[idx, width*i:width*(i+1)] = 2*mp*p.basis(T,R)
            w0[idx]=2*((1-u)-(xp>u))
            w0[idx]+= (2*mp-c*diag)*P(xp)/A
            for j,(l2,d2) in enumerate(zip(p.L,p.D)):
                cuts=[0.,1.]
                if j==i: cuts.append(T)
                for xx in (xp-u,xp+u):
                    if l2 < xx < l2+d2: cuts.append((xx-l2)/d2)
                cuts=sorted(set(cuts))
                for c1,c2 in zip(cuts,cuts[1:]):
                    if c2<=c1: continue
                    v=c1*g+c2*f
                    vr=(1-c1)*g+(1-c2)*f
                    gap=abs(xp-(l2+v*d2))
                    if j==i:
                        gap=d2*(abs(T-c1)*g+abs(T-c2)*f)
                    if j==i+1: gap=d*R+v*d2
                    if j==i-1: gap=d*T+vr*d2
                    ww=h*d2*(c2-c1)*P(gap)
                    X[idx, width*j:width*(j+1)] -= p.basis(v,vr)@ww
                    if gap[m]>u:
                        B[idx,width*j:width*(j+1)]-=2*(p.basis(v,vr)@ww)
                    sing=ww@P(l2+v*d2)/A
                    y[idx]+=sing
                    w0[idx]+=(c-2*(gap[m]>u))*sing
    mask=weights**.2
    D=np.linalg.svd(X*mask[:,None],full_matrices=False)
    U0,S,V=D
    inv=(V.T*(S/(S*S+cutoff**2)))@U0.T
    coef=inv@(y*mask)
    w1=w0+B@coef
    ww=inv@(w1*mask)
    err=(weights@(X@coef-y)**2)**.5,(weights@(X@ww-w1)**2)**.5
    coef=np.stack((coef,ww))
    co=coef.reshape(2,size,-1)
    if np.abs(co).max()>=9000:
        raise ArithmeticError("trial too large")
    return np.rint(co*1e15).astype(np.int64),err
