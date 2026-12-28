"""Numerical search only. This quadrature is not used in the proof."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"

from pathlib import Path
from functools import lru_cache
import csv
import numpy as np


@lru_cache(None)
def rule(m):
    x,w=np.polynomial.legendre.leggauss(m)
    return (x+1)/2,w/2


def clipped(b,u,m=80):
    g,w=rule(m)
    r,q=1-u,1-b
    l=np.r_[r*g**3,r+(.5-r)*g]
    w=np.r_[3*r*g*g*w,(.5-r)*w]
    x=np.r_[l,1-l[::-1]]
    w=np.r_[w,w[::-1]]
    c=u**(-b)
    def F(t):
        return np.minimum(t,u)**(-b)
    def mass(j):
        return c**j*(u/(1-j*b)+r)
    def G(d,p):
        # ∫_0^p (2a+d) F(a) F(a+d) da
        part=c*np.maximum(u-d,0)**(2-b)*b/(q*(2-b))
        return np.where(p+d<=u,(p*(p+d))**q/q,part+
                        np.where(p<=u,c*p**q*(2*p/(2-b)+d/q),
                                 c*c*(p*(p+d)+b*u*u/(2-b)+b*u*d/q)))
    X,Y=x[:,None],x[None,:]
    dx=np.abs(X-Y)
    d=dx+np.eye(len(x))
    f=F(x)
    L=-F(d)**2*w
    A=mass(2)
    z=np.linalg.solve(L-np.diag(L.sum(1))+w,f**2-w@f**2)
    end=(c*c-A+(w*f*f)@z[::-1])/A
    T=F(x[::-1])*G(x[::-1],x)
    I=(w*T)@(z-end)
    B=.5*c*(w@(f*f[::-1]))
    E=dx*F(d)*np.outer(f,f)
    y=2*z-z[::-1]
    J=w@np.triu(E*(y[:,None]-y))@w
    W=F(d)*(G(d,1-np.maximum(X,Y))-G(d,np.minimum(X,Y)))
    Q=.5*w@(W*(z[:,None]-z)**2)@w
    Q+=(w@(f*G(x,1-x)))/A**2*(mass(4)-w@f**4)
    return 2*(B+I+J-Q)/A**2


def main():
    with Path(__file__).with_name("plateau.csv").open("w",encoding="utf-8",newline="") as out:
        csvout=csv.writer(out,lineterminator="\n")
        csvout.writerow(["b","cutoff","nodes","K_approx"])
        for m in [36,72,144]:
            for b in [.229634,.229635,.22964]:
                vals=[]
                for u in [.65,.66,.663,.664,.665,.666,2/3,.667,.668,.67,.68]:
                    k=clipped(b,u,m)
                    vals.append((float(k),u))
                    csvout.writerow([b,u,4*m,float(k)])
                print(b,4*m,min(vals),flush=True)


if __name__=="__main__":
    main()
