"""Exploratory quadrature, not a certificate. Writes exploration.csv when run."""
import csv
from pathlib import Path
from math import comb
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np


def clipped(m,b,u,v=1.):
    C=(v/u)**b
    def f(y):
        return np.minimum(y,u)**(-b)*np.maximum(y/v,1)**(-b)
    def integral(k):
        e=1-k*b
        return (u**e+C**k*(1-v**e))/e + (v-u)*u**(-k*b)
    def G(d,p):
        # ∫_0^p (2a+d) f(a)f(a+d) da
        U=u**(-b)
        def val(y):
            return y**(1-b)
        def base(y):
            return (y*(y+d))**(1-b)/(1-b)
        def left(y):
            return 2*y**(2-b)/(2-b) + d*val(y)/(1-b)
        def right(y):
            return 2*(y+d)**(2-b)/(2-b) - d*val(y+d)/(1-b)
        A=np.clip(u-d,0,p);B=np.clip(v-d,0,p)
        P=np.minimum(u,p);Q=np.minimum(v,p)
        M=np.minimum(P,B);N=np.maximum(P,B)
        g=base(A)
        g+=U*(left(M)-left(A))
        g+=C*(base(P)-base(M))
        g+=U**2*(B-P)*(B+P+d)*(B>P)
        g+=C*U*(right(Q)-right(N))
        return g+C**2*(base(p)-base(Q))
    return approximate(m,f,integral,G)


def polynomial(m,b,coefs):
    t=1-b
    def f(y):
        return y**(-b)*np.polynomial.polynomial.polyval(y*y,coefs)
    def integral(j):
        return sum(c/(1-j*b+2*i) for i,c in enumerate(np.polynomial.polynomial.polypow(coefs,j)))
    terms={}
    for i,c0 in enumerate(coefs):
        for j,c1 in enumerate(coefs[:i+1]):
            L=2*(i-j)
            if not c0*c1:continue
            for a in range(L//2+1):
                h=1 if L==0 else comb(L-a,a)*L//(L-a)
                key=(2*j+a,L-2*a)
                terms[key]=terms.get(key,0)+h*c0*c1
    def G(d,p):
        v=p*(p+d)
        return sum(c*d**l*v**(t+j)/(t+j) for (j,l),c in terms.items())
    return approximate(m,f,integral,G)


def approximate(m,f,integral,G):
    A=integral(2)
    g,w=np.polynomial.legendre.leggauss(m)
    r=3
    l=.5*((1+g)/2)**r
    w0=.25*r*((1+g)/2)**(r-1)*w
    w=np.r_[w0,w0[::-1]]
    x=np.r_[l,1-l[::-1]]
    X=x[:,None]
    Y=x[None,:]
    dx=np.abs(X-Y)
    d=dx+np.eye(len(w))
    ft=f(x)
    L=-f(d)**2*w
    M=L-np.diag(L.sum(1))+w
    z=np.linalg.solve(M,ft**2 - (w@ft**2))
    z1=(f(1.)**2-A+(w*ft**2)@z[::-1])/A
    W=f(d)*(G(d,1-np.maximum(X,Y))-G(d,np.minimum(X,Y)))
    B=.5*f(1.)*(w@(ft*ft[::-1]))
    T=f(x[::-1])*G(x[::-1],x)
    I=w@(T*(z-z1))
    E=dx*f(d)*np.outer(ft,ft)
    y=(2*z-z[::-1])
    J=w@np.triu(E*(y[:,None]-y))@w
    Q=.5*w@(W*(z[:,None]-z)**2)@w
    q0=w@(f(x)*G(x,1-x))
    Q+=q0/A**2*(integral(4)-w@ft**4)
    K=2*(B+I+J-Q)/A**2
    return K
def transition(m,r,b):
    return [1]+[0 if j<r else (-1)**(j-r)*comb(m,j)*comb(j-1,r-1)*b/(2*j-b) for j in range(1,m+1)]



def main():
    with Path(__file__).with_name("exploration.csv").open("w",encoding="utf-8",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(["family","b","u","v","M","R","nodes","K_approx"])
        for b in (.1,.2,.225,.2296,.22965,.2297,.2298):
            for m in (48,96):
                for u,v in ((1,1),(.5,1),(.6,1),(.67,1),(.7,1),(.8,1),(.9,1),(.2,.8),(.5,.8)):
                    writer.writerow(["clipped",b,u,v,"","",2*m,clipped(m,b,u,v)])
                for M,R in ((3,3),(5,4),(6,4),(8,5)):
                    writer.writerow(["polynomial",b,"","",M,R,2*m,polynomial(m,b,transition(M,R,b))])
        for m in (72,128,160):
            b=.2297
            writer.writerow(["polynomial",b,"","",6,4,2*m,polynomial(m,b,transition(6,4,b))])
    print("exploration.csv written")


if __name__=="__main__":
    main()
