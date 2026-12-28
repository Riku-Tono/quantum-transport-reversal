"""Basis and triangular cells adapted from ../../ratio_break/upper/clipped.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/".codex_math_dependencies"))
from flint import fmpq as Q,arb as R,arb_poly as Poly,ctx
import json
ctx.prec=180
import argparse
parser=argparse.ArgumentParser()
modes=parser.add_mutually_exclusive_group()
modes.add_argument('--left',action='store_const',dest='name',const='left')
modes.add_argument('--right',action='store_const',dest='name',const='right')
parser.add_argument('--saved',action='store_true')
options=parser.parse_args()
name=options.name
side=name is not None
u0={'left':Q(6661972915,10**10),'right':Q(666197292,10**9),None:Q(6661973,10**7)}[name]
data,dot_data=json.loads(Path(__file__).with_name((name or "trial")+".json").read_text("ascii"))
for table in [data,dot_data]:
    if len(table)!=3 or not all(sum(map(abs,l))<11*10**15 and len(l)==51 and all(type(x) is int for x in l) for l in table):
        raise ValueError("trial")
def make(l):
    a=[R(Q(j,10**15)) for j in l]
    return [Poly(a[:11])] + [Poly(a[k:k+5]) for k in range(11,51,5)]
coefs=list(map(make,data))
b0=Q(229634852894985,10**15)
b=R(b0)
s=2*b
a=1-s
q=1-b
u=R(u0)
l=1-u
h=2*u-1
width=(l,h,l)
C=u**(-b)
C2=C*C
A=C2*(u/a+1-u)
M4=C2*C2*(u/(1-2*s)+1-u)
zero=R(0)
one=R(1)
def fr(t):
    p=t**a
    v=t**(2*a-1)
    return p,v,p*v,p*p*v

def trial(c,x,y,U,V):
    return (c[0](x) + c[1](x)*U[0]+c[2](x)*U[1]+c[3](x)*U[2]+c[4](x)*U[3]
           +c[5](y)*V[0]+c[6](y)*V[1]+c[7](y)*V[2]+c[8](y)*V[3])

dc=list(map(make,dot_data))
r0=-2*C2*l/A
def point(t,r):
    # r=1-t. The outer pieces have equal length and exchange under reflection.
    U,V=fr(t),fr(r)
    X=t*l,l+t*h,u+t*l
    Rv=u+r*l,l+r*h,r*l
    f=X[0]**(-b),X[1]**(-b),C
    g=C,Rv[1]**(-b),Rv[2]**(-b)
    z=[trial(c,t,r,U,V) for c in coefs]
    zr=[trial(c,r,t,V,U) for c in coefs[::-1]]
    z[0]+=f[0]*f[0]/A
    zr[2]+=g[2]*g[2]/A
    hx=X[0]*f[0],X[1]*f[1],X[2]*C
    k=Rv[0]*C,Rv[1]*g[1],Rv[2]*g[2]
    w=[trial(c,t,r,U,V) for c in dc]
    rw=[trial(c,r,t,V,U) for c in dc[::-1]]
    w[0]+=r0*f[0]*f[0]/A
    rw[2]+=r0*g[2]*g[2]/A
    return X,Rv,f,g,z,zr,hx,k,w,rw

def mesh(n,d):
    for i in range(-n,n+1):
        t=(i*d).exp()
        r=1/(1+t)
        x=t*r
        yield x,r,x*r*d

k1=1/q
k2=2/(2-b)
mult1=C*b/((2-b)*q)
mult2=b*u*u/(2-b)
mult3=b*u/q

def Gx(x,y,X,Y,i,j,d,m):
    # p=x <=y=x+d, X=x*F(x), Y=y*F(y)
    if j<2:return X*Y*k1
    if i<2:return m+C*X*(k2*x+d*k1)
    return m+C2*(x*y+mult2+mult3*d)

def G1(x,w,X,i,t):
    # y=1, w=1-x; x-l is zero or positive in the last two pieces
    m=mult1*((h*t if i==1 else h+l*t)**(2-b)) if i>0 else zero
    return Gx(x,one,X,C,i,2,w,m)

def build_dist(t,r,d,D,y,ry):
    # d = y-t, D=1-d. Complementary arguments evaluate both F and P_d.
    aa=l*d
    ab=h+l*D
    bb=h*d
    ba=l+h*D
    cc=l*r+h*y
    cd=l*t+h*ry
    ee=h*r+l*y
    ef=h*t+l*ry
    def pair(x,v):
        f=x**(-b)
        g=v**(-b)
        return (x,f*f,f,x*f,mult1*v*v*g,v*g*u*C/q),(v,g*g,g,v*g,mult1*x*x*f,x*f*u*C/q)
    da,xa=pair(aa,ab)
    db,_=pair(bb,ba)
    dc,xc=pair(cc,cd)
    de,xe=pair(ee,ef)
    return ((da,dc,(u+aa,C2,C,(u+aa)*C,zero,zero)),
            (xe,db,de),
            (xa,xc,da))

def degree(x,i):
    if i<2:return x**a/a
    return C2*(u/a+(x-u))
