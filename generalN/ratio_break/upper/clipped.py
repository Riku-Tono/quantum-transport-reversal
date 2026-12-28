"""Rigorous evaluation of the clipped profile. See README.md for constants."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/".codex_math_dependencies"))
from flint import fmpq as Q,arb as R,arb_poly as Poly,ctx
import json
ctx.prec=188
import argparse
parser=argparse.ArgumentParser(description=__doc__)
options=parser.add_mutually_exclusive_group()
for i,name in enumerate(("reference","left","right"),1):
    options.add_argument("--"+name,action="store_const",const=i,dest="index")
index=parser.parse_args().index or 0
reference=index>0
data=json.loads(Path(__file__).with_name("trial%d.json"%index).read_text("ascii"))
if len(data)!=3 or not all(sum(map(abs,l))<10**17 and len(l)==61 and all(type(x) is int for x in l) for l in data):
    raise ValueError("trial")
def make(l):
    a=[R(Q(j,10**16)) for j in l]
    return [Poly(a[:13])] + [Poly(a[k:k+6]) for k in range(13,61,6)]
coefs=list(map(make,data))
b0=Q(229634852896,10**12)
b=R(b0)
s=2*b
a=1-s
q=1-b
u0=(Q(6661973,10**7),Q(2,3),Q(666179,10**6),Q(666216,10**6))[index]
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
    return X,Rv,f,g,z,zr,hx,k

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
        return (x,f*f,f,x*f,mult1*v*v*g),(v,g*g,g,v*g,mult1*x*x*f)
    da,xa=pair(aa,ab)
    db,_=pair(bb,ba)
    dc,xc=pair(cc,cd)
    de,xe=pair(ee,ef)
    return ((da,dc,(u+aa,C2,C,(u+aa)*C,zero)),
            (xe,db,de),
            (xa,xc,da))

def inner(t,r,X,rule):
    xx,rx,fx,gx,zx,zrx,hx,kx=X
    Z=[zero]*6
    J=[zero]*6
    W=[zero]*6
    for v,w,p in rule:
        d=r*v
        yy,ry,fy,gy,zy,zry,hy,ky=point(t+d,r*w)
        tab=build_dist(t,r,d,t+r*w,t+d,r*w)
        for i in range(3):
            for j in range(3):
                dist,ks,fd,ef,m=tab[i][j]
                if j>=i:
                    g1=Gx(xx[i],yy[j],hx[i],hy[j],i,j,dist,m)
                    g2=Gx(ry[j],rx[i],ky[j],kx[i],2-j,2-i,dist,m)
                else:
                    g1=Gx(yy[j],xx[i],hy[j],hx[i],j,i,dist,m)
                    g2=Gx(rx[i],ry[j],kx[i],ky[j],2-i,2-j,dist,m)
                pw=p*width[j]
                wj=pw*fd*(g2-g1)
                W[i]+=wj*(zx[i]-zy[j])
                W[5-i]-=wj*(zrx[i]-zry[j])
                jj=pw*ef if j>=i else -pw*ef
                J[i]+=jj*fy[j]
                J[5-i]-=jj*gy[j]
                kd=pw*ks
                Z[i]+=kd*zy[j]
                Z[5-i]+=kd*zry[j]
    return [[a*r for a in v] for v in (Z,J,W)]

def degree(x,i):
    if i<2:return x**a/a
    return C2*(u/a+(x-u))

outer_step=R(Q(135,1000))
inner_step=R(Q(225,1000))
outer_n=1000
inner_n=400

def calculate(progress=False):
    from time import perf_counter
    now=perf_counter()
    outer=list(mesh(outer_n,outer_step))
    rule=list(mesh(inner_n,inner_step))
    z_end=trial(coefs[2],one,zero,fr(one),fr(zero))
    end=A*z_end-C2+A
    values=[]
    for k,(t,r,p) in enumerate(outer):
        X=point(t,r)
        values.append((X,inner(t,r,X,rule)))
        if progress and k%50==0:print(k,round(perf_counter()-now,3),flush=True)
    D2=B=T=E=W=I=zero
    for k,(t,r,p) in enumerate(outer):
        X,rows=values[k]
        xx,rx,fx,gx,zx,zrx,hx,kx=X
        for i in range(3):
            z,j,w=(a[i]+b1[i+3] for a,b1 in zip(rows,values[-1-k][1]))
            diag=degree(xx[i],i)+degree(rx[i],2-i)
            residual=diag*zx[i]-z+A-fx[i]*fx[i]
            D2+=p*width[i]*residual**2
            B+=p*width[i]/2*C*fx[i]*gx[i]
            tx=gx[i]*G1(xx[i],rx[i],hx[i],i,t)
            T+=p*width[i]*tx*(zx[i]-z_end)
            E+=p*width[i]*fx[i]*j*(2*zx[i]-zrx[i])
            W+=p*width[i]*zx[i]*w
            I+=p*width[i]*tx
    # Add omitted singular term in W via exact integration of x^{-2s}.
    corr=1/(1-2*s)-sum(p*sum(w*x**(-2*s) for w,x in zip(width,v[0][0])) for (_,_,p),v in zip(outer,values))
    W+=I*corr/(A*A)
    # x=1, y in one of three pieces
    for t,r,p in rule:
        X=point(t,r)
        end-=p*sum(w*y*gr*gr for w,y,gr in zip(width,X[4],X[3]))
    H=B+T+E-W
    for k,v in zip(("D2","D1","B","T","E","W","mass term","H","K"),
        (D2,end,B,T,E,W,corr,H,2*H/(A*A))):
        print(k,v.str(17))
    print("seconds",round(perf_counter()-now,3))
    return D2,end,H
