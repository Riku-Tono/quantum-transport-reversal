"""Rigorous evaluation of the clipped profile. See README.md for constants."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/".codex_math_dependencies"))
from flint import fmpq as Q,arb as R,arb_poly as Poly,ctx
import json
ctx.prec=210
data=json.loads(Path(__file__).with_name("trial.json").read_text("ascii"))
if len(data)!=3 or not all(sum(map(abs,l))<10**19 and len(l)==71 and all(type(x) is int for x in l) for l in data):
    raise ValueError("trial")
def make(l):
    a=[R(Q(j,10**18)) for j in l]
    return [Poly(a[:15])] + [Poly(a[k:k+7]) for k in range(15,71,7)]
coefs=list(map(make,data))
b0=Q(22963485289499074,10**17)
b=R(b0)
s=2*b
a=1-s
q=1-b
u0=Q(66619729175,10**11)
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

la=json.loads(Path(__file__).with_name("adj.json").read_text("ascii"))
if len(la)!=3 or not all(sum(map(abs,l))<23*10**16 and len(l)==97 and all(type(x) is int for x in l) for l in la):
    raise ValueError("adjoint")
def make_adjoint(l):
    a=[R(Q(j,10**16)) for j in l]
    return [Poly(a[:13])]+[Poly(a[k:k+6]) for k in range(13,97,6)]
adjcoefs=list(map(make_adjoint,la))
I0=R(Q(109895134,10**8))
J0=C2*((1-u*u)/2+u*u/(2-s))
def adjoint(t,r,X):
    xx,rx,fx,gx=X[:4]
    def extended(t):
        p=fr(t)
        return list(p)+[t**q,t**(1-3*b),t**(2-5*b)]
    z,y=extended(t),extended(r)
    result=[c[0](t)+sum(f(t)*p for f,p in zip(c[1:8],z))+sum(f(r)*p for f,p in zip(c[8:],y)) for c in adjcoefs]
    result[0]+=2*fx[0]*(J0-I0*fx[0]/A)/A
    result[2]+=gx[2]*(J0-I0*gx[2]/A)/A
    return result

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

outer_step=R(Q(140,1000))
inner_step=R(Q(172,1000))
outer_n=1390
inner_n=700

def evaluate(index,parts,progress=False):
    """Part index takes paired positive and negative nodes, 0 in the first part."""
    from time import perf_counter
    start=perf_counter()
    if not 0<=index<parts:
        raise ValueError("part index")
    outer=[z for k,z in enumerate(mesh(outer_n,outer_step),-outer_n) if abs(k)%parts==index]
    rule=list(mesh(inner_n,inner_step))
    zend=trial(coefs[2],one,zero,fr(one),fr(zero))
    D2=B=T=E=W=I=X2=Hcorr=zero
    for k in range((len(outer)+1)//2):
        # Both points needed for either inner integral.
        pair=[k,len(outer)-1-k]
        if pair[0]==pair[1]:pair.pop()
        rows=[]
        for m in pair:
            t,r,p=outer[m]
            X=point(t,r)
            rows.append((X,inner(t,r,X,rule)))
        for zidx,m in enumerate(pair):
            t,r,p=outer[m]
            (xx,rx,fx,gx,zx,zrx,hx,kx),rs=rows[zidx]
            lam=adjoint(t,r,rows[zidx][0])
            for i in range(3):
                z,j,w=(a[i]+b1[i+3] for a,b1 in zip(rs,rows[-1-zidx][1]))
                diag=degree(xx[i],i)+degree(rx[i],2-i)
                residual=diag*zx[i]-z+A-fx[i]*fx[i]
                wt=p*width[i]
                D2+=wt*residual**2
                Hcorr+=wt*lam[i]*residual
                B+=wt/2*C*fx[i]*gx[i]
                tx=gx[i]*G1(xx[i],rx[i],hx[i],i,t)
                T+=wt*tx*(zx[i]-zend)
                E+=wt*fx[i]*j*(2*zx[i]-zrx[i])
                W+=wt*zx[i]*w
                I+=wt*tx
                X2+=wt*xx[i]**(-2*s)
        if progress and k%25==0:
            print("part",index,"pairs",k,"elapsed",round(perf_counter()-start,1),file=sys.stderr,flush=True)
    values=[D2,B,T,E,W,I,X2,Hcorr]
    payload=json.dumps(dict(index=index,parts=parts,nodes=len(outer),b=str(b0),u=str(u0),
                            values=[v.str(36) for v in values]))
    print(payload)
    if progress:print("elapsed",round(perf_counter()-start,1),file=sys.stderr,flush=True)
    return payload

def endpoint():
    zend=trial(coefs[2],one,zero,fr(one),fr(zero))
    val=A*zend-C2+A
    for t,r,p in mesh(inner_n,inner_step):
        X=point(t,r)
        val-=p*sum(w*y*gr*gr for w,y,gr in zip(width,X[4],X[3]))
    return val

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=[0,1])
    parser.add_argument("--save",action="store_true",help="write the printed data beside this file")
    options=parser.parse_args()
    payload=evaluate(options.part,2,True)
    if options.save:
        Path(__file__).with_name(f"part{options.part}.json").write_text(payload+"\n",encoding="ascii")
