"""Rigorous evaluation of the clipped profile. See README.md for constants."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/".codex_math_dependencies"))
from flint import fmpq as Q,arb as R,arb_poly as Poly,ctx
ctx.prec=154
data=[
    [1292679363803,626859491825,-59492233102,43495740721,-8217662405,2581872756,-599592220,186362700080,237119248740,19942256856,-2583722592978,-572961781397,188920948186,-292363274221,-275015755029,-114994654913,21631347,10023444754,32940734557,-36873,-1999492589,11580392724,-54858643,-10626572737,-46824119252],
    [-542711706664,-332340593370,10648033759,125302020976,78442002660,-36911711612,9340553346,739093796,553067863358,-98386139306,-1159747,-81086676370,521692533827,-1912004654,-654724227222,-386463306973,-383133253,-239394069876,-28521453210,624045,39844295732,-160632290477,983319890,323008899066,176203246752],
    [-749967654152,-303493508029,64906194965,24099553122,2242101962,-1162788055,301372979,289191,40452816303,-33320340154,-4698,912381911,48625638255,1249381,44749791839,-30648214876,5480642,19167292383,-15501307666,-4570,-1357246441,-79088569006,-15937287,-35732654469,27185329611]
]
sharp = "--sharp" in sys.argv[1:]
if sharp:
    data=[
        [1292666940765,626854517706,-59491083249,43495904614,-8217674555,2581874871,-599592386,186362819361,237118153631,19941835666,-2583702528423,-572959126363,188921037054,-292363132151,-275014339312,-114994511581,21631408,10023743513,32940844093,-36873,-1999512676,11579288343,-54859193,-10627029368,-46824127781],
        [-542705813805,-332337384563,10648375070,125303016703,78441820376,-36911638879,9340537473,739088593,553064305967,-98387262553,-1159744,-81086268661,521690228733,-1912004265,-654720949311,-386462747177,-383130526,-239392371999,-28520920506,624043,39844092222,-160631066419,983319557,323007376992,176202828828],
        [-749961126335,-303491220019,64905459611,24099597754,2242093645,-1162784881,301372199,289259,40453127864,-33320264744,-4698,912366913,48625150039,1249206,44749428343,-30648202490,5480526,19166976848,-15501356352,-4570,-1357227910,-79087547375,-15937089,-35732289219,27185328674],
    ]
if len(data)!=3 or not all(sum(map(abs,l))<7*10**12 and len(l)==25 for l in data):
    raise ValueError("trial")
def make(l):
    a=[R(Q(j,10**12)) for j in l]
    return [Poly(a[:7])] + [Poly(a[k:k+3]) for k in range(7,25,3)]
coefs=list(map(make,data))
b0=Q(22963486,10**8) if sharp else Q(229635,10**6)
b=R(b0)
s=2*b
a=1-s
q=1-b
u=R(2)/3
C=u**(-b)
C2=C*C
A=C2*(u/a+1-u)
M4=C2*C2*(u/(1-2*s)+1-u)
zero=R(0)
one=R(1)
def fr(t):
    p=t**a
    v=t**(2*a-1)
    return p,v,p*v

def trial(c,x,y,U,V):
    return (c[0](x) + c[1](x)*U[0]+c[2](x)*U[1]+c[3](x)*U[2]
           +c[4](y)*V[0]+c[5](y)*V[1]+c[6](y)*V[2])

def point(t,r):
    # Lists for x=(i+t)/3 and xr=1-x. t+r=1, both computed without subtraction.
    U,V=fr(t),fr(r)
    X=t/3,(t+1)/3,(t+2)/3
    Rv=(r+2)/3,(r+1)/3,r/3
    f=X[0]**(-b),X[1]**(-b),C
    g=C,Rv[1]**(-b),Rv[2]**(-b)
    z=[trial(c,t,r,U,V) for c in coefs]
    zr=[trial(c,r,t,V,U) for c in coefs[::-1]]
    z[0]+=f[0]*f[0]/A
    zr[2]+=g[2]*g[2]/A
    h=X[0]*f[0],X[1]*f[1],X[2]*C
    k=Rv[0]*C,Rv[1]*g[1],Rv[2]*g[2]
    return X,Rv,f,g,z,zr,h,k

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

def G1(x,w,X,i):
    # y=1, w=1-x
    m=mult1*(x-one/3)**(2-b) if i>0 else zero
    return Gx(x,one,X,C,i,2,w,m)

def build_dist(d,D):
    # d=(1-t)*v, D=t+(1-t)*(1-v) exactly 1-d
    dl=[(1+D)/3,D/3,d/3,(1+d)/3,(2+d)/3]
    sl=[d/3,(1+d)/3,(1+D)/3,D/3]
    F=[e**(-b) for e in dl[:4]]+[C]
    v=[mult1*e**(2-b) for e in sl]+[zero]
    return [(x,f*f,f,x*f*(1 if l>=2 else -1),m) for l,(x,f,m) in enumerate(zip(dl,F,v))]

def inner(t,r,X,rule):
    xx,rx,fx,gx,zx,zrx,hx,kx=X
    Z=[zero]*6
    J=[zero]*6
    W=[zero]*6
    for v,w,p in rule:
        d=r*v
        yy,ry,fy,gy,zy,zry,hy,ky=point(t+d,r*w)
        tab=build_dist(d,t+r*w)
        for i in range(3):
            for j in range(3):
                dist,ks,fd,ef,m=tab[j-i+2]
                if j>=i:
                    g1=Gx(xx[i],yy[j],hx[i],hy[j],i,j,dist,m)
                    g2=Gx(ry[j],rx[i],ky[j],kx[i],2-j,2-i,dist,m)
                else:
                    g1=Gx(yy[j],xx[i],hy[j],hx[i],j,i,dist,m)
                    g2=Gx(rx[i],ry[j],kx[i],ky[j],2-i,2-j,dist,m)
                wj=p*fd*(g2-g1)
                W[i]+=wj*(zx[i]-zy[j])
                W[5-i]-=wj*(zrx[i]-zry[j])
                jj=p*ef
                J[i]+=jj*fy[j]
                J[5-i]-=jj*gy[j]
                kd=p*ks
                Z[i]+=kd*zy[j]
                Z[5-i]+=kd*zry[j]
    return [[a*r/3 for a in v] for v in (Z,J,W)]

def degree(x,i):
    if i<2:return x**a/a
    return C2*(u/a+(x-u))

def calculate(n=530,m=245,coarse=False,progress=False):
    # Both orientations of the triangular cell. Store integrals indexed by outer node.
    from time import perf_counter
    now=perf_counter()
    outer=list(mesh(n,R(Q(19,100)) if not coarse else R(4)/n))
    rule=list(mesh(m,R(Q(3,10)) if not coarse else R(4)/m))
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
            D2+=p/3*residual**2
            B+=p/6*C*fx[i]*gx[i]
            tx=gx[i]*G1(xx[i],rx[i],hx[i],i)
            T+=p/3*tx*(zx[i]-z_end)
            E+=p/3*fx[i]*j*(2*zx[i]-zrx[i])
            W+=p/3*zx[i]*w
            I+=p/3*tx
    # Add omitted singular term in W via exact integration of x^{-2s}.
    corr=1/(1-2*s)-sum(p/3*sum(x**(-2*s) for x in v[0][0]) for (_,_,p),v in zip(outer,values))
    W+=I*corr/(A*A)
    # x=1, y=(j+t)/3
    for t,r,p in rule:
        X=point(t,r)
        end-=p/3*sum(y*gr*gr for y,gr in zip(X[4],X[3]))
    H=B+T+E-W
    for k,v in zip(("D2","D1","B","T","E","W","mass term","H","K"),
        (D2,end,B,T,E,W,corr,H,2*H/(A*A))):
        print(k,v.str(17))
    print("seconds",round(perf_counter()-now,3))
    return D2,end,H

if __name__=="__main__":
    calculate(progress=True)
