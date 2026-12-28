"""Convolution reduction for an even polynomial multiplier."""
from pathlib import Path
from runpy import run_path
from math import comb
from functools import lru_cache
import sys
core = run_path(str(Path(__file__).resolve().parents[2]/"beta_positivity"/"root"/"certify.py"))
A,Q,S,mat,ctx = (core[key] for key in ("A","Q","Series","arb_mat","ctx"))
mon,conv,beta = (core[key] for key in ("mon","conv","beta"))
from flint import arb_poly as Poly,fmpq_poly as Rat


def transition(p,q,values,b):
    v=Rat(list(map(int,values)))
    g=(Rat([0,1])**p * Rat([1,-1])**q * v**2).integral()
    g=g/g(1)
    P=Rat([Q(1)]+[b*g[i]/(2*i-b) for i in range(1,len(g))])(Rat([0,0,1]))
    return P


def columns(p):
    # p(x-y) by ascending powers of y.
    return [Rat([(-1)**j*comb(l,j)*p[l] for l in range(j,len(p))])
            for j in range(len(p))]


def weight(P,t):
    # R satisfies (x+y)tR + xy*(d_x+d_y)R=(x+y)P(x)P(y)
    m=P.degree()
    R=[]
    for j in range(2*m+1):
        R.append(Rat([(P[i]*P[j]+(P[i+1]*P[j-1]-(t+i+1)*R[j-1][i+1] if j else 0))/(t+j)
                      for i in range(2*m+1-j)]))
    if not all(p[i]==R[i][j] for j,p in enumerate(R) for i in range(2*m+1)):
        raise ArithmeticError("R asymmetry")
    out=[Rat() for _ in range(3*m+1)]
    for l,u in enumerate(columns(P)):
        for i,v in enumerate(R):
            out[l+i] += u*v
    return out


def conv_y(u,v):
    out=[Poly() for _ in range(len(u)+len(v)-1)]
    for j,y in enumerate(v):
        if y.is_zero():continue
        for i,x in enumerate(u):
            out[i+j] += x*y
    return out


@lru_cache(None)
def recurrence(p,u,s,j):
    # T_j = C_j(x)*T0 + D_j(x)*T1
    if j<=1:
        return (Poly([1-j]), Poly([j]))
    L=recurrence(p,u,s,j-1)
    M=recurrence(p,u,s,j-2)
    a=Poly([A(p+j-s), A(p+u+j)])
    b=A(p+j-1)
    c=A(1/(p+u+j+1-s))
    return tuple(c*(a*x-b*y.left_shift(1)) for x,y in zip(L,M))


def reduce_kernel(cols,p,u,s,shift=0):
    U,V=Poly(),Poly()
    for j,h in enumerate(cols):
        R,T=recurrence(p,u,s,j+shift)
        U+=h*R
        V+=h*T
    return U,V


def mono(side,p,u):
    return mon(u,p) if side else mon(p,u)


def pair(side,p,u,s):
    if side:
        return conv(u,p,s),conv(u,p+1,s)
    return conv(p,u,s),conv(p+1,u,s)


def local(side,P):
    return P(Poly([1,-Q(1,2)] if side else [0,Q(1,2)]))


def times(side,P,series):
    h=local(side,P)
    return S({Q(0):h})*series


def integrate_y(side,cols,p,u,s):
    ab=pair(side,p,u,s)
    cd=reduce_kernel(cols,p,u,s)
    return times(side,cd[0],ab[0])+times(side,cd[1],ab[1])


def evaluate_fit(z,f):
    return [f.value(x) for x in z]


def fit(b,P,A0,D=14,J=2):
    s=2*b
    r=1-s
    base=[(-s,Q(0))]
    classes=[(Q(0),Q(0),range(1,D+1))]
    for j in range(1,J+1):
        classes.append((j*r-1,Q(0),range(int(j==1),D+1)))
        classes.append((Q(0),j*r+1,range(D)))
    bb=P**2
    cols=list(map(Poly,columns(bb)))
    degree=Poly([A(bb[i]/(i+r)) for i in range(len(bb))])
    g=Poly(bb)
    m=sum(len(a) for p,u,a in classes)
    z=[(A(i+1)/(2*m))**5 for i in range(2*m)]
    X,Y=[],[]
    for side in (0,1):
        x=[1-v/2 if side else v/2 for v in z]
        xx=[1-v for v in x]
        diag=[u*v**A(r)+a*c**A(r) for u,v,a,c in zip(degree.evaluate(x),x,degree.evaluate(xx),xx)]
        rhs=[u*v**A(-s)-A(A0) for u,v in zip(g.evaluate(x),x)]
        cols_list=[]
        for p,u,I in [(*base[0],[0])]+classes:
            T0,T1=(evaluate_fit(z,F) for F in pair(side,p,u,s))
            B=[di*a**A(p)*c**A(u) for di,a,c in zip(diag,x,xx)]
            for i in I:
                h,j=reduce_kernel(cols,p,u,s,i)
                col=[f*v**i-y0*t0-y1*t1 for f,v,y0,y1,t0,t1 in zip(B,x,h.evaluate(x),j.evaluate(x),T0,T1)]
                if i==0 and p==-s:
                    rhs=[f-h0/A(A0) for f,h0 in zip(rhs,col)]
                else:
                    cols_list.append(col)
        X.extend(list(row) for row in zip(*cols_list))
        Y.extend([a] for a in rhs)
    M=mat(X).mid()
    Mt=M.transpose()
    V=(Mt*M).solve(Mt*mat(Y).mid(),algorithm="approx")
    h=iter(V.entries())
    return [(p,u,Poly(([A(1/A0)] if p==-s else [A(0)]*I.start)+[next(h).mid() for _ in I]))
            for p,u,I in classes]


def test(b,P,D=14,J=2,dps=180):
    ctx.dps=dps
    conv.__globals__["N"]=dps*5
    r,t=1-2*b,1-b
    s=2*b
    c=P(1)
    def moment(k):
        p=P**k
        return sum(x/(1+j-k*b) for j,x in enumerate(p))
    A0=moment(2)
    M4=moment(4)
    print("b",b,"degree",P.degree(),"c",A(c).str(11),"A",A(A0).str(11),flush=True)
    trial=fit(b,P,A0,D,J)
    print("fit done",flush=True)
    # use coefficients directly at the endpoint
    endpoint=sum(Y(1) for p,u,Y in trial if u==0)
    bb=P**2
    deg=Poly([A(bb[i]/(i+r)) for i in range(len(bb))])
    kcols=list(map(Poly,columns(bb)))
    ecol=list(map(Poly,columns(P)))
    Hcols=weight(P,t)
    Trow=Poly(sum(Hcols,Rat()))
    Hcols=list(map(Poly,Hcols))
    x=Poly([0,1])
    Aend=Ejump=D2=Ti=E=Qval=A(0)
    for side in (0,1):
        def term(p=0,u=0,coeff=Poly([1])):
            return times(side,coeff,mono(side,p,u))
        M=term(r,0,deg)+term(0,r,deg(1-x))
        z=sum((term(p,u,Y) for p,u,Y in trial),S())
        zr=sum((term(u,p,Y(1-x)) for p,u,Y in trial),S())
        Kz=sum((integrate_y(side,conv_y(kcols,Y),p,u,s) for p,u,Y in trial),S())
        diff=M*z-Kz-term(-s,0,Poly(bb))+A(A0)*term()
        D2+=(diff*diff).int()
        Aend+=(term(0,-s,Poly(bb)(1-x))*z).int()
        Ejump+=A(c)*term(-b,t,Poly(P)*Poly(P)(1-x)).int()
        Ti+=(term(t,-b,Trow)*(z-endpoint*term())).int()
        # d F(d), with the signed row (y-x)F(|x-y|).
        Ka=conv_y(ecol,Poly(P))
        signed=integrate_y(side,[Poly()]+Ka,-b,Q(0),b)-times(side,x,integrate_y(side,Ka,-b,Q(0),b))
        E+=(term(-b,0,Poly(P))*signed*(2*z-zr)).int()
        Tq=integrate_y(side,Hcols,t,Q(0),b)
        def U(Z,rev):
            def part(p,u,Y):
                if rev:
                    p,u,Y=u,p,Y(1-x)
                return integrate_y(side,conv_y(Hcols,Y),p+t,u,b)
            Kz=sum((part(p,u,Y) for p,u,Y in trial),S())
            return (term(t)*Z*(Z*Tq-Kz)).int()
        Qval+=U(z,False)-U(zr,True)
    D1=A(A0)*endpoint-Aend-A(c*c-A0)
    epsilon=abs(D2).abs_upper().sqrt()
    const=A(c**3/t)
    err=const*((abs(D1)+epsilon*A(M4).sqrt())/A(A0*t)+4*epsilon/A(r).sqrt()+epsilon*(2*A(M4-A0**2).sqrt()+epsilon))
    H=Ejump+Ti+E+Qval
    enclosure=H+A(0,err)
    K=2*enclosure/A(A0**2)
    print("residual",epsilon.str(8),"D1",D1.str(8))
    print("B I E -Q",*[h.str(13) for h in (Ejump,Ti,E,Qval)])
    print("H",H.str(13),"error",err.str(8),"K",K.str(10),flush=True)
    return enclosure,K

if __name__=="__main__":
    b=Q(2297,10000)
    test(b,transition(3,2,[1],b),D=8,dps=115)
