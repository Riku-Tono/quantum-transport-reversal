"""Ball-arithmetic counterexample to the universal ratio conjecture near beta_*.

Run with python -B generalN/general_coupling/extremal/certify_profile.py.
Only the primitive series calculations from the earlier proof are imported.
"""
from pathlib import Path
from runpy import run_path
from math import comb

source = Path(__file__).resolve().parents[2]/"beta_positivity"/"root"/"certify.py"
lib = run_path(str(source))
A, Q, P, mat, ctx = (lib[name] for name in ("A", "Q", "Series", "arb_mat", "ctx"))
mon, conv, beta, edge, assemble = (lib[name] for name in ("mon", "conv", "beta", "edge", "assemble"))
conv.__globals__["N"] = 640
ctx.dps = 115


def certify(b,J=2,D=8):
    if not 0<b<Q(1,4):
        raise ArithmeticError("Invalid exponent or amplitude")
    r=1-2*b
    t=1-b
    amps=[(Q(1),0),(15*b/(8-b),8),(-24*b/(10-b),10),(10*b/(12-b),12)]
    c=sum(h for h,_ in amps)
    weights=[(h*v*(1 if m==l else 2),m+l) for h,m in amps for v,l in amps if m<=l]
    mass=sum(v/(r+l) for v,l in weights)
    M4=sum(h*v/(1-4*b+l+m) for h,l in weights for v,m in weights)
    parts={}
    for h,m in amps:
        for v,l in amps:
            k=m-l
            if k<0:continue
            for j in range(k//2+1):
                coef=Q(1) if k==0 else Q(k*comb(k-j,j), k-j)
                for g,d in amps:
                    key=(d+k-2*j, t+l+j)
                    parts[key]=parts.get(key,0)+coef*h*v*g/(t+l+j)
    terms=[(A(v),m,q) for (m,q),v in parts.items()]
    def operations(side):
        def w(p=0,u=0):
            return mon(*edge(side,p,u))
        def T(p,u,a):
            return conv(*edge(side,p,u),a)
        degree=sum((A(v/(r+l))*(w(r+l)+w(0,r+l)) for v,l in weights),P())
        g=sum((A(v)*w(l-2*b) for v,l in weights),P())-A(mass)*w()
        def L(p,u):
            return degree*w(p,u)-sum((A(v)*T(p,u,2*b-l) for v,l in weights),P())
        return w,T,L,g

    # Any trial would do. This overdetermined system only generates candidates.
    trial=[(j,0) for j in range(1,D+1)]
    for j in range(1,J+1):
        trial+=[(j*r-1+i,0) for i in range(int(j==1),D+1)]
        trial+=[(0,j*r+1+i) for i in range(D)]
    base=(-2*b,0)
    c0=A(1/mass)
    count=3*len(trial)
    nodes=[(A(j+1)/count)**8 for j in range(count)]
    rows, rhs=[],[]
    for side in (0,1):
        w,T,L,g=operations(side)
        target=g-c0*L(*base)
        cols=[L(*pair) for pair in trial]
        for z in nodes:
            rows.append([col.value(z) for col in cols])
            rhs.append([target.value(z)])
    m=mat(rows).mid()
    mt=m.transpose()
    X=(mt*m).solve(mt*mat(rhs).mid(),algorithm="approx")
    f=[(c0,*base)]+[(h.mid(),*pq) for h,pq in zip(X.entries(),trial)]
    endpoint=sum(h for h,p,u in f if u==0)
    err1=A(mass)*endpoint-sum(h*A(v)*beta(1+p,1+u+l-2*b) for h,p,u in f for v,l in weights)-A(c**2-mass)
    B=A(c)*sum(A(h*v)*beta(t+l,t+m+1) for h,l in amps for v,m in amps)
    D2=I=E=energy=A(0)
    for side in (0,1):
        w,T,L,g=operations(side)
        z=assemble(f,w)
        rz=assemble(f,lambda p,u:w(u,p))
        res=assemble(f,L)-g
        D2+=(res*res).int()
        Trow=sum((h*w(q,m-b) for h,m,q in terms),P())
        I+=(Trow*(z-endpoint*w())).int()
        F=sum((A(h)*w(m-b) for h,m in amps),P())
        erow=sum((A(h*v)*(T(m+1-b,0,b-l)-w(1)*T(m-b,0,b-l)) for h,m in amps for v,l in amps),P())
        E+=(F*erow*(2*z-rz)).int()
        for h,m,q in terms:
            row=T(q,0,b-m)
            def U(Z,rev):
                data=assemble(f,lambda p,u:T(q+u,p,b-m) if rev else T(q+p,u,b-m))
                return (w(q)*Z*(row*Z-data)).int()
            energy+=h*(U(z,False)-U(rz,True))
    H=B+I+E+energy
    eps=abs(D2).abs_upper().sqrt()
    C=A(c**3/t)
    err_end=(abs(err1)+eps*A(M4).sqrt())/A(mass)
    err=C*(err_end/A(t)+4*eps/A(r).sqrt()+eps*(2*A(M4-mass**2).sqrt()+eps))
    enclosure=H+A(0,err)
    K=2*enclosure/A(mass**2)
    print("b",b,"P coefficients",amps,"P(1)",A(c).str(12),"mass",A(mass).str(12))
    print("basis",len(f),"residual L2 <=",eps.str(9),"D(1)",err1.str(10))
    print("B I E -Q",*(a.str(12) for a in (B,I,E,energy)))
    print("H_trial",H.str(14),"error <=",err.str(9),"K",K.str(14))
    print("H lower",enclosure.lower().str(10),"H upper",enclosure.upper().str(10))
    if not (c<Q(11,10) and mass<2 and enclosure<A("-0.00001")):
        raise ArithmeticError("Expected bounds were not certified")
    return K


if __name__=="__main__":
    b=Q(2297,10000)
    certificate=certify(b)
    if not certificate<0:
        raise ArithmeticError("Negative sign not certified")
    print("PASS")
