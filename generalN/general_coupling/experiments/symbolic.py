"""Small-size identities by exact determinants. Save small N expressions."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / ".codex_math_dependencies"))
import sympy as sp
from flint import fmpz_mpoly_ctx
from couplings import fmpq, exact
import csv

HERE=Path(__file__).resolve().parent

def polynomial(n):
    """Return P,D for c_N=2P/D; det grounded Laplacian used for denominator."""
    y=sp.symbols("x2:"+str(n+1))
    f=(0,1)+y
    b=[f[n-i] for i in range(n)]
    L=sp.Matrix(n-1,n-1,lambda i,j:
        sum(f[abs(i-l)]**2 for l in range(n)) if i==j else -f[abs(i-j)]**2)
    D=L.det()
    R=sum(t*t for t in b)
    rhs=sp.Matrix([[int(i==0)*R-b[i]**2,R-n*b[i]**2] for i in range(n-1)])
    M=(L.adjugate()*rhs).col_join(sp.zeros(1,2))
    p=0
    for i in range(n):
        for j in range(i+1,n):
            W=sum((2*l-i-j)*f[abs(i-l)]*f[abs(l-j)] for l in range(n))
            U,V=M[i,0]-M[j,0],M[i,1]-M[j,1]
            p+=f[j-i]*(W*U*V+D*(j-i)*b[i]*b[j]*(V+n*U))
    return y,sp.Poly(p,*y),R,D

def transform(y,p):
    ctx=fmpz_mpoly_ctx.get(tuple("h"+str(i+2) for i in range(len(y))))
    z=ctx.gens()
    deg=p.total_degree()
    one=0*z[0]+1
    q=0*one
    carry=[one]
    for t in z[::-1]:
        carry.insert(0,carry[0]+t)
    for ex,c in p.terms():
        term=int(c)*carry[0]**(int(deg)-sum(ex))
        for i,d in enumerate(ex):
            term*=carry[i+1]**d
        q+=term
    return z,q

def check_cubic(prefix):
    # Exact interpolation at z=0,1,2,3 and independent check at 4.
    x=sp.symbols("z")
    def c(z):
        u=prefix+[fmpq(z)]
        return sp.Rational(str(exact(u)*sum(a*a for a in u)**2/2))
    q=sp.Poly(sp.interpolate([(i,c(i)) for i in range(4)],x),x)
    if not (q.eval(4)==c(4) and q.degree()==3 and q.LC()<0):
        raise ArithmeticError("cubic interpolation failure")
    return q

def main():
    print("sympy",sp.__version__)
    stats=[]
    data=[]
    for n in (2,3,4,5):
        y,p,R,D=polynomial(n)
        if p.degree(y[-1])!=3:
            raise ArithmeticError("cubic degree")
        z,q=transform(y,p)
        tc=q(*[0 for _ in y])
        if n<=4 and not (tc>0 and min(q.coeffs())>0):
            raise ArithmeticError("monotone sign check")
        stat=(n+1,len(p.terms()),p.total_degree(),p.degree(y[-1]),len(q),min(q.coeffs()),tc)
        print(stat,flush=True)
        stats.append(stat)
        if n<=4:
            data.append("N="+str(n+1)+"\nR="+str(R)+"\nD="+str(sp.factor(D))+
                        "\nP="+str(sp.factor(p.as_expr()))+"\n")
    with (HERE/"symbolic_counts.csv").open("w",newline="",encoding="utf-8") as out:
        wr=csv.writer(out,lineterminator="\n")
        wr.writerow(["N","P_terms","P_degree","last_degree","Q_terms","Q_min_nonzero","Q_constant"])
        wr.writerows(stats)
    cases=[[fmpq(1),fmpq(1,12),fmpq(1,36),fmpq(1,108)],
           [fmpq(1),fmpq(23),fmpq(3,2),fmpq(1,40),fmpq(1,33)]]
    for i,pre in enumerate(cases):
        q=check_cubic(pre)
        if i==0:
            if not q.eval(sp.Rational(1,324))<0<q.eval(sp.Rational(1,108)):
                raise ArithmeticError("monotone witness")
        elif q.nth(1)>=0:
            raise ArithmeticError("nonmonotone witness")
        data.append("prefix="+str(pre)+"\nR^2 c_N/2="+str(q.as_expr())+"\n")
    (HERE/"polynomials.txt").write_text("\n".join(data),encoding="utf-8",newline="\n")
    print("PASS")

if __name__=="__main__":
    main()
