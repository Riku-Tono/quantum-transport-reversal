"""Independent strong-noise sign test, beta=1; python-flint and Python 3.10+."""
import math,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
from flint import fmpz_mat as M, fmpz_poly as P
from weak_bernstein import interp

def test(N):
    n=N-1
    L=math.lcm(*range(1,N))
    # weights and vertex indices as in Eq (1) of beta1_threshold_proof.html
    w=[[L//abs(i-j) if i!=j else 0 for j in range(N)] for i in range(N)]
    def evaluate(q):
        rows=[[-w[i][j]**2*(q if j<n else 1) for j in range(N)] for i in range(n)]
        for i in range(n):
            rows[i][i]=-sum(rows[i])
        mat=M([row[:-1] for row in rows])
        det=mat.det()
        sol=mat.solve(M([[int(i==0),1] for i in range(n)]))
        def col(j):
            vals=[det*sol[i,j] for i in range(n)]
            assert all(x.denominator==1 for x in vals)
            return [x.numerator for x in vals]+[0]
        U,T=col(0),col(1)
        out=0
        for j in range(N):
            h=[q if i<n and j<n else 1 for i in range(N)]
            for i in range(N):
                if i==j: continue
                f=w[i][j]*(T[i]-T[j])*h[i]
                out+=f*sum(w[j][k]*w[k][i]*(U[k]-U[j])*h[k]*((i-j)*h[i]+(k-j)*h[k]) for k in range(N))
        return out
    # interpolate at x=q-1. In real units out = q det(mat)^2 c_N / L.
    p=interp([evaluate(q) for q in range(1,2*n+5)])
    assert p.degree()==2*n-1
    # x=(r-1)/2; multiply by 2^deg.
    shifted=P([v<<(p.degree()-i) for i,v in enumerate(p)])(P([-1,1]))
    assert max(shifted.coeffs())<0
    return shifted.degree()

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
        print(N,test(N),'all negative',flush=True)
