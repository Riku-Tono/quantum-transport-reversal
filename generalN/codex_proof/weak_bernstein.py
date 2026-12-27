"""Integer certificates for weak-noise transport, with python-flint."""
import sys,math,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
from flint import fmpz as Z,fmpz_mat as M, fmpz_poly as P

def sample(n,a,kind):
    D=math.lcm(*range(1,n+1))
    low=int(kind=='B'); m=n+1-low
    K=M([[D//abs(i-j) if i!=j else (i+low)*D*a for j in range(m)] for i in range(m)])
    t=M([[D//i for i in range(1,n+1)]]) if low else M([[1]+[0]*n])
    O=[t.entries()]
    for _ in range(1,m):
        t=t*K; O.append(t.entries())
    O=M(O).transpose()
    det=O.det()
    assert det
    q=O.solve(M([[0]]*(m-1)+[[1]]))
    q=[(r*det) for r in q.entries()]
    assert all(x.denominator==1 for x in q)
    v=P([x.numerator for x in q])
    # trace of v(K)^2 using the logarithmic derivative of the reversed characteristic polynomial
    cp=K.charpoly().coeffs()[::-1]
    traces=[Z(m)]
    for j in range(1,2*m-1):
        traces.append(-sum(cp[i]*traces[j-i] for i in range(1,min(j,m+1)))-(j*cp[j] if j<=m else 0))
    return det,sum(a*b for a,b in zip((v*v).coeffs(),traces))

def interp(ys):
    z=P([0,1]); p=P([]); f=P([1])
    for j,v in enumerate(ys):
        s,r=divmod(v-p(j),math.factorial(j));assert r==0
        p+=s*f;f*=z-j
    return p
def cert(p):
    # Homogenise x=t/(1-t) on [0,1]. Scale Bernstein coefficients
    # by the common m!, then retain lower bounds using floor divisions.
    m=p.degree()
    fac=[math.factorial(j) for j in range(m+1)]
    y=[int(c)*fac[j]*fac[m-j] for j,c in enumerate(p)]
    shift=max(0,min(abs(c).bit_length() for c in y if c)-m-128)
    def visit(b,depth):
        if min(b)>0:return 1,depth
        assert depth<60 and b[0]>0 and b[-1]>0
        left=[b[0]]; right=[b[-1]]
        for _ in range(m):
            b=[(x+v)>>1 for x,v in zip(b,b[1:])]
            left.append(b[0]); right.append(b[-1])
        k,l=visit(left,depth+1)
        u,v=visit(right[::-1],depth+1)
        return k+u,max(l,v)
    return visit([c>>shift for c in y],0)
def check(n,kind):
    h=n*(n-1)//2
    m=2*h+2*(kind=='A')
    ds,ns=zip(*(sample(n,j,kind) for j in range(m+2)))
    D=interp(ds[:h+1]);assert all(D(i)==d for i,d in enumerate(ds))
    N=interp(ns); assert N.degree()<=m
    diff=N(P([0,-1]))*D*D
    q=P(diff.coeffs()[1::2])
    return q.degree(),cert(q)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
        for kind in sys.argv[3]:
            t=time.time()
            print(N,kind,*check(N-1,kind),round(time.time()-t,2),flush=True)
