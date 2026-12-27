"""Exact sign for the new F criterion. See F_criterion.md."""
import sys,math,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.codex_math_dependencies'))
from weak_bernstein import cert
from flint import fmpz as Z,fmpz_mat as M, fmpz_poly as P
def value(n,a):
    D=math.lcm(*range(1,n+1))
    K=M([[D//abs(i-j) if i!=j else (i+1)*D*a for j in range(n)] for i in range(n)])
    t=M([[D//i for i in range(1,n+1)],[D//(n+1-i) for i in range(1,n+1)]])
    R=sum(b*b for b in t.tolist()[0])
    k=K; diag=[]; src=[]; inj=[]; traces=[]
    for p in range(1,n):
        d=[k[i,i] for i in range(n)];diag.append(d);tr=sum(d);traces.append(tr)
        tk=t*k*t.transpose()
        src.append([n*tk[0,0]-R*tr,n*tk[1,1]-R*tr]);inj.append([R*(n*d[-1]-tr),R*(n*d[0]-tr)])
        if p<n-1:k*=K
    A=M(diag)
    for p in range(n,2*n-1):
        k*=K;traces.append(sum(k[i,i] for i in range(n)))
    # Gram matrix of the off-diagonal parts of K,...,K^(n-1).
    G=M([[traces[i+j+1] for j in range(n-1)] for i in range(n-1)])-A*A.transpose()
    def det(j):
        return M([row+[s[j]-b[j]] for row,s,b in zip(G.tolist(),src,inj)] + [[s[j] for s in src]+[0]]).det()
    v=det(0)-det(1)
    assert v%(2*a)==0
    return v//(2*a)
def poly(n):
    m=(n-1)*(n-2)//2
    x=P([0,1]); ans=P([0]); b=P([1])
    for k in range(1,m+3):
        v=value(n,k);d,r=divmod(v-ans(k*k),b(k*k));assert r==0
        if k>m+1:assert d==0
        ans+=b*d;b*=x-k*k
    return ans

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
        start=time.time()
        p=poly(N-1)
        print(N,p.degree(),cert(p),round(time.time()-start,2),flush=True)
