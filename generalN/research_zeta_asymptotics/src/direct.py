"""Direct finite-lattice enclosure for c_(n+1)/n^(1+beta), using Arb."""
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE.parents[1] / ".codex_math_dependencies"))
from flint import arb as A, arb_poly, ctx, fmpq as Q


def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def dot(x, y):
    return sum((a*b for a,b in zip(x,y)), A(0))


def solve(k, b):
    """CG only proposes an approximation. A fresh residual certifies its error."""
    n = len(b)
    prefix = [A(0)]
    for a in k[1:n]:
        prefix.append(prefix[-1]+a)
    diag = [(x+y)/n for x,y in zip(prefix, prefix[::-1])]
    kernel = arb_poly(k[n-1:0:-1]+[A(0)]+k[1:n])

    def apply(x):
        prod = kernel*arb_poly(x)
        return [d*v-prod[i+n-1]/n for i,(v,d) in enumerate(zip(x,diag))]

    def project(x):
        mean = sum(x, A(0))/n
        return [(v-mean).mid() for v in x]

    x = [A(0)]*n
    r = p = project(b)
    rr = dot(r,r).mid()
    target = A(10)**(-ctx.dps+12)
    for _ in range(ctx.dps+20):
        if rr < target**2:
            break
        Ap = apply(p)
        alpha = (rr/dot(p,Ap)).mid()
        x = [(a+alpha*b).mid() for a,b in zip(x,p)]
        r = project([u-alpha*v for u,v in zip(r,Ap)])
        new = dot(r,r).mid()
        p = project([u+(new/rr)*v for u,v in zip(r,p)])
        rr = new

    # Gap >=1 on 1^perp, so any solution difference differs from the
    # matching candidate difference by <= 2*||b-Lx||_2.
    residual = [u-v for u,v in zip(b,apply(x))]
    err = sum((abs(y).abs_upper()**2 for y in residual), A(0)).sqrt()
    check(err < target*100, (n, "residual", err))
    return [v+A(0,err) for v in x], err


def lattice(n, beta, dps):
    check(isinstance(n,int) and n >= 2 and isinstance(beta,Q) and beta >= 0, "input")
    ctx.dps = dps
    f = [A(0)]+[A(Q(n,j))**A(beta) for j in range(1,n+1)]
    k = [v*v for v in f]
    rho = sum(k,A(0))/n
    g = [a/rho for a in k[:0:-1]]
    u, err1 = solve(k, [(n if j==0 else 0)-z for j,z in enumerate(g)])
    v, err2 = solve(k, [1-z for z in g])
    inner = outer = A(0)
    for d in range(1,n):
        G = [A(0)]
        for m in range(1,n-d):
            G.append(G[-1]+(2*m+d)*f[m]*f[m+d])
        a = b = A(0)
        for i in range(n-d):
            j = i+d
            du = u[i]-u[j]
            dv = v[i]-v[j]
            a += (G[n-j-1]-G[i]) * du*dv
            b += f[n-i]*f[n-j]*(du+dv)
        inner += a*f[d]
        outer += b*d*f[d]
    value = (inner/(n*n) + outer/(rho*n))*2/(n*n)
    check(value.is_finite(), (n,beta))
    return value, err1+err2


if __name__ == "__main__":
    for n in (16,128,512):
        print(n, lattice(n,Q(23,100),55))
