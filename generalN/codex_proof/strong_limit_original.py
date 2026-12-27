"""Certificate for c_N(infinity)<0 for beta=1, N >=14.
Run python strong_limit.py without -O. NumPy proposes solutions;
every pass/fail decision uses integers or rational numbers.
"""
import os
for name in ["OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"]:
    os.environ[name] = "1"
from fractions import Fraction as F
import numpy as np

def finite(n):
    assert 13 <= n < 800
    D, M, K, Q, V = 4_000_000_000, 10**8, 10**4, 10**6, 10**9
    # Float proposal only. n=N-1, potentials u,z=tau/n up to constants.
    s = np.arange(n,0,-1,dtype=np.int64)
    h = 1. / s
    w = h*h / (h@h)
    d = np.abs(s[:,None]-s)
    np.fill_diagonal(d, 1)
    L = -2. / d**2
    np.fill_diagonal(L, 0)
    np.fill_diagonal(L, -L.sum(1))
    b = np.column_stack([-w,1./n-w])
    b[0,0] += 1
    X = np.linalg.solve(L + 1./n,b)
    X -= .5*(X.max(0)+X.min(0))
    x = np.rint(M*X).astype(np.int64)
    # Integer residual. Row abs sum < 13.16 D, so product with 1.25 M
    # plus M*D is below 7e18. R0/D <= R < (R0+n)/D.
    assert x.max()<=5*M//4 and x.min()>=-5*M//4
    B = -(2*D//(d*d))
    np.fill_diagonal(B,0)
    np.fill_diagonal(B,-B.sum(1))
    R0 = int((D//(s*s)).sum())
    assert R0>D
    w0 = np.array([D*D//(R0*i*i) for i in range(n,0,-1)],dtype=np.int64)
    b0 = np.column_stack([-w0,D//n-w0])
    b0[0,0] += D
    assert np.abs(B@x-M*b0).max() <= D*M//2_500_000
    # Residual of x/M at most 4e-7 + (2.5*n + n+2)/D < 2e-6.
    # At extrema of error e, L e dominates (2/n)*(e_i-mean e) in
    # magnitude. Pairwise errors <= 2e-6*n. Rounding down to K adds 1/K.
    err = F(n,500_000)+F(1,K)
    u,z = (x//(M//K)).T
    assert np.ptp(u)<=5*K//2 and np.ptp(z)<=3*K//2
    i,j = np.triu_indices(n,1)
    du,dz = u[i]-u[j], z[i]-z[j]
    # p truncated with absolute error <= n/V. Error in l/Q <= 3/Q.
    H = np.cumsum(np.r_[np.int64(0),V//s[::-1]])
    p = H[n-1::-1]-H[:-1]
    l = (p[i]+p[j])//((j-i)*(V//Q))
    mass = int(np.abs(l).sum())
    assert mass*4*K*K < 2**63
    pairs = n*(n-1)//2
    # Absolute product error <= (2.5+1.5+err)*err < 5*err.
    cint = F(int((l*du*dz).sum()),Q*K*K)+F(mass,Q)*5*err+F(3*pairs*4,Q)
    # Exit weights, floor at V. Error of each sum of differences <=2*err.
    l = V//(s[i]*s[j])
    mass = int(l.sum())
    assert mass*4*K < 2**63
    top = F(int((l*(du+dz)).sum()),V*K)+F(mass,V)*2*err+F(5*pairs,V)
    assert top>0
    bound = cint + F(D,2*R0)*top
    assert bound < 0, (n,float(bound))
    return bound

def log_lower(v):
    # <= log v by 2 atanh t. Power-of-two reduction and 5 positive terms.
    if v<=1: return F(0)
    k=0
    while v>=2:
        v/=2
        k+=1
    t=(v-1)/(v+1)
    # 0.6931 < log(2) by same expansion
    r=k*F(6931,10000)+sum(2*t**i/i for i in range(1,10,2))
    return F(int(r*10**6),10**6)

def large():
    assert sum(2*F(1,3)**i/i for i in range(1,10,2)) > F(6931,10000)
    eps = F(1,800)
    grid = [F(i*i,80*80) for i in range(81)]
    lower = F(0)
    for a,B in zip(grid,grid[1:]):
        b = B+eps
        for c,D in zip(grid,grid[1:]):
            d = D+eps
            if b>=c or b+d>=1: continue
            f=log_lower((1-b)*(1-d)/(b*d))
            g=log_lower(c*(1-b)/(b*(1-c+eps)))
            h=log_lower(min(c*(1-c),d*(1-d))/(b*(1-b)))
            lower+=2*(B-a)*(D-c)*f*g*h/(d-a)
    assert lower>10
    return lower

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the certificate checks")
    print("W_n/n lower bound (n>=800):",float(large()),flush=True)
    largest=(F(-1000),0)
    for n in range(13,800):
        result=finite(n)
        largest=max(largest,(result,n))
        if n%100==0 or n in (13,799): print("n",n,"upper bound c/(8n)",float(result),flush=True)
    print("Largest upper bound",float(largest[0]),"at n",largest[1])
