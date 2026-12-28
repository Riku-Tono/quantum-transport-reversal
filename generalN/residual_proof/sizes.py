"""Fixed-size, continuous-gradient certificate. See report.md for error bounds."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from fractions import Fraction as F
from math import isqrt
import sys
import numpy as np

B = 2**18
D = B**3
def check(test, *info):
    if not test:
        raise ArithmeticError(info)

def split(v):
    check(v.dtype == np.int64 and np.max(np.abs(v)) <= 2*D)
    h = (v+B//2)//B
    u = (h+B//2)//B
    return [z.astype(np.float64) for z in (u,h-u*B,v-h*B)]

def product(s, v):
    # Digits at most 2B, dimensions at most 1024. All binary64 dot products
    # have integer terms, with sums of absolute values at most 2**48.
    t = split(v)
    def diag(k):
        return sum((s[i] @ t[k-i]).astype(np.int64)
                   for i in range(max(0,k-2),min(k,2)+1))
    q = (diag(4)//B + diag(3))//B
    return diag(0)*B + diag(1) + (diag(2)+q)//B

def norm(z):
    # Round each magnitude up to a multiple of 2**-18.
    check(np.max(np.abs(z)) <= 300*D)
    a = (np.abs(z)+2**36-1)//2**36
    sq = a*a
    check(np.max(sq) <= 2**62//len(z))
    return F(isqrt(sum(map(int,sq.sum(axis=1))))+1,2**18)

def tiny(z):
    # Only used on very small residuals.
    mx = int(np.max(np.abs(z)))
    check(mx*mx*len(z)**2 < 2**63)
    return F(isqrt(int((z*z).sum()))+1,D)

def rev(z):
    return z[::-1,::-1]

def flow(U, parity):
    H = (U-U.T)/2
    check(np.all(np.isfinite(H)) and np.max(abs(H))<1.99)
    H = np.triu(np.rint((H+parity*rev(H))*(D/2)).astype(np.int64),1)
    H = H-H.T
    check(np.array_equal(rev(H),parity*H))
    guard(H,6)
    return H

def guard(H,limit):
    check(np.all((H>=-2*D)&(H<=2*D)))
    check(((np.abs(H)+1023)//1024).sum(axis=0).max()<=limit*(D//1024))
    k=np.arange(len(H))
    check(np.all(np.abs(H)<=8*D//np.maximum(1,abs(k[:,None]-k))))

def model(n):
    check(13<=n<=1024)
    x = np.arange(1,n+1,dtype=np.int64)
    dx = x[:,None]-x
    r = abs(dx)
    c = D//np.maximum(1,r)
    np.fill_diagonal(c,0)
    R = H = P = F(0)
    for i in range(1,n+1):
        P += H/i**2
        R += F(1,i**2)
        H += F(1,i)
    m = P*(5*n-4)/(R**2*(n-1))
    a2 = int(D/R)
    T = a2//(x[:,None]*x)
    E = np.zeros_like(T)
    E[0,0]=D
    Q = (a2//2)//np.maximum(1,r)
    np.fill_diagonal(Q,0)
    # Exact bound for the replacement of off(C^2) using harmonic sums.
    h = np.concatenate(([0],np.cumsum(D//x)))
    i,j = np.minimum(x[:,None],x),np.maximum(x[:,None],x)
    c2 = (4*h[np.maximum(0,r-1)] + 2*c + h[i-1]-h[j-1]
          +h[n-j]-h[n-i])//np.maximum(1,r)
    np.fill_diagonal(c2,0)
    # Avoid large integer products. Round q0 to 2^-30, with error <2^-27.
    check(np.max(abs(c2))<4*D)
    q0 = ((c2//2**24)*(a2//2**24)//(2**31*(n-1)))*2**24
    q1 = Q*(x[:,None]+x-n-1)//(n-1)
    return x, dx, c, T, E, Q, q0, q1, m

def case(n, end, medium=False):
    x,dx,c,T,E,Q,q0,q1,m = model(n)
    sc = split(c)
    # Only proposals.
    C = c/D
    t = 1/x
    if not medium:
        _,V = np.linalg.eigh(C)
        q = (t@V)/V[0]
        S = V[1:].T@V[:-1]
        A = (S-S.T)/(q[:,None]+q)
        inputs = [V@A@V.T,V@(A*q[:,None]*q)@V.T/(t@t)]
    else:
        inputs = [np.sign(dx)*C**2/(2*(t@t))]*2
    err = F(1,10**5)
    even,odd = [],[]
    for L,U in zip([E,T],inputs):
        for parity in [1,-1]:
            W = U*((x[:,None]+x-n-1)/(n-1)) if parity==1 else U
            s = parity*L+rev(L)
            if parity==1:
                s = s.copy()
                s[np.diag_indices(n)] -= 2*D//n
            if parity==1 or medium:
                corr = np.cumsum(np.diag(s)/(2*D)-np.sum(C*W,axis=1))[:-1]
                Y = np.diag(corr,1)
                W = W+Y-Y.T
            w = flow(W,parity)
            cw = product(sc,w)
            z = s+cw+cw.T
            if parity==1 or medium:
                check(np.abs(z.diagonal()).max()<=2**16)
                np.fill_diagonal(z,0)
                if parity==1:
                    even.append((z-q0,dx*w-q1))
                else:
                    odd.append((z,dx*w-Q))
            else:
                # Correct to an exact solution (one inverse on opposite parity).
                eps = (tiny(z)+F(20*n,D)) * F((n+1)**3,4)
                odd.append((dx*w-Q,eps*(n-1)+err))
    (e,ee),(f,ff) = even
    if medium:
        (b,bb),(d,dd) = odd
        v,vv = d+b//2,dd+bb//2
        vals = [(norm(u)+err,norm(y)+err) for u,y in [(f,ff),(v,vv),(e,ee),(d,dd)]]
        return m,vals
    (b,eb),(d,ed) = odd
    v,ev=d+b//2,ed+eb/2+err
    # Weighted polarization, omitting Cauchy-Schwarz between the two sources.
    check(end%2==0)
    def cost(u,y,v,epsilon,coeff):
        # n*u - coeff*v + (an)*y, endpoint an=end maximizes norm by parity
        check(max(int(np.max(np.abs(u)))*n,int(np.max(np.abs(y)))*end,
                  int(np.max(np.abs(v)))*coeff)<100*D)
        z = n*u - coeff*v + end*y
        return (norm(z)+(n+end)*err+coeff*epsilon)**2/(4*n*coeff)
    penalty = cost(f,ff,v,ev,8)+cost(e,ee,-d,ed,90)/2
    return m-penalty

if __name__=="__main__":
    start,last=map(int,sys.argv[1:3])
    end=int(sys.argv[3]) if len(sys.argv)>3 else 28
    for n in range(start,last+1):
        value=case(n,end)
        print(n, end, int(100000*value),flush=True)
        check(value>F(1,100),n,"small")
