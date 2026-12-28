"""Finite coefficient in the original entrance-to-exit indexing; NumPy and FLINT."""
import os
import sys
from math import lcm
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / ".codex_math_dependencies"))
import numpy as np
from flint import fmpq, fmpz, fmpz_mat


def compute(f, gradient=False):
    """Return c_N for f=(f(1),...,f(N-1)), optionally also dc_N/df."""
    f = np.asarray(f, dtype=float)
    n = len(f)
    i = np.arange(n)
    D = i[None, :] - i[:, None]
    d = abs(D)
    T = np.r_[0., f][d]
    K = T*T
    L = np.diag(K.sum(1)) - K
    L += 1/n
    b = f[::-1]
    R = b @ b
    w = b*b / R
    u, v = np.linalg.solve(L, np.stack([(i == 0) - w, 1-n*w], axis=1)).T

    def diff(x):
        return x[:, None]-x[None, :]

    du, dv = diff(u), diff(v)
    B = D*T
    M = B @ T
    X = M + M.T
    W = T*X
    H = B * b[:, None] * b[None, :]
    gH = (dv+n*du)/R
    gW = du*dv
    exit_term = np.sum(H*gH)
    c = np.sum(W*gW) + exit_term
    if not gradient:
        return c

    gu = 2*((W*dv).sum(1)+n*H.sum(1)/R)
    gv = 2*((W*du).sum(1)+H.sum(1)/R)
    p, q = np.linalg.solve(L, np.stack([gu, gv], axis=1)).T
    gw = -p-n*q
    gb = 2*b*(gw-gw@w-exit_term)/R + 2*(gH*B)@b
    gT = -T*(du*diff(p)+dv*diff(q)) + gH*D*b[:, None]*b[None, :]
    A = gW*T
    gT += gW*X+2*D*(A@T)+2*(B.T@A)
    g = np.bincount(d.ravel(), weights=gT.ravel(), minlength=n+1)[1:] + gb[::-1]
    return c, g


def exact(f):
    """Exact rational verifier; direct triple sums and grounded Laplacian."""
    f = [fmpq(0)] + [fmpq(v) for v in f]
    scale = lcm(*(int(x.denominator) for x in f))
    f = [(v*scale).numerator for v in f]
    n = len(f)-1
    ix = range(n)
    b = f[n:0:-1]
    R = sum(v*v for v in b)
    k = [[f[abs(i-j)]**2 for j in ix] for i in ix]
    L = [[sum(k[i]) if i == j else -k[i][j] for j in ix] for i in ix]
    A = fmpz_mat([row[:-1] for row in L[:-1]])
    rhs = fmpz_mat([[int(i == 0)*R - b[i]**2, R-n*b[i]**2] for i in range(n-1)])
    sol = A.solve(rhs)
    den = fmpz(lcm(*(int(x.denominator) for x in sol.entries())))
    u, v = [[(sol[i,j]*den).numerator for i in range(n-1)] + [fmpz(0)] for j in range(2)]
    value = fmpz(0)
    for i in ix:
        for j in range(i+1,n):
            W = sum((2*l-i-j)*f[abs(i-l)]*f[abs(l-j)] for l in ix)
            du, dv = u[i]-u[j], v[i]-v[j]
            value += f[j-i]*(W*du*dv + den*(j-i)*b[i]*b[j]*(dv+n*du))
    return fmpq(2*value*scale,(R*den)**2)


def from_local(x):
    """x[k-1] = log(f(k)/f(k+1))/log(1+1/k)."""
    r = np.arange(1, len(x)+1)
    return np.exp(np.r_[0., -np.cumsum(x*np.log1p(1/r))])


def objective(x):
    """The scale-free objective f(n)c_N/n and gradient in local exponents."""
    f = from_local(x)
    c, g = compute(f, gradient=True)
    w = f[-1]/len(f)
    # Homogeneity f.grad c = -c removes a cancellation at the left endpoint.
    grad = w*np.cumsum(f*g)[:-1]*np.log1p(1/np.arange(1, len(f)))
    return w*c, grad


def test():
    rng = np.random.default_rng(2077)
    for n in (2,3,4,5,13,33):
        for _ in range(4):
            f = [fmpq(1)] + [fmpq(int(a), 1000) for a in rng.integers(55, 1180, size=n-1)]
            c = float(exact(f))
            z, grad = compute([float(a) for a in f], gradient=True)
            if not np.isclose(c,z,rtol=1e-10,atol=1e-11):
                raise ArithmeticError((n,c,z))
            x = rng.random(n-1)
            d = rng.normal(size=n-1)
            u, g = objective(x)
            h = 2**-18
            fd = (objective(x+h*d)[0] - objective(x-h*d)[0])/(2*h)
            if not np.isclose(g@d,fd,atol=5e-8,rtol=2e-7):
                raise ArithmeticError((n,fd,g@d))
    print("PASS: 24 rational checks, 24 directional derivatives")


if __name__ == "__main__":
    test()
