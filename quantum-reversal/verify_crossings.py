"""Certify uphill vs downhill flux ordering for a 1/r single-particle chain.

Run: python verify_crossings.py > crossings.csv
Python 3.10+ and NumPy. The eigensolver only proposes witnesses.
The certification step works with unbounded Python integers, including the
matrix products (NumPy dtype=object). See proof.md for the error estimate.
"""
import csv
import math
import os
import sys
from fractions import Fraction as F

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np


def approximate(n, sign, k):
    """Unit source with absorption at the last site. k = 10*n*Gamma."""
    g = k / (10*n)
    x = np.arange(n)
    dist = np.abs(x[:, None] - x[None, :])
    h = (1.-np.eye(n)) / (10*np.maximum(dist, 1))
    h += np.diag(sign * (x-(n-1)/2)/n)
    m = -1j*h
    m[-1, -1] -= .05
    w, v = np.linalg.eig(m)
    inv = np.linalg.inv(v)
    denom = g-w[:, None]-w.conj()[None, :]
    left = (v[:, :, None] * v[:, None, :].conj()).reshape(n, n*n)
    right = (inv[:, None, :] * inv[None, :, :].conj()).reshape(n*n, n)
    r = ((left/denom.ravel()) @ right).real
    p = np.linalg.solve(np.eye(n)-g*r, r[:, 0])
    source = g*p
    source[0] += 1.
    def solve(z):
        return v @ ((inv@z@inv.conj().T)/denom) @ v.conj().T
    y = solve(np.diag(source))
    return (y+y.conj().T)*.5


def ceilroot(i):
    return math.isqrt(i-1)+1 if i else 0


def enclose(n, sign, k, y):
    """Return center and rigorous absolute error for the inverse flux."""
    if not (3 <= n <= 128 and sign in (-1, 1) and k in (1, 10)):
        raise ValueError("Outside the range of this certificate")
    scale = 1 << 60
    def integers(a):
        return np.array([[int(round(float(z)*scale)) for z in row]
                         for row in a], dtype=object)
    x, z = integers(y.real), integers(y.imag)
    if not (np.array_equal(x,x.T) and np.array_equal(z,-z.T)):
        raise ArithmeticError("Non-Hermitian witness")
    # H multiplied by L. An additive multiple of the identity is irrelevant.
    L = 20*math.lcm(*range(1,n+1))
    h = np.array([[L//(10*abs(i-j)) if i!=j else
                   sign*(2*i-n+1)*(L//(2*n)) for j in range(n)]
                  for i in range(n)], dtype=object)
    hx, hz = h@x, h@z
    real = -(hz+hz.T)
    imag = hx-hx.T
    for part, mat in ((real,x),(imag,z)):
        off = mat.copy()
        np.fill_diagonal(off,0)
        part += (k*(L//(10*n))) * off
        part[-1,:] += (L//20)*mat[-1,:]
        part[:,-1] += (L//20)*mat[:,-1]
    real[0,0] -= scale*L
    ss = (real*real).sum() + (imag*imag).sum()
    delta = F(ceilroot(ss), scale*L)
    # Bound ||[H, .]|| + kappa + Gamma <= 4, using the centered H.
    row_bound = F(1,2)+sum(F(1,5*r) for r in range(1,n))
    if 2*row_bound + F(1,10) + F(k,10*n) > 4:
        raise ArithmeticError("Row-sum bound failed")
    c = 10*(n-1)
    d = ceilroot(10*n) + (1+4*c)*ceilroot(10*n//k)
    err = ceilroot(n)*(2*c+d*d)*delta
    return F(x.trace(),scale), err


def check(n,k):
    t,e = enclose(n,1,k,approximate(n,1,k))
    s,f = enclose(n,-1,k,approximate(n,-1,k))
    if min(t-e,s-f) <= 0:
        raise ArithmeticError(f"Cannot prove positivity at {n}, {k}")
    lo, hi = (s-f)/(t+e), (s+f)/(t-e)
    if (k==1 and hi>=1) or (k==10 and lo<=1):
        raise ArithmeticError(f"Inconclusive at {n}, {k}, ratio {float(lo)}..{float(hi)}")
    # Export outward-rounded bounds for flux_up / flux_down.
    def floor(a):
        return (a.numerator*10**8)//a.denominator
    def dec(i):
        return f"{i//10**8}.{i%10**8:08d}"
    return dec(floor(lo)),dec(-floor(-hi))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["N","ratio_low_min","ratio_low_max","ratio_high_min","ratio_high_max"])
    for n in range(3,129):
        writer.writerow([n,*check(n,1),*check(n,10)])
        sys.stdout.flush()
