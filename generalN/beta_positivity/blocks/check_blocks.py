"""Check positivity for every 2^10 <= n <= 2^34, 0 <= 2*beta <= 236/512.

Requires Python 3 and NumPy with IEEE binary64 arithmetic. See README.md.
The BLAS iteration generates candidates only. All certificates are checked
with elementary directed operations, including verification of square roots.
"""
from __future__ import annotations
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")


# All elementary operations use finite normal binary64 numbers or exact zeros.
# Outward errors are 8 unit roundoffs. Negative quantities are permitted.
EPS = 2.0**-50


def lo(x):
    return x - EPS * np.abs(x)


def hi(x):
    return x + EPS * np.abs(x)


def opposite(out):
    return hi if out is lo else lo


def power(x, t, out):
    """One-sided x**t for nonnegative x and dyadic t in [-1,1]."""
    x = np.asarray(x, dtype=np.float64)
    if t < 0:
        return out(1.0 / power(x, -t, opposite(out)))
    k, m = float(t).as_integer_ratio()
    require(0 <= k <= m <= 1024)
    if k == m:
        return x
    y = np.ones_like(x)
    while m > 1:
        u = out(y * x) if k & 1 else y
        y = out(out(np.sqrt(u)))
        require(np.all(y >= 0))
        if out is lo:
            require(np.all(hi(y * y) <= u))
        else:
            require(np.all(lo(y * y) >= u))
        k >>= 1
        m >>= 1
    return y


def total(a, out, axis=None):
    """One-sided sum of at most 2^20 nonnegative terms."""
    require(a.size <= 2**20 and np.min(a) >= 0)
    margin = 2.0**-30 if out is hi else -(2.0**-30)
    return out((1.0 + margin) * np.sum(a, axis=axis))


def partition(b, step):
    """Actual grid edges are exact multiples of 2^-52."""
    d = int(np.ceil((b - 1) * np.log(2.0) / np.log1p(step)))
    x = 0.5 / (1 + step)**np.arange(d, -1, -1)
    x = np.rint(x * 2**52) * (2.0**-52)
    x = np.r_[0, x, 1 - x[-2::-1], 1]
    require(len(x) <= 1401 and np.all(np.diff(x) > 0))
    require(x[0] == 0 and np.array_equal(x, 1 - x[::-1]))
    return x


def weights(x, h, s, S):
    """Matrices of lower and upper integrals over blocks at each edge."""
    i, j = np.triu_indices(len(x))
    d = x[j] - x[i]

    def primitive(upper, out):
        if upper:
            q = 1 - S
            # Near t=0 the bound on the kernel is (t/2)^(-S)-1.
            v = np.where(d <= 2*h,
                         2 * power(d/2, q, out),
                         out(power(h, q, out) + power(np.maximum(d-h, 0), q, out)))
            a = out(out(v / q) - d)
        else:
            q = 1 - s
            t = np.minimum(d, 1 - h)
            v = out(power(t+h, q, out) - power(h, q, opposite(out)))
            a = out(out(v / q) - t)
        mat = np.empty((len(x), len(x)))
        mat[i, j] = mat[j, i] = a
        return mat

    def integrate(upper):
        out = hi if upper else lo
        far = primitive(upper, out)
        near = primitive(upper, opposite(out))
        left = np.arange(len(x)-1)[None, :] < np.arange(len(x))[:, None]
        integral = np.where(left, far[:, :-1] - near[:, 1:],
                            far[:, 1:] - near[:, :-1])
        return np.maximum(0, out(integral))

    return integrate(False), integrate(True)


def barriers(x, h, ell, s, S, rmin, rmax, tmax, Wlo, Whi, above):
    """Return certified upper or lower monotone steps for f and z."""
    if above:
        edge = x[1:]
        A = power(np.minimum(edge+h, 1), -s, lo)
        B = power(np.maximum(edge, h), -s, lo)
        g = hi(1 - lo(np.array([A / rmax, B / tmax])))
        W = np.tril(Wlo[1:], -1) + np.triu(Whi[1:], 1)
        out = lo
    else:
        edge = x[:-1]
        A = power(np.maximum(edge, ell), -S, hi)
        B = power(np.maximum(ell, np.maximum(edge-h, edge/2)), -S, hi)
        g = lo(1 - hi(np.array([A, B]) / rmin))
        W = np.tril(Whi[:-1], -1) + np.triu(Wlo[:-1], 1)
        out = hi

    # Fast approximate proposals. No accuracy assumption on these operations.
    degree = 1 + W.sum(axis=1)
    F = g / degree
    for _ in range(32):
        F = (g + F @ W.T) / degree
        if above:
            F = np.maximum.accumulate(F, axis=1)
        else:
            F = np.minimum.accumulate(F[:, ::-1], axis=1)[:, ::-1]
    F += 1.e-4 if above else -1.e-4

    # Exact sign test using each binary64 candidate itself as a step function.
    inv = opposite(out)
    require(np.isfinite(F).all() and np.all(np.diff(F) >= 0))
    for a, rhs in zip(F, g):
        delta = a[:, None] - a[None, :]
        pos = out(W * out(np.maximum(0, delta)))
        neg = inv(W * inv(np.maximum(0, -delta)))
        # Positive row sums, each with at most 1400 terms.
        P = total(pos[:700], out, 1)
        Q = total(neg[:700], inv, 1)
        if len(a) > 700:
            P = np.r_[P, total(pos[700:], out, 1)]
            Q = np.r_[Q, total(neg[700:], inv, 1)]
        value = out(out(a + P) - Q)
        require(np.all(value >= rhs if above else value <= rhs))
    return F


def check(a, b, k, K, step):
    """One slab. s, S are endpoints of the range of 2*beta."""
    h, ell = 2.0**-a, 2.0**-b
    s, S = k / 512, K / 512
    e, E = 1 - S/2, 1 - s/2
    rmin = lo(lo(1 / (1-s)) - hi(hi(hi(1 / (1-s)) - 0.5) * power(h, 1-s, hi)))
    rmax = hi(1 / (1-S))
    tmax = hi(rmax + power(h, 1-S, hi))
    require(rmin > 0)
    x = partition(b, step)
    L, H, w = x[:-1], x[1:], np.diff(x)
    Wlo, Whi = weights(x, h, s, S)
    f, z = barriers(x, h, ell, s, S, rmin, rmax, tmax, Wlo, Whi, False)
    F, Z = barriers(x, h, ell, s, S, rmin, rmax, tmax, Wlo, Whi, True)
    require(np.all(f <= F) and np.all(z <= Z))
    del Wlo, Whi

    i, j = np.triu_indices(len(w))
    P, p, Q, q = L[i], H[i], L[j], H[j]
    mass = w[i] * w[j]
    gap = np.maximum(0, Q-p)
    correction = hi(2*h / (1-S))

    # Upper bound on the magnitude of the negative interior part.
    # For i=j the measure is triangular and the kernel primitive is explicit.
    width = np.maximum(w[i], w[j])
    gapmin = np.maximum(gap-h, gap/2)
    D = hi(power(width/2, -S/2, hi) / e)
    ix = gapmin > 0
    D[ix] = np.minimum(D[ix], power(gapmin[ix], -S/2, hi))
    D[i == j] = hi(D[i == j] / (1+e))
    W1 = power(hi((1-P)*(1-Q)), e, hi)
    W2 = power(lo(np.maximum(P-h, 0)*np.maximum(Q-h, 0)), E, lo)
    W = hi(D * np.maximum(0, hi(hi(hi(W1-W2)/e) + correction)))
    df, dz = hi(F[j]-f[i]), hi(Z[::-1][i]-z[::-1][j])
    require(np.all(df >= 0) and np.all(dz >= 0))
    neg = total(hi(hi(hi(mass)*W) * hi(df*hi(df+dz))), hi)

    # Positive regular contributions (internal and exit).
    df = np.maximum(0, lo(f[j]-F[i]))
    dz = np.maximum(0, lo(z[::-1][i]-Z[::-1][j]))
    W1 = power(lo(P*Q), E, lo)
    W2 = power(hi(np.minimum(1, 1-P+h)*np.minimum(1, 1-Q+h)), e, hi)
    D = power(np.minimum(q-P+h, 1), -s/2, lo)
    W = lo(D * np.maximum(0, lo(lo(lo(W1-W2)/E) - correction)))
    pos = total(lo(lo(lo(mass)*W) * lo(df*lo(df+dz))), lo)
    X, Y = np.minimum(1, p+h), np.minimum(1, q+h)
    U = power(np.maximum(0, gap-h), E, lo)
    V = power(hi(X*Y), -s/2, lo)
    ex = lo(total(lo(lo(lo(mass)*lo(U*V))*lo(2*df+dz)), lo) / rmax)

    # Jump contributions, integrated over the first coordinate only.
    X = np.minimum(1, H+h)
    U = power(1-X, E, lo)
    V = power(X, -s/2, lo)
    ej = lo(lo(total(lo(w*lo(U*V)), lo) / rmax) / tmax)
    V = lo(power(L, E, lo) - power(h, e, hi))
    W = lo(np.maximum(0, lo(lo(V/E) - correction)) * power(1-L, -s/2, lo))
    ij = lo(total(lo(lo(w*W)*np.maximum(0, lo(f[-1]-F))), lo) / tmax)
    result = 2*lo(lo(lo(lo(pos + ex) + ej) + ij) - neg)
    require(np.isfinite(result) and result > 1/32)
    print(f"{a:2d}..{b:2d}  {k:3d}..{K:3d}  {len(w):4d}  {result:.8f}", flush=True)
    return result


def main():
    np.seterr(all="raise")
    require(np.finfo(np.float64).eps == 2**-52)
    print("log2(n)  512*s    cells   bound (rounded for display)")
    slabs = [(10, 34, 0, [(64, .20), (128, .14), (160, .14), (176, .10),
                          (192, .09), (208, .075), (216, .075),
                          (220, .06), (224, .05)]),
             (10, 18, 224, [(228, .07), (232, .06), (236, .045)]),
             (18, 34, 224, [(228, .06), (232, .04), (234, .04),
                            (235, .04), (236, .04)])]
    for a, b, k, ranges in slabs:
        for K, step in ranges:
            check(a, b, k, K, step)
            k = K
    print("PASS: c_N / n^(1+beta) > 1/32.")


if __name__ == "__main__":
    main()