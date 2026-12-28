"""Strong-dephasing coefficient in the limit of infinite exit-noise ratio, c_N(infinity, beta).

Notation (n = N - 1 internal sites, the exit is site N = n + 1):

    t_d = d**(-beta)                      coupling at distance d
    b_i = t_{N-i},  R = sum_i b_i**2,  w_i = b_i**2 / R
    (L u)_i = sum_{j != i} t_{|i-j|}**2 (u_i - u_j)          (internal sites only)
    L u = e_1 - w ,     L v = 1 - n w                        (each fixed up to a constant)

    c_N(inf) = C_int + C_exit
    C_int  = 2 sum_{i<j<=n} W_ij (u_i-u_j)(v_i-v_j)
    W_ij   = t_ij sum_{l != i,j} (2l-i-j) t_il t_lj
           = t_d [ G_d(n-j) - G_d(i-1) ],   d = j-i,   G_d(M) = sum_{m=1..M} (2m+d) t_m t_{m+d}
    C_exit = (2/R) sum_{i<j<=n} (j-i) t_ij b_i b_j [ (v_i-v_j) + n (u_i-u_j) ]

Three implementations:
    c_exact_fraction(N, beta)   integer beta, Fractions (no rounding)
    c_dense(N, beta)            float64, dense solve, O(n^2) memory
    c_fast(N, beta)             float64, FFT + conjugate gradients, O(n) memory, O(n^2) time
and an independent reference
    c_theorem3_mp(N, beta, q)   the triangle sum of report.md Theorem 3 at a finite coherence
                                ratio q = (1+r)/2 in mpmath (used to test the limit formula).
"""
from __future__ import annotations

from fractions import Fraction as Fr

import numpy as np


# ----------------------------------------------------------------------------------------------
# exact rational version (integer beta)
# ----------------------------------------------------------------------------------------------
def _solve_fr(A, bs):
    n = len(A)
    M = [row[:] + [b[i] for b in bs] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [e * inv for e in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [[M[i][n + k] for i in range(n)] for k in range(len(bs))]


def c_exact_fraction(N, beta, parts=False):
    n = N - 1
    t = [Fr(0)] + [Fr(1, d ** beta) for d in range(1, N + 1)]
    b = [t[N - i] for i in range(1, n + 1)]
    R = sum(x * x for x in b)
    w = [x * x / R for x in b]
    L = [[(sum(t[abs(i - k)] ** 2 for k in range(n) if k != i) if i == j else -t[abs(i - j)] ** 2)
          for j in range(n - 1)] for i in range(n - 1)]                      # ground the last internal site
    ru = [(Fr(1) if i == 0 else Fr(0)) - w[i] for i in range(n - 1)]
    rv = [Fr(1) - n * w[i] for i in range(n - 1)]
    if n > 1:
        u, v = _solve_fr(L, [ru, rv])
    else:
        u, v = [], []
    u = u + [Fr(0)]
    v = v + [Fr(0)]
    Cint = Fr(0)
    Cexit = Fr(0)
    for i in range(n):
        for j in range(i + 1, n):
            Wij = t[j - i] * sum((2 * l - i - j) * t[abs(i - l)] * t[abs(l - j)] for l in range(n) if l != i and l != j)
            Cint += 2 * Wij * (u[i] - u[j]) * (v[i] - v[j])
            Cexit += 2 / R * (j - i) * t[j - i] * b[i] * b[j] * ((v[i] - v[j]) + n * (u[i] - u[j]))
    return (Cint, Cexit) if parts else Cint + Cexit


# ----------------------------------------------------------------------------------------------
# float64 building blocks
# ----------------------------------------------------------------------------------------------
def powers(n, beta):
    """p[k] = k**(-beta) for k = 1..n+1, p[0] = 0."""
    p = np.zeros(n + 2)
    p[1:] = np.arange(1, n + 2, dtype=float) ** (-float(beta))
    return p


def rhs(n, p):
    b = p[n:0:-1].copy()                 # b_i = t_{n+1-i}, i = 1..n
    R = float(np.sum(b[::-1] ** 2))      # sum smallest terms last -> first; order irrelevant at this accuracy
    w = b * b / R
    ru = -w.copy()
    ru[0] += 1.0
    rv = 1.0 - n * w
    return b, R, ru, rv


def solve_dense(n, p, ru, rv):
    idx = np.arange(n)
    T2 = (p ** 2)[np.abs(idx[:, None] - idx[None, :])]
    L = -T2
    L[idx, idx] = T2.sum(1)
    sol = np.zeros((n, 2))
    if n > 1:
        sol[: n - 1] = np.linalg.solve(L[: n - 1, : n - 1], np.stack([ru[: n - 1], rv[: n - 1]], axis=1))
    return sol[:, 0], sol[:, 1]


class ToeplitzLaplacian:
    """Matrix-free L = diag(D) - T2 with T2_ij = |i-j|**(-2 beta), via FFT."""

    def __init__(self, n, p):
        self.n = n
        p2 = p[: n] ** 2                              # p2[d], d = 0..n-1 (p2[0] = 0)
        m = 1
        while m < 2 * n:
            m *= 2
        ker = np.zeros(m)
        ker[:n] = p2
        ker[m - n + 1:] = p2[1:][::-1]
        self.m = m
        self.fk = np.fft.rfft(ker)
        cs = np.concatenate(([0.0], np.cumsum(p2[1:])))   # cs[M] = sum_{k<=M} k^{-2 beta}, M = 0..n-1
        i = np.arange(n)
        self.D = cs[i] + cs[n - 1 - i]

    def T2(self, x):
        return np.fft.irfft(self.fk * np.fft.rfft(x, self.m), self.m)[: self.n]

    def __call__(self, x):
        return self.D * x - self.T2(x)


def solve_cg(n, p, ru, rv, tol=1e-15, maxit=20000, info=None):
    """Jacobi-preconditioned CG on the singular consistent system, kept orthogonal to constants."""
    A = ToeplitzLaplacian(n, p)
    Dinv = 1.0 / A.D
    out = []
    for r0 in (ru, rv):
        r0 = r0 - r0.mean()
        x = np.zeros(n)
        r = r0.copy()
        z = Dinv * r
        z -= z.mean()
        pk = z.copy()
        rz = float(r @ z)
        nb = float(np.linalg.norm(r0))
        it = 0
        best = nb
        stall = 0
        while it < maxit:
            Ap = A(pk)
            a = rz / float(pk @ Ap)
            x += a * pk
            r -= a * Ap
            it += 1
            res = float(np.linalg.norm(r))
            if res <= tol * nb:
                break
            if res < 0.999 * best:                     # rounding floor reached: stop instead of iterating to maxit
                best = res
                stall = 0
            else:
                stall += 1
                if stall > 60:
                    break
            z = Dinv * r
            z -= z.mean()
            rz2 = float(r @ z)
            if rz2 <= 0.0:
                break
            pk = z + (rz2 / rz) * pk
            rz = rz2
        # one step of residual correction with the true residual
        rt = r0 - A(x)
        rt -= rt.mean()
        res = float(np.linalg.norm(rt)) / nb
        if info is not None:
            info.append((it, res))
        out.append(x - x.mean())
    return out[0], out[1]


def pair_sums(n, p, b, R, u, v, d_lo=1, d_hi=None, split=False):
    """C_int and C_exit accumulated over distances d_lo <= d < d_hi (O(n) memory).

    With split=True the internal part is returned as (entrance-side, exit-side) according to the
    sign of W_ij, i.e. of n + 1 - i - j.
    """
    if d_hi is None:
        d_hi = n
    Cp = Cm = Ce = 0.0
    twom = 2.0 * np.arange(1, n + 1, dtype=float)
    # preallocated work arrays: fresh large temporaries in every iteration cost page faults
    B1, B2, B3, B4, B5 = (np.empty(n) for _ in range(5))
    for d in range(d_lo, d_hi):
        L = n - d                                      # number of pairs (i, i+d)
        G = B1[:L]
        G[0] = 0.0
        if L > 1:
            g = B2[: L - 1]
            np.add(twom[: L - 1], d, out=g)
            g *= p[1:L]
            g *= p[1 + d:n]
            np.cumsum(g, out=G[1:])
        Wd = B2[:L]
        np.subtract(G[::-1], G, out=Wd)                # W_{i,i+d} / t_d  for i = 1..L
        du = B3[:L]
        np.subtract(u[:L], u[d:], out=du)
        dv = B4[:L]
        np.subtract(v[:L], v[d:], out=dv)
        e = B5[:L]
        np.multiply(du, float(n), out=e)
        e += dv
        e *= b[:L]
        Ce += d * p[d] * float(e @ b[d:])
        du *= dv
        du *= Wd
        h = L // 2                                     # first half: i + j < n + 1 -> W > 0
        Cp += 2.0 * p[d] * float(du[:h].sum())
        Cm += 2.0 * p[d] * float(du[h:].sum())
    Ce *= 2.0 / R
    if split:
        return Cp, Cm, Ce
    return Cp + Cm, Ce


def c_dense(N, beta, parts=False):
    n = N - 1
    p = powers(n, beta)
    b, R, ru, rv = rhs(n, p)
    u, v = solve_dense(n, p, ru, rv)
    Cp, Cm, Ce = pair_sums(n, p, b, R, u, v, split=True)
    return (Cp, Cm, Ce) if parts else Cp + Cm + Ce


def c_fast(N, beta, parts=False, info=None):
    n = N - 1
    p = powers(n, beta)
    b, R, ru, rv = rhs(n, p)
    u, v = solve_cg(n, p, ru, rv, info=info)
    Cp, Cm, Ce = pair_sums(n, p, b, R, u, v, split=True)
    return (Cp, Cm, Ce) if parts else Cp + Cm + Ce


def c_auto(N, beta, parts=False):
    return c_dense(N, beta, parts) if N <= 400 else c_fast(N, beta, parts)


# ----------------------------------------------------------------------------------------------
# independent reference: Theorem 3 of report.md at finite q, in mpmath
# ----------------------------------------------------------------------------------------------
def c_theorem3_mp(N, beta, q, dps=60):
    import mpmath as mp
    mp.mp.dps = dps
    beta = mp.mpf(beta)
    q = mp.mpf(q)
    v = [[mp.mpf(0) if i == j else mp.mpf(abs(i - j)) ** (-beta) for j in range(N)] for i in range(N)]
    gh = [[q if (i == N - 1 or j == N - 1) else mp.mpf(1) for j in range(N)] for i in range(N)]
    k = [[mp.mpf(0) if i == j else 2 * v[i][j] ** 2 / gh[i][j] for j in range(N)] for i in range(N)]
    Lr = mp.matrix(N - 1, N - 1)
    for i in range(N - 1):
        for j in range(N - 1):
            Lr[i, j] = sum(k[i]) if i == j else -k[i][j]
    e1 = mp.matrix(N - 1, 1)
    e1[0] = 1
    one = mp.matrix([1] * (N - 1))
    u = list(mp.lu_solve(Lr, e1)) + [mp.mpf(0)]
    tau = list(mp.lu_solve(Lr, one)) + [mp.mpf(0)]
    tot = mp.mpf(0)
    for i in range(N - 1):
        acc = mp.mpf(0)
        for j in range(N):
            if j == i:
                continue
            for kk in range(N):
                if kk == i or kk == j:
                    continue
                pref = v[i][j] * v[j][kk] * v[kk][i]
                t1 = -(u[j] - u[kk]) * ((i - j) / gh[i][j] + (kk - j) / gh[kk][j]) / (gh[i][j] * gh[kk][j])
                t2 = (u[kk] - u[i]) * ((i - j) / gh[i][j] + (i - kk) / gh[i][kk]) / (gh[i][j] * gh[i][kk])
                acc += pref * (t1 + t2)
        tot += tau[i] * 2 * acc
    return 2 * tot


def c_limit_mp(N, beta, dps=60):
    """The limit formula itself in mpmath (dense, small N)."""
    import mpmath as mp
    mp.mp.dps = dps
    beta = mp.mpf(beta)
    n = N - 1
    t = [mp.mpf(0)] + [mp.mpf(d) ** (-beta) for d in range(1, N + 1)]
    b = [t[N - i] for i in range(1, n + 1)]
    R = mp.fsum(x * x for x in b)
    w = [x * x / R for x in b]
    L = mp.matrix(n - 1, n - 1)
    for i in range(n - 1):
        for j in range(n - 1):
            L[i, j] = mp.fsum(t[abs(i - kk)] ** 2 for kk in range(n) if kk != i) if i == j else -t[abs(i - j)] ** 2
    ru = mp.matrix([(1 if i == 0 else 0) - w[i] for i in range(n - 1)])
    rv = mp.matrix([1 - n * w[i] for i in range(n - 1)])
    u = list(mp.lu_solve(L, ru)) + [mp.mpf(0)]
    v = list(mp.lu_solve(L, rv)) + [mp.mpf(0)]
    Cint = mp.mpf(0)
    Cexit = mp.mpf(0)
    for i in range(n):
        for j in range(i + 1, n):
            Wij = t[j - i] * mp.fsum((2 * l - i - j) * t[abs(i - l)] * t[abs(l - j)] for l in range(n) if l != i and l != j)
            Cint += 2 * Wij * (u[i] - u[j]) * (v[i] - v[j])
            Cexit += 2 / R * (j - i) * t[j - i] * b[i] * b[j] * ((v[i] - v[j]) + n * (u[i] - u[j]))
    return Cint, Cexit
