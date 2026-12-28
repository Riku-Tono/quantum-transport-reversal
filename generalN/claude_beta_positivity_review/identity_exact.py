"""The three finite identities in exact rational arithmetic (integer beta), and in float64 (general beta).

Every part of the proof first rewrites the starting sum c_N(inf, beta):
    (A) proof.md (2)          A_h^2 c_N / (2 n^(1+b)) = B_h + T_h(z_h) + E_h(2 z_h - R z_h) - Q_h(z_h,z_h) + Q_h(z_h,d_h) - E_h(d_h)
    (B) small/README.md (1)   rho^2 c_N / (2 n^(beta-1)) = sum_{p<q} ( omega X (X+Y) + D (2X+Y) )
    (C) blocks/README.md §3   c_N / (2 n^(1+beta)) = double integral + two jump terms
The identities are algebraic in the couplings t_d = d^(-beta), so integer beta tests them without
rounding: both sides are computed as fractions and compared with ==.  The left side comes from
cinf.c_exact_fraction (the starting formula as published); the right sides are coded from the text.
"""
from __future__ import annotations

import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "generalN" / "claude_beta_star"))
import cinf


def solve_mean_zero(M, rhs):
    """Solve the singular consistent system M x = rhs (row sums of M are zero) with sum(x) = 0."""
    n = len(rhs)
    if n == 1:
        return [Fr(0)]
    A = [row[: n - 1] + [rhs[i]] for i, row in enumerate(M[: n - 1])]
    for c in range(n - 1):
        piv = next(r for r in range(c, n - 1) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(n - 1):
            if r != c and A[r][c] != 0:
                fac = A[r][c]
                A[r] = [x - fac * y for x, y in zip(A[r], A[c])]
    x = [A[i][n - 1] for i in range(n - 1)] + [Fr(0)]
    mean = sum(x) / n
    return [v - mean for v in x]


def laplacian(n, weight):
    """M[p][q] for (L g)_p = sum_{q != p} weight(|p-q|) (g_p - g_q)."""
    M = [[Fr(0)] * n for _ in range(n)]
    for p in range(n):
        for q in range(n):
            if p != q:
                M[p][q] = -weight(abs(p - q))
                M[p][p] += weight(abs(p - q))
    return M


def G_sum(n, d, M, beta):
    """h sum_{j=1}^{M} (2 j h + d h) [j h (j h + d h)]^(-beta), h = 1/n."""
    return sum((Fr(2 * j + d, n) * Fr(n * n, j * (j + d)) ** beta for j in range(1, M + 1)), Fr(0)) * Fr(1, n)


def side_A(n, beta):
    h = Fr(1, n)
    kern = lambda d: h * Fr(n, d) ** (2 * beta)
    L = laplacian(n, kern)
    fh = [Fr(n, p) ** (2 * beta) for p in range(1, n + 1)]
    Ah = h * sum(fh)
    zh = solve_mean_zero(L, [v - Ah for v in fh])
    bh = [Fr(n, n - p) ** (2 * beta) for p in range(1, n)] + [Fr(1)]
    eta = [x - y for x, y in zip(bh, fh[::-1])]
    dh = solve_mean_zero(L, eta)

    def W(p, q):          # 1 <= p < q <= n
        d = q - p
        return Fr(n, d) ** beta * (G_sum(n, d, n - q, beta) - G_sum(n, d, p - 1, beta))

    def E(p, q):
        d = q - p
        return Fr(d, n) * Fr(n, d) ** beta * Fr(n * n, p * q) ** beta

    pairs = [(p, q) for p in range(1, n + 1) for q in range(p + 1, n + 1)]
    Wv = {pq: W(*pq) for pq in pairs}
    Ev = {pq: E(*pq) for pq in pairs}
    Qf = lambda g, j: h * h * sum(Wv[p, q] * (g[p - 1] - g[q - 1]) * (j[p - 1] - j[q - 1]) for p, q in pairs)
    Ef = lambda g: h * h * sum(Ev[p, q] * (g[p - 1] - g[q - 1]) for p, q in pairs)
    Tf = lambda g: h * sum(-Wv[p, n] * (g[p - 1] - g[n - 1]) for p in range(1, n))
    Bh = h * sum(Ev[p, n] for p in range(1, n))
    comb = [2 * x - y for x, y in zip(zh, zh[::-1])]
    Hh = Bh + Tf(zh) + Ef(comb) - Qf(zh, zh) + Qf(zh, dh) - Ef(dh)
    return Hh, Ah


def side_B(n, beta):
    h = Fr(1, n)
    t = [None] + [Fr(n, d) ** beta for d in range(1, n + 1)]
    k = [None] + [v * v for v in t[1:]]
    rho = sum(k[1:]) / n
    L = laplacian(n, lambda d: k[d] / n)
    F = solve_mean_zero(L, [k[p] - rho for p in range(1, n + 1)])
    H = solve_mean_zero(L, [rho * (n * (p == n) - 1) for p in range(1, n + 1)])
    tot = Fr(0)
    for p in range(1, n + 1):
        for q in range(p + 1, n + 1):
            d = q - p
            om = t[d] * (G_sum(n, d, p - 1, beta) - G_sum(n, d, n - q, beta))
            Dpq = Fr(d, n) * t[d] * t[p] * t[q]
            X = F[p - 1] - F[q - 1]
            Y = H[q - 1] - H[p - 1]
            tot += om * X * (X + Y) + Dpq * (2 * X + Y)
    return tot, rho


def side_C(n, beta):
    eta = Fr(1, n)
    A = [Fr(n, p) ** (2 * beta) for p in range(1, n + 1)]
    B = [Fr(n, max(1, p - 1)) ** (2 * beta) for p in range(1, n + 1)]
    r, t = eta * sum(A), eta * sum(B)
    L = laplacian(n, lambda d: eta * Fr(n, d) ** (2 * beta))
    f = solve_mean_zero(L, [1 - v / r for v in A])
    z = solve_mean_zero(L, [1 - v / t for v in B])
    tot = Fr(0)
    for p in range(1, n + 1):
        for q in range(p + 1, n + 1):
            d = q - p
            W = Fr(n, d) ** beta * (G_sum(n, d, p - 1, beta) - G_sum(n, d, n - q, beta))
            J = Fr(d, n) * Fr(n, d) ** beta * Fr(n * n, p * q) ** beta
            Fd = f[q - 1] - f[p - 1]
            Zd = z[n - p] - z[n - q]                 # z(1-x) - z(1-y): reflected cells
            tot += eta * eta * (W * Fd * (Fd + Zd) + J / r * (2 * Fd + Zd))
    for p in range(1, n):                            # jump terms, Y = 1
        d = n - p
        W = Fr(n, d) ** beta * G_sum(n, d, p - 1, beta)
        J = Fr(d, n) * Fr(n, d) ** beta * Fr(n, p) ** beta
        tot += eta * W * (f[n - 1] - f[p - 1]) / t + eta * J / (r * t)
    return tot


def main():
    ok = True
    for beta in (1, 2):
        for n in range(2, 10):
            c = cinf.c_exact_fraction(n + 1, beta)
            Hh, Ah = side_A(n, beta)
            a_ok = Ah * Ah * c == 2 * Fr(n) ** (1 + beta) * Hh
            SB, rho = side_B(n, beta)
            b_ok = rho * rho * c == 2 * Fr(n) ** (beta - 1) * SB
            c_ok = c == 2 * Fr(n) ** (1 + beta) * side_C(n, beta)
            if not all(isinstance(v, Fr) for v in (c, Hh, Ah, SB, rho)):
                raise TypeError("a float slipped into the exact computation")
            ok = ok and a_ok and b_ok and c_ok
            print(f"beta={beta} n={n}: c_N = {float(c):+.6f}   (A) {a_ok}   (B) {b_ok}   (C) {c_ok}", flush=True)
    print("all identities exact" if ok else "MISMATCH")


if __name__ == "__main__":
    main()
