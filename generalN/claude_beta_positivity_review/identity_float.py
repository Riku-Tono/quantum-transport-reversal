"""The three finite identities in float64 for non-integer beta (see identity_exact.py for integer beta).

(A) proof.md (2):   A_h^2 c_N / (2 n^(1+b)) = B_h + T_h(z_h) + E_h(2 z_h - R z_h) - Q_h(z_h,z_h) + Q_h(z_h,d_h) - E_h(d_h)
(B) small/README (1): rho^2 c_N / (2 n^(beta-1)) = sum_{p<q} ( omega X (X+Y) + D (2X+Y) )
(C) blocks/README §3: c_N / (2 n^(1+beta)) = lattice form of the three integrals

c_N itself is taken from the starting formula (claude_beta_star/cinf.py, dense float64).
Everything else is coded here from the text of the proof, not from the verification scripts.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "claude_beta_star"))
import cinf


def solve_mean_zero(Lap, rhs, h):
    n = len(rhs)
    return np.linalg.solve(Lap + h * np.ones((n, n)), rhs)


def side_A(n, b):
    s, a, t, h = 2 * b, 1 - 2 * b, 1 - b, 1.0 / n
    p = np.arange(1, n + 1)
    X = p * h
    dist = np.abs(p[:, None] - p[None, :])
    kh = (np.maximum(dist, 1) * h) ** (-s)
    off = h * kh
    np.fill_diagonal(off, 0.0)
    Lh = np.diag(off.sum(1)) - off
    fh = X ** (-s)
    Ah = h * fh.sum()
    zh = solve_mean_zero(Lh, fh - Ah, h)
    bh = np.empty(n)
    bh[:-1] = ((n - p[:-1]) * h) ** (-s)
    bh[-1] = 1.0
    eta = bh - fh[::-1]
    dh = solve_mean_zero(Lh, eta, h)
    # weights
    D = dist * h
    Wh = np.zeros((n, n))
    for d in range(1, n):
        j = np.arange(1, n + 1)
        g = h * (2 * j * h + d * h) * (j * h * (j * h + d * h)) ** (-b)
        G = np.concatenate(([0.0], np.cumsum(g)))        # G[M] = G_D(M h)
        pp = np.arange(1, n - d + 1)                     # X = pp h, Y = (pp+d) h
        val = (d * h) ** (-b) * (G[n - (pp + d)] - G[pp - 1])
        Wh[pp - 1, pp + d - 1] = val
        Wh[pp + d - 1, pp - 1] = val
    Eh = np.where(dist > 0, np.maximum(D, h) ** t * (X[:, None] * X[None, :]) ** (-b), 0.0)
    Th = -Wh[:, -1]
    Bh = h * Eh[:, -1].sum()

    def Q(g, j):
        return 0.5 * h * h * np.sum(Wh * (g[:, None] - g[None, :]) * (j[:, None] - j[None, :]))

    def E(g):
        iu = np.triu_indices(n, 1)
        return h * h * np.sum(Eh[iu] * (g[iu[0]] - g[iu[1]]))

    def T(g):
        return h * np.sum(Th * (g - g[-1]))

    Rz = zh[::-1]
    parts = dict(B=Bh, T=T(zh), E=E(2 * zh - Rz), Qzz=-Q(zh, zh), Qzd=Q(zh, dh), Ed=-E(dh))
    return sum(parts.values()), Ah, parts


def side_B(n, beta):
    """small/README: exit-ordered p = 1..n, t_d = (n/d)^beta."""
    s, h = 2 * beta, 1.0 / n
    d = np.arange(1, n + 1)
    tt = (n / d) ** beta                       # t_d, d = 1..n
    k = tt ** 2
    rho = k.sum() / n
    p = np.arange(1, n + 1)
    dist = np.abs(p[:, None] - p[None, :])
    kk = np.where(dist > 0, (n / np.maximum(dist, 1)) ** s, 0.0)
    A = (np.diag(kk.sum(1)) - kk) / n
    rF = k - rho
    rH = -rho * np.ones(n)
    rH[-1] += rho * n
    M = A + np.ones((n, n)) / n
    F = np.linalg.solve(M, rF)
    H = np.linalg.solve(M, rH)
    tot = 0.0
    for dd in range(1, n):
        z = dd / n
        j = np.arange(1, n + 1)
        g = h * (2 * j * h + z) * (j * h * (j * h + z)) ** (-beta)
        G = np.concatenate(([0.0], np.cumsum(g)))
        pp = np.arange(1, n - dd + 1)
        qq = pp + dd
        om = tt[dd - 1] * (G[pp - 1] - G[n - qq])
        Dpq = z * tt[dd - 1] * tt[pp - 1] * tt[qq - 1]
        Xpq = F[pp - 1] - F[qq - 1]
        Ypq = H[qq - 1] - H[pp - 1]
        tot += np.sum(om * Xpq * (Xpq + Ypq) + Dpq * (2 * Xpq + Ypq))
    return tot, rho, (F, H)


def side_C(n, beta):
    """blocks/README: f, z lattice solutions; value of c_N / (2 n^(1+beta))."""
    s, eta = 2 * beta, 1.0 / n
    p = np.arange(1, n + 1)
    Ap = (p * eta) ** (-s)
    Bp = (np.maximum(1, p - 1) * eta) ** (-s)
    r = eta * Ap.sum()
    t = eta * Bp.sum()
    dist = np.abs(p[:, None] - p[None, :])
    off = np.where(dist > 0, eta * (np.maximum(dist, 1) * eta) ** (-s), 0.0)
    Ln = np.diag(off.sum(1)) - off
    f = solve_mean_zero(Ln, 1 - Ap / r, eta)
    z = solve_mean_zero(Ln, 1 - Bp / t, eta)
    X = p * eta
    Bq = 1 - beta
    tot = 0.0
    jump_int = 0.0
    jump_exit = 0.0
    for dd in range(1, n):
        D = dd * eta
        m = np.arange(1, n + 1)
        g = eta * (2 * m * eta + D) * (m * eta * (m * eta + D)) ** (-beta)
        G = np.concatenate(([0.0], np.cumsum(g)))
        pp = np.arange(1, n - dd + 1)
        qq = pp + dd
        # W = W+ - W- ; W+ = D^-beta eta sum_{m=n-q+1}^{p-1}, W- = D^-beta eta sum_{m=p}^{n-q}
        W = D ** (-beta) * (G[pp - 1] - G[n - qq])
        J = D ** Bq * (X[pp - 1] * X[qq - 1]) ** (-beta)
        Fd = f[qq - 1] - f[pp - 1]
        # Z = z(1-x) - z(1-y): 1-x lies in cell pbar = n+1-p
        Zd = z[n - pp] - z[n - qq]
        # the double integral is over 0<x<y<1 including the jump cell only through F, Z
        tot += eta * eta * np.sum(W * Fd * (Fd + Zd) + J / r * (2 * Fd + Zd))
        # jump terms use Y = 1 i.e. q = n
        if True:
            pj = n - dd
            Wj = D ** (-beta) * (G[pj - 1] - G[0])
            jump_int += eta * Wj * (f[-1] - f[pj - 1])
            jump_exit += eta * D ** Bq * (X[pj - 1] * 1.0) ** (-beta)
    return tot + jump_int / t + jump_exit / (r * t), (f, z, r, t)


def main():
    worst = 0.0
    print("  n   beta    c_N(start)        (A) rel.err   (B) rel.err   (C) rel.err")
    for n in (2, 3, 4, 5, 7, 12, 33, 100, 257):
        for beta in (0.0, 0.05, 0.125, 0.21, 0.2298, 0.23, 0.3):
            c = cinf.c_dense(n + 1, beta)
            HA, Ah, _ = side_A(n, beta)
            cA = 2 * n ** (1 + beta) * HA / Ah ** 2
            SB, rho, _ = side_B(n, beta)
            cB = 2 * n ** (beta - 1) * SB / rho ** 2
            SC, _ = side_C(n, beta)
            cC = 2 * n ** (1 + beta) * SC
            worst = max(worst, abs(cA / c - 1), abs(cB / c - 1), abs(cC / c - 1))
            print(f"{n:4d} {beta:6.4f} {c:18.10f} {abs(cA/c-1):12.2e} {abs(cB/c-1):12.2e} {abs(cC/c-1):12.2e}")
    print(f"largest relative difference: {worst:.2e}")


if __name__ == "__main__":
    main()
