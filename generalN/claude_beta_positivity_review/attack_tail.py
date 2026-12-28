"""Attack on the tail estimate (proof.md §§3-7).

1. Lattice inequalities that the proof states for all h (tested at n = 64 ... 4096):
       (5)  |z_h| <= h^-s,  |z_h| <= 28 on x >= 1/2,  |z_h - f_h/m| <= 34,  ||z_h||_2 <= 4
       §6   ||d_h||_1 <= 2 h^a,  ||v_0||_2 <= 12 h^a,  |Q_h(z_h,d_h)| <= 340 h^a + 1600 h^t,  |E_h(d_h)| <= 34 h^a
       (7)  sup_x int |W - W_h| dy <= 25 h^t   (rows sampled; quadrature in the distance variable)
2. The boxed estimate (13):  | H_h - H - (w0/A^2) D_s(h) | <= 6500 h^a + 100 h^(1-3b),
   with H = A^2 K / 2 taken from the independent Galerkin code continuum.py and H_h from the
   starting formula (cinf.py), n up to 2^15.  The left side is also compared with the next term of
   the formal expansion of the earlier report,  (1-2b)/(1-b) zeta(3b) h^(1-3b).
3. The margin of §7 with the true size of the error instead of 6500 and 100.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "generalN" / "claude_beta_star"))
import cinf
import continuum

GX, GW = np.polynomial.legendre.leggauss(10)


def lattice(n, b):
    s, a, t, h = 2 * b, 1 - 2 * b, 1 - b, 1.0 / n
    p = np.arange(1, n + 1)
    X = p * h
    dist = np.abs(p[:, None] - p[None, :])
    kh = (np.maximum(dist, 1) * h) ** (-s)
    off = h * kh
    np.fill_diagonal(off, 0.0)
    mh = h * kh.sum(1)
    Lh = np.diag(off.sum(1)) - off + h
    fh = X ** (-s)
    Ah = h * fh.sum()
    zh = np.linalg.solve(Lh, fh - Ah)
    bh = np.empty(n)
    bh[:-1] = ((n - p[:-1]) * h) ** (-s)
    bh[-1] = 1.0
    eta = bh - fh[::-1]
    dh = np.linalg.solve(Lh, eta)
    Wh = np.zeros((n, n))
    j = np.arange(1, n + 1)
    for d in range(1, n):
        g = h * (2 * j * h + d * h) * (j * h * (j * h + d * h)) ** (-b)
        G = np.concatenate(([0.0], np.cumsum(g)))
        pp = np.arange(1, n - d + 1)
        val = (d * h) ** (-b) * (G[n - (pp + d)] - G[pp - 1])
        Wh[pp - 1, pp + d - 1] = val
        Wh[pp + d - 1, pp - 1] = val
    Eh = np.where(dist > 0, (dist * h) ** t * (X[:, None] * X[None, :]) ** (-b), 0.0)
    return dict(n=n, b=b, s=s, a=a, t=t, h=h, X=X, mh=mh, fh=fh, Ah=Ah, zh=zh, eta=eta, dh=dh, Wh=Wh, Eh=Eh)


def m_cont(x, s):
    return (x ** (1 - s) + (1 - x) ** (1 - s)) / (1 - s)


def lattice_claims(L):
    n, s, a, t, h, X, zh, dh = L["n"], L["s"], L["a"], L["t"], L["h"], L["X"], L["zh"], L["dh"]
    out = {}
    out["|z_h|_inf / h^-s  (<=1)"] = np.max(np.abs(zh)) * h ** s
    out["max_{x>=1/2}|z_h|  (<=28)"] = np.max(np.abs(zh[X - h >= 0.5 - 1e-15])) if n > 2 else 0.0
    # sup over x in each cell of |z_h - f_h/m(x)|: m is concave, so the extremes are at the cell ends
    worst = 0.0
    for xx in (X - h + 1e-300, X):
        worst = max(worst, np.max(np.abs(zh - L["fh"] / m_cont(np.minimum(xx, 1.0), s))))
    out["|z_h - f_h/m|_inf  (<=34)"] = worst
    out["||z_h||_2  (<=4)"] = math.sqrt(h * np.sum(zh * zh))
    out["||d_h||_1 / h^a  (<=2)"] = h * np.sum(np.abs(dh)) / h ** a
    v0 = dh - L["eta"] / L["mh"]
    out["||v_0||_2 / h^a  (<=12)"] = math.sqrt(h * np.sum(v0 * v0)) / h ** a
    Wh = L["Wh"]
    Q = 0.5 * h * h * np.sum(Wh * (zh[:, None] - zh[None, :]) * (dh[:, None] - dh[None, :]))
    out["|Q_h(z_h,d_h)| / (340h^a+1600h^t)  (<=1)"] = abs(Q) / (340 * h ** a + 1600 * h ** t)
    iu = np.triu_indices(n, 1)
    E = h * h * np.sum(L["Eh"][iu] * (dh[iu[0]] - dh[iu[1]]))
    out["|E_h(d_h)| / h^a  (<=34)"] = abs(E) / h ** a
    return out


def W_cont(x, y, b):
    t = 1 - b
    return np.abs(x - y) ** (-b) / t * (((1 - x) * (1 - y)) ** t - (x * y) ** t)


def row_error(L, x):
    """int_0^1 |W(x,y) - W_h(X,Y)| dy for one x, by Gauss-Legendre in v = (distance)^(1-b) on every cell piece."""
    n, b, h = L["n"], L["b"], L["h"]
    t = 1 - b
    px = min(n, max(1, math.ceil(x / h - 1e-12)))
    total = 0.0
    edges = np.arange(0, n + 1) * h
    for side in (-1, 1):
        # pieces in the distance u = |x - y|, cut at the cell edges
        if side < 0:
            cuts = x - edges[edges < x][::-1]
            cuts = np.concatenate(([0.0], cuts))
        else:
            cuts = edges[edges > x] - x
            cuts = np.concatenate(([0.0], cuts))
        lo, hi = cuts[:-1] ** t, cuts[1:] ** t
        v = 0.5 * (hi + lo)[:, None] + 0.5 * (hi - lo)[:, None] * GX[None, :]
        u = v ** (1 / t)
        y = x + side * u
        y = np.clip(y, 1e-300, 1.0)
        qy = np.clip(np.ceil(y / h - 1e-12).astype(int), 1, n)
        wh = L["Wh"][px - 1, qy - 1]
        integrand = np.abs(W_cont(x, y, b) - wh) * u ** b / t        # dy = u^b dv / (1-b)
        total += np.sum(0.5 * (hi - lo)[:, None] * GW[None, :] * integrand)
    return total


def kernel_claim(L, samples=24):
    n, h, t = L["n"], L["h"], L["t"]
    rng = np.random.default_rng(1)
    xs = [0.5 * h, h * (1 - 1e-9), h * (1 + 1e-9), 1 - 0.5 * h, 1 - h * (1 + 1e-9), 1 - 1e-12, 0.5 - 0.3 * h, 0.25, 0.75]
    xs += list(rng.uniform(0, 1, samples))
    worst = max(row_error(L, min(max(x, 1e-12), 1.0)) for x in xs)
    row_one = row_error(L, 1.0)                          # this is ||T - T_h||_1
    return worst / h ** t, row_one / h ** t


def K_value(b):
    if b == 0:
        return 1.0
    return continuum.K_extrapolated(b, delta=0.08, levels=3)["K"]


def boxed(b, sizes, K):
    s, a, t = 2 * b, 1 - 2 * b, 1 - b
    A = 1 / a
    H = A * A * K / 2
    w0 = math.gamma(1 - b) * math.gamma(1 + t) / math.gamma(2 + t - b) / t
    pred = (1 - 2 * b) / (1 - b) * float(mp.zeta(3 * b)) if b > 0 else 0.0
    rows = []
    for n in sizes:
        h = 1.0 / n
        p = np.arange(1, n + 1, dtype=float)
        Ah = h * np.sum((p * h) ** (-s))
        Ds = 1 / (1 - 2 * s) - h * np.sum((p * h) ** (-2 * s))
        c = cinf.c_auto(n + 1, b)
        Hh = Ah * Ah * c / (2 * n ** (1 + b))
        gain = w0 / A ** 2 * Ds
        res = Hh - H - gain
        bound = 6500 * h ** a + 100 * h ** (1 - 3 * b)
        rows.append((n, Hh, H, gain, res, res / h ** (1 - 3 * b), pred, abs(res) / bound,
                     gain / h ** (1 - 2 * s), abs(res) / h ** (1 - 2 * s)))
    return rows


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "lattice"):
        print("== 1. lattice inequalities (value, claimed bound in brackets) ==")
        for b in (0.0, 0.05, 0.125, 0.21, 0.2298, 0.23):
            for n in (64, 256, 1024, 4096):
                L = lattice(n, b)
                cl = lattice_claims(L)
                print(f"b={b:.4f} n={n:5d}: " + ";  ".join(f"{k} {v:.4g}" for k, v in cl.items()), flush=True)
                if n <= 1024:
                    kw, kt = kernel_claim(L)
                    print(f"                 sup_x int|W-W_h| / h^t (<=25) {kw:.4g};  ||T-T_h||_1 / h^t (<=25) {kt:.4g}", flush=True)
    if mode in ("all", "boxed"):
        print("\n== 2. the boxed estimate (13) ==")
        print("columns: n, H_h, H, (w0/A^2)D_s, residual, residual/h^(1-3b), predicted limit, |residual|/bound, "
              "gain/h^(1-2s), |residual|/h^(1-2s)")
        sizes = [2 ** k for k in range(6, 16)]
        for b in (0.05, 0.125, 0.21, 0.22, 0.2298032773):
            K = K_value(b)
            print(f"b={b}: K={K:.9f}")
            for row in boxed(b, sizes, K):
                print("   %6d  %.9f  %.9f  %.9f  %+.3e  %+.4f  %+.4f  %.3e  %.4f  %.4f" % row, flush=True)


if __name__ == "__main__":
    main()
