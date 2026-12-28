"""Attack on small/check_small.py: compare the integer certificates with the true lattice.

For an interval of s = 2 beta the certificate claims, for every s in the interval,
    lower gradient <= f_i(s), g_i(s) <= upper gradient        (i = 1..n-1)
    L(s) <= L_bound,   J(s) >= J_bound,   c_N / n^(1+beta) >= normalized.
The left sides are recomputed here in float64 from the definitions in small/README.md and from the
starting formula (cinf.py).  A single violation would refute the certificate.
"""
from __future__ import annotations

import importlib.util
import os
import sys
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / ".codex_math_dependencies"))
sys.path.insert(0, str(ROOT / "generalN" / "claude_beta_star"))
import cinf

spec = importlib.util.spec_from_file_location("check_small", HERE.parent / "beta_positivity" / "small" / "check_small.py")
cs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cs)
Q = cs.Q


def truth(n, s):
    beta = s / 2
    d = np.arange(1, n + 1)
    t = (n / d) ** beta
    k = t * t
    rho = k.sum() / n
    p = np.arange(1, n + 1)
    dist = np.abs(p[:, None] - p[None, :])
    kk = np.where(dist > 0, (n / np.maximum(dist, 1)) ** s, 0.0)
    M = (np.diag(kk.sum(1)) - kk) / n + 1.0 / n
    F = np.linalg.solve(M, k - rho)
    rH = -rho * np.ones(n)
    rH[-1] += rho * n
    H = np.linalg.solve(M, rH)
    w = ((n + 1 - p) / n) ** (1 - beta)
    tt = np.where(dist > 0, (n / np.maximum(dist, 1)) ** beta, 0.0)
    iu = np.triu_indices(n, 1)
    X = F[iu[0]] - F[iu[1]]
    Y = H[iu[1]] - H[iu[0]]
    L = np.sum(tt[iu] * w[iu[0]] * w[iu[1]] / (1 - beta) * X * (X + Y))
    J = np.sum((iu[1] - iu[0]) / n * tt[iu] * t[iu[0]] * t[iu[1]] * (2 * X + Y))
    return dict(f=F[:-1] - F[1:], g=H[1:] - H[:-1], L=L, J=J, rho=rho,
                c=cinf.c_dense(n + 1, beta) / n ** (1 + beta))


def certified(n, powers, a, b):
    low, high = cs.bounds(powers[a], n), cs.bounds(powers[b], n)
    f, h = cs.certificate(n, low, high, True)
    r, z = cs.certificate(n, low, high, False)
    # body of check_small.compare, kept verbatim so that loss and gain can be inspected
    t = high[1]
    w = [j * t[j - 1] for j in range(n, 0, -1)]
    y = [wi * (fi + hi) for wi, fi, hi in zip(w, f, h)]
    op = cs.toeplitz(t[:-1])
    loss = sum(fi * (yi * tw - wi * ty) for fi, yi, wi, tw, ty in zip(f, y, w, op(w), op(y)))
    t = low[0]
    weights = [j * t[j - 1] for j in range(1, n)]
    signed = cs.toeplitz(weights, [-x for x in weights])(t)
    gain = sum(ti * (2 * ri + zi) * si for ti, ri, zi, si in zip(t, r, z, signed))
    ratio, normalized = cs.compare(n, low, high, b)
    Lb = Fraction(200 * loss, (200 - b) * n * n * Q ** 5)
    Jb = Fraction(gain, n * Q ** 4)
    grad = lambda cum: np.diff(np.array([float(Fraction(v, Q)) for v in cum]))
    return dict(f_up=grad(f), g_up=grad(h), f_lo=grad(r), g_lo=grad(z), L=float(Lb), J=float(Jb),
                ratio=float(ratio), normalized=float(normalized))


def main():
    sizes = [int(v) for v in sys.argv[1:]] or [2, 3, 4, 7, 16, 61, 200, 512, 1024]
    last = max(sizes)
    powers = {b: [cs.power_floor(j, Fraction(b, 200)) for j in range(1, last + 1)] for b in cs.CUTS}
    worst = 1e9
    print("    n   100s interval   s tested   true c/n^(1+b)  certified   margins: grad(lo,up)  L  J  c")
    for n in sizes:
        for a, b in zip(cs.CUTS, cs.CUTS[1:]):
            cert = certified(n, powers, a, b)
            for s in (a / 100, (a + b) / 200, b / 100):
                tr = truth(n, s)
                scale_f = max(1e-300, np.max(np.abs(tr["f"])))
                scale_g = max(1e-300, np.max(np.abs(tr["g"])))
                m_lo = min(np.min(tr["f"] - cert["f_lo"]) / scale_f, np.min(tr["g"] - cert["g_lo"]) / scale_g) if n > 1 else 0
                m_up = min(np.min(cert["f_up"] - tr["f"]) / scale_f, np.min(cert["g_up"] - tr["g"]) / scale_g) if n > 1 else 0
                m_L = (cert["L"] - tr["L"]) / max(tr["J"], 1e-300)
                m_J = (tr["J"] - cert["J"]) / max(tr["J"], 1e-300)
                m_c = tr["c"] - cert["normalized"]
                margins = (m_lo, m_up, m_L, m_J, m_c)
                # tolerance for float64 noise of the reference solution only
                bad = min(margins) < -1e-9
                worst = min(worst, min(margins))
                print(f"{n:5d}   [{a:2d},{b:2d}]   {s:8.4f}   {tr['c']:12.6f}   {cert['normalized']:9.6f}   "
                      f"{m_lo:9.2e} {m_up:9.2e} {m_L:9.2e} {m_J:9.2e} {m_c:9.2e}" + ("   VIOLATED" if bad else ""), flush=True)
    print(f"smallest margin: {worst:.3e}")


if __name__ == "__main__":
    main()
