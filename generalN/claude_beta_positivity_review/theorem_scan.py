"""Direct tests of the statement itself (no part of the proof is used).

1. c_N(inf, beta) > n^(5 beta) / 32 on a grid: every n = 2..600 and a geometric ladder up to 24000,
   beta in [0, beta_*] (float64, cinf.py).
2. beta = beta_* (midpoint of the certified bracket), n = 1e3 ... 1e40 with the block-coarse-grained
   lattice (cgl.py):  c_N / n^(5 beta_*)  against  C_* + a_3 zeta(3 beta_*) n^(-beta_*).
   C_* is recomputed here with mpmath from 2 (1-2b)^4 B(2-b,1-b)/(1-b) * (-zeta(4b)).
3. The rounded input 0.2298033: where the two-term law K + C n^-(1-4b) changes sign.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "generalN" / "claude_beta_star"))
import cgl
import cinf

BSTAR = "0.22980327732852945"


def constants():
    mp.mp.dps = 30
    b = mp.mpf(BSTAR)
    a = 2 * (1 - 2 * b) ** 4 * mp.beta(2 - b, 1 - b) / (1 - b)
    C = -a * mp.zeta(4 * b)
    a3 = 2 * (1 - 2 * b) ** 3 / (1 - b) * mp.zeta(3 * b)
    print("== constants at the midpoint of the certified bracket (mpmath) ==")
    print("C_* =", mp.nstr(C, 15), "   proof: 2.117515282630 < C_* < 2.117515282631")
    print("gamma = 1/(1-4 beta_*) =", mp.nstr(1 / (1 - 4 * b), 15), "   proof: 12.378245919727 < gamma < 12.378245919728")
    print("a_3 zeta(3 beta_*) =", mp.nstr(a3, 8))
    kp = mp.mpf("-84.4063098")
    print("C_*/(-K') with K' = -84.4063098:", mp.nstr(C / -kp, 10), "   proof: 0.02508716808 .. 0.02508716814")
    Kr = mp.mpf("-1.913617375e-6")
    br = mp.mpf("0.2298033")
    ar = 2 * (1 - 2 * br) ** 4 * mp.beta(2 - br, 1 - br) / (1 - br)
    Cr = -ar * mp.zeta(4 * br)
    nc = (Cr / -Kr) ** (1 / (1 - 4 * br))
    print("rounded input 0.2298033: two-term law changes sign near n =", mp.nstr(nc, 4), "= 2^" + mp.nstr(mp.log(nc, 2), 5),
          "  (the counterexample of the proof is n = 2^400)")
    return float(C), float(a3)


def grid():
    print("\n== 1. direct grid: min over n of 32 c_N / n^(5 beta)  (must be > 1) ==")
    ladder = sorted(set(list(range(2, 601)) + [int(round(600 * 1.25 ** k)) for k in range(1, 17)] + [24000]))
    betas = [0.0, 0.01, 0.03, 0.06, 0.1, 0.14, 0.18, 0.2, 0.21, 0.22, 0.225, 0.2295, float(BSTAR)]
    worst = 1e9
    for beta in betas:
        best = (1e99, 0)
        for n in ladder:
            if beta == 0.0 and n > 399:
                c = n - 1.0                 # all couplings equal: c_N = N - 2 exactly (the CG right side vanishes)
            else:
                c = cinf.c_auto(n + 1, beta)
            best = min(best, (32 * c / n ** (5 * beta), n))
        worst = min(worst, best[0])
        print(f"beta={beta:.14f}: min = {best[0]:.4f} at n = {best[1]}   ({len(ladder)} sizes up to {ladder[-1]})", flush=True)
    print(f"smallest value on the grid: {worst:.4f}")


def large(C, a3):
    print("\n== 2. beta = beta_*, coarse-grained lattice: c_N / n^(5 beta_*) ==")
    print("        n        cgl (Richardson)   cgl (delta=0.02)   C_* + a_3 zeta(3b) n^-b    difference")
    b = float(BSTAR)
    for ex in (3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40):
        n = 10 ** ex
        ext, fine, coarse = cgl.c_cgl(n, b)
        sc = float(n) ** (5 * b)
        pred = C + a3 * float(n) ** (-b)
        print(f"   1e{ex:<3d}   {ext / sc:14.6f}   {fine / sc:14.6f}   {pred:14.6f}   {ext / sc - pred:+.2e}", flush=True)
    print("direct (cinf.py) for comparison:")
    for n in (1000, 10000, 30000):
        c = cinf.c_auto(n + 1, b)
        print(f"   n={n}: {c / n ** (5 * b):.6f}   prediction {C + a3 * n ** (-b):.6f}", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["grid", "large"]
    C, a3 = constants()
    if "grid" in which:
        grid()
    if "large" in which:
        large(C, a3)
