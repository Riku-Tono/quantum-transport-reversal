"""Checks of the limit formula and of the fast evaluator.

(1) beta = 1, N = 3..13: Fractions against the exact c_N(infinity) stored by exact_strong_noise.py.
(2) non-integer beta: the triangle sum of Theorem 3 at q = 10^k (mpmath, 60 digits) must converge
    to the limit formula like 1/q.
(3) beta = 0: c = N - 2.
(4) dense float64 against mpmath; FFT/CG evaluator against the dense one.
(5) known first-negative sizes: beta = 1 -> 14, 0.5 -> 76, 0.4 -> 246.

Run:  python check_formula.py        (about 2 min)
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cinf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    t0 = time.time()
    ref = json.load(open(os.path.join(HERE, "..", "results", "exact_strong_noise_beta1.json")))
    ok = True
    print("(1) beta = 1, exact rational comparison with results/exact_strong_noise_beta1.json")
    for e in ref:
        if e.get("c_at_infinity") is None:
            continue
        N = e["N"]
        mine = cinf.c_exact_fraction(N, 1)
        same = (mine == Fr(e["c_at_infinity"]))
        ok &= same
        print(f"    N={N:2d}  identical={same}  c={float(mine):+.10f}")
    ci, ce = cinf.c_exact_fraction(14, 1, parts=True)
    print(f"    N=14  C_int={float(ci):+.4f}  C_exit={float(ce):+.4f}  c={float(ci + ce):+.6f}")

    print("(2) Theorem 3 triangle sum at finite q -> limit formula (mpmath, 60 digits)")
    for N, beta in ((5, "0.3"), (7, "0.1"), (8, "0.45"), (9, "0.75"), (6, "1.7")):
        ci, ce = cinf.c_limit_mp(N, beta)
        lim = ci + ce
        errs = []
        for k in (6, 12, 24):
            cq = cinf.c_theorem3_mp(N, beta, mp.mpf(10) ** k)
            errs.append(abs(cq - lim))
        ratio_ok = errs[0] < mp.mpf(10) ** -4 and errs[1] < mp.mpf(10) ** -10 and errs[2] < mp.mpf(10) ** -22
        ok &= bool(ratio_ok)
        print(f"    N={N} beta={beta}: limit={mp.nstr(lim, 15)}  |c(q)-limit| at q=1e6,1e12,1e24: "
              + ", ".join(mp.nstr(x, 3) for x in errs) + f"  ok={bool(ratio_ok)}")

    print("(3) beta = 0: c = N - 2")
    for N in (3, 10, 57):
        c = cinf.c_dense(N, 0.0)
        ok &= abs(c - (N - 2)) < 1e-10
        print(f"    N={N}: c={c:.12f}")

    print("(4) float64 implementations")
    for N, beta in ((12, 0.3), (20, 0.1), (30, 0.45)):
        ci, ce = cinf.c_limit_mp(N, beta, dps=40)
        cd = cinf.c_dense(N, beta)
        ok &= abs(cd - float(ci + ce)) < 1e-10 * max(1.0, abs(float(ci)))
        print(f"    N={N} beta={beta}: mp={mp.nstr(ci + ce, 14)}  dense={cd:.12f}")
    for N, beta in ((500, 0.1), (500, 0.3), (1500, 0.2), (1500, 0.45), (800, 0.8), (600, 1.0)):
        info = []
        pd = cinf.c_dense(N, beta, parts=True)
        pf = cinf.c_fast(N, beta, parts=True, info=info)
        scale = abs(pd[0]) + abs(pd[1]) + abs(pd[2])
        err = max(abs(a - b) for a, b in zip(pd, pf)) / scale
        ok &= err < 1e-10
        print(f"    N={N} beta={beta}: dense c={sum(pd):+.8e}  fast c={sum(pf):+.8e}  rel.err(parts)={err:.1e}  "
              f"CG iterations={[i for i, _ in info]} residuals={[f'{r:.1e}' for _, r in info]}")

    print("(5) first negative N")
    for beta, Nc in ((1.0, 14), (0.5, 76), (0.4, 246)):
        a = cinf.c_dense(Nc - 1, beta)
        b = cinf.c_dense(Nc, beta)
        ok &= (a > 0 > b)
        print(f"    beta={beta}: c_{Nc - 1}={a:+.4f}  c_{Nc}={b:+.4f}")
    print("ALL OK" if ok else "FAILED", f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
