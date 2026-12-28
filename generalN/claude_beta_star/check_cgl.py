"""Accuracy of the block-coarse-grained lattice (cgl.py) against the direct evaluation (cinf.py).

The error is (c_cgl - c_exact) divided by the sum of the absolute values of the three parts.
Also checks the block sums of x^(-tau) beyond 2^53 against closed forms.

Run:  python check_cgl.py        (about 3 min; writes results/check_cgl.txt)
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import big  # noqa: E402
import cgl  # noqa: E402
import cinf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    t0 = time.time()
    with open(os.path.join(HERE, "results", "check_cgl.txt"), "w", encoding="utf-8") as fh:
        def log(s):
            print(s, flush=True)
            fh.write(s + "\n")
            fh.flush()

        log("      N   beta   c/scale      error/scale, Richardson over delta = 0.08, 0.04   and over 0.04, 0.02")
        for N, beta in ((1001, 0.05), (5001, 0.20), (20001, 0.25), (20001, 0.40), (100001, 0.30), (5001, 0.50),
                        (20001, 0.55), (5001, 0.60), (20001, 0.70), (3001, 0.90), (3001, 1.50)):
            if N > 50000:
                ex = np.array(big.c_parallel(N, beta, pool_size=4))
            elif N <= 400:
                ex = np.array(cinf.c_dense(N, beta, parts=True))
            else:
                ex = np.array(cinf.c_fast(N, beta, parts=True))
            sc = float(np.abs(ex).sum())
            errs = []
            for d0 in (0.08, 0.04):
                ext, fine, coarse = cgl.c_cgl(N - 1, beta, delta=d0, parts=True)
                errs.append((float(ext.sum()) - float(ex.sum())) / sc)
            log(f" {N:6d}   {beta:4.2f}   {float(ex.sum()) / sc:+.4f}      {errs[0]:+.1e}                                        {errs[1]:+.1e}"
                f"     [{time.time() - t0:.0f}s]")
        log("block sums  sum_{x=x0}^{x0+w-1} x^(-tau)  beyond 2^53 (tau = 0.46): value and the leading closed form x0^(-tau) * w")
        H = cgl.Harm(0.46)
        for x0, w in ((1e15, 1.0), (1e18, 1.0), (1e30, 1.0), (1e30, 1e20)):
            got = float(H.block(np.array([x0]), np.array([w]))[0])
            log(f"   x0={x0:.0e} w={w:.0e}: {got:.12e}   x0^(-tau) w = {x0 ** -0.46 * w:.12e}   ratio - 1 = {got / (x0 ** -0.46 * w) - 1:+.1e}")
        log("c_N / n^(1+beta) at beta = 0.1 across 2^53 (must be continuous; K = 1.1736480)")
        for k in (14, 15, 16, 17, 20):
            ext, _, _ = cgl.c_cgl(10 ** k, 0.1, delta=0.08)
            log(f"   N = 1e{k}: {ext / float(10 ** k) ** 1.1:.7f}")
