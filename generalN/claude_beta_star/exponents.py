"""Growth exponent of |c_N(infinity, beta)|:  p(beta) = 1+beta (beta<1/4), 5 beta (1/4..1/2); estimates beyond 1/2 (see predicted()).

Local exponents d log|c| / d log n are measured
  * with the block-coarse-grained lattice at n = 1e20, 1e30, 1e40 for beta <= 0.6,
  * with the direct evaluator (FFT + CG) at N = 10001, 20001, 40001 for beta = 0.7 .. 1.0,
  * with the direct evaluator (dense solve) at N = 2001, 4001, 8001 for beta > 1.
The last two groups are far from the asymptotic regime and are shown as they are.
For 1/4 < beta < 1/2 the predicted amplitude is  c_N / n^(5 beta) -> -a(beta) zeta(4 beta).

Run:  python exponents.py        (about 25 min)
"""
import json
import math
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cgl  # noqa: E402
import cinf  # noqa: E402
import continuum as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def predicted(beta):
    """1+b on [0, 1/4]; 5b on [1/4, 1/2] (both derived and checked); beyond 1/2 a scaling estimate only:
    4-3b on [1/2, 3/4], 1+b on [3/4, 3/2], 7-3b on [3/2, 2], 1 above 2."""
    if beta < 0.25:
        return 1.0 + beta
    if beta < 0.5:
        return 5.0 * beta
    if beta < 0.75:
        return 4.0 - 3.0 * beta
    if beta < 1.5:
        return 1.0 + beta
    if beta < 2.0:
        return 7.0 - 3.0 * beta
    return 1.0


if __name__ == "__main__":
    t0 = time.time()
    out = open(os.path.join(HERE, "results", "exponents.txt"), "a", encoding="utf-8")
    jpath = os.path.join(HERE, "results", "exponents.json")
    rows = json.load(open(jpath)) if os.path.exists(jpath) else []       # finished exponents are not recomputed
    done = {(r["method"], r["beta"]) for r in rows}
    for r in rows:
        r["p_pred"] = predicted(r["beta"])

    def log(s):
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()

    def save():
        json.dump(rows, open(os.path.join(HERE, "results", "exponents.json"), "w"), indent=1)

    log("direct evaluation, FFT + CG, N = 10001, 20001, 40001")
    log(" beta   p_pred   local exponent 1e4..2e4   2e4..4e4      c_N at 40001")
    for beta in (0.7, 0.8, 0.9, 1.0):
        if ("direct", beta) in done:
            continue
        vals = [float(cinf.c_fast(N, beta)) for N in (10001, 20001, 40001)]
        e1 = math.log(abs(vals[1] / vals[0])) / math.log(2.0)
        e2 = math.log(abs(vals[2] / vals[1])) / math.log(2.0)
        rows.append(dict(beta=beta, p_pred=predicted(beta), local=[e1, e2], method="direct", c=vals))
        log(f" {beta:4.2f}   {predicted(beta):5.3f}    {e1:7.4f}   {e2:7.4f}     {vals[2]:+.5e}   [{time.time() - t0:.0f}s]")
        save()
    log("direct evaluation, dense solve, N = 2001, 4001, 8001")
    for beta in (1.25, 1.5, 2.0):
        if ("direct", beta) in done:
            continue
        vals = [float(cinf.c_dense(N, beta)) for N in (2001, 4001, 8001)]
        e1 = math.log(abs(vals[1] / vals[0])) / math.log(2.0)
        e2 = math.log(abs(vals[2] / vals[1])) / math.log(2.0)
        rows.append(dict(beta=beta, p_pred=predicted(beta), local=[e1, e2], method="direct", c=vals))
        log(f" {beta:4.2f}   {predicted(beta):5.3f}    {e1:7.4f}   {e2:7.4f}     {vals[2]:+.5e}   [{time.time() - t0:.0f}s]")
        save()
    log("coarse-grained lattice (delta = 0.08, 0.04, Richardson), n = 1e20, 1e30, 1e40")
    log(" beta   p_pred   local exponent 1e20..1e30   1e30..1e40     c/n^p at 1e40     -a zeta(4 beta)")
    for beta in (0.10, 0.20, 0.30, 0.35, 0.40, 0.45, 0.55, 0.60, 0.70):
        if ("cgl", beta) in done:
            continue
        vals = [cgl.c_cgl(10 ** k, beta, delta=0.08)[0] for k in (20, 30, 40)]
        e1 = math.log(abs(vals[1] / vals[0])) / math.log(1e10)
        e2 = math.log(abs(vals[2] / vals[1])) / math.log(1e10)
        p = predicted(beta)
        amp = vals[2] / (10.0 ** (40 * p))
        ref = -C.a_coeff(beta) * float(mp.zeta(4 * beta)) if 0.25 < beta < 0.5 else None
        rows.append(dict(beta=beta, p_pred=p, local=[e1, e2], amp=amp, amp_pred=ref, method="cgl"))
        log(f" {beta:4.2f}   {p:5.3f}    {e1:7.4f}   {e2:7.4f}          {amp:+.6e}   "
            + (f"{ref:+.6e}" if ref is not None else "     -") + f"   [{time.time() - t0:.0f}s]")
        save()
