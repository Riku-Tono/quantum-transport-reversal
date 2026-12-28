"""First size with a negative coefficient, N_c(beta) = min{N >= 3 : c_N(infinity, beta) < 0}, for beta < 0.4.

For every beta:
  1. every N from 3 to FULL (default 1500) is evaluated, so no early sign change is missed there;
  2. beyond FULL the sign is sampled on a geometric grid (ratio 1.25) until it turns negative;
  3. the bracket is closed with the Illinois variant of regula falsi applied to c_N / n^(1+beta) as a
     function of log n, down to consecutive integers when N <= EXACT, else to a relative width 0.5 %.
Step 3 assumes a single sign change inside the bracket; step 2 can miss a narrow negative window
between grid points.  Both are stated in the report.

Run:  python scan_Nc.py 0.40 0.39 ...          (appends to results/scan_Nc.jsonl)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json
import math
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import big  # noqa: E402
import cinf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FULL = 1500
EXACT = 400000
NCAP = 1300000
POOL = 4


def evaluate(N, beta):
    if N <= 400:
        parts = cinf.c_dense(N, beta, parts=True)
    elif N < 30000:
        parts = cinf.c_fast(N, beta, parts=True)
    else:
        parts = big.c_parallel(N, beta, pool_size=POOL)
    parts = tuple(float(x) for x in parts)
    return sum(parts), parts


def run(beta, log):
    t0 = time.time()
    cache = {}

    def f(N):
        if N not in cache:
            cache[N] = evaluate(N, beta)
            c, parts = cache[N]
            log(f"    N={N:8d}  c={c:+.8e}  c/n^(1+beta)={c / (N - 1) ** (1 + beta):+.8f}  "
                f"margin={abs(c) / sum(abs(x) for x in parts):.1e}  [{time.time() - t0:.0f}s]")
        return cache[N][0]

    log(f"beta={beta}")
    first_neg = None
    cmax = (-1e300, None)
    for N in range(3, FULL + 1):
        c, _ = evaluate(N, beta)
        cache[N] = (c, _)
        if c > cmax[0]:
            cmax = (c, N)
        if c < 0:
            first_neg = N
            break
    if first_neg is not None:
        lo, hi = first_neg - 1, first_neg
        log(f"    full scan 3..{first_neg}: first negative at N={first_neg}")
    else:
        log(f"    full scan 3..{FULL}: all positive; max so far c={cmax[0]:.6g} at N={cmax[1]}")
        lo = FULL
        N = FULL
        hi = None
        while N < NCAP:
            N = min(NCAP, int(math.ceil(N * 1.25)))
            if f(N) < 0:
                hi = N
                break
            lo = N
        if hi is None:
            log(f"    no sign change up to N={NCAP}")
            return dict(beta=beta, Nc=None, positive_up_to=NCAP, seconds=time.time() - t0)
        g = lambda M: f(M) / (M - 1) ** (1 + beta)
        flo, fhi = g(lo), g(hi)
        side = 0
        while hi - lo > 1 and (hi <= EXACT or hi / lo > 1.005):
            x = (math.log(lo) * fhi - math.log(hi) * flo) / (fhi - flo)
            M = int(round(math.exp(x)))
            M = min(max(M, lo + 1), hi - 1)
            fm = g(M)
            if fm < 0:
                hi, fhi = M, fm
                if side == -1:
                    flo *= 0.5
                side = -1
            else:
                lo, flo = M, fm
                if side == 1:
                    fhi *= 0.5
                side = 1
    out = dict(beta=beta, Nc=hi if hi - lo == 1 else None, lo=lo, hi=hi,
               c_lo=cache[lo][0], c_hi=cache[hi][0], parts_lo=cache[lo][1], parts_hi=cache[hi][1],
               full_scan_to=min(FULL, hi), seconds=time.time() - t0)
    log(f"    => N_c in ({lo}, {hi}]  c_lo={out['c_lo']:+.6g}  c_hi={out['c_hi']:+.6g}  [{out['seconds']:.0f}s]")
    return out


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    fh = open(os.path.join(HERE, "results", "scan_Nc_log.txt"), "a", encoding="utf-8")

    def log(s):
        print(s, flush=True)
        fh.write(s + "\n")
        fh.flush()

    for a in sys.argv[1:]:
        res = run(float(a), log)
        with open(os.path.join(HERE, "results", "scan_Nc.jsonl"), "a", encoding="utf-8") as jf:
            jf.write(json.dumps(res) + "\n")
