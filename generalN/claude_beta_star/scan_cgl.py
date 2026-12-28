"""Zero crossing of c_N(infinity, beta) in N with the block-coarse-grained lattice (cgl.py).

    python scan_cgl.py nc 0.30 0.29 ...      N_c(beta) by root finding in log n
    python scan_cgl.py table 0.1 0.2 ...     c_N / n^(1+beta) for N = 1e2 .. 1e40 next to the asymptotic forms

The root search uses Richardson extrapolation over delta = 0.08, 0.04; the root is then re-evaluated
with delta = 0.04, 0.02 and the change is reported as the uncertainty.
"""
import json
import math
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cgl  # noqa: E402
import continuum as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def asym(beta, n, Kreg, order=2):
    """K_reg - a Z4 (+ a3 zeta(3 beta) n^-(1-3 beta)),  Z4 = 1/(1-4b) + zeta(4b) n^-(1-4b)  (log n + gamma at b = 1/4)."""
    a = C.a_coeff(beta)
    e4 = 1.0 - 4.0 * beta
    L = math.log(n)
    if abs(e4) < 1e-9:
        Z4 = L + float(mp.euler)
    else:
        Z4 = 1.0 / e4 + float(mp.zeta(4 * beta)) * math.exp(-e4 * L)
    val = Kreg - a * Z4
    if order >= 2:
        val += C.a3_coeff(beta) * float(mp.zeta(3 * beta)) * math.exp(-(1.0 - 3.0 * beta) * L)
    return val


def f_cgl(beta, L, delta=0.08):
    n = int(round(math.exp(L)))
    ext, fine, coarse = cgl.c_cgl(n, beta, delta=delta)
    sc = float(n) ** (1.0 + beta)
    return ext / sc, fine / sc, n


def find_nc(beta, log):
    t0 = time.time()
    Kreg = C.K_extrapolated(beta, delta=0.16, levels=3)["Kreg"]
    lo, hi = math.log(50.0), math.log(1e45)
    for order in (2, 1):
        flo, fhi = asym(beta, math.exp(lo), Kreg, order), asym(beta, math.exp(hi), Kreg, order)
        if flo > 0 > fhi:
            a, b = lo, hi
            for _ in range(80):
                m = 0.5 * (a + b)
                if asym(beta, math.exp(m), Kreg, order) > 0:
                    a = m
                else:
                    b = m
            if order == 2:
                L2 = 0.5 * (a + b)
            else:
                L1 = 0.5 * (a + b)
        else:
            if order == 2:
                L2 = None
            else:
                L1 = None
    guess = L2 if L2 is not None else (L1 if L1 is not None else math.log(1e6))
    log(f"beta={beta}: K_reg={Kreg:.7f}; asymptotic estimate of N_c: 3-term {math.exp(L2) if L2 else float('nan'):.4g}, "
        f"2-term {math.exp(L1) if L1 else float('nan'):.4g}")
    # bracket
    a = max(math.log(200.0), guess - 0.6)
    fa, _, na = f_cgl(beta, a)
    log(f"    n={na:.6g}: c/n^(1+beta)={fa:+.3e}")
    step = 0.6
    if fa < 0:
        b, fb = a, fa
        while True:
            a = b - step
            fa, _, na = f_cgl(beta, a)
            log(f"    n={na:.6g}: c/n^(1+beta)={fa:+.3e}")
            if fa > 0:
                break
            b, fb = a, fa
            step *= 1.5
    else:
        while True:
            b = a + step
            fb, _, nb = f_cgl(beta, b)
            log(f"    n={nb:.6g}: c/n^(1+beta)={fb:+.3e}")
            if fb < 0:
                break
            a, fa = b, fb
            step *= 1.5
    side = 0
    cache = {}

    def g(L):
        n = int(round(math.exp(L)))
        if n not in cache:
            cache[n] = f_cgl(beta, math.log(n))[0]
            log(f"    n={n:.10g}: c/n^(1+beta)={cache[n]:+.3e}")
        return cache[n], n

    fa, na = g(a)
    fb, nb = g(b)
    for _ in range(40):
        if nb - na <= 1 or (nb - na) < 2e-6 * na:
            break
        x = (math.log(na) * fb - math.log(nb) * fa) / (fb - fa)
        nx = int(round(math.exp(x)))
        nx = min(max(nx, na + 1), nb - 1)
        fx, nx = g(math.log(nx))
        if fx < 0:
            nb, fb = nx, fx
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            na, fa = nx, fx
            if side == 1:
                fb *= 0.5
            side = 1
    fa, fb = cache[na], cache[nb]
    Lr = (math.log(na) * fb - math.log(nb) * fa) / (fb - fa)
    # slope over +-3 % and the effect of the finer pair of meshes
    f_up = f_cgl(beta, Lr + 0.03)[0]
    f_dn = f_cgl(beta, Lr - 0.03)[0]
    slope = (f_up - f_dn) / 0.06
    f2, _, n2 = f_cgl(beta, math.log(nb), delta=0.04)
    dL = -(f2 - fb) / slope
    Nc = math.exp(Lr + dL) + 1.0
    res = dict(beta=beta, Nc=Nc, log10Nc=math.log10(Nc), Nc_coarse=math.exp(Lr) + 1.0, rel_shift=dL, n_lo=na, n_hi=nb,
               slope_dlogn=slope, Kreg=Kreg, Nc_asym3=(math.exp(L2) if L2 else None), Nc_asym2=(math.exp(L1) if L1 else None),
               seconds=time.time() - t0)
    log(f"    => N_c = {Nc:.7g}  (finer meshes moved log N by {dL:+.1e}; slope d(c/n^(1+beta))/dlog n = {slope:.4f})  [{res['seconds']:.0f}s]")
    return res


def table(beta, log):
    r = C.K_extrapolated(beta, delta=0.16, levels=3)
    Kreg, a = r["Kreg"], r["a"]
    e4 = 1.0 - 4.0 * beta
    K = Kreg - a / e4 if e4 > 0 else float("nan")
    log(f"beta={beta}: K_reg={Kreg:.7f}  a={a:.7f}  K={K:+.7f}")
    log("      N        c/n^(1+beta)   K_reg - a Z4    + a3 zeta(3b) n^-(1-3b)    C_int+      C_int-      C_exit")
    rows = []
    for k in [2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40]:
        n = 10 ** k
        ext, fine, coarse = cgl.c_cgl(n, beta, delta=0.08, parts=True)
        sc = float(n) ** (1.0 + beta)
        val = float(ext.sum()) / sc
        a1 = asym(beta, n, Kreg, 1)
        a2 = asym(beta, n, Kreg, 2)
        rows.append(dict(log10n=k, c=val, asym2=a1, asym3=a2, parts=[float(x) / sc for x in ext]))
        log(f"   1e{k:<3d}   {val:+.7f}     {a1:+.7f}      {a2:+.7f}          " + "  ".join(f"{float(x) / sc:+.6f}" for x in ext))
    return dict(beta=beta, Kreg=Kreg, a=a, K=K, rows=rows)


if __name__ == "__main__":
    mode = sys.argv[1]
    fh = open(os.path.join(HERE, "results", f"scan_cgl_{mode}_log.txt"), "a", encoding="utf-8")

    def log(s):
        print(s, flush=True)
        fh.write(s + "\n")
        fh.flush()

    for arg in sys.argv[2:]:
        res = find_nc(float(arg), log) if mode == "nc" else table(float(arg), log)
        with open(os.path.join(HERE, "results", f"scan_cgl_{mode}.jsonl"), "a", encoding="utf-8") as jf:
            jf.write(json.dumps(res) + "\n")
