"""Two consistency attacks on the enclosures themselves.

1. blocks/check_blocks.py widens every float64 result by EPS = 2^-50 (and sums by 2^-30) instead of
   using an interval library.  If the certified bounds depended on the size of that padding, the
   rounding model would matter.  The slabs are recomputed with the padding multiplied by 2^10 and 2^20.
2. root/certify.py returns a ball for K(beta) from a trial function.  Balls obtained from different
   trial spaces (levels 2, 3, 4) are independent certificates of the same number and must overlap.
   An error bound that is too small would show up as two disjoint balls.
"""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path
from runpy import run_path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

HERE = Path(__file__).resolve().parent


def blocks():
    spec = importlib.util.spec_from_file_location("check_blocks", HERE.parent / "beta_positivity" / "blocks" / "check_blocks.py")
    cb = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cb)
    np.seterr(all="raise")
    slabs = [(18, 34, 235, 236, .04), (10, 34, 220, 224, .05), (10, 18, 232, 236, .045), (10, 34, 0, 64, .20)]
    print("== 1. certified bound of a slab as a function of the outward padding of every float64 operation ==")
    print("slab (log2 n, 512 s)            EPS=2^-50        EPS=2^-46        EPS=2^-42      change")
    import contextlib
    import io
    for slab in slabs:
        values = []
        for shift in (0, 4, 8):
            cb.EPS = 2.0 ** (-50 + shift)
            with contextlib.redirect_stdout(io.StringIO()):
                values.append(cb.check(*slab))
        cb.EPS = 2.0 ** -50
        a, b, k, K, _ = slab
        print(f"{a}..{b}, {k}..{K}".ljust(28) + "".join(f"{v:17.12f}" for v in values) + f"   {values[0] - values[2]:.2e}", flush=True)
    # How much room do the barrier checks have?  Repeat one slab with larger paddings until it fails.
    print("largest padding with which the barrier checks of slab 18..34, 235..236 still pass:")
    for shift in range(8, 30, 2):
        cb.EPS = 2.0 ** (-50 + shift)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                cb.check(18, 34, 235, 236, .04)
            print(f"   EPS = 2^{-50 + shift}: pass", flush=True)
        except ArithmeticError:
            print(f"   EPS = 2^{-50 + shift}: fails", flush=True)
            break
    cb.EPS = 2.0 ** -50


def power():
    """Exact test of the only transcendental function of check_blocks.py.

    power(x, k/m, lo) <= x^(k/m) <= power(x, k/m, hi) is decided with integers:
    for doubles y, x and m a power of two,  y^m <= x^k  is a comparison of two rationals.
    """
    from fractions import Fraction as Fr
    spec = importlib.util.spec_from_file_location("check_blocks", HERE.parent / "beta_positivity" / "blocks" / "check_blocks.py")
    cb = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cb)
    np.seterr(all="raise")
    rng = np.random.default_rng(7)
    xs = np.concatenate((10.0 ** rng.uniform(-11, 0, 400), rng.uniform(0, 1, 200),
                         [1.0, 0.5, 2.0 ** -10, 2.0 ** -18, 2.0 ** -34, 2.0 ** -35, 1 - 2.0 ** -52, 2.0 ** -52]))
    exps = [1 / 512, 3 / 512, 64 / 512, 117 / 512, 118 / 512, 235 / 512, 236 / 512, 276 / 512, 394 / 512, 511 / 512, 0.5, 1 - 236 / 1024]
    tested = bad = 0
    for t in exps + [-v for v in exps]:
        k, m = abs(t).as_integer_ratio()
        low = cb.power(xs, t, cb.lo)
        high = cb.power(xs, t, cb.hi)
        for x, a, b in zip(xs, low, high):
            X, A, B = Fr(float(x)), Fr(float(a)), Fr(float(b))
            if t > 0:
                ok = A ** m <= X ** k <= B ** m
            else:                                   # a <= x^(-k/m) <= b
                ok = A ** m * X ** k <= 1 <= B ** m * X ** k
            tested += 1
            bad += not ok
    print(f"== 0. power(x, t, lo/hi) against exact rational comparison: {tested} cases, {bad} violations ==")


def root():
    sys.path.insert(0, str(HERE.parents[1] / ".codex_math_dependencies"))
    core = run_path(str(HERE.parent / "beta_positivity" / "root" / "certify.py"))
    A, Q, ctx = core["A"], core["Q"], core["ctx"]
    certify, expand = core["certify"], core["expand"]
    ctx.dps = 95
    core["N"] = 190
    print("\n== 2. K(beta) from three trial spaces: the balls must overlap ==")
    points = [Q(3, 200), Q(1, 10), Q(137, 1000), Q(219, 1000), Q(2255, 10000), Q(2298032773285294, 10 ** 16),
              Q(2298032773285295, 10 ** 16), Q(2298033, 10 ** 7), Q(2445, 10000)]
    ok = True
    for b in points:
        balls, notes = [], []
        for level in (2, 3, 4):
            try:
                balls.append(certify(b, level, level))
                notes.append(f"{balls[-1].mid().str(17, radius=False)} +/- {float(balls[-1].rad()):.1e}")
            except ValueError:                      # two exponents of this trial space differ by an integer
                notes.append("(resonant: refused)")
            expand.cache_clear()
        overlap = all(x.overlaps(y) for x in balls for y in balls)
        ok = ok and overlap
        print(f"beta={b}: " + "   ".join(notes) + f"   overlap={overlap}", flush=True)
    print("all balls overlap" if ok else "DISJOINT BALLS FOUND")


if __name__ == "__main__":
    which = sys.argv[1:] or ["power", "blocks", "root"]
    if "power" in which:
        power()
    if "blocks" in which:
        blocks()
    if "root" in which:
        root()
