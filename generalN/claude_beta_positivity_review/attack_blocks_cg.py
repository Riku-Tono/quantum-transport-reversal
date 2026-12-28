"""Barriers of blocks/check_blocks.py against lattice solutions at n = 2^18 ... 2^22.

The dense comparison (attack_blocks.py) stops at n = 5000.  The five slabs with 2^18 <= n <= 2^34 and
the large-n end of the other slabs are tested here for the enclosure  f- <= f <= f+,  z- <= z <= z+
only: the two lattice equations are solved matrix-free (FFT product, Jacobi-preconditioned CG).
The five functional bounds need O(n^2) sums and are not recomputed at these sizes.
"""
from __future__ import annotations

import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

import attack_blocks as ab


class Lattice:
    """(L f)_p = eta sum_{q != p} (|p-q| eta)^(-s) (f_p - f_q), p = 1..n, matrix-free."""

    def __init__(self, n, s):
        self.n, self.s, self.eta = n, s, 1.0 / n
        d = np.arange(1, n, dtype=float)
        ker = self.eta * (d * self.eta) ** (-s)
        m = 1
        while m < 2 * n:
            m *= 2
        full = np.zeros(m)
        full[1:n] = ker
        full[m - n + 1:] = ker[::-1]
        self.m = m
        self.fk = np.fft.rfft(full)
        cs = np.concatenate(([0.0], np.cumsum(ker)))
        i = np.arange(n)
        self.diag = cs[i] + cs[n - 1 - i]

    def __call__(self, x):
        return self.diag * x - np.fft.irfft(self.fk * np.fft.rfft(x, self.m), self.m)[: self.n]

    def solve(self, rhs, tol=1e-13, maxit=400):
        rhs = rhs - rhs.mean()
        x = np.zeros(self.n)
        if not np.any(rhs):                     # s = 0: both right sides vanish and f = z = 0
            return x, 0.0, 0
        r = rhs.copy()
        z = r / self.diag
        z -= z.mean()
        p = z.copy()
        rz = float(r @ z)
        nb = float(np.linalg.norm(rhs))
        for it in range(maxit):
            Ap = self(p)
            alpha = rz / float(p @ Ap)
            x += alpha * p
            r -= alpha * Ap
            if np.linalg.norm(r) <= tol * nb:
                break
            z = r / self.diag
            z -= z.mean()
            rz2 = float(r @ z)
            p = z + (rz2 / rz) * p
            rz = rz2
        x -= x.mean()
        res = rhs - self(x)
        res -= res.mean()
        return x, float(np.linalg.norm(res)) / nb, it + 1


def solutions(n, s):
    eta = 1.0 / n
    p = np.arange(1, n + 1, dtype=float)
    Ap = (p * eta) ** (-s)
    Bp = (np.maximum(1, p - 1) * eta) ** (-s)
    r = eta * Ap.sum()
    t = eta * Bp.sum()
    L = Lattice(n, s)
    f, rf, itf = L.solve(1 - Ap / r)
    z, rz, itz = L.solve(1 - Bp / t)
    return f, z, r, t, max(rf, rz), max(itf, itz)


def main():
    np.seterr(all="raise")
    slabs = [(18, 34, 224, 228, .06), (18, 34, 228, 232, .04), (18, 34, 232, 234, .04), (18, 34, 234, 235, .04),
             (18, 34, 235, 236, .04), (10, 34, 220, 224, .05), (10, 34, 0, 64, .20), (10, 34, 128, 160, .14)]
    sizes = [2 ** 18, 2 ** 18 + 1, 3 * 2 ** 18 + 7, 2 ** 20, 2 ** 22]
    if len(sys.argv) > 1:
        sizes = [int(v) for v in sys.argv[1:]]
    worst = 1e9
    for slab in slabs:
        a, b, k, K, step = slab
        cert = ab.certificate(a, b, k, K, step)
        print(f"slab log2n {a}..{b}, 512s {k}..{K}: certified bound {cert['result']:.6f}", flush=True)
        for n in sizes:
            for s in (k / 512, K / 512):
                t0 = time.time()
                with np.errstate(all="ignore"):
                    f, z, r, t, res, its = solutions(n, s)
                gf = ab.enclosure_gap(cert["x"], cert["f"], cert["F"], f, n)
                gz = ab.enclosure_gap(cert["x"], cert["z"], cert["Z"], z, n)
                checks = dict(f_low=gf[0], f_up=gf[1], z_low=gz[0], z_up=gz[1], r_low=r - cert["rmin"],
                              r_up=cert["rmax"] - r, t_low=t - cert["rmin"], t_up=cert["tmax"] - t)
                bad = [name for name, v in checks.items() if v < 0]
                worst = min(worst, min(checks.values()))
                mono = bool(np.all(np.diff(f) >= -1e-11) and np.all(np.diff(z) >= -1e-11))
                print(f"  n={n:8d} s={s:.6f} CG residual {res:.1e} ({its} it)  monotone={mono}  "
                      f"min margin {min(checks.values()):.3e} ({min(checks, key=checks.get)})"
                      + ("   VIOLATED: " + ",".join(bad) if bad else "") + f"   [{time.time() - t0:.0f} s]", flush=True)
    print(f"smallest margin: {worst:.3e}")


if __name__ == "__main__":
    main()
