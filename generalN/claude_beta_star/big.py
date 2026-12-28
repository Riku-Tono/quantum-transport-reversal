"""Parallel evaluation of c_N(infinity, beta) for large N (the O(n^2) pair sum split over processes).

    python big.py 0.3 100001 300001        prints the three parts and c / n^(1+beta) for each N

The linear systems are solved once in the parent (FFT + CG); the workers only accumulate pair sums.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cinf  # noqa: E402

_G = {}


def _init(n, beta, u, v):
    p = cinf.powers(n, beta)
    b, R, _, _ = cinf.rhs(n, p)
    _G.update(n=n, p=p, b=b, R=R, u=u, v=v)


def _work(rng):
    g = _G
    return cinf.pair_sums(g["n"], g["p"], g["b"], g["R"], g["u"], g["v"], rng[0], rng[1], split=True)


def chunks(n, nchunk):
    """Split d = 1..n-1 into ranges of roughly equal work (work per d is n - d)."""
    total = n * (n - 1) / 2.0
    edges = [1]
    for k in range(1, nchunk):
        target = total * k / nchunk                  # sum_{d'<d} (n-d') = (d-1)(2n-d)/2
        d = int(n - 0.5 - np.sqrt((n - 0.5) ** 2 - 2.0 * target)) + 1
        edges.append(max(edges[-1], min(d, n)))
    edges.append(n)
    return [(a, b) for a, b in zip(edges[:-1], edges[1:]) if b > a]


def c_parallel(N, beta, pool_size=8, info=None, pool=None):
    n = N - 1
    p = cinf.powers(n, beta)
    b, R, ru, rv = cinf.rhs(n, p)
    u, v = cinf.solve_cg(n, p, ru, rv, info=info)
    if n < 4000:
        return cinf.pair_sums(n, p, b, R, u, v, split=True)
    with Pool(pool_size, initializer=_init, initargs=(n, beta, u, v)) as pl:
        res = pl.map(_work, chunks(n, 8 * pool_size), chunksize=1)
    return tuple(float(np.sum([r[k] for r in res])) for k in range(3))


if __name__ == "__main__":
    beta = float(sys.argv[1])
    for a in sys.argv[2:]:
        N = int(a)
        t = time.time()
        info = []
        Cp, Cm, Ce = c_parallel(N, beta, info=info)
        n = N - 1
        s = n ** (1 + beta)
        print(f"beta={beta} N={N}: C_int+={Cp:.12e} C_int-={Cm:.12e} C_exit={Ce:.12e} c={Cp + Cm + Ce:+.10e} "
              f"c/n^(1+beta)={(Cp + Cm + Ce) / s:+.8f}  parts/n^(1+beta)=({Cp / s:+.6f},{Cm / s:+.6f},{Ce / s:+.6f}) "
              f"CG={info} [{time.time() - t:.0f}s]", flush=True)
