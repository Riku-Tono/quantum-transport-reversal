"""The five functional bounds of the hardest slab (2^18 <= n <= 2^34, 235 <= 512 s <= 236) at n = 2^18.

attack_blocks.py compares neg, pos, ex, ij, ej with the lattice only for n <= 5000 (slabs that start
at 2^10).  Here the same comparison is made at the small-n end of a slab that starts at 2^18:
f and z come from the matrix-free solver of attack_blocks_cg.py and the O(n^2) pair sums are split
over four processes.

    python attack_blocks_big.py [log2 n] [512 s] [slab: a b k K step]
"""
from __future__ import annotations

import os
import sys
import time
from multiprocessing import Pool

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


def chunk(args):
    n, s, f, z, r, t, d_lo, d_hi = args
    beta, eta = s / 2, 1.0 / n
    m = np.arange(1, n + 1, dtype=float)
    pw = (m * eta) ** (-beta)                 # (m eta)^(-beta), m = 1..n
    twom = 2.0 * m * eta
    neg = pos = ex = ij = ej = 0.0
    B1, B2, B3, B4 = (np.empty(n) for _ in range(4))
    for dd in range(d_lo, d_hi):
        D = dd * eta
        L = n - dd                            # number of pairs
        G = B1[:L]
        G[0] = 0.0
        if L > 1:
            g = B2[: L - 1]
            np.add(twom[: L - 1], D, out=g)
            g *= pw[: L - 1]
            g *= pw[dd: n - 1]
            g *= eta
            np.cumsum(g, out=G[1:])
        W = B2[:L]
        np.subtract(G, G[::-1], out=W)        # (G_D(p-1) - G_D(n-q)) for p = 1..L
        W *= D ** (-beta)
        Fd = B3[:L]
        np.subtract(f[dd:], f[:L], out=Fd)
        Zd = B4[:L]
        np.subtract(z[dd:], z[:L], out=Zd)
        Zd = Zd[::-1]
        # exit part
        ex += D ** (1 - beta) * float(np.dot(pw[:L] * pw[dd:], 2 * Fd + Zd))
        prod = Fd * (Fd + Zd)
        prod *= W
        part = float(prod[prod > 0].sum())
        pos += part
        neg += part - float(prod.sum())
        ij += D ** (-beta) * G[L - 1] * (f[-1] - f[L - 1])
        ej += D ** (1 - beta) * pw[L - 1]
    return (neg * eta * eta, pos * eta * eta, ex * eta * eta / r, ij * eta / t, ej * eta / (r * t))


def main():
    import attack_blocks as ab
    import attack_blocks_cg as cg
    logn = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    s512 = float(sys.argv[2]) if len(sys.argv) > 2 else 236.0
    slab = tuple(float(v) if i == 4 else int(v) for i, v in enumerate(sys.argv[3:8])) if len(sys.argv) > 7 else (18, 34, 235, 236, .04)
    n, s = 2 ** logn, s512 / 512
    t0 = time.time()
    np.seterr(all="raise")
    cert = ab.certificate(*slab)
    with np.errstate(all="ignore"):
        f, z, r, t, res, its = cg.solutions(n, s)
    print(f"slab {slab}: certified bound {cert['result']:.6f};  n = 2^{logn}, s = {s512}/512, CG residual {res:.1e}", flush=True)
    edges = np.linspace(1, n, 65).astype(int)
    edges[-1] = n
    jobs = [(n, s, f, z, r, t, int(a), int(b)) for a, b in zip(edges[:-1], edges[1:])]
    np.seterr(all="warn")
    with Pool(4) as pool:
        parts = pool.map(chunk, jobs, chunksize=1)
    neg, pos, ex, ij, ej = (sum(p[i] for p in parts) for i in range(5))
    value = 2 * (pos + ex + ij + ej - neg)
    print(f"true pieces:      neg {neg:.6f}  pos {pos:.6f}  ex {ex:.6f}  ij {ij:.6f}  ej {ej:.6f}   2(sum) = {value:.6f}")
    print(f"certified bounds: neg {cert['neg']:.6f}  pos {cert['pos']:.6f}  ex {cert['ex']:.6f}  ij {cert['ij']:.6f}  ej {cert['ej']:.6f}   2(sum) = {cert['result']:.6f}")
    ok = cert["neg"] >= neg and cert["pos"] <= pos and cert["ex"] <= ex and cert["ij"] <= ij and cert["ej"] <= ej
    gf = ab.enclosure_gap(cert["x"], cert["f"], cert["F"], f, n)
    gz = ab.enclosure_gap(cert["x"], cert["z"], cert["Z"], z, n)
    print(f"barrier margins: f {gf[0]:.3e} {gf[1]:.3e}   z {gz[0]:.3e} {gz[1]:.3e}")
    print(("all five bounds hold" if ok else "VIOLATED") + f"   [{time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main()
