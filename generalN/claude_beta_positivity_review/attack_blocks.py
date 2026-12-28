"""Attack on blocks/check_blocks.py: compare every certified bound with the true lattice.

For one slab (log2 n in [a,b], 512 s in [k,K]) the certificate produces
    - step functions f-, f+, z-, z+ that should enclose the lattice solutions for EVERY n, s of the slab,
    - five numbers neg, pos, ex, ij, ej that should bound the five pieces of c_N / (2 n^(1+beta)).
Here the same objects are recomputed with the functions of check_blocks.py and tested against
dense float64 solutions of the lattice equations at sizes inside the slab (including sizes that
are not powers of two, so that lattice cells and certificate blocks do not line up).

A single violation would refute the certificate.  Passing proves nothing about the rounding.
"""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("check_blocks", HERE.parent / "beta_positivity" / "blocks" / "check_blocks.py")
cb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cb)
lo, hi, power, total = cb.lo, cb.hi, cb.power, cb.total


def certificate(a, b, k, K, step):
    """Copy of check_blocks.check() that returns the intermediate bounds instead of one number."""
    h, ell = 2.0 ** -a, 2.0 ** -b
    s, S = k / 512, K / 512
    e, E = 1 - S / 2, 1 - s / 2
    rmin = lo(lo(1 / (1 - s)) - hi(hi(hi(1 / (1 - s)) - 0.5) * power(h, 1 - s, hi)))
    rmax = hi(1 / (1 - S))
    tmax = hi(rmax + power(h, 1 - S, hi))
    x = cb.partition(b, step)
    L, H, w = x[:-1], x[1:], np.diff(x)
    Wlo, Whi = cb.weights(x, h, s, S)
    f, z = cb.barriers(x, h, ell, s, S, rmin, rmax, tmax, Wlo, Whi, False)
    F, Z = cb.barriers(x, h, ell, s, S, rmin, rmax, tmax, Wlo, Whi, True)
    del Wlo, Whi
    i, j = np.triu_indices(len(w))
    P, p, Q, q = L[i], H[i], L[j], H[j]
    mass = w[i] * w[j]
    gap = np.maximum(0, Q - p)
    correction = hi(2 * h / (1 - S))
    width = np.maximum(w[i], w[j])
    gapmin = np.maximum(gap - h, gap / 2)
    D = hi(power(width / 2, -S / 2, hi) / e)
    ix = gapmin > 0
    D[ix] = np.minimum(D[ix], power(gapmin[ix], -S / 2, hi))
    D[i == j] = hi(D[i == j] / (1 + e))
    W1 = power(hi((1 - P) * (1 - Q)), e, hi)
    W2 = power(lo(np.maximum(P - h, 0) * np.maximum(Q - h, 0)), E, lo)
    Wneg = hi(D * np.maximum(0, hi(hi(hi(W1 - W2) / e) + correction)))
    df, dz = hi(F[j] - f[i]), hi(Z[::-1][i] - z[::-1][j])
    neg = total(hi(hi(hi(mass) * Wneg) * hi(df * hi(df + dz))), hi)
    df = np.maximum(0, lo(f[j] - F[i]))
    dz = np.maximum(0, lo(z[::-1][i] - Z[::-1][j]))
    W1 = power(lo(P * Q), E, lo)
    W2 = power(hi(np.minimum(1, 1 - P + h) * np.minimum(1, 1 - Q + h)), e, hi)
    D = power(np.minimum(q - P + h, 1), -s / 2, lo)
    Wpos = lo(D * np.maximum(0, lo(lo(lo(W1 - W2) / E) - correction)))
    pos = total(lo(lo(lo(mass) * Wpos) * lo(df * lo(df + dz))), lo)
    X, Y = np.minimum(1, p + h), np.minimum(1, q + h)
    U = power(np.maximum(0, gap - h), E, lo)
    V = power(hi(X * Y), -s / 2, lo)
    ex = lo(total(lo(lo(lo(mass) * lo(U * V)) * lo(2 * df + dz)), lo) / rmax)
    X = np.minimum(1, H + h)
    U = power(1 - X, E, lo)
    V = power(X, -s / 2, lo)
    ej = lo(lo(total(lo(w * lo(U * V)), lo) / rmax) / tmax)
    V = lo(power(L, E, lo) - power(h, e, hi))
    Wj = lo(np.maximum(0, lo(lo(V / E) - correction)) * power(1 - L, -s / 2, lo))
    ij = lo(total(lo(lo(w * Wj) * np.maximum(0, lo(f[-1] - F))), lo) / tmax)
    return dict(x=x, f=f, F=F, z=z, Z=Z, rmin=rmin, rmax=rmax, tmax=tmax,
                neg=neg, pos=pos, ex=ex, ij=ij, ej=ej, result=2 * ((pos + ex + ej + ij) - neg))


def lattice(n, s):
    """True objects of blocks/README for one n and s = 2 beta (float64, dense)."""
    beta, eta = s / 2, 1.0 / n
    p = np.arange(1, n + 1)
    Ap = (p * eta) ** (-s)
    Bp = (np.maximum(1, p - 1) * eta) ** (-s)
    r = eta * Ap.sum()
    t = eta * Bp.sum()
    dist = np.abs(p[:, None] - p[None, :]).astype(float)
    off = eta * (np.maximum(dist, 1) * eta) ** (-s)
    np.fill_diagonal(off, 0.0)
    Ln = -off
    Ln[np.diag_indices(n)] = off.sum(1)
    Ln += eta                                    # + projection onto constants -> mean-zero solutions
    f = np.linalg.solve(Ln, 1 - Ap / r)
    z = np.linalg.solve(Ln, 1 - Bp / t)
    del Ln, off
    X = p * eta
    Bq = 1 - beta
    neg = pos = ex = ij = ej = 0.0
    m = np.arange(1, n + 1)
    for dd in range(1, n):
        D = dd * eta
        g = eta * (2 * m * eta + D) * (m * eta * (m * eta + D)) ** (-beta)
        G = np.concatenate(([0.0], np.cumsum(g)))
        pp = np.arange(1, n - dd + 1)
        qq = pp + dd
        Wsigned = D ** (-beta) * (G[pp - 1] - G[n - qq])
        Fd = f[qq - 1] - f[pp - 1]
        Zd = z[n - pp] - z[n - qq]
        prod = Fd * (Fd + Zd)
        pos += eta * eta * np.sum(np.maximum(Wsigned, 0) * prod)
        neg += eta * eta * np.sum(np.maximum(-Wsigned, 0) * prod)
        ex += eta * eta * np.sum(D ** Bq * (X[pp - 1] * X[qq - 1]) ** (-beta) * (2 * Fd + Zd)) / r
        pj = n - dd
        ij += eta * D ** (-beta) * G[pj - 1] * (f[-1] - f[pj - 1]) / t
        ej += eta * D ** Bq * X[pj - 1] ** (-beta) / (r * t)
    return dict(f=f, z=z, r=r, t=t, neg=neg, pos=pos, ex=ex, ij=ij, ej=ej,
                value=2 * (pos + ex + ij + ej - neg), monotone=bool(np.all(np.diff(f) >= -1e-13) and np.all(np.diff(z) >= -1e-13)))


def enclosure_gap(x, lower, upper, values, n):
    """Smallest margins  values - lower  and  upper - values  over every point of every lattice cell."""
    eta = 1.0 / n
    p = np.arange(1, n + 1)
    left, right = (p - 1) * eta, p * eta
    # block of a point y in (L_i, H_i]: index = searchsorted(x, y, 'left') - 1
    first = np.searchsorted(x, left, side="right") - 1          # block containing points just right of `left`
    last = np.searchsorted(x, right, side="left") - 1           # block containing `right`
    first = np.clip(first, 0, len(x) - 2)
    last = np.clip(last, 0, len(x) - 2)
    low_gap = values - lower[last]                               # lower step is nondecreasing: worst at the right end
    up_gap = upper[first] - values                               # upper step is nondecreasing: worst at the left end
    return low_gap.min(), up_gap.min()


def run(slab, sizes, out):
    a, b, k, K, step = slab
    cert = certificate(a, b, k, K, step)
    print(f"slab log2n {a}..{b}, 512s {k}..{K}: certified bound {cert['result']:.6f}", file=out, flush=True)
    worst = 1e9
    for n in sizes:
        for s in (k / 512, (k + K) / 1024, K / 512):
            tr = lattice(n, s)
            gf = enclosure_gap(cert["x"], cert["f"], cert["F"], tr["f"], n)
            gz = enclosure_gap(cert["x"], cert["z"], cert["Z"], tr["z"], n)
            checks = dict(
                f_low=gf[0], f_up=gf[1], z_low=gz[0], z_up=gz[1],
                r_low=tr["r"] - cert["rmin"], r_up=cert["rmax"] - tr["r"], t_up=cert["tmax"] - tr["t"], t_low=tr["t"] - cert["rmin"],
                neg=cert["neg"] - tr["neg"], pos=tr["pos"] - cert["pos"], ex=tr["ex"] - cert["ex"],
                ij=tr["ij"] - cert["ij"], ej=tr["ej"] - cert["ej"], total=tr["value"] - cert["result"])
            bad = [name for name, v in checks.items() if v < 0]
            worst = min(worst, min(checks.values()))
            print(f"  n={n:6d} s={s:.6f} true c/n^(1+b)={tr['value']:.6f} monotone={tr['monotone']} "
                  f"min margin={min(checks.values()):.3e} ({min(checks, key=checks.get)})"
                  + ("   VIOLATED: " + ",".join(bad) if bad else ""), file=out, flush=True)
            if bad:
                print("    ", {key: float(f"{v:.4e}") for key, v in checks.items()}, file=out, flush=True)
    return worst


def main():
    np.seterr(all="raise")
    slabs = {"lowS": (10, 34, 0, 64, .20), "midS": (10, 34, 192, 208, .075), "hardA": (10, 34, 220, 224, .05),
             "top18": (10, 18, 232, 236, .045), "top34": (18, 34, 235, 236, .04), "top34b": (18, 34, 224, 228, .06)}
    sizes = {"lowS": (1024, 1025, 1531, 3000), "midS": (1024, 1777, 4096), "hardA": (1024, 1025, 2047, 4096),
             "top18": (1024, 1025, 1300, 2048, 5000), "top34": (), "top34b": ()}
    which = sys.argv[1:] or list(slabs)
    for name in which:
        cert_sizes = sizes[name]
        if not cert_sizes:
            # slabs that start at n = 2^18 cannot be tested by a dense solve; only report the certificate
            a, b, k, K, step = slabs[name]
            cert = certificate(a, b, k, K, step)
            print(f"slab log2n {a}..{b}, 512s {k}..{K}: certified bound {cert['result']:.6f} (no dense comparison)", flush=True)
            continue
        worst = run(slabs[name], cert_sizes, sys.stdout)
        print(f"  smallest margin over this slab: {worst:.3e}", flush=True)


if __name__ == "__main__":
    main()
