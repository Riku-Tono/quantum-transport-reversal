"""Block-coarse-grained lattice: c_N(infinity, beta) for sizes far beyond the direct O(N^2) evaluation.

The lattice 1..n is cut into consecutive blocks that are symmetric under i -> n+1-i:
single sites for the first S sites next to either end, then blocks of floor(delta * p) sites, p being
the distance to the nearer end.  u and v are taken constant on every block (Galerkin projection of the
lattice equations).  Every lattice sum over a pair of blocks is evaluated exactly (generalised harmonic
numbers) or with a controlled Euler-Maclaurin form; no continuum limit is taken:

    A_KK' = sum_{i in K, j in K'} |i-j|^(-2 beta)                (Laplacian)
    T_KK' = sum |i-j|^(-beta),   E_KK' = sum |i-j|^(1-beta)     (weights)
    W_ij / t_ij = G_d(n-j) - G_d(i-1)  at the block centres, with
        G_d(M) = sum_{m<=M} (2m+d) (m(m+d))^(-beta)
               = exact sum                          for M < M0  (sites next to an end)
               = C_d + EM(M, M+d)                   for M >= M0
        EM(a,b) = (ab)^(1-beta)/(1-beta) + g/2 + Dg/12 - D^3 g/720 + D^5 g/30240,
        g = (a+b)(ab)^(-beta),  D = d/da + d/db.

The only approximation is the block-constant ansatz, with an error O(delta^2); `c_cgl` removes the
leading term by Richardson extrapolation over delta and delta/2.  Works for n up to about 1e60.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np

GLX8, GLW8 = np.polynomial.legendre.leggauss(8)
M0 = 40                 # sites next to an end that use exact sums for G_d
SMIN = 64               # at least this many single-site blocks next to each end


class Harm:
    """H_z^(tau) = sum_{k<=z} k^(-tau) for real tau != 1; exact table up to ZT, Euler-Maclaurin beyond."""
    ZT = 4096

    def __init__(self, tau):
        self.tau = float(tau)
        k = np.arange(1, self.ZT + 1, dtype=float)
        self.tab = np.concatenate(([0.0], np.cumsum(k ** (-self.tau))))
        self.one = abs(self.tau - 1.0) < 1e-12
        self.zeta = float(mp.euler) if self.one else float(mp.zeta(self.tau))

    def _lead(self, z):
        return np.log(z) if self.one else z ** (1.0 - self.tau) / (1.0 - self.tau)

    def _corr(self, z):
        t = self.tau
        zi = 1.0 / z
        return z ** (-t) * (0.5 - t * zi / 12.0 + t * (t + 1) * (t + 2) * zi ** 3 / 720.0
                            - t * (t + 1) * (t + 2) * (t + 3) * (t + 4) * zi ** 5 / 30240.0)

    def __call__(self, z):
        z = np.asarray(z, dtype=float)
        out = np.empty(z.shape)
        small = z <= self.ZT
        out[small] = self.tab[np.rint(z[small]).astype(np.int64)]
        zl = z[~small]
        out[~small] = self.zeta + self._lead(zl) + self._corr(zl)
        return out

    def diff(self, z1, z2):
        """H(z2) - H(z1) for z2 >= z1 >= 0 without cancellation."""
        z1 = np.asarray(z1, dtype=float)
        z2 = np.asarray(z2, dtype=float)
        out = np.empty(z1.shape)
        tab = z2 <= self.ZT
        out[tab] = self.tab[np.rint(z2[tab]).astype(np.int64)] - self.tab[np.rint(z1[tab]).astype(np.int64)]
        lo = (~tab) & (z1 <= 30)
        if lo.any():
            out[lo] = self(z2[lo]) - self.tab[np.rint(z1[lo]).astype(np.int64)]
        hi = (~tab) & (~lo)
        if hi.any():
            a, b = z1[hi], z2[hi]
            c1 = 1.0 - self.tau
            lg = np.log1p((b - a) / a)
            lead = lg if self.one else a ** c1 * np.expm1(c1 * lg) / c1
            out[hi] = lead + (self._corr(b) - self._corr(a))
        return out


    def block(self, x0, w):
        """sum_{x = x0}^{x0+w-1} x^(-tau).  The count w is passed separately: beyond 2^53 the difference
        (x0 + w - 1) - (x0 - 1) of two floats no longer returns it."""
        x0 = np.asarray(x0, dtype=float)
        w = np.asarray(w, dtype=float)
        out = np.empty(x0.shape)
        top = x0 + w - 1.0
        tab = top <= self.ZT
        out[tab] = self.tab[np.rint(top[tab]).astype(np.int64)] - self.tab[np.rint(x0[tab]).astype(np.int64) - 1]
        lo = (~tab) & (x0 <= 31)
        if lo.any():
            out[lo] = self(top[lo]) - self.tab[np.rint(x0[lo]).astype(np.int64) - 1]
        hi = (~tab) & (~lo)
        if hi.any():
            a = x0[hi] - 1.0
            ww = w[hi]
            c1 = 1.0 - self.tau
            lg = np.log1p(ww / a)
            lead = lg if self.one else a ** c1 * np.expm1(c1 * lg) / c1
            # (1/2)[(a+w)^-tau - a^-tau] and the next term, written without subtracting nearly equal numbers
            t = self.tau
            r = np.expm1(-t * lg)                               # (a+w)^-tau / a^-tau - 1
            r1 = np.expm1(-(t + 1.0) * lg)
            out[hi] = lead + a ** (-t) * (0.5 * r - t / (12.0 * a) * r1)
        return out


class PairSum:
    """S(g, w1, w2) = sum_{a<w1} sum_{b<w2} (g+a+b)^(-sigma), g >= 1 the smallest distance."""

    def __init__(self, sigma):
        self.sigma = float(sigma)
        self.H0 = Harm(sigma)
        self.H1 = Harm(sigma - 1.0)

    def Psi(self, z):
        """sum_{d<z} (z-d) d^(-sigma) for z >= 0."""
        z = np.asarray(z, dtype=float)
        zz = np.maximum(z - 1.0, 0.0)
        return z * self.H0(zz) - self.H1(zz)

    def __call__(self, g, w1, w2):
        s = self.sigma
        g = np.asarray(g, dtype=float)
        w1 = np.broadcast_to(np.asarray(w1, dtype=float), g.shape)
        w2 = np.broadcast_to(np.asarray(w2, dtype=float), g.shape)
        out = np.empty(g.shape)
        one = (w1 == 1.0) & (w2 == 1.0)
        out[one] = g[one] ** (-s)
        tot = g + w1 + w2
        exact = (~one) & (tot * tot < 1e5 * w1 * w2)
        if exact.any():
            ge, a, b = g[exact], w1[exact], w2[exact]
            out[exact] = self.Psi(ge + a + b - 1.0) - self.Psi(ge + a - 1.0) - self.Psi(ge + b - 1.0) + self.Psi(ge - 1.0)
        far = (~one) & (~exact)
        if far.any():
            G = g[far] - 1.0                              # distance between the unit boxes around the two blocks
            ws = np.minimum(w1[far], w2[far])
            wl = np.maximum(w1[far], w2[far])
            c1 = 1.0 - s
            acc = np.zeros(G.shape)
            for xq, wq in zip(GLX8, GLW8):
                z = G + 0.5 * ws * (xq + 1.0)
                lg = np.log1p(wl / z)
                acc += wq * (lg if abs(c1) < 1e-12 else z ** c1 * np.expm1(c1 * lg) / c1)
            zc = G + 0.5 * (ws + wl)
            out[far] = acc * 0.5 * ws * (1.0 - s * (s + 1.0) / (12.0 * zc * zc))
        return out


def em_terms(beta):
    """Monomials (coef, x, y) of EM(a,b) = sum coef a^x b^y."""
    g = {(1.0 - beta, -beta): 1.0, (-beta, 1.0 - beta): 1.0}

    def D(poly):
        out = {}
        for (x, y), c in poly.items():
            for key, cc in (((x - 1.0, y), c * x), ((x, y - 1.0), c * y)):
                if cc != 0.0:
                    k2 = (round(key[0], 12), round(key[1], 12))
                    out[k2] = out.get(k2, 0.0) + cc
        return out

    if abs(beta - 1.0) < 1e-12:
        raise ValueError("beta = 1: the leading Euler-Maclaurin term is logarithmic; use the direct evaluator")
    terms = {(1.0 - beta, 1.0 - beta): 1.0 / (1.0 - beta)}

    def add(poly, fac):
        for key, c in poly.items():
            k2 = (round(key[0], 12), round(key[1], 12))
            terms[k2] = terms.get(k2, 0.0) + fac * c

    add(g, 0.5)
    d1 = D(g)
    add(d1, 1.0 / 12.0)
    d3 = D(D(d1))
    add(d3, -1.0 / 720.0)
    d5 = D(D(d3))
    add(d5, 1.0 / 30240.0)
    return [(c, x, y) for (x, y), c in terms.items()]


def em_eval(terms, a, b):
    la = np.log(a)
    lb = np.log(b)
    out = np.zeros(np.broadcast(a, b).shape)
    for c, x, y in terms:
        out += c * np.exp(x * la + y * lb)
    return out


def build_blocks(n, delta):
    """Blocks as (p_lo, p_hi) measured from the nearer end; returns arrays ordered along the chain."""
    n = int(n)
    half = n // 2
    S = max(SMIN, int(math.ceil(1.0 / delta)))
    lo, hi = [], []
    p = 1
    while p <= half:
        w = 1 if p <= S else max(1, int(delta * p))
        h = min(p + w - 1, half)
        if half - h < max(1, w // 2) and h < half:      # do not leave a sliver at the centre
            h = half
        lo.append(p)
        hi.append(h)
        p = h + 1
    m = len(lo)
    lo = np.array(lo, dtype=float)
    hi = np.array(hi, dtype=float)
    mid = n % 2 == 1
    if mid:
        c = float(half + 1)
        plo = np.concatenate((lo, [c], lo[::-1]))
        phi = np.concatenate((hi, [c], hi[::-1]))
        left = np.concatenate((np.ones(m + 1, bool), np.zeros(m, bool)))
    else:
        plo = np.concatenate((lo, lo[::-1]))
        phi = np.concatenate((hi, hi[::-1]))
        left = np.concatenate((np.ones(m, bool), np.zeros(m, bool)))
    return dict(n=float(n), M=len(plo), plo=plo, phi=phi, left=left, w=phi - plo + 1.0)


def _gap_row(blk, j):
    """Smallest lattice distance between block j and every later block."""
    plo, phi, left, n = blk["plo"], blk["phi"], blk["left"], blk["n"]
    k = np.arange(j + 1, blk["M"])
    if left[j]:
        g = np.where(left[k], plo[k] - phi[j], (n + 1.0 - phi[k]) - phi[j])
    else:
        g = plo[j] - phi[k]
    return k, np.maximum(g, 1.0)


def pair_matrix(blk, sigma):
    M, w = blk["M"], blk["w"]
    ps = PairSum(sigma)
    A = np.zeros((M, M))
    for j in range(M - 1):
        k, g = _gap_row(blk, j)
        val = ps(g, w[j], w[k])
        A[j, j + 1:] = val
        A[j + 1:, j] = val
    return A


def evaluate(n, beta, delta, return_fields=False):
    """Block-constant Galerkin value of (C_int+, C_int-, C_exit) at mesh parameter delta."""
    blk = build_blocks(n, delta)
    M, w, left, plo, phi = blk["M"], blk["w"], blk["left"], blk["plo"], blk["phi"]
    nf = blk["n"]
    s = 2.0 * beta
    pc = 0.5 * (plo + phi)
    a = np.where(left, pc - 1.0, nf - pc)               # i - 1   at the block centre
    e = np.where(left, nf - pc, pc - 1.0)               # n - i
    # block sums of b_i^2 = (n+1-i)^(-2 beta) and of b_i
    H2 = Harm(s)
    Hb = Harm(beta)
    xlo = np.where(left, nf + 1.0 - phi, plo)           # range of the exit distance n+1-i over the block
    xhi = np.where(left, nf + 1.0 - plo, phi)
    R = float(H2(np.array([nf]))[0])
    Wk = H2.block(xlo, w) / R
    bbar = Hb.block(xlo, w) / w
    ru = -Wk.copy()
    ru[0] += 1.0
    rv = w - nf * Wk
    # Laplacian
    A = pair_matrix(blk, s)
    sq = np.sqrt(w)
    Lt = -A / np.outer(sq, sq)
    dg = A.sum(1) / w
    Lt[np.arange(M), np.arange(M)] += dg
    nh = sq / math.sqrt(nf)
    Lt += float(np.median(dg)) * np.outer(nh, nh)
    sol = np.linalg.solve(Lt, np.stack([ru / sq, rv / sq], axis=1))
    U = sol[:, 0] / sq
    V = sol[:, 1] / sq
    del A, Lt
    # weights
    T = pair_matrix(blk, beta)
    Em = pair_matrix(blk, beta - 1.0)
    terms = em_terms(beta)
    mm = np.arange(1, M0 + 1, dtype=float)

    def G_exact(d, Mv):
        """sum_{m<=Mv} (2m+d)(m(m+d))^(-beta), Mv integer < M0 (arrays)."""
        out = np.zeros(d.shape)
        for m in mm[:-1]:
            use = Mv >= m
            if not use.any():
                break
            out[use] += (2.0 * m + d[use]) * (m * (m + d[use])) ** (-beta)
        return out

    def C_of_d(d):
        tot = np.zeros(d.shape)
        for m in mm:
            tot += (2.0 * m + d) * (m * (m + d)) ** (-beta)
        return tot - em_eval(terms, np.full(d.shape, float(M0)), M0 + d)

    Cp = Cm = Ce = 0.0
    for j in range(M - 1):
        k = np.arange(j + 1, M)
        aj = a[j]
        ek = e[k]
        d = np.where(left[k] if left[j] else False, pc[k] - pc[j], 0.0)
        if left[j]:
            d = np.where(left[k], pc[k] - pc[j], (nf + 1.0 - pc[k]) - pc[j])
        else:
            d = pc[j] - pc[k]
        near_in = aj < M0                                # block j is one of the first M0 sites
        near_out = ek < M0                               # block k is one of the last M0 sites
        Hm = np.empty(len(k))
        bulk = (~near_out) & (not near_in)
        if bulk.any():
            Hm[bulk] = em_eval(terms, ek[bulk], e[j] * np.ones(bulk.sum())) - em_eval(terms, aj * np.ones(bulk.sum()), a[k][bulk])
        rest = ~bulk
        if rest.any():
            dr = d[rest]
            ekr = ek[rest]
            Cd = C_of_d(dr)
            gout = np.where(ekr < M0, G_exact(dr, ekr), 0.0)
            big = ekr >= M0
            if big.any():
                gout[big] = Cd[big] + em_eval(terms, ekr[big], ekr[big] + dr[big])
            if near_in:
                gin = G_exact(dr, np.full(dr.shape, aj))
            else:
                gin = Cd + em_eval(terms, np.full(dr.shape, aj), aj + dr)
            Hm[rest] = gout - gin
        dU = U[j] - U[k]
        dV = V[j] - V[k]
        contrib = 2.0 * T[j, j + 1:] * Hm * dU * dV
        pos = Hm > 0
        Cp += float(contrib[pos].sum())
        Cm += float(contrib[~pos].sum())
        Ce += float((Em[j, j + 1:] * bbar[j] * bbar[k]) @ (dV + nf * dU))
    Ce *= 2.0 / R
    if return_fields:
        return (Cp, Cm, Ce), dict(U=U, V=V, blk=blk)
    return Cp, Cm, Ce


def c_cgl(n, beta, delta=0.04, parts=False):
    """Richardson-extrapolated value from delta and delta/2; also returns the unextrapolated fine value."""
    c1 = np.array(evaluate(n, beta, delta))
    c2 = np.array(evaluate(n, beta, delta / 2.0))
    ext = (4.0 * c2 - c1) / 3.0
    if parts:
        return ext, c2, c1
    return float(ext.sum()), float(c2.sum()), float(c1.sum())


if __name__ == "__main__":
    import sys
    import time
    beta = float(sys.argv[1])
    for arg in sys.argv[2:]:
        N = int(float(arg))
        n = N - 1
        t = time.time()
        ext, fine, coarse = c_cgl(n, beta, parts=True)
        sc = float(n) ** (1.0 + beta)
        print(f"beta={beta} N={N:.6g}: c/n^(1+beta) extrapolated={ext.sum() / sc:+.8f}  delta=0.02: {fine.sum() / sc:+.8f}  "
              f"delta=0.04: {coarse.sum() / sc:+.8f}   parts={[float(x / sc) for x in ext]}  [{time.time() - t:.0f}s]", flush=True)
