"""Strong-noise boundary x_c(N, beta): tables, closed forms in the two limits, N_max(beta).

  (1) x_c(N,beta) table (float64 triangle-sum formula, root bracketing on x in [0, 1e8])
  (2) beta = 0 (all-to-all): exact check of
          F_N(r) = -16(N-1)(N-2) [r^2-(2N-3)r-2(N+2)] / ((1+r)^3 ((N-1)r+N+1))
  (3) beta -> infinity: exact check of
          lim 2^beta F_N(r) = 32 [(N-6)r^2+(4N-11)r+7(N-1)] / ((N-1)^2 (1+r)^2 (r+N-1)^2)
  (4) N_max(beta) = largest N for which c_N(x) has a positive root (sign of c_N(infinity))

Run:  python scan_beta_N.py           (about 10 min; (4) dominates)
      python scan_beta_N.py quick     (skips the slow large-N part of (4))
"""
import sys
import time
from fractions import Fraction as Fr

import numpy as np
import sympy as S

import exact_strong_noise as E
from qtransport import brentq, strong_noise

x = E.x


def roots_c(N, beta):
    f = lambda z: strong_noise(N, z, beta)[1]
    xs = np.concatenate([[0.0], np.logspace(-4, 8, 500)])
    vals = np.array([f(z) for z in xs])
    rts = [brentq(f, p, q) for p, q, fp, fq in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]) if fp * fq < 0]
    return rts, vals[0], vals[-1]


def table():
    betas = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 12.0]
    Ns = list(range(3, 17)) + [20, 25, 30, 40]
    print("(1) x_c(N,beta); '-' = no positive root of c_N (then c_N < 0 on [0,inf): uphill wins at strong noise for every r)")
    print("    beta \\ N " + " ".join(f"{N:>7d}" for N in Ns))
    for b in betas:
        row = []
        for N in Ns:
            rts, c0, ci = roots_c(N, b)
            assert c0 < 0 and len(rts) <= 1, (N, b, rts)
            row.append(f"{rts[0]:7.4g}" if rts else "      -")
        print(f"    {b:8.2f} " + " ".join(row), flush=True)


def closed_forms():
    ok0 = all(S.cancel(E.exact_coeffs(N, 0)[2]
                       + 16 * (N - 1) * (N - 2) * (x ** 2 - (2 * N - 3) * x - 2 * (N + 2)) / ((1 + x) ** 3 * ((N - 1) * x + N + 1))) == 0
              for N in range(3, 41))
    print("(2) beta=0 closed form exact for N=3..40:", ok0)

    def eval_nnn(N, q):
        gh = [[q if (i == N - 1 or j == N - 1) else Fr(1) for j in range(N)] for i in range(N)]
        k = [[(2 / gh[i][j] if abs(i - j) == 1 else Fr(0)) for j in range(N)] for i in range(N)]
        Lr = [[(sum(k[i]) if i == j else -k[i][j]) for j in range(N - 1)] for i in range(N - 1)]
        (u, tau), _ = E.solve_frac(Lr, [[Fr(1)] + [Fr(0)] * (N - 2), [Fr(1)] * (N - 1)])
        u = u + [Fr(0)]; tau = tau + [Fr(0)]
        Om = [[Fr(i - j) / gh[i][j] for j in range(N)] for i in range(N)]
        Gi = [[1 / gh[i][j] for j in range(N)] for i in range(N)]
        tot = Fr(0)
        for i in range(N - 1):
            for j in range(N):
                for kk in range(N):
                    if len({i, j, kk}) < 3 or sorted([abs(i - j), abs(j - kk), abs(kk - i)]) != [1, 1, 2]:
                        continue                 # triangles with exactly one next-nearest-neighbour link
                    tot += tau[i] * 2 * (-(u[j] - u[kk]) * (Om[i][j] + Om[kk][j]) * Gi[i][j] * Gi[kk][j]
                                         + (u[kk] - u[i]) * (Om[i][j] + Om[i][kk]) * Gi[i][j] * Gi[i][kk])
        return sum(u), 2 * tot

    q = S.Symbol('q')
    ok = True
    for N in range(3, 41):
        qs = [Fr(3 * i + 2, 5) for i in range(8)]
        dat = [eval_nnn(N, qq) for qq in qs]
        Pc, _ = E.newton_interp(qs, [c * qq ** 3 for (t0, c), qq in zip(dat, qs)])
        Pt, _ = E.newton_interp(qs, [t0 for (t0, c) in dat])
        Ft = S.cancel((-(Pc.as_expr() / q ** 3) / Pt.as_expr() ** 2).subs(q, (1 + x) / 2))
        cf = 32 * ((N - 6) * x ** 2 + (4 * N - 11) * x + 7 * (N - 1)) / ((N - 1) ** 2 * (1 + x) ** 2 * (x + N - 1) ** 2)
        ok &= (S.cancel(Ft - cf) == 0)
    print("(3) beta->inf closed form exact for N=3..40:", ok)
    for N in (3, 4, 5):
        rt = ((4 * N - 11) + S.sqrt((4 * N - 11) ** 2 + 28 * (N - 1) * (6 - N))) / (2 * (6 - N))
        print(f"     r_c({N}, beta=inf) = {S.nsimplify(rt)} = {S.N(rt, 15)}")
    print("     N >= 6: numerator has only positive coefficients -> no boundary (uphill wins at strong noise for every r)")


def nmax(quick):
    def cinf(N, b):
        return strong_noise(N, 1e9, b)[1]

    def Nmax(b, hi):
        lo = 3
        if cinf(hi, b) > 0:
            return f"> {hi}"
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if cinf(mid, b) > 0:
                lo = mid
            else:
                hi = mid
        return str(lo)

    print("(4) N_max(beta): largest N with a positive root (bisection on the sign of c_N(x=1e9))")
    for b in (0.25, 0.4, 0.45, 0.5, 0.6, 0.75, 0.9, 1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 10.0):
        if quick and b < 0.6:
            continue
        hi = 640 if b < 0.45 else (400 if b < 0.6 else 200)
        print(f"     beta={b:5.2f}: N_max = {Nmax(b, hi)}", flush=True)


if __name__ == "__main__":
    t = time.time()
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    table()
    closed_forms()
    nmax(quick)
    print(f"[{time.time() - t:.0f}s]")
