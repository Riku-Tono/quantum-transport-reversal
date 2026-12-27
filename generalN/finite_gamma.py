"""Finite-dephasing structure for N >= 4: counterexamples and the fold mechanism.

Sections (all J = 1 units, beta = 1 unless stated):
  (a) EXACT rational counterexample: N=4, d=3, kappa=1/20, r=33/10 > x_c(4):
      DeltaPhi has signs (-,+,-) at Gamma = 1/100, 15/2, 10^4  -> two reversals above the
      strong-noise boundary.  Full Lindblad equation, Fractions only (no floating point).
  (b) overshoot coefficient  C_N(a) = lim Gamma^2 (h(Gamma) - x_c) = alpha_N + beta_N a^2
  (c) sup_Gamma h, kappa_c, and the true boundary r_true(a,kappa) = max_Gamma [h - kappa/Gamma]
  (d) crossing tables (3 crossings below x_c, 2 crossings above x_c)
  (e) fold point (two crossings merge at finite Gamma), confirmed with 40-digit arithmetic
  (f) universal divergence law of the outermost crossing
  (g) coherent limit Gamma -> 0 (sign of DeltaPhi at weak noise)
  (h) N >= 14: no boundary, reversal for every r

Run:  python finite_gamma.py            (all sections, ~20-40 min single-threaded)
      python finite_gamma.py a d f      (selected sections)
      python finite_gamma.py c=13       (section (c) for N = 13 only)
"""
from __future__ import annotations

import os
import sys
import time

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # small matrices: threads only add overhead
from fractions import Fraction as Fr

import numpy as np

from qtransport import (brentq, delta_T_stable, lindblad_flux, real_system,
                        strong_noise, vmat, hamiltonian)
from exact_strong_noise import solve_frac

LOG = np.logspace


def xc_strong(N, beta=1.0):
    f = lambda x: strong_noise(N, x, beta)[1]
    xs = np.concatenate([[0.0], LOG(-3, 8, 450)])
    vals = [f(x) for x in xs]
    r = [brentq(f, p, q) for p, q, fp, fq in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]) if fp * fq < 0]
    return r[0] if r else None


def h_curve(N, a, G, beta=1.0, xs=None):
    """Largest zero in x of D(G, x) (None if D has no sign change)."""
    # x <= 1e5: beyond that float64 loses the sign of D (checked against 50-digit arithmetic)
    xs = LOG(-3, 5, 49) if xs is None else xs
    f = lambda x: delta_T_stable(N, 1.0, a, G, x, beta)
    vals = [f(x) for x in xs]
    idx = [i for i in range(len(xs) - 1) if vals[i] * vals[i + 1] < 0]
    if not idx:
        return None, 0
    i = idx[-1]
    return brentq(f, xs[i], xs[i + 1], xtol=0, rtol=1e-14), len(idx)


def crossings(N, a, kappa, r, beta=1.0, glo=-5, ghi=9, n=421):
    Gs = LOG(glo, ghi, n)
    f = lambda G: delta_T_stable(N, 1.0, a, G, r + kappa / G, beta)
    vals = np.array([f(G) for G in Gs])
    rts = [brentq(f, p, q, xtol=0, rtol=1e-13) for p, q, fp, fq in zip(Gs[:-1], Gs[1:], vals[:-1], vals[1:]) if fp * fq < 0]
    return rts, int(np.sign(vals[0])), int(np.sign(vals[-1]))


def golden_max(f, lo, hi, tol=1e-10):
    """maximise f on [lo,hi] in log-variable (golden section)."""
    gr = (np.sqrt(5) - 1) / 2
    a_, b_ = np.log(lo), np.log(hi)
    c_, d_ = b_ - gr * (b_ - a_), a_ + gr * (b_ - a_)
    fc, fd = f(np.exp(c_)), f(np.exp(d_))
    while b_ - a_ > tol:
        if fc > fd:
            b_, d_, fd = d_, c_, fc
            c_ = b_ - gr * (b_ - a_); fc = f(np.exp(c_))
        else:
            a_, c_, fc = c_, d_, fd
            d_ = a_ + gr * (b_ - a_); fd = f(np.exp(d_))
    xm = np.exp(0.5 * (a_ + b_))
    return xm, f(xm)


# ----------------------------------------------------------------------------
# (a) exact rational Lindblad steady state
# ----------------------------------------------------------------------------
def lindblad_flux_exact(N, s, J, d, Gamma, r, kappa, beta=1):
    """Phi_s = kappa*rho_NN from the full Lindblad generator, Fractions only."""
    J, d, Gamma, r, kappa = map(Fr, (J, d, Gamma, r, kappa))
    H = [[(s * d * i if i == j else J * Fr(1, abs(i - j) ** beta)) for j in range(N)] for i in range(N)]
    rates = [Gamma] * (N - 1) + [r * Gamma]
    n2 = N * N
    Re = [[Fr(0)] * n2 for _ in range(n2)]
    Im = [[Fr(0)] * n2 for _ in range(n2)]
    for i in range(N):
        for j in range(N):
            row = i * N + j
            for k in range(N):                    # -i (H rho - rho H)
                Im[row][k * N + j] -= H[i][k]
                Im[row][i * N + k] += H[k][j]
            if i != j:                            # pure dephasing + sink damping of coherences
                Re[row][row] -= (rates[i] + rates[j]) / 2
            if i == N - 1:
                Re[row][row] -= kappa / 2
            if j == N - 1:
                Re[row][row] -= kappa / 2
    Re[0][n2 - 1] += kappa                        # re-injection |1><N| rho |N><1|
    # real form [[Re,-Im],[Im,Re]] (u;w) = 0 with rho = u + i w ; replace first row by trace = 1
    A = [Re[i] + [-e for e in Im[i]] for i in range(n2)] + [Im[i] + Re[i] for i in range(n2)]
    b = [Fr(0)] * (2 * n2)
    # (the (1,1) equation is redundant by trace conservation: drop its real and imaginary parts)
    A[0] = [Fr(1) if (c < n2 and c // N == c % N) else Fr(0) for c in range(2 * n2)]
    b[0] = Fr(1)                                  # Re Tr rho = 1
    A[n2] = [Fr(1) if (c >= n2 and (c - n2) // N == (c - n2) % N) else Fr(0) for c in range(2 * n2)]   # Im Tr rho = 0
    (sol,), _ = solve_frac(A, [b])
    rho_NN = sol[n2 - 1]
    herm = max(max(abs(sol[i * N + j] - sol[j * N + i]), abs(sol[n2 + i * N + j] + sol[n2 + j * N + i])) for i in range(N) for j in range(N))
    assert herm == 0 and sum(sol[i * N + i] for i in range(N)) == 1
    return kappa * rho_NN


def section_a():
    print("(a) EXACT counterexample (Fractions, full Lindblad):  N=4, beta=1, J=1, d=3, kappa=1/20, r=33/10")
    quintic = lambda z: 4935 * z ** 5 + 13600 * z ** 4 - 30456 * z ** 3 - 148618 * z ** 2 - 181071 * z - 71830
    print("    x_c(4) is the unique positive root of 4935x^5+13600x^4-30456x^3-148618x^2-181071x-71830;")
    print("    quintic(33/10) =", quintic(Fr(33, 10)), "> 0  and quintic(3) =", quintic(Fr(3)), "< 0  ->  3 < x_c(4) < 33/10 = r")
    for G in (Fr(1, 100), Fr(15, 2), Fr(10 ** 4)):
        pu = lindblad_flux_exact(4, +1, 1, 3, G, Fr(33, 10), Fr(1, 20))
        pd = lindblad_flux_exact(4, -1, 1, 3, G, Fr(33, 10), Fr(1, 20))
        dphi = pu - pd
        fl = lindblad_flux(4, 1, 1.0, 3.0, float(G), 3.3, 0.05) - lindblad_flux(4, -1, 1.0, 3.0, float(G), 3.3, 0.05)
        print(f"    Gamma={str(G):>6}: DeltaPhi = {float(dphi):+.6e} (exact sign {'+' if dphi > 0 else '-'};"
              f" Phi_+={float(pu):.6e}; float64 Lindblad check {fl:+.3e}; numerator has {len(str(abs(dphi.numerator)))} digits)")
    print("    => signs (-,+,-): TWO reversals although r > x_c(4).  'r >= r_c implies downhill for all Gamma' is false for N=4.")


def section_b():
    print("(b) overshoot coefficient C_N(a) = lim Gamma^2 (h - x_c)/J^2 = alpha_N + beta_N a^2   (h = zero curve of DeltaPhi in the (Gamma,x) plane)")
    print("    N    x_c          alpha_N      beta_N      check a=1 (pred / direct)     overshoot (C>0) for")
    for N in range(3, 14):
        xc = xc_strong(N)
        G = 3000.0
        xs = np.linspace(xc * (1 - 2e-3), xc * (1 + 2e-3), 5)
        C = {}
        for a in (0.5, 2.0, 1.0):
            hv, _ = h_curve(N, a, G, xs=xs)
            C[a] = (hv - xc) * G * G
        be = (C[2.0] - C[0.5]) / (4.0 - 0.25)
        al = C[0.5] - 0.25 * be
        if al < 0 and be < 0:
            rng = "never"
        elif al > 0 and be > 0:
            rng = "all a"
        elif al < 0:
            rng = f"a > {np.sqrt(-al / be):.4f}"
        else:
            rng = f"a < {np.sqrt(-al / be):.4f}"
        print(f"    {N:<4} {xc:<12.8f} {al:+11.5f} {be:+11.5f}   {al + be:+.5f} / {C[1.0]:+.5f}        {rng}")


def section_c(Ns=range(3, 13)):
    print("(c) x_sup(a) = sup_Gamma h(Gamma)  (kappa -> 0 limit of the true boundary),  kappa_c = sup_Gamma Gamma (h - x_c),")
    print("    and r_true for the parameters of Lawrence-Wang-Segal (J=0.1, kappa=0.1, N*d=1  ->  a=10/N, kappa/J=1)")
    Gs = LOG(-1, 4, 61)
    for N in Ns:
        xc = xc_strong(N)
        out = []
        for a in (0.1, 1.0, 10.0):
            hs = np.array([(h_curve(N, a, G)[0] or np.nan) for G in Gs])
            i = int(np.nanargmax(hs))
            if hs[i] > xc * (1 + 1e-7) and 0 < i < len(Gs) - 1:
                Gm, hm = golden_max(lambda G: h_curve(N, a, G)[0], Gs[i - 1], Gs[i + 1], 1e-7)
            else:
                Gm, hm = np.inf, xc
            kc = np.nanmax(Gs * (hs - xc))
            out.append(f"a={a:<4}: x_sup={hm:.5f}@G={Gm:.3g}, kappa_c={max(kc, 0):.3g}")
        a0 = 10.0 / N
        hs = np.array([(h_curve(N, a0, G)[0] or np.nan) for G in Gs])
        rho = hs - 1.0 / Gs
        i = int(np.nanargmax(rho))
        if rho[i] > xc * (1 + 1e-7) and 0 < i < len(Gs) - 1:
            Gm, rt = golden_max(lambda G: h_curve(N, a0, G)[0] - 1.0 / G, Gs[i - 1], Gs[i + 1], 1e-7)
            tail = f"r_true={rt:.5f} (fold at Gamma/J={Gm:.3g})"
        else:
            tail = "r_true=x_c (escape to infinity)"
        print(f"    N={N:<3} x_c={xc:<10.6f} | " + " | ".join(out) + f" | paper params a={a0:.3f}: {tail}", flush=True)


def section_d():
    for (N, a, k, rs) in [(4, 3.0, 0.05, (3.0, 3.2, 3.2374, 3.24, 3.28, 3.30, 3.32, 3.325, 3.5)),
                          (5, 1.0, 0.3, (3.0, 3.5, 3.577346, 3.584346, 3.586346, 3.588346, 3.65, 3.69, 3.70, 3.75))]:
        print(f"(d) crossings along the physical path  N={N}, d/J={a}, kappa/J={k}   (x_c={xc_strong(N):.6f})")
        for r in rs:
            rts, s0, s1 = crossings(N, a, k, r)
            print(f"    r={r:<9}: sign(G->0)={s0:+d} sign(G->inf)={s1:+d}  #crossings={len(rts)}  Gamma_*={['%.6g' % z for z in rts]}")


def section_e():
    import mpmath as mp
    N, a, k = 4, 3.0, 0.05
    print(f"(e) fold point (tangency DeltaPhi = dDeltaPhi/dGamma = 0):  N={N}, d/J={a}, kappa/J={k}")
    Gf, rf = golden_max(lambda G: h_curve(N, a, G, xs=np.linspace(3.0, 3.6, 13))[0] - k / G, 3.0, 20.0, 1e-9)
    print(f"    float64: Gamma_fold={Gf:.8f}, r_true={rf:.10f}   (x_c={xc_strong(N):.10f})")
    mp.mp.dps = 40
    v = [[mp.mpf(0) if i == j else mp.mpf(1) / abs(i - j) for j in range(N)] for i in range(N)]

    def D_mp(G, xx):
        T = []
        for s in (1, -1):
            A, b, npop = real_system(N, s, mp.mpf(1), mp.mpf(a), mp.mpf(G), mp.mpf(xx), v, mp.mpf(0), mp.mpf(1))
            y = mp.lu_solve(mp.matrix(A), mp.matrix(b))
            T.append(sum(y[i] for i in range(npop)))
        return T[1] - T[0]

    for dr in (-1e-6, +1e-6):
        r = rf + dr
        vals = [D_mp(G, r + k / G) for G in np.linspace(Gf * 0.9, Gf * 1.1, 21)]
        print(f"    40-digit check r = r_true{dr:+.0e}: max_Gamma D = {mp.nstr(max(vals), 5)} "
              f"({'two crossings' if max(vals) > 0 else 'no crossing'} near Gamma_fold)")


def section_f():
    print("(f) outermost crossing:  (x_c - r) Gamma_* / kappa   for  x_c - r = 1e-1 ... 1e-5   [n = total number of crossings]")
    for (N, a, k) in [(3, 1.0, 1.0), (4, 0.3, 1.0), (4, 3.0, 0.05), (5, 1.0, 0.3), (6, 1.0, 2.0), (8, 0.5, 1.0), (12, 0.2, 1.0), (13, 1.0, 0.5)]:
        xc = xc_strong(N)
        out = []
        for eps in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
            rts, _, _ = crossings(N, a, k, xc - eps, ghi=10, n=301)
            out.append(f"{eps * max(rts) / k:.6f}(n={len(rts)})")
        print(f"    N={N:<3} d/J={a:<4} kappa/J={k:<5}: " + "  ".join(out), flush=True)


def coherent_D(N, a, kappa, beta=1.0):
    """<t>_- - <t>_+ at Gamma = 0 exactly (pure Schroedinger evolution with exit loss)."""
    out = []
    I = np.eye(N)
    for s in (+1, -1):
        Heff = hamiltonian(N, s, 1.0, a, beta).astype(complex)
        Heff[N - 1, N - 1] -= 0.5j * kappa
        A = -1j * (np.kron(Heff, I) - np.kron(I, Heff.conj()))
        b = np.zeros(N * N, dtype=complex); b[0] = -1.0
        Y = np.linalg.solve(A, b).reshape(N, N)
        out.append(np.trace(Y).real)
    return out[1] - out[0], out[0]


def section_g():
    print("(g) coherent limit Gamma = 0:  sign of <t>_- - <t>_+  (= sign DeltaPhi) on a 41 x 41 log grid  a, kappa in [1e-3, 1e3]")
    av = LOG(-3, 3, 41); kv = LOG(-3, 3, 41)
    for N in range(3, 17):
        npos = 0; nneg = 0; ex = None; relmin = np.inf
        for a in av:
            for k in kv:
                D, T = coherent_D(N, a, k)
                relmin = min(relmin, abs(D) / T)
                if D > 0:
                    npos += 1
                    ex = ex or (a, k, D / T)
                else:
                    nneg += 1
        msg = f"    N={N:<3}: downhill wins at {nneg} points, uphill wins at {npos} points; min |D|/T = {relmin:.1e}"
        if ex:
            msg += f"; first uphill point a={ex[0]:.3g}, kappa={ex[1]:.3g}, D/T={ex[2]:+.2e}"
        print(msg, flush=True)
    # cross-check with the finite-Gamma stable solver
    for (N, a, k) in [(4, 1.0, 1.0), (7, 0.3, 3.0)]:
        Dc, _ = coherent_D(N, a, k)
        Ds = delta_T_stable(N, 1.0, a, 1e-8, k / 1e-8)
        print(f"    cross-check N={N} a={a} kappa={k}: Gamma=0 formula {Dc:+.8e}  vs  stable solver at Gamma=1e-8 {Ds:+.8e}")


def section_h():
    print("(h) N >= 14 (beta=1): no positive root of c_N(x); reversal for every r")
    for N in (14, 16, 20):
        for a in (0.3, 3.0):
            Gs = LOG(-2, 4, 25)
            top = np.array([delta_T_stable(N, 1.0, a, G, 1e5) for G in Gs])
            ch = [i for i in range(len(Gs) - 1) if top[i] * top[i + 1] < 0]
            Ginf = brentq(lambda G: delta_T_stable(N, 1.0, a, G, 1e5), Gs[ch[-1]], Gs[ch[-1] + 1], xtol=0, rtol=1e-10) if ch else None
            out = []
            for r in (0.0, 10.0, 100.0, 1e4):
                rts, s0, s1 = crossings(N, a, 1.0, r, glo=-3, ghi=6, n=109)
                out.append(f"r={r:g}: n={len(rts)} [{s0:+d}->{s1:+d}]")
            print(f"    N={N} d/J={a}: x=1e5 row changes sign {len(ch)}x, uphill for Gamma/J > {Ginf if Ginf is None else round(Ginf, 4)}; "
                  + "; ".join(out), flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or list("abcdefgh")
    t0 = time.time()
    for w in which:
        if "=" in w:                              # e.g.  c=13  -> section (c) for N = 13 only
            name, val = w.split("=")
            globals()["section_" + name]([int(z) for z in val.split(",")])
        else:
            globals()["section_" + w]()
        print(f"    [{time.time() - t0:.0f}s]", flush=True)
