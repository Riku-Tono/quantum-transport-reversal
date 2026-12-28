"""Attack on root/certify.py (continuum coefficient K and its first zero).

1. K from certify.py against the independent Galerkin code continuum.py (and the values of log30).
2. The closed form used for T_t[x^p (1-x)^u] (conv) against direct mpmath quadrature.
3. The residual D = L f - g of the fitted trial function, recomputed point by point with mpmath
   quadrature and integrated; compared with the certified eps >= ||D||_2 and with D(1).
4. The interpolation remainder: K at points between the nodes against the node polynomial.
5. The certified residual norm of the level-4 trial function as a function of beta (is the tiny
   residual at the bracket special, or the same nearby?).
"""
from __future__ import annotations

import sys
from pathlib import Path
from runpy import run_path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "generalN" / "claude_beta_star"))
core = run_path(str(HERE.parent / "beta_positivity" / "root" / "certify.py"))
A, Q, ctx = core["A"], core["Q"], core["ctx"]
certify, fit, conv, expand = core["certify"], core["fit"], core["conv"], core["expand"]


def to_mp(x):
    return mp.mpf(x.mid().str(60, radius=False)) if hasattr(x, "mid") else mp.mpf(str(x)) if not isinstance(x, (int, Q)) else mp.mpf(int(x.p)) / int(x.q) if isinstance(x, Q) else mp.mpf(x)


def part1():
    import continuum
    print("== 1. K: certify.py (ball) | continuum.py (Galerkin, Richardson) | difference ==")
    ctx.dps = 70
    core["N"] = 145
    for num, den in ((1, 20), (1, 10), (3, 20), (1, 5), (201, 1000), (21, 100), (22, 100), (9, 40), (23, 100)):
        try:
            y = certify(Q(num, den), 3, 3)
        except ValueError as err:           # exponents of the trial functions hit an integer: the tool refuses
            print(f"beta={num}/{den}: certify.py raises ValueError({err})", flush=True)
            continue
        finally:
            expand.cache_clear()
        k2 = continuum.K_extrapolated(num / den, delta=0.08, levels=3)["K"]
        print(f"beta={num}/{den}: {y.str(12)}   {k2:+.9f}   {float(y.mid()) - k2:+.2e}", flush=True)
    print("log30 (ChatGPT, logistic map + midpoint + CG): K(0.1)=1.1736481, K(0.23)=-0.0167725")


def part2():
    print("\n== 2. conv(p,u,t) against quadrature of int_0^1 |x-y|^-t y^p (1-y)^u dy ==")
    ctx.dps = 60
    core["N"] = 190
    mp.mp.dps = 40
    cases = [(Q(-2, 5), 0, Q(2, 5)), (Q(3, 5), 0, Q(2, 5)), (0, Q(8, 5), Q(2, 5)), (Q(9, 10), Q(1, 2), Q(1, 5)),
             (Q(4, 5), 0, Q(1, 5)), (Q(-23, 100), 0, Q(23, 100)), (Q(77, 100), Q(131, 100), Q(23, 100)),
             (2, 0, Q(46, 100)), (Q(-46, 100), 0, Q(46, 100))]
    worst = mp.mpf(0)
    for p, u, t in cases:
        ser = conv(p, u, t)
        pm, um, tm = (mp.mpf(int(Q(v).p)) / int(Q(v).q) for v in (p, u, t))
        for x in ("0.03", "0.21", "0.5"):
            xm = mp.mpf(x)
            ref = mp.quad(lambda y: abs(xm - y) ** (-tm) * y ** pm * (1 - y) ** um, [0, xm, 1])
            val = mp.mpf(ser.value(A(2) * A(x)).mid().str(45, radius=False))
            worst = max(worst, abs(val - ref) / abs(ref))
        print(f"p={p}, u={u}, t={t}: largest relative difference so far {mp.nstr(worst, 3)}", flush=True)
    expand.cache_clear()


def part3(level, beta, dps, nterms, samples=36):
    print(f"\n== 3. residual of the trial function, beta={beta}, level {level} ==")
    ctx.dps = dps
    core["N"] = nterms
    s = 2 * beta
    r = 1 - s
    trial = fit(s, level, level)
    expand.cache_clear()
    mp.mp.dps = 50
    sm, rm = mp.mpf(int(s.p)) / int(s.q), mp.mpf(int(r.p)) / int(r.q)
    terms = [(mp.mpf(c.mid().str(60, radius=False)) if hasattr(c, "mid") else mp.mpf(c),
              mp.mpf(int(Q(p).p)) / int(Q(p).q), mp.mpf(int(Q(u).p)) / int(Q(u).q)) for c, p, u in trial]

    def f(x):
        return mp.fsum(c * x ** p * (1 - x) ** u for c, p, u in terms)

    def D(x):
        m = (x ** rm + (1 - x) ** rm) / rm
        pts = [0, x / 2, x, (1 + x) / 2, 1] if 0 < x < 1 else [0, mp.mpf(1) / 2, 1]

        def integrand(y):
            # tanh-sinh nodes can round onto a singular end point; their weight is far below the working precision
            if y <= 0 or y >= 1 or y == x:
                return mp.mpf(0)
            return abs(x - y) ** (-sm) * f(y)

        integral = mp.quad(integrand, pts)
        return m * f(x) - integral - 1 + rm * x ** (-sm)

    d1 = D(mp.mpf(1))
    # geometric sample towards both ends; int D^2 dx by the trapezoid rule in log(distance to the end)
    total = mp.mpf(0)
    largest = mp.mpf(0)
    for side in (0, 1):
        prev = None
        for i in range(0, samples):
            dist = mp.mpf(1) / 2 * mp.mpf("0.5") ** i
            x = dist if side == 0 else 1 - dist
            val = D(x) ** 2 * dist
            largest = max(largest, abs(D(x)))
            if prev is not None:
                total += (prev + val) / 2 * mp.log(2)
            prev = val
    y = certify(beta, level, level, True)
    expand.cache_clear()
    print(f"quadrature: |D(1)| = {mp.nstr(abs(d1), 6)},  max sampled |D| = {mp.nstr(largest, 6)},  "
          f"||D||_2 (log-trapezoid estimate) = {mp.nstr(mp.sqrt(total), 6)}")
    print(f"K ball returned: {y.str(18)}")


def part4():
    print("\n== 4. interpolation between nodes, panel 0.21..0.22 (units of the proof: |K - P| <= C |omega(t)|) ==")
    ctx.dps = 70
    core["N"] = 145
    c, h, m = Q(215, 1000), Q(5, 1000), 10
    ts = [Q(2 * i + 1 - m, m) for i in range(m)]
    vals = []
    for t in ts:
        vals.append(mp.mpf(certify(c + h * t, 2, 2).mid().str(40, radius=False)))
        expand.cache_clear()
    mp.mp.dps = 40
    tsm = [mp.mpf(int(t.p)) / int(t.q) for t in ts]
    for tq in (Q(-1), Q(-4, 5), Q(-1, 20), Q(3, 5), Q(1)):
        direct = mp.mpf(certify(c + h * tq, 2, 2).mid().str(40, radius=False))
        expand.cache_clear()
        t = mp.mpf(int(tq.p)) / int(tq.q)
        poly = mp.fsum(v * mp.fprod((t - u) / (ti - u) for u in tsm if u != ti) for v, ti in zip(vals, tsm))
        omega = mp.fprod(t - u for u in tsm)
        bound = mp.mpf(4800) / 3 ** (m + 1) * abs(omega)
        print(f"t={float(t):+.2f}: K - P = {mp.nstr(direct - poly, 4)},  allowed {mp.nstr(bound, 4)}", flush=True)


def part5():
    print("\n== 5. level 4: certified eps >= ||D||_2 and |D(1)| across beta ==")
    ctx.dps = 95
    core["N"] = 190
    import contextlib
    import io
    for b in (Q(2255, 10000), Q(2290, 10000), Q(22975, 100000), Q(2298, 10000), Q(22981, 100000), Q(2299, 10000), Q(2305, 10000)):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            y = certify(b, 4, 4, True)
        expand.cache_clear()
        first = buf.getvalue().splitlines()[0]
        print(first.replace("basis 40 ", "") + f"   K = {y.mid().str(15, radius=False)} +/- {float(y.rad()):.1e}", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    if "1" in which:
        part1()
    if "2" in which:
        part2()
    if "3" in which:
        part3(2, Q(215, 1000), 70, 145)
        part3(4, Q(2298032773285294, 10 ** 16), 95, 190, samples=22)
    if "4" in which:
        part4()
    if "5" in which:
        part5()
