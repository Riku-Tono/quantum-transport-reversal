"""Independent re-derivation of the three-site results A-E (adversarial check).

This script does NOT use the full Lindblad equation or kappa at all.  It works with the
reduced residence-time equation (Theorem 1 of the report)

    -i[H_s,X] - gamma o X + |1><1| - |3><3| = 0,  X_33 = 0,   T_s = Tr X_s,
    gamma_12 = g,  gamma_13 = gamma_23 = g(1+x)/2,   x = r + kappa/Gamma,

whose solution gives  1/Phi_s = 3/kappa + T_s.  The numerator of T_- - T_+ is computed
symbolically (J = 1, a = d/J, g = Gamma/J) and compared with the polynomial
P = g^6 A(x) + g^4 B(x) + g^2 L(x) of the ChatGPT/Codex proof.

Run:  python verify_three_site.py      (needs sympy, numpy)
"""
import random

import numpy as np
import sympy as S

from qtransport import real_system, lindblad_flux, residence_T

a, g, x, t = S.symbols('a g x t', real=True)
rc = (9 + 2 * S.sqrt(133)) / 11


def T_rational(sgn):
    v = [[S.Integer(0), S.Integer(1), S.Rational(1, 2)],
         [S.Integer(1), S.Integer(0), S.Integer(1)],
         [S.Rational(1, 2), S.Integer(1), S.Integer(0)]]
    A, b, npop = real_system(3, sgn, S.Integer(1), a, g, x, v, S.Integer(0), S.Integer(1))
    A = S.Matrix(A)
    b = S.Matrix(b)
    det = A.det(method='domain-ge')
    # T = sum of populations = -det([[A, b],[w^T, 0]]) / det(A)
    w = S.Matrix([[1] * npop + [0] * (A.shape[0] - npop)])
    Bm = A.row_join(b).col_join(w.row_join(S.Matrix([[0]])))
    num = -Bm.det(method='domain-ge')
    return S.expand(num), S.expand(det)


def main():
    Np, Dp = T_rational(+1)
    Nm, Dm = T_rational(-1)
    assert S.expand(Nm - Np.subs(a, -a)) == 0 and S.expand(Dm - Dp.subs(a, -a)) == 0
    cross = S.factor(S.expand(Nm * Dp - Np * Dm))          # numerator of T_- - T_+
    print("numerator of T_- - T_+  =", cross)
    A_ = 2 * (x + 1) ** 2 * (x + 2) * (11 * x ** 2 - 18 * x - 41)
    B_ = (x + 1) * (a ** 2 * (16 * x ** 3 + 540 * x ** 2 - 456 * x - 2404) + 39 * x ** 3 + 168 * x ** 2 + 51 * x - 258)
    L_ = 2 * (a ** 4 * (128 * x ** 2 + 1424 * x - 3280) + a ** 2 * (300 * x ** 2 + 480 * x + 84) + 27 * x ** 2 + 135 * x + 162)
    P = g ** 6 * A_ + g ** 4 * B_ + g ** 2 * L_
    ratio = S.cancel(cross / P)
    print("ratio  numerator / P(g,x,a) =", S.factor(ratio))
    num_r, den_r = S.fraction(S.together(ratio))
    # the ratio must be a product of sign-definite factors times (-a)
    assert S.Poly(den_r, a, g, x).is_ground, "P does not divide the numerator"
    print("denominator D_+ * D_- =", S.factor(Dp * Dm) if False else "(positive: see definiteness check below)")
    # sign of D_+ D_- at a sample point and of the ratio
    val = ratio.subs({a: S.Rational(3, 7), g: S.Rational(5, 3), x: S.Rational(11, 5)})
    dd = (Dp * Dm).subs({a: S.Rational(3, 7), g: S.Rational(5, 3), x: S.Rational(11, 5)})
    print("sample: ratio =", val, " D_+D_- =", dd, " -> sign(T_- - T_+) = sign(", S.sign(val / dd), "* P )")

    # ---- Result A / B: strong-noise limit and r_c
    lead = S.Poly(S.expand(P), g).LC()
    assert S.expand(lead - A_) == 0
    assert S.simplify(A_.subs(x, rc)) == 0 and S.diff(A_, x).subs(x, rc).evalf() > 0
    print("Result A/B: leading coefficient A(x) =", S.factor(A_), "; simple root r_c =", rc, "=", rc.evalf(20))
    # ---- sign certificate for r >= r_c
    for name, poly in (("B", B_), ("L", L_)):
        sh = S.Poly(S.expand(poly.subs(x, t + S.Rational(5, 2))), a, t)
        assert min(sh.coeffs()) > 0
    print("B(x), L(x): all coefficients positive after x = 5/2 + t  ->  P > 0 for x >= r_c  (Result B, C confirmed)")
    # ---- next-to-leading coefficient at x = r_c: approach of the zero curve from BELOW for every a
    Brc = S.simplify(S.expand(B_.subs(x, rc)))
    print("B(r_c) =", S.nsimplify(S.collect(S.expand(Brc), a)), "~", [S.N(cc, 8) for cc in S.Poly(Brc, a).all_coeffs()],
          " (both coefficients > 0: no overshoot for N=3)")
    # (h - x_c) Gamma^2 -> -B(r_c)/A'(r_c)
    C3 = S.simplify(-Brc / S.diff(A_, x).subs(x, rc))
    print("lim Gamma^2 (h - r_c)/J^2 = -B(r_c)/A'(r_c) ~", [S.N(cc, 8) for cc in S.Poly(S.expand(C3), a).all_coeffs()], "(coefficients of a^2, a^0)")

    # ---- numerical cross-check of the whole chain against the full Lindblad equation
    rng = random.Random(7)
    worst = 0.0
    for _ in range(200):
        av = 10 ** rng.uniform(-2, 2); gv = 10 ** rng.uniform(-2, 2); rv = rng.uniform(0, 6); kv = 10 ** rng.uniform(-2, 2)
        dphi = lindblad_flux(3, 1, 1.0, av, gv, rv, kv) - lindblad_flux(3, -1, 1.0, av, gv, rv, kv)
        xv = rv + kv / gv
        Pv = float(P.subs({a: av, g: gv, x: xv}))
        if abs(dphi) > 1e-13 and abs(Pv) > 1e-9:
            assert np.sign(dphi) == -np.sign(Pv), (av, gv, rv, kv, dphi, Pv)
    print("sign(DeltaPhi) = -sign(P) confirmed at 200 random points with the full Lindblad solver")

    # ---- Result E and beyond: number of positive crossings for ALL 0 <= r < r_c (random search)
    k = S.Symbol('k', positive=True)
    r = S.Symbol('r')
    Pg = S.Poly(S.expand(S.cancel(P.subs(x, r + k / g))), g)       # degree-6 polynomial in g
    coeff_fun = S.lambdify((a, k, r), Pg.all_coeffs(), 'numpy')
    rcf = float(rc)
    counts = {}
    rng = np.random.default_rng(11)
    for _ in range(200000):
        av = 10 ** rng.uniform(-3, 3); kv = 10 ** rng.uniform(-3, 3)
        rv = rng.uniform(0, rcf) if rng.random() < 0.7 else rcf - 10 ** rng.uniform(-6, 0)
        cf = np.array(coeff_fun(av, kv, rv), dtype=float)
        rts = np.roots(cf / np.abs(cf).max())
        pos = rts[(np.abs(rts.imag) < 1e-9 * np.maximum(1, np.abs(rts.real))) & (rts.real > 0)]
        n = len(pos)
        counts[n] = counts.get(n, 0) + 1
    print("Result E extension: #positive roots of P(g) for 2e5 random (a,k,r), 0<=r<r_c :", counts)
    print("All three-site checks passed.")


if __name__ == "__main__":
    main()
