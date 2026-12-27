"""Exact (rational-arithmetic) strong-noise coefficient for general N.

For integer beta the couplings v_ij = |i-j|**(-beta) are rational, so the triangle-sum
formula of the report (Sec. 3) can be evaluated exactly.  With q = (1+x)/2 we have

    t0(x) = 1^T Lr^{-1} e_1 ,     c(x) = 2 tau^T M3 u ,     F_N = -c/t0^2 ,

where q*Lr = M(q) = q*L_in + 2*D_exit is a polynomial matrix.  Hence
    c(q) * q * det M(q)^2   and   t0(q) * det M(q)
are polynomials of degree <= 2N-1 and <= N-1.  They are reconstructed by exact
evaluation at rational points + Newton interpolation (no floating point anywhere),
then reduced with SymPy.  Positive roots are counted with Sturm sequences.

Run:  python exact_strong_noise.py            (beta = 1, N = 3..30; closed forms for N <= 13, Sturm counts beyond;
                                               writes results/exact_strong_noise_beta1.json)
      python exact_strong_noise.py 2 3 12     (beta = 2, N = 3..12)
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction as Fr

import sympy as S

x = S.Symbol('x')


def solve_frac(A, bs):
    """Solve A y = b for several right-hand sides with Fractions; also returns det(A)."""
    n = len(A)
    M = [row[:] + [b[i] for b in bs] for i, row in enumerate(A)]
    det = Fr(1)
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        piv = M[c][c]
        det *= piv
        inv = 1 / piv
        M[c] = [e * inv for e in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [[M[i][n + k] for i in range(n)] for k in range(len(bs))], det


def eval_point(N, beta, q):
    """Exact (t0, c, detM) at coherence ratio q = (1+x)/2 (a Fraction)."""
    v = [[Fr(0) if i == j else Fr(1, abs(i - j) ** beta) for j in range(N)] for i in range(N)]
    gh = [[q if (i == N - 1 or j == N - 1) else Fr(1) for j in range(N)] for i in range(N)]
    k = [[Fr(0) if i == j else 2 * v[i][j] ** 2 / gh[i][j] for j in range(N)] for i in range(N)]
    Lr = [[(sum(k[i]) if i == j else -k[i][j]) for j in range(N - 1)] for i in range(N - 1)]
    e1 = [Fr(1)] + [Fr(0)] * (N - 2)
    one = [Fr(1)] * (N - 1)
    (u, tau), detL = solve_frac(Lr, [e1, one])
    u = u + [Fr(0)]
    tau = tau + [Fr(0)]
    Om = [[Fr(i - j) / gh[i][j] for j in range(N)] for i in range(N)]
    Gi = [[1 / gh[i][j] for j in range(N)] for i in range(N)]
    tot = Fr(0)
    for i in range(N - 1):
        acc = Fr(0)
        for j in range(N):
            if j == i:
                continue
            for kk in range(N):
                if kk == i or kk == j:
                    continue
                pref = v[i][j] * v[j][kk] * v[kk][i]
                t1 = -(u[j] - u[kk]) * (Om[i][j] + Om[kk][j]) * Gi[i][j] * Gi[kk][j]
                t2 = (u[kk] - u[i]) * (Om[i][j] + Om[i][kk]) * Gi[i][j] * Gi[i][kk]
                acc += pref * (t1 + t2)
        tot += tau[i] * 2 * acc
    c = 2 * tot
    t0 = sum(u)
    detM = detL * q ** (N - 1)          # det(q*Lr)
    return t0, c, detM


def newton_interp(xs, ys):
    """Exact Newton interpolation -> SymPy polynomial in Symbol q."""
    q = S.Symbol('q')
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = S.Poly(0, q, domain='QQ')
    for i in range(n - 1, -1, -1):
        poly = poly * S.Poly(q - S.Rational(xs[i].numerator, xs[i].denominator), q, domain='QQ') \
            + S.Poly(S.Rational(coef[i].numerator, coef[i].denominator), q, domain='QQ')
    return poly, q


def exact_coeffs(N, beta=1):
    """Return (c(x), t0(x), F(x)) as reduced SymPy rational functions of x."""
    npts = 2 * N + 4                    # degree bound 2N-1 for c*q*detM^2 (+ spare points as a check)
    qs = [Fr(3 * i + 2, 5) for i in range(npts)]
    data = [eval_point(N, beta, qq) for qq in qs]
    Pc, q = newton_interp(qs, [c * qq * dm * dm for (t0, c, dm), qq in zip(data, qs)])
    Pt, _ = newton_interp(qs, [t0 * dm for (t0, c, dm) in data])
    Pd, _ = newton_interp(qs, [dm for (t0, c, dm) in data])
    assert Pc.degree() <= 2 * N - 1 and Pd.degree() <= N - 1 and Pt.degree() <= N - 1, "degree bound violated"
    qx = (1 + x) / 2
    c = S.cancel((Pc.as_expr() / (q * Pd.as_expr() ** 2)).subs(q, qx))
    t0 = S.cancel((Pt.as_expr() / Pd.as_expr()).subs(q, qx))
    # independent spot check at a point not used for interpolation
    qq = Fr(7, 3)
    t0e, ce, _ = eval_point(N, beta, qq)
    xv = S.Rational(2 * qq.numerator - qq.denominator, qq.denominator)
    assert S.Rational(ce.numerator, ce.denominator) == c.subs(x, xv)
    assert S.Rational(t0e.numerator, t0e.denominator) == t0.subs(x, xv)
    F = S.cancel(-c / t0 ** 2)
    return c, t0, F


def analyse(N, beta=1, verbose=True):
    c, t0, F = exact_coeffs(N, beta)
    num, den = S.fraction(S.together(F))
    num = S.Poly(num, x)
    den = S.Poly(den, x)
    cont, prim = num.primitive()
    lc_sign = 1
    # count positive roots of the numerator exactly (Sturm); multiplicities via square-free part
    sqf = S.Poly(prim.sqf_part(), x)
    npos = sqf.count_roots(0, S.oo) - (1 if sqf.eval(0) == 0 else 0)
    nden = S.Poly(den.sqf_part(), x).count_roots(0, S.oo)
    facs = S.factor_list(prim.as_expr())
    roots = []
    for f, mult in facs[1]:
        fp = S.Poly(f, x)
        if fp.count_roots(0, S.oo) - (1 if fp.eval(0) == 0 else 0) > 0:
            for rt in fp.real_roots():
                if rt.is_positive:
                    roots.append((str(fp.as_expr()), mult, str(S.N(rt, 30))))
    # limit x -> oo of c(x) (sign decides whether a boundary can exist)
    c_inf = S.limit(c, x, S.oo)
    out = dict(N=N, beta=beta, F=str(S.factor(F)), F_numerator=str(prim.as_expr()),
               F_numerator_degree=prim.degree(), n_positive_roots=int(npos),
               n_positive_poles=int(nden), positive_roots=roots,
               c_at_0=str(c.subs(x, 0)), c_at_infinity=str(c_inf),
               c_at_infinity_float=float(c_inf), F_at_0=str(F.subs(x, 0)))
    if verbose:
        print(f"N={N} beta={beta}: deg(num F)={prim.degree()}  #positive roots={npos}  "
              f"#positive poles={nden}  c(inf)={float(c_inf):+.6g}")
        for fstr, mult, val in roots:
            print(f"     root x_c = {val}  (mult {mult})  of  {fstr if len(fstr) < 300 else fstr[:300] + '...'}")
        if N <= 5:
            print("     F_N(r) =", S.factor(F))
    return out


def analyse_fast(N, beta=1, verbose=True):
    """Sturm count only (no rational-function simplification): fast for larger N.

    c(q) * q * det M(q)^2 = Pc(q) and q * det M^2 > 0 for q > 0, so the sign pattern of
    c_N(x) on x > 0 is that of the polynomial Pc on q > 1/2.
    """
    npts = 2 * N + 4
    qs = [Fr(3 * i + 2, 5) for i in range(npts)]
    data = [eval_point(N, beta, qq) for qq in qs]
    Pc, q = newton_interp(qs, [c * qq * dm * dm for (t0, c, dm), qq in zip(data, qs)])
    assert Pc.degree() <= 2 * N - 1
    _, prim = Pc.primitive()
    sqf = S.Poly(prim.sqf_part(), q)
    half = S.Rational(1, 2)
    npos = sqf.count_roots(half, S.oo) - (1 if sqf.eval(half) == 0 else 0)
    s0 = int(S.sign(Pc.eval(half)))              # sign of c(x=0)
    sinf = int(S.sign(Pc.LC()))                  # sign of c(x->infinity)
    out = dict(N=N, beta=beta, method="Sturm count of Pc(q) on q > 1/2", degree_Pc=Pc.degree(),
               n_positive_roots=int(npos), sign_c_at_0=s0, sign_c_at_infinity=sinf)
    if verbose:
        print(f"N={N} beta={beta}: deg Pc={Pc.degree()}  #roots of c_N on x>0 = {npos}  "
              f"sign c(0) = {s0:+d}  sign c(inf) = {sinf:+d}")
    return out


if __name__ == "__main__":
    beta = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    n0 = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    n1 = int(sys.argv[3]) if len(sys.argv) > 3 else 30
    nfull = int(sys.argv[4]) if len(sys.argv) > 4 else 13   # full closed forms up to here, Sturm-only beyond
    res = []
    t = time.time()
    os.makedirs("results", exist_ok=True)
    fn = f"results/exact_strong_noise_beta{beta}.json"
    for N in range(n0, n1 + 1):
        res.append(analyse(N, beta) if N <= nfull else analyse_fast(N, beta))
        print(f"     [{time.time() - t:.1f}s]", flush=True)
        with open(fn, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1)
    print("wrote", fn)
