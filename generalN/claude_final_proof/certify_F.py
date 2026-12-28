"""Computer-assisted proof of  F(-a) - F(a) > 0  (Codex's F criterion) for fixed n = N-1
and ALL a in [a_lo, a_hi], by exact integer/rational arithmetic.

    python certify_F.py n_min n_max [step=1] [a_hi=3/10]      (do not use -O)
    a_lo = 1/(20 n^3) (the upper end of Codex's small-gradient theorem)

Mathematics (report.md, sections 4-6).  K = C + a X,  C_ij = 1/|i-j|,  X = diag(1..n),
t_i = 1/i,  R = t.t,  T = t t^T / R,  T' = reversal of T,  E_i = e_i e_i^T.

  Delta F = G(s_f, s_v) - (1/2) G(s_e, s_d),
  s_f = T'+T,  s_v = T'-T + (E_n-E_1)/2,  s_e = E_1+E_n,  s_d = T'-T,

where G is the Dirichlet form of  P off P  on the commutant of K.  Two exact facts:

 (A) K-direction:   G(s,s') = kappa_s kappa_s' / ||C||_F^2 + Gperp(s,s'),
                    kappa_f kappa_v / ||C||_F^2 = m1 * a   (closed form), kappa_e = 0.
 (B) Thomson bound: for every real antisymmetric A with diag(S + [C,A]) constant and every
                    real beta,  Gperp(s,s) <= || off(S + [C,A]) + a [X,A] - beta C ||_F^2,
                    and the same with s replaced by a linear combination of sources.

Hence for all eps, eps' > 0 (polarisation of the positive form Gperp):

  Delta F >= m1 a - (1/4)||eps N_f - N_v/eps||^2 - (1/8)||eps' N_e + N_d/eps'||^2,   (*)

with N_s = off(S+[C,A_s]) + a[X,A_s] - beta_s C.  With eps^2 = gamma a, eps'^2 = gamma' a the
right side times 8 gamma gamma' a is a polynomial P(a) of degree 4 with rational coefficients;
P > 0 on an interval is certified by positivity of its Bernstein coefficients.

NumPy (floating point) is used ONLY to propose the flows A_s and the numbers gamma, gamma'.
The flows are rounded to dyadic rationals, the diagonal constraint is repaired exactly, and
every quantity entering (*) is then computed with Python integers / Fractions.
"""
import os
import sys
import math
import time
from fractions import Fraction as Fr

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

if not __debug__:
    raise RuntimeError("run without -O: the certificate relies on assert")

BITS = 46          # flows are multiples of 2**-BITS


# --------------------------------------------------------------------------- float proposals
def float_model(n, a):
    i = np.arange(1, n + 1, dtype=float)
    C = 1 / (abs(i[:, None] - i) + np.eye(n)) - np.eye(n)
    return C + np.diag(a * i), 1 / i


def float_sources(n):
    i = np.arange(1, n + 1, dtype=float)
    t = 1 / i
    T = np.outer(t, t) / (t @ t)
    Tp = T[::-1, ::-1].copy()
    E1 = np.zeros((n, n)); E1[0, 0] = 1
    En = np.zeros((n, n)); En[-1, -1] = 1
    # order: f, v2 (= 2 s_v), e, d
    return [Tp + T, 2 * (Tp - T) + (En - E1), E1 + En, Tp - T]


def float_flows(n, astar, S_list):
    """Near-optimal antisymmetric flows at gradient astar (proposal only)."""
    K, _ = float_model(n, astar)
    w, V = np.linalg.eigh(K)
    P = V ** 2
    L = np.eye(n) - P.T @ P + np.ones((n, n)) / n
    d = w[:, None] - w[None, :]
    np.fill_diagonal(d, 1.0)
    out = []
    for S in S_list:
        mu = np.trace(S) / n
        s = np.einsum('ij,ij->j', V, S @ V) - mu
        y = np.linalg.solve(L, s)
        Y = (V * y) @ V.T
        Nm = Y - np.diag(np.diag(Y)) - S + mu * np.eye(n)
        Ah = (V.T @ Nm @ V) / d
        np.fill_diagonal(Ah, 0.0)
        A = V @ Ah @ V.T
        out.append((A - A.T) / 2)
    return out


# --------------------------------------------------------------------------- exact part
class Exact:
    """Integer data of the model for one n."""

    def __init__(self, n):
        self.n = n
        self.D = D = math.lcm(*range(1, n + 1))
        Ct = np.zeros((n, n), dtype=object)
        for i in range(n):
            for j in range(n):
                if i != j:
                    Ct[i, j] = D // abs(i - j)
        self.Ct = Ct                                   # C = Ct / D
        tt = [D // (i + 1) for i in range(n)]          # t = tt / D
        self.Lam = Lam = sum(x * x for x in tt)        # R = Lam / D^2
        Tt = np.array([[x * y for y in tt] for x in tt], dtype=object)   # T = Tt / Lam
        Tp = Tt[::-1, ::-1].copy()
        E1 = np.zeros((n, n), dtype=object); E1[0, 0] = Lam
        En = np.zeros((n, n), dtype=object); En[n - 1, n - 1] = Lam
        self.S = [Tp + Tt, 2 * (Tp - Tt) + (En - E1), E1 + En, Tp - Tt]  # S = S~ / Lam
        self.normC2 = Fr(int((Ct * Ct).sum()), D * D)
        # closed-form main term  m1 = u (4 z + n - 1)/||C||^2
        R = Fr(Lam, D * D)
        tCt = Fr(sum(int(tt[i]) * int(Ct[i, j]) * int(tt[j]) for i in range(n) for j in range(n)), D ** 3)
        Hn = Fr(sum(tt), D)
        self.u = tCt / R
        self.z = Fr(n + 1, 2) - Hn / R
        self.m1 = self.u * (4 * self.z + n - 1) / self.normC2
        # exact K-direction pairings (used only as convenient choices of beta)
        self.beta0 = [2 * self.u / self.normC2, Fr(0), Fr(0), Fr(0)]              # constant part
        self.beta1 = [Fr(0), (4 * self.z + n - 1) / self.normC2, Fr(0), 2 * self.z / self.normC2]  # * a
        self.Omega = 2 * n * Lam * D * D * (1 << BITS)

    def flow_matrices(self, k, A_float):
        """Exact integer matrices (Omega * M0, Omega * M1) for source k and the rounded flow."""
        n, D, Lam, Ct = self.n, self.D, self.Lam, self.Ct
        St = self.S[k]
        sc = float(1 << BITS)
        At = np.zeros((n, n), dtype=object)
        for i in range(n):
            row = A_float[i]
            for j in range(i + 1, n):
                v = int(round(row[j] * sc))
                At[i, j] = v
                At[j, i] = -v
        CA = Ct.dot(At)
        Bt = CA + CA.T                                   # [C,A_main] = Bt / (D 2^BITS)
        trS = int(sum(St[i, i] for i in range(n)))
        # exact repair of the diagonal constraint with nearest-neighbour corrections
        dl = [0] * (n - 1)                               # delta_i = dl[i] / (2 n Lam D 2^BITS)
        acc = 0
        for i in range(n):
            e = D * (1 << BITS) * trS - n * (D * (1 << BITS) * int(St[i, i]) + Lam * int(Bt[i, i]))
            acc -= e
            if i < n - 1:
                dl[i] = acc
        assert acc == 0, "trace mismatch"
        dlo = np.array(dl, dtype=object)
        CAd = np.zeros((n, n), dtype=object)
        CAd[:, 1:] += Ct[:, :-1] * dlo[None, :]          # C_{i,j-1} delta_{j-1}
        CAd[:, :-1] -= Ct[:, 1:] * dlo[None, :]          # - C_{i,j+1} delta_j
        Bd = CAd + CAd.T                                 # Omega * [C,A_delta]
        full = 2 * n * D * D * (1 << BITS) * St + 2 * n * Lam * D * Bt + Bd      # Omega*(S+[C,A])
        mu = 2 * D * D * (1 << BITS) * trS                                       # Omega * tr S / n
        for i in range(n):
            assert full[i, i] == mu, "diagonal constraint violated"
            full[i, i] = 0
        M0 = full
        idx = np.arange(n)
        diff = np.array(idx[:, None] - idx[None, :], dtype=object)
        M1 = 2 * n * Lam * D * D * diff * At             # Omega * [X,A_main]
        for i in range(n - 1):                           # Omega * [X,A_delta]
            M1[i, i + 1] -= D * dl[i]
            M1[i + 1, i] -= D * dl[i]
        assert all(M1[i, i] == 0 for i in range(n))
        return M0, M1


def ip(Ma, Mb, den):
    return Fr(int((Ma * Mb).sum()), den)


def bernstein_positive(coef, a0, a1):
    """Bernstein coefficients of sum coef[k] a^k on [a0,a1]; returns their minimum."""
    deg = len(coef) - 1
    # shift/scale: a = a0 + (a1-a0) s
    c = [Fr(0)] * (deg + 1)
    h = a1 - a0
    for k, ck in enumerate(coef):
        for j in range(k + 1):
            c[j] += ck * math.comb(k, j) * a0 ** (k - j) * h ** j
    b = [sum(Fr(math.comb(j, k), math.comb(deg, k)) * c[k] for k in range(j + 1)) for j in range(deg + 1)]
    return min(b)


def certify_interval(ex, a0, a1):
    """Try to certify Delta F > 0 on [a0,a1] with flows proposed at the geometric mean.
    Returns a certified lower bound of Delta F / a on the interval, or None."""
    n = ex.n
    astar = math.sqrt(float(a0) * float(a1))
    flows = float_flows(n, astar, float_sources(n))
    M = [ex.flow_matrices(k, flows[k]) for k in range(4)]
    Om2 = ex.Omega ** 2
    OmD = ex.Omega * ex.D
    # quadratic polynomials  <N_k, N_l>(a),  N_k = M0_k + a M1_k - (beta0_k + a beta1_k) C
    def poly(k, l):
        g = [[ip(M[k][i], M[l][j], Om2) for j in range(2)] for i in range(2)]
        ck = [ip(M[k][i], ex.Ct, OmD) for i in range(2)]
        cl = [ip(M[l][i], ex.Ct, OmD) for i in range(2)]
        bk = [ex.beta0[k], ex.beta1[k]]
        bl = [ex.beta0[l], ex.beta1[l]]
        out = [Fr(0)] * 3
        for i in range(2):
            for j in range(2):
                out[i + j] += g[i][j] - bk[i] * cl[j] - bl[j] * ck[i] + bk[i] * bl[j] * ex.normC2
        return out
    pf = poly(0, 0)
    pv = [x / 4 for x in poly(1, 1)]        # source 1 is 2 s_v
    dfv = [x / 2 for x in poly(0, 1)]
    pe = poly(2, 2)
    pd = poly(3, 3)
    ded = poly(2, 3)
    ev = lambda p, a: float(p[0]) + float(p[1]) * a + float(p[2]) * a * a
    g1 = math.sqrt(max(ev(pv, astar), 1e-300) / max(ev(pf, astar), 1e-300)) / astar
    g2 = math.sqrt(max(ev(pd, astar), 1e-300) / max(ev(pe, astar), 1e-300)) / astar
    gam, gamp = Fr(g1).limit_denominator(10 ** 9), Fr(g2).limit_denominator(10 ** 9)
    assert gam > 0 and gamp > 0
    # P(a) = 8 g g' m1 a^2 - 2 g' (g^2 a^2 pf + pv - 2 g a dfv) - g (g'^2 a^2 pe + pd + 2 g' a ded)
    P = [Fr(0)] * 5
    P[2] += 8 * gam * gamp * ex.m1
    for k in range(3):
        P[k + 2] -= 2 * gamp * gam * gam * pf[k]
        P[k] -= 2 * gamp * pv[k]
        P[k + 1] += 4 * gamp * gam * dfv[k]
        P[k + 2] -= gam * gamp * gamp * pe[k]
        P[k] -= gam * pd[k]
        P[k + 1] -= 2 * gam * gamp * ded[k]
    bmin = bernstein_positive(P, a0, a1)
    if bmin <= 0:
        return None
    # Delta F / a = P(a)/(8 g g' a^2) >= bmin/(8 g g' a1^2); refine the reported bound on 8 sub-intervals
    cuts = [a0] + [Fr(float(a0) * (float(a1) / float(a0)) ** (j / 8)).limit_denominator(10 ** 15) for j in range(1, 8)] + [a1]
    lbs = []
    for c0, c1 in zip(cuts, cuts[1:]):
        b = bernstein_positive(P, c0, c1)
        assert b > 0
        lbs.append(b / (8 * gam * gamp * c1 * c1))
    return min(lbs)


def certify_n(n, a_lo, a_hi, ratio=4.0, out=sys.stdout):
    t0 = time.time()
    ex = Exact(n)
    # initial geometric grid
    k = max(1, math.ceil(math.log(float(a_hi) / float(a_lo)) / math.log(ratio)))
    pts = [a_lo] + [Fr(float(a_lo) * (float(a_hi) / float(a_lo)) ** (j / k)).limit_denominator(10 ** 12)
                    for j in range(1, k)] + [a_hi]
    todo = [(pts[j], pts[j + 1], 0) for j in range(k)][::-1]
    worst, count = None, 0
    while todo:
        a0, a1, depth = todo.pop()
        lb = certify_interval(ex, a0, a1)
        if lb is None:
            assert depth < 12, "subdivision failed at n=%d [%s,%s]" % (n, a0, a1)
            mid = Fr(math.sqrt(float(a0) * float(a1))).limit_denominator(10 ** 12)
            assert a0 < mid < a1
            todo.append((mid, a1, depth + 1))
            todo.append((a0, mid, depth + 1))
            continue
        count += 1
        worst = lb if worst is None else min(worst, lb)
    print("n=%d N=%d  a in [%.3e, %.3f]  intervals=%d  m1=%.6f  certified min DeltaF/a >= %.6f  (%.1fs)"
          % (n, n + 1, float(a_lo), float(a_hi), count, float(ex.m1), float(worst), time.time() - t0),
          file=out, flush=True)
    return worst


if __name__ == "__main__":
    n_min, n_max = int(sys.argv[1]), int(sys.argv[2])
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    a_hi = Fr(sys.argv[4]) if len(sys.argv) > 4 else Fr(3, 10)
    for n in range(n_min, n_max + 1, step):
        certify_n(n, Fr(1, 20 * n ** 3), a_hi)
