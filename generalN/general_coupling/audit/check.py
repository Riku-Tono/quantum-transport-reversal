"""Exact sign, normalization and large-exit audit. Uses only the standard library."""
from csv import writer
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb, factorial
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent
ZERO = F(0)


def require(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def solve(A, b, c):
    """Gauss-Jordan elimination for SPD rational A with two columns."""
    n = len(A)
    M = [list(map(F, row + [x, y])) for row, x, y in zip(A, b, c)]
    det = F(1)
    for j in range(n):
        d = M[j][j]
        require(d > 0, "SPD pivot")
        det *= d
        M[j] = [x/d for x in M[j]]
        for k in range(n):
            if k != j:
                M[k] = [x-M[k][j]*y for x,y in zip(M[k], M[j])]
    return det, [row[n] for row in M], [row[n+1] for row in M]


def schur(seq, q):
    """Pair-space Schur expansion at finite q. Return det(q*L+B), t0, c(q)."""
    q = F(q)
    n = len(seq)
    ids, full = range(n), range(n+1)
    T = [[ZERO if i == j else F(seq[abs(i-j)-1]) for j in full] for i in full]
    M = [[sum(q*T[i][k]**2 for k in ids) + T[i][n]**2 if i == j
          else -q*T[i][j]**2 for j in ids] for i in ids]
    det, u, t = solve(M, [q/2] + [0]*(n-1), [q/2]*n)

    def fields(g):
        z = g + [ZERO]
        X = [[T[i][j]*(z[j]-z[i])/(q if n in (i,j) else 1) for j in full] for i in full]
        Y = [[X[i][j]*(i-j)/(q if n in (i,j) else 1) for j in full] for i in full]
        CX = [[sum(T[i][k]*X[k][j] - X[i][k]*T[k][j] for k in full)
               if i != j else ZERO for j in full] for i in full]
        return CX, Y

    cu, yu = fields(u)
    ct, yt = fields(t)
    c = 2*sum(ct[i][j]*yu[i][j] + yt[i][j]*cu[i][j] for i in full for j in full)
    return det, sum(u), c


def leading(values, degree):
    """Leading coefficient via forward differences with an extra check point."""
    require(len(values) >= degree+2, "sample count")
    for j in range(len(values)-degree):
        a = sum((-1)**(degree-k)*comb(degree, k)*values[j+k]
                for k in range(degree+1))/factorial(degree)
        if j == 0:
            out = a
        require(a == out, "degree sanity")
    return out


def extract(seq):
    n = len(seq)
    determinants, polynomial = [], []
    for q in range(1, 2*n+2):
        d, t0, c = schur(seq, q)
        determinants.append(d)
        polynomial.append(q*d*d*c)
        if tuple(seq) == (1, F(1, 2)):
            x = F(2*q-1)
            require(-c/t0**2 == -(11*x**2-18*x-41)/((x+1)**3*(x+2)),
                    "three-site finite-exit flux coefficient")
    det_top = leading(determinants, n-1)
    require(det_top > 0, "determinant at infinity")
    return leading(polynomial, 2*n-1) / det_top**2


def pair_sum(seq):
    """Independent direct limiting formula. Ground the last internal vertex."""
    n = len(seq)
    f = [ZERO] + list(map(F, seq))
    b = f[:0:-1]
    R = sum(x*x for x in b)
    w = [x*x/R for x in b]
    A = [[sum(f[abs(i-k)]**2 for k in range(n)) if i == j else -f[abs(i-j)]**2
          for j in range(n-1)] for i in range(n-1)]
    _, u, v = solve(A, [int(i == 0)-w[i] for i in range(n-1)],
                    [1-n*w[i] for i in range(n-1)])
    u.append(ZERO)
    v.append(ZERO)
    internal, outgoing = ZERO, ZERO
    for i,j in combinations(range(n), 2):
        g = f[j-i]
        W = g*sum((2*k-i-j)*f[abs(i-k)]*f[abs(k-j)] for k in range(n))
        du, dv = u[i]-u[j], v[i]-v[j]
        internal += 2*W*du*dv
        outgoing += 2*(j-i)*g*b[i]*b[j]*(dv+n*du)/R
    return internal, outgoing


def cases():
    rng = random.Random(914)
    for n in range(2, 14):
        yield "flat", [F(1)]*n
        yield "inverse", [F(1,j) for j in range(1,n+1)]
        if n <= 8:
            yield "nonpower", [F(1)] + [F(rng.randint(1, 25), 20) for _ in range(1,n)]
            yield "alternating_decay", [F(10, 10+j//2) for j in range(1,n+1)]
            yield "nearest_only", [F(1)] + [ZERO]*(n-1)


def main():
    archive = json.loads((HERE.parents[1] / "results" / "exact_strong_noise_beta1.json")
                         .read_text(encoding="utf-8"))
    records = {a["N"]: a for a in archive}
    rows = []
    for label, seq in cases():
        N = len(seq)+1
        i, e = pair_sum(seq)
        c = extract(seq)
        require(isinstance(c,F) and c == i+e, (N,label,c,i+e))
        scale = F(7,3)
        require(scale*sum(pair_sum([t*scale for t in seq])) == c, "scale")
        if label == "flat":
            require(c == N-2, "flat")
        if label == "nearest_only":
            require(c == 0, "bipartite")
        if label == "inverse":
            row = records[N]
            if N <= 13:
                require(c > 0 and c == F(row["c_at_infinity"]), ("archive", N))
            else:
                require(c < 0 and row["sign_c_at_infinity"] == -1, "N=14")
            if N >= 13:
                print(f"N={N}, beta=1, c={c}, approx={float(c):.12g}")
        rows.append([label, N, " ".join(map(str,seq)), i, e, c, float(c)])
    with (HERE/"results.csv").open("w", newline="", encoding="utf-8") as f:
        out = writer(f, lineterminator="\n")
        out.writerow(["case","N","f_1_to_n","internal","exit","c_exact","c_approx"])
        out.writerows(rows)
    print(f"PASS {len(rows)} rational large-exit comparisons and scaling checks")


if __name__ == "__main__":
    main()
