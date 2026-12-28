"""第1巻の隣接比証明 (1) から、小さい有理列の c_N を直接求める。"""
from fractions import Fraction as Q


def solve(matrix, rhs):
    """正定値有理対称行列に対する前進消去と後退代入。"""
    n = len(rhs)
    rows = [row+[r] for row, r in zip(matrix, rhs)]
    for i in range(n):
        if rows[i][i] <= 0:
            raise ArithmeticError("positive pivot")
        for j in range(i+1, n):
            factor = rows[j][i]/rows[i][i]
            for k in range(i, n+1):
                rows[j][k] -= factor*rows[i][k]
    sol = [Q(0)]*n
    for i in reversed(range(n)):
        tail = sum(rows[i][k]*sol[k] for k in range(i+1, n))
        sol[i] = (rows[i][-1]-tail)/rows[i][i]
    if any(sum(a*x for a, x in zip(row, sol)) != r for row, r in zip(matrix, rhs)):
        raise ArithmeticError("residual")
    return sol


def coefficient(f):
    n = len(f)
    h = Q(1, n)
    fn = Q(f[-1])
    a = [Q(0)]+[v/fn for v in f]
    k = [v*v for v in a]
    rho = h*sum(k)
    # L+P は定数空間で恒等、平均ゼロ上で L
    matrix = []
    for i in range(n):
        row = [h*(1-k[abs(i-j)]) for j in range(n)]
        row[i] += 1-sum(row)
        matrix.append(row)
    F = solve(matrix, [v-rho for v in k[1:]])
    U = solve(matrix, [-rho]*(n-1)+[rho*(n-1)])
    H = Q(0)
    for d in range(1, n):
        G = [Q(0)]
        for j in range(1, n-d):
            G.append(G[-1]+h*h*(2*j+d)*a[j]*a[j+d])
        for p in range(1, n+1-d):
            q = p+d
            J = d*h*a[d]*a[p]*a[q]
            W = a[d]*(G[n-q]-G[p-1])
            X = F[p-1]-F[q-1]
            Y = U[q-1]-U[p-1]
            H += h*h*(J*(2*X+Y)-W*X*(X+Y))
    return 2*n*H/(rho*rho*fn)


def main():
    for n in range(2, 14):
        if coefficient([1]*n) != n-1:
            raise ArithmeticError("constant")
    print("constant N=3..14: c_N=N-2")
    inv = [coefficient([Q(1, r) for r in range(1, N)]) for N in (13, 14)]
    expected = Q(-219673476029993885669491262632073866530535977493646549692996962481323527006503,
                 44867903892453900622755698566429098704839048565653790870162788486543714174681)
    if inv[1] != expected or not Q("1.210647479654") < inv[0] < Q("1.210647479655"):
        raise ArithmeticError("inverse distance")
    print("inverse N=13,14", *map(float, inv))
    print("c_14", inv[1])
    cases = [coefficient([1, Q(1, 12), Q(1, 36), Q(1, 108), Q(1, d)]) for d in (324, 108)]
    if not (Q("-0.001341681") < cases[0] < Q("-0.001341680")
            and Q("0.014876975") < cases[1] < Q("0.014876976")):
        raise ArithmeticError("fifth amplitude")
    print("N=6 f5=1/324,1/108", *cases)
    print("PASS")


if __name__ == "__main__":
    main()
