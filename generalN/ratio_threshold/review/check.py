"""第1巻について査読結果を再検算する。Python 3.9 以降、標準ライブラリのみ。

査読コードと旧検証コードの import なし。判定には整数と Fraction だけを使う。
"""
from fractions import Fraction as Q
from math import isqrt

S = 10**9
HALF = Q(1, 2)
L = Q(28, 25)


def require(ok, context):
    if not ok:
        raise ArithmeticError(context)


def root_floor(x, degree):
    """整数 Newton 法で整数根を挟む。"""
    r = 1 << ((x.bit_length() + degree - 1) // degree)
    while True:
        new = ((degree - 1)*r + x // r**(degree-1)) // degree
        if new >= r:
            break
        r = new
    require(r**degree <= x < (r+1)**degree, "integer root")
    return r


def small():
    """§5 の右端和。分散と重みを分数に戻し、査読の余分な 1/n の影響も比較。"""
    ends = []
    corrected, as_sent = [], []
    for n in range(1, 513):
        U = [root_floor(S**5*n//p, 5) for p in range(1, n+1)]
        Y = [(1+root_floor(S**5*p//n, 5))**3 for p in range(1, n+1)]
        # p/n が固定なら 25*S**2*n は正の部分の共通分母
        offset = [28*n*((u+1)**2-S*S) for u in U[:-1]]
        slope = [50*S*(n-1-i)*u for i, u in enumerate(U[:-1])]
        denominator = 625*S**4*n**3
        row = []
        for t in [0, 1]:
            num = S*sum(max(A-t*B, 0)**2 for A, B in zip(offset, slope))
            row.append(-((-num)//denominator))
        ends.append(row)
        if n == 1:
            continue
        var = n*sum((u+1)**4 for u in U)-sum(u*u for u in U)**2
        C = Q(9*(isqrt(var)+1), 5*n*S*S)
        M = Q(Y[0], S**3)-Q(1, n)
        first = (Q(n-1, 2*n)-C*M)/(1+M)
        # 線形補間 (1-q/n)R_q(0)+(q/n)R_q(1) の後に 1/n で平均
        average = sum(Q(y*((n-q)*r0+q*r1), n*S**4)
                      for q, (y, (r0, r1)) in enumerate(zip(Y, ends), 1))/n
        loss = Q(5, 8)*average
        if n == 2:
            require(loss == 0, "endpoint R_2(1)")
        if n == 3:
            require(loss > 0, "loss n=3")
            print("n=3  lower original / corrected", float(first-loss/n), float(first-loss))
        corrected.append((first-loss, n))
        as_sent.append((first-loss/n, n))
    low, n = min(corrected)
    require((low, n) == min(as_sent) and n == 2 and low > Q("0.17595249"), "small")
    print("n=2..512  same minimum", float(low), "n", n)
    print("corrected n>=3 minimum", float(min(corrected[1:])[0]), "n", min(corrected[1:])[1])
    return low


def integral_table(k):
    """§6.1 の Π(j/k) 上界。正の部分を取る前の二次式を有効区間に加算。"""
    changes = [[0]*3 for _ in range(k+2)]
    k5 = k**5
    for ell in range(k):
        a = 28*k5*(k-ell)*(k+ell)
        d = 50*ell*(k5-(ell+1)**5)
        end = k+1 if d == 0 else min(k+1, 1+(a-1)//d)
        require(a > (end-1)*d and (end > k or a <= end*d), "support")
        for i, value in enumerate((a*a, -2*a*d, d*d)):
            changes[0][i] += value
            changes[end][i] -= value
    c0 = c1 = c2 = 0
    table = []
    denominator = 125*k**15
    for j, (r0, r1, r2) in enumerate(changes[:-1]):
        c0, c1, c2 = c0+r0, c1+r1, c2+r2
        num = S*(c0+j*(c1+j*c2))
        table.append((num+denominator-1)//denominator)
    require(all(x >= y >= 0 for x, y in zip(table, table[1:])), "monotonicity")
    return table


def large(m):
    k = 2*m
    table = integral_table(k)
    m5 = m**5
    integral = variation = 0
    prev = 0
    for X in range(1, m+1):
        i = X-1
        val = S
        first = S*(m5-X**5)
        scale = 2*i**4
        coeff = -25*X**3
        for Z in range(X, m+1):
            j = Z-1
            index = scale*j//m**4
            gain = first*max(j, X)//(m5*X)
            neg_loss = (coeff*Z**2*table[index])//(42*m5)
            val = min(val, gain+neg_loss)
        integral += (X**5-i**5)*val
        if i:
            variation += max(0, prev-val)
        prev = val
    I = Q(integral, m5*S)
    V = Q(variation, S)
    low = I-V/512
    print("m k I V lower", m, k, float(I), float(V), float(low))
    require(low > (Q("0.03693236") if m == 2048 else Q("0.03")), "large")
    return low


def sharpen(b, sd, cap, target, finite, grid):
    """旧補足 §§1–3 の定数の全比較。指数の分母を払って整数比較する。"""
    s, s0 = 2*b, Q(2, 5)
    a, t = 1-s, 1-b
    require(s0 < s < HALF, "range")
    def check_pow(exponent, upper):
        p, q = exponent.numerator, exponent.denominator
        require(Q(2)**p < upper**q, "power inequality")
    check_pow(b, Q(9, 5)*t*t)
    check_pow(-t, Q(18, 25)*t)
    B = 1/(t+t*t)
    extra = (1-t)*B/2
    require(1/t < Q(7, 5) and 2*t*B > 2*extra and t > HALF, "monotonicity")
    require(B+extra/511 < Q(7, 10), "row mean")
    require((9*s)**2 < (5*a*cap)**2*(1-2*s) and cap < Q(7, 2), "C")
    delta_sd2 = 2*(s-s0)**2/((1-2*s)*(1-2*s0)*(1-s-s0))
    require(delta_sd2 < sd*sd, "sd")
    w, u = Q(11, 25), Q(29, 100)
    pos = L*(1-w*w/3)-u
    require(64*w**5 > 1 and 512*u**5 > 1 and pos > 0, "first cell")
    require(Q(25, 42)*(5*pos**2-L**2) > Q(9, 10), "Jensen")
    check_pow(9*(Q(1, 5)-a), Q(9, 10)*Q(63, 128)/(cap+B))

    def pi(s):
        return 2*L**2*s*s/((1-2*s)*(1-s))

    d = 3*(s-s0)/(8*a)
    diff = pi(s)-pi(s0)
    low1 = (min(finite, Q(17, 100)) - Q(5, 8)*(d*pi(s0)+diff)
            - 4*d-Q(9, 5)*sd)
    low2 = grid-Q(25, 42)*(d*pi(s0)+(1/(1+a)+Q(1, 512))*diff)
    factor = 2*a*a*min(low1, low2)
    require(factor > target, "positivity")
    if b == Q("0.2008"):
        require(low1 > Q("0.05854") and low2 > Q("0.0010154")
                and factor > Q("0.000727"), "reported values")
    print("b, H small, H large, c*f(n)/n", *map(float, (b, low1, low2, factor)))


def counterexample():
    # 旧 finite_negative.md §2 の 5 行。H の区間は旧 extremal/results.txt から。
    b = Q("0.2297")
    P = [(0, 1), (8, 15*b/(8-b)), (10, -24*b/(10-b)), (12, 10*b/(12-b))]
    A = sum(x*y/(1-2*b+i+j) for i, x in P for j, y in P)
    bound = Q("1.1")
    require(A < 2 and sum(x for _, x in P) < bound, "mass, polynomial")
    require(4*bound**4/(1-4*b) < 20**2 and bound**4/(1-4*b) < 8**2, "rows")
    require(8+10*330+20*108 <= 6000 and 8*20+2*176 <= 600, "T")
    require(bound*(4+2*8*2) <= 100 and bound*4 <= 5, "E")
    row = (100, 600*108+16*6330, 200*24+30*330, 1200*64+512*330, (256+10)*4)
    C = sum(row)
    require(C == 427704, "error constant")
    print("error terms", row, "sum", C)
    delta = Q("0.0001766928701")-Q("4.31e-14")
    coarse = Q("0.000176")
    trial = Q("-0.00017813945621349")+Q("2.00e-18")
    error = Q("1.44658607e-6")+Q("3.15e-15")
    require(trial+error < -delta, "H_trial and residual")
    require(delta > coarse and C**25 < Q("0.000173384")**25*2**780, "m=2^780")
    exact = HALF-2*b
    require(exact == Q(203, 5000), "exact exponent")
    for tol in [coarse, delta]:
        for power, j in [(Q(1, 25), 780), (exact, 768)]:
            p, q = power.numerator, power.denominator
            v = (C/tol)**q
            require(2**(p*(j-1)) <= v < 2**(p*j), "least dyadic")
            print("H <=", float(-tol), "exponent", power, "least dyadic j", j)
    # 誤差評価が負を保証する最小の整数 m を求め、その前後を再検査する。
    ratio = (C/delta)**5000
    m = root_floor(ratio.numerator//ratio.denominator, 203)+1
    require((m-1)**203 <= ratio < m**203 and m <= 7*2**765, "least sufficient m")
    require(C**5000 < Q("0.000175707")**5000*2**(768*203), "dyadic error")
    print("least m for the stated upper endpoint with exponent 203/5000")
    print(m)


def main():
    finite = small()
    grids = {m: large(m) for m in [512, 2048]}
    for m, b, sd, cap, target in [
        (512, "0.2005", "0.016", "2.71", "0.0035"),
        (512, "0.2006", "0.020", "2.72", "0.0005"),
        (2048, "0.2008", "0.027", "2.74", "0.0005"),
    ]:
        sharpen(*map(Q, (b, sd, cap, target)), finite, grids[m])
    counterexample()
    print("PASS")


if __name__ == "__main__":
    main()
