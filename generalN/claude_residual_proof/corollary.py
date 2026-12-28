"""系 C の検査（有理数演算のみ）。

residual_proof/small.md の評価 (1) は n >= 500 と任意の a > 0 で成り立つ。
そこで使われた偏極の重み 2.8, 5.5 は任意の正数 w1, w2 に替えられる:

  -rho/a <= [(2.634 + .86|w1-1.5|)^2 + (.906 an)^2]/(4 w1)
          + [(3.625 + .70|w2-3|)^2 + (1.585 an)^2]/(8 w2).

n >= 3516 では m_1(n) の下界を 2.60 から 2.6539 に上げられるので、
同じ定数のまま an の上限が 9/4 から 2.37 まで伸びる。
このスクリプトは (i) m_1 の下界、(ii) an = 2.37 での上界、
(iii) 既存の表との接続を確認する。
"""
from fractions import Fraction as F
from math import isqrt


def check(cond, *info):
    if not cond:
        raise ArithmeticError(info)


def m1_lower(n0):
    """m_1(n) >= (2/Z^2) (3 - 4 H_{n0}/(n0 R_{n0})) S_{n0} for every n >= n0."""
    h = s = r = F(0)
    for i in range(1, n0 + 1):
        s += h/i**2          # S = sum H_{i-1}/i^2
        r += F(1, i*i)       # R = sum 1/i^2
        h += F(1, i)         # H = sum 1/i
    z_up = r + F(2, 2*n0 + 1)   # zeta(2) <= R_n + 1/(n+1/2)  (中点則)
    return 2*s*(3 - 4*h/(n0*r))/z_up**2


def penalty(tau, w1, w2):
    f = ((F('2.634') + F('.86')*abs(w1 - F('1.5')))**2 + (F('.906')*tau)**2)/(4*w1)
    e = ((F('3.625') + F('.70')*abs(w2 - 3))**2 + (F('1.585')*tau)**2)/(8*w2)
    return f + e


def main():
    # 元の主張の再確認: 重み (2.8, 5.5)、an = 9/4
    check(penalty(F(9, 4), F('2.8'), F('5.5')) < F('2.574'))
    n0 = 3516
    low = m1_lower(n0)
    check(low > F('2.6539'))
    print("m_1(n) lower bound for n >= 3516:", float(low))
    tau = F('2.37')
    w1, w2 = F('2.95'), F('5.8')
    pen = penalty(tau, w1, w2)
    check(pen < F('2.6436'))
    check(F('2.6539') - pen > F(1, 100))
    print("penalty at an = 2.37 with weights (2.95, 5.8):", float(pen))
    print("margin m_1 - penalty >", float(F('2.6539') - pen))
    # 上界は an について増加なので 0 < an <= 2.37 の全体で Delta F/a > 0.01。
    # 既存の表: n >= 3450 で a >= .00064 は証明済み。
    last = max(n for n in range(n0, 4096) if tau/n >= F('.00064'))
    check(last == 3703)
    # n >= 4096 の行 (a >= .00062) とは接続しない。
    check(tau/4096 < F('.00062'))
    print("all a > 0 now covered for n <=", last, "(N <=", last + 1, ")")
    print("PASS")


if __name__ == '__main__':
    main()
