"""報告 §5 のスカラー不等式の検査（有理数演算）。

条件 I' : 全ての n >= 3516 で次の六つの上界があれば、0 < an <= 6.4 で |rho|/a < 2.29。
  Vv = |V_v - 1.5 alpha_n C|_* <= .60,  Vd = |V_d - alpha_n C|_* <= .32,
  f1 = |R_{f,1}|_* <= .45,  e1 = |R_{e,1}|_* <= .95,  f0 = |n R_{f,0}|_* <= 1.82,  e0 = |n R_{e,0}|_* <= 2.41
m_1(n) > 2.6539 (corollary.py) なので Delta F/a > 0.36 となる。
位置の重みを使わない場合 (f1 <= .68, e1 <= 1.45, Vv <= .56, Vd <= .28) は an <= 5.5 まで。
"""
from fractions import Fraction as F
from math import isqrt


def up(q):
    """sqrt の上界（10^-12 単位で切り上げ）"""
    return F(isqrt(int(F(q)*10**24)) + 1, 10**12)


def phat(tau, Vv, Vd, f0, e0, f1, e1):
    tau, Vv, Vd, f0, e0, f1, e1 = map(F, (tau, Vv, Vd, f0, e0, f1, e1))
    return (Vv*(up(f0**2 + tau**2*f1**2) + f0) + Vd*(up(e0**2 + tau**2*e1**2) + e0)/2)/2


def check(cond, *info):
    if not cond:
        raise ArithmeticError(info)


m1 = F('2.6539')
a = phat('6.4', '.60', '.32', '1.82', '2.41', '.45', '.95')
b = phat('5.5', '.56', '.28', '1.82', '2.41', '.68', '1.45')
c = phat('6.4', '.56', '.28', '1.82', '2.41', '.68', '1.45')
check(a < F('2.29') and m1 - a > F('.36'))
check(b < F('2.44') and m1 - b > F('.21'))
print("with position weight, an <= 6.4:", float(a))
print("without position weight, an <= 5.5:", float(b), "  (an = 6.4 would give", float(c), ")")
# 測定値（n = 3516, 浮動小数）での値。証明ではない。
print("measured n = 3516:", float(phat('6.4', '.47993', '.21636', '.56772', '1.23159', '.34019', '.74638')))
print("PASS")
