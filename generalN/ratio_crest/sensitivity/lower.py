"""One-sided derivative certificate. All inequalities use exact rationals."""
from fractions import Fraction as R
from math import isqrt
from decimal import Decimal, getcontext
getcontext().prec = 22


def root(x):
    scale = 10**14
    y = R(isqrt((scale**2*x.numerator)//x.denominator)+1, scale)
    assert y*y >= x
    return y


def expminus(x):
    term = total = R(1)
    for j in range(1, 30):
        term *= x/j
        total += term
    assert x > 0
    return 1/total


def show(name, x):
    print(name, Decimal(x.numerator)/Decimal(x.denominator))


b0, b1 = R(47, 207), R(2271, 10000)
s0, s, c = 2*b0, 2*b1, R(17, 4)
a, r, q = 1-s, 1-2*s, 1-b1
t, D, k = s/a, 2/(s0*(1-s0))-c, s*root(1/r)
assert 0 < s0 < s < R(1, 2) and b1*c < 1 and D > 0
assert t*(a-s) < s
Z2 = t*t*a*(1/r+t/(r+a))
Z = root(Z2)
M = t*t*a*(2/r**2+D/r+t*(2/(r+a)**2+D/(r+a)))
J = 2*expminus(a*c/2)/a**2
d0 = expminus(c/2)
assert 2*J < c and d0 < 1
W0 = c*Z
W1 = J*(1+k*Z+Z*root(d0/(1-d0)))
V = 1/q-q/(1+q)
assert V >= 1/(a+1)
T0 = root(1/a-1/(a+1))/q
I0 = V/q
E0 = V*root(1/a)
Qz = Z*root(1/(1+q))/q
Qd = 2*Z2/q*(1/q**2-1/(q+1)**2-q*(1/(q+1)**2-1/(q+2)**2)
             +(1/q-1/(q+1)-q*(1/(q+1)-1/(q+2)))/q+1/(q+1)-q/(q+2))
L = 2*R(605, 1000)*M+Qd+(T0+I0*k+3*E0+2*Qz)*W0+I0*W1
for name in ['k', 'Z', 'M', 'J', 'W0', 'W1', 'T0', 'I0', 'E0', 'Qz', 'Qd', 'L']:
    show(name, globals()[name])
assert L < R('268.754') < 269
beta = b0+R(19, 9000*269)
assert R('0.2270609880933139') < beta < b1
assert R(19,9000)-R('268.754')*(beta-b0) > R('0.00000193')
print('beta exact', beta)
show('beta', beta)
show('uniform margin at beta >=', R(19, 9000)-L*(beta-b0))
print('PASS')
