"""One-sided derivative certificate, adapted from ratio_crest/sensitivity/lower.py."""
from fractions import Fraction as R
from math import isqrt
from decimal import Decimal, getcontext
getcontext().prec = 22
if not __debug__:
    raise RuntimeError("assertions required")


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


b0, b1 = R(47,206), R(22816,100000)
s0, s, c = 2*b0, 2*b1, R(369, 100)
a, r, q = 1-s, 1-2*s, 1-b1
t, D, k = s/a, 2/(s0*(1-s0))-c, s*root(1/r)
assert 0 < s0 < s < R(1, 2) and b1*c < 1 and D > 0
assert t*(a-s) < s and s0*c < 2
assert k > 1 and 2*(1+a) >= 3 and b1 <= R('0.23')
Z2 = t*t*a*(1/r+t/(r+a))
Z = root(Z2)
M = t*t*a*(2/r**2+D/r+t*(2/(r+a)**2+D/(r+a)))
J = 2*expminus(a*c/2)/a**2
d0 = expminus(c/2)
R0 = 2/(1-s0)**2 - c/(1-s0) + c + 4*(s-s0)/a**3
assert R0 < c and d0 < 1
W0 = c*Z
W1 = R('0.605')*J*t/(1-d0)
V = 1/q-q/(1+q)
assert V >= 1/(a+1)
T0 = root(1/a-1/(a+1))/q
I0 = V/q
E0 = root(6/(a*(1+a)**3*(2+a)*(3+a))+V**2/(3+2*a-s))
F0 = root(T0**2 + I0**2*(k**2 - 1)) + 3*E0
Qz = Z*root(1/(1+2*q))/q
Qd = 2*Z2/q*(1/q**2-1/(q+1)**2-q*(1/(q+1)**2-1/(q+2)**2)
             +(1/q-1/(q+1)-q*(1/(q+1)-1/(q+2)))/q+1/(q+1)-q/(q+2))
L = 2*R(605, 1000)*M+Qd+(F0+2*Qz)*W0+W1
for name in ['k', 'Z', 'M', 'J', 'W0', 'W1', 'T0', 'I0', 'E0', 'F0', 'R0', 'Qz', 'Qd', 'L']:
    show(name, globals()[name])
assert L < R('242.254')
beta=b0+R(1,242254)
assert beta==R(2846536,12476081)
assert R("0.22815946770464218") < beta < b1
assert R(1,1000) - L*(beta-b0)>0
assert 2*(1-s0)**2/1000>R('0.000591196')
assert 4**159>(1/(R(26,100)*(1-b0)*(2-b0)))**206
assert ((R(1,2)**2*R(3,10))**103)*1024**47 > R(13,10)**206
assert (16*b0/2)**2*R(3,10)>R(3,4)**2
assert 2/(2-s0)<R(13,10)
show("lower", beta)
print('PASS')
