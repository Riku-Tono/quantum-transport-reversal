"""Exact rational upper bounds on the derivative near the right endpoint."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")

h = Q(1, 500)
a, q, r = Q(".54"), Q(".77"), Q(".08")
s = 1-a
t = s/a
k2 = s*s/r
Z2 = t*t*a*(1/r+t/(r+a))
V = 1/q-q/(1+q)
T2 = (1/a-1/(1+a))/q**2
I0 = V/q
E2 = 6/(a*(1+a)**3*(2+a)*(3+a))+V**2/(3+2*a-s)
assert Z2 < Q("2.332")**2 and Z2+t*t < Q("2.5")**2
assert T2 + I0**2*(k2-1) < Q("2.025")**2 and E2 < Q(".738")**2
assert Z2/((1+2*q)*q*q) < Q("1.900")**2
assert Q("2.025")+3*Q(".738")+2*Q("1.900") < Q("8.04")
assert Q(".734")**2 < a and 2*Q(".734")/q-Q("1.5") > Q(".225")
assert (2*a-1)*(1/q-Q(".5"))+a*(1/q-1) == Q(867,3850) > Q(".225")

# Local powers.
assert (1-h)**46*Q("1.01")**100 >= 1
assert (1-2*h)**23*Q("1.01")**100 >= 1
assert h**77 < (q*Q(".011"))**100 and h**54 < (a*Q(".065"))**100
assert h**27 < (q*Q(".243"))**100 and h < Q(".045")**2
assert h**154 < Q(".002")**100
assert (1-h)**2/2-h > Q(".49")
assert V < 1 and 1/q < Q("1.3") and 1/a + Q(".065") < Q("1.92")
assert Q("2.5")**2/(1-h) < Q("2.51")**2
assert Q("2.332")+t*Q(".045") < Q("2.38")
assert 2/a < Q("1.93")**2 and a*a/r < Q("1.91")**2
K2 = 2*a*a/r-1+2*Q("2.38")**2+2*Q("1.91")*Q("2.38")
assert K2 < Q("5.18")**2
assert Q("1.3")*(Q("1.01")*Q(".045")*Q("2.5")+Q(".011")*Q("2.51")) < Q(".19")
m = Q("1.92")
assert Q("1.01")*((Q("1.62")+m)**2/Q("2.16")-Q("1.96"))/m < Q("2.1")

# Direct variation and total.
assert Q("1.01")**3*(Q(".243")*Q("2.5")+Q("6.25")*Q(".011")
                      +Q(".255")*Q("7.5")) < Q("2.7")
assert Q(".065") < Q(".255")**2
assert Q("1.01")**2*(2*(Q("2.51")+Q("6.25"))*Q(".011")
                      +h*(2*Q("2.51")*Q(".011")+Q(".255")*Q("2.5"))) < Q(".2")
assert Q("1.01")*Q("1.93")*(3*Q("2.5")+2*Q(".045")*Q("6.25")) < 16
D = (2*Q("1.01")*(Q("5.18")*Q("8.04")+2*Q(".19")+Q(".605"))
     + Q("2.1")+Q("2.7")+Q(".2")+16)
assert D < 110 and Q(867,3850)-110*h > Q(".005")
print("D upper bound", D)
print("S lower bound", Q(867,3850)-110*h, "+ 3H")
print("PASS")
