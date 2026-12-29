"""Uniform sign at the end of a power-law prefix. Exact Fraction checks."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")

q1, q2, q3, q4 = (1 / (1 - j * Q("0.230")) for j in range(1, 5))
MESH = 4096


def constants():
    # All estimates below use eps <= 1/2048.
    eps = Q(1, 2048)
    assert q1 < Q("1.3") and q2 < Q("1.852") and 1/(2-Q("0.46")) < 1
    assert q4 < Q("3.54")**2 and 3*q4 < Q("6.13")**2
    assert Q("3.54") + 1 < 5
    assert Q("3.54") * 5 < 18
    assert 4*q4 < Q("7.08")**2 and Q("7.08") * Q("3.54") + 8 < 34
    assert Q("6.13") * Q("3.54") + 2 + 1 < 25
    assert Q("3.54") + 52*eps < 4
    assert 1 + 18*eps < 2 and 8*48 < 400
    # U_W, lambda.
    assert Q("1.3")*2*q1 < 4 and Q("1.3")**2 * 2*q2*25 < 13**2
    assert 68+13+4 == 85
    assert 2**23 < Q("1.2")**100
    assert 2 * Q("1.4")*5 + 2*Q("1.3")*5 < 28 and q2 < Q("1.4")**2
    assert 2+1+2*85+36+28+Q("1.21")*q4+7*48 < 600
    # Direct terms at d=x, t=x, d+t=x.
    assert 2*q2*(25+16)+60*eps < 153
    assert 200*q1 + Q("2.4")*25 < 400
    assert 400*eps+24+140+2*q2*eps*2 < 166
    assert 2*q2*eps*(25+16)*eps+40*eps+25*q2*eps**2 < 1
    assert 1 + 153 + 166 + 1 < 400
    # 54/23 < 12/5, and s/(1-s) < 0.852.
    assert Q(54,23) < Q(12,5) and q2-1 < Q("0.852")


def upper(i, eps):
    # t = u^5, so t^(12/5) = u^12.
    u = Q(i, MESH)
    lo, hi = u**5, Q(i+1, MESH)**5
    a = 1 + Q("0.852")*(1-u**12) + 2*eps
    v = 1/((1-2*eps)*(Q(1,2)+(a-1)*lo/(1+lo)))
    # Terms depending on V all contain A V, which increases with A.
    return (
        6*q3*a*hi
        + 2*q2*a*(a*hi**2+(1+Q("1.21")*v*(a-1))*(1-lo**2))
        + q1*a**2*hi*(v*hi**2+2*max(0,2*(1-lo**2)-1/a))
        + eps*v*(400*q1*a**2*hi+2*q2*a*(600+400*a))
    )


def main():
    constants()
    for k, b in [(13,Q(".227")), (12,Q(".228")), (11,Q(".2296"))]:
        eps = Q(1, 2**k)
        worst, i = max((upper(j,eps), j) for j in range(MESH))
        leading = 4*(1-52*eps)*(1/(1-4*b)-q2)
        gap = leading-worst
        print("b >=", b, "r <= 2^-"+str(2*k), "cells", MESH, "max cell", i,
              "scaled margin >=", int(10000*gap), "/ 10000")
        assert gap > 1
    print("PASS")


if __name__ == "__main__":
    main()
