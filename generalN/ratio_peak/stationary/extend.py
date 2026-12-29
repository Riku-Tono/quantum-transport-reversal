"""Refinement using estimates on the end interval. Fractions throughout."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")

q1, q2, q3, q4 = (1/(1-j*Q(".23")) for j in range(1,5))
MESH = 4096


def constants():
    e = Q(1, 256)
    z = Q("2.332")
    Z = Q("2.5")
    adj = Q("8.04")
    iu = Q("1.122")
    assert (q1-1/(1+q1))*q1 < iu
    assert Q(1,1)/Q("1.54") < Q(".65")
    assert Q("3.54")*Z < 9 and Q("6.13")*Z + e < 16
    assert (Q("7.08")+q2)*z < 21
    assert Q("3.54")+30*e < Q("3.66")
    assert Q("3.66")*2*adj < 59
    assert e**54 <= Q(1,16)**100
    assert Q("1.3")*2*q1 < 4
    assert Q("1.3")**2 * 2*q2*Z**2 < Q("6.26")**2
    assert 21*iu+Q("6.26")+4*e < 30
    assert 9*iu+2*Q(".65")*Q("1.4")*Z+Q("1.01")*Q("1.3")*Z < 18
    assert Q("1.01")*Q("1.3")/16 < Q(".1")
    assert Q(".1")+e+2*30+18+Q("1.21")*q4+Q("6.13")*adj < 143
    assert 2*q2*(16+Q("3.66")**2)+30*e < 110
    assert 50*q1+Q("2.4")*Z**2 < 80
    assert 80*e+12+Q(".65")*78+4*q2*e < 64
    assert 2*q2*e*(16+Q("3.66")**2)*e+20*e+16*q2*e**2 < 1
    assert e+110+64+1 < 176


def upper(i, eps):
    u = Q(i, MESH)
    lo, hi = u**5, Q(i+1, MESH)**5
    a = 1+Q(".852")*(1-u**12)+2*eps
    factor = min(lo/(1+lo), Q(1,3))
    v = 1/((1-2*eps)*(Q(1,2)+Q(3,2)*(a-1)*factor))
    j = min(1,Q(".65")*v)
    return (
        6*q3*a*hi*j
        + 2*q2*a*(a*hi**2+(1+Q("1.21")*v*(a-1))*(1-lo**2))
        + q1*a**2*hi*(v*hi**2+2*j*max(0,2*(1-lo**2)-1/a))
        + eps*v*(176*q1*a**2*hi+2*q2*a*(143+59*a))
    )


def main():
    constants()
    for e, b in [(Q(1,512),Q(".227")), (Q(3,1024),Q(".228")), (Q(1,256),Q(".2296"))]:
        worst, i = max((upper(j,e), j) for j in range(MESH))
        leading = 4*(1-7*e)*(1/(1-4*b)-q2)
        gap = leading-worst
        print("b >=", b, "r <=", e*e, "cells", MESH, "max cell", i,
              "scaled margin >=", int(10000*gap), "/ 10000")
        assert gap > 1
    print("PASS")


if __name__ == "__main__":
    main()
