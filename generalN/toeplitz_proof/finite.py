"""Integer/rational certificate for finite.md. Run with Python 3.9+.

No numerical libraries, floating-point comparisons, or problem-size cutoff.
All endpoints in the finite square are outward-rounded multiples of 1/S.
"""

from fractions import Fraction as F
from math import isqrt

S = 10**18
K = 1024
CORNER = (
    ("e", 2727, 593, "5.5", "1", "1"),
    ("d", 557, 365, "2.75", ".5", "0"),
    ("v", 959, 115, "2.167", ".5", ".5"),
)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, n):
    # n >= 0
    return a[0] * n, a[1] * n


def div(a, n):
    # n > 0
    return a[0] // n, -((-a[1]) // n)


def sq(a):
    return max(a[0]**2, a[1]**2)


zero = (0, 0)
one = (S, S)


def tails(p):
    # Trapezoid lower bound and integral over midpoint cells for upper bound.
    m = 10 * K
    lo = F(1, (p - 1) * m**(p - 1)) + F(1, 2 * m**p)
    hi = F(1, p - 1) / F(2*m - 1, 2)**(p - 1)
    a = [zero] * (m + 1)
    a[m] = (int(S * lo), -((-S * hi) // 1))
    for i in range(m - 1, 0, -1):
        a[i] = add(a[i + 1], div(one, i**p))
    return a


def comm(y, i, j):
    r = j - i
    left = zero if r == 1 else div(sub(y[j - 1], y[i]), r - 1)
    return add(left, div(sub(y[i - 1], y[j]), r + 1))


def head():
    h, t = tails(2), tails(3)
    require(1644*S < 1000*h[1][0] <= 1000*h[1][1] < 1645*S, "zeta2")
    require(1202*S < 1000*t[1][0] <= 1000*t[1][1] < 1203*S, "zeta3")
    yd = [zero] + [mul(t[i+1], i) for i in range(1, K+1)]
    ye = [zero] + [sub(yd[i], h[i+1]) for i in range(1, K+1)]
    yv = [add(d, div(e, 2)) for d, e in zip(yd, ye)]
    y2 = [sum(map(sq, y)) for y in (ye, yd, yv)]
    d2 = [0, 0, 0]
    harmonic, q2 = zero, 0
    two = mul(one, 2)
    for i in range(1, K+1):
        q2 += sq(mul(sub(h[i+1], div(harmonic, i)), 4))
        harmonic = add(harmonic, div(one, i))
        for j in range(i+1, K+1):
            l = div(sub(h[i], h[j]), j-i)
            e = add(l, comm(ye, i, j))
            d = add(sub(l, div(two, i*j)), comm(yd, i, j))
            v = add(d, div(e, 2))
            d2[0] += 2*sq(e)
            d2[1] += 2*sq(d)
            d2[2] += 2*sq(v)
    for k, row in enumerate(CORNER):
        dy, yy = row[1:3]
        require(10**6*d2[k] < (S*dy)**2, "corner D")
        require(10**6*y2[k] < (S*yy)**2, "corner y")
    # log(K) < 7 since exp(7) > K (positive Taylor partial sum).
    term = total = F(1)
    for i in range(1, 21):
        term *= F(7, i)
        total += term
    require(total > K, "log K")
    require(F(q2, S**2) + F(16*(7**2+4*7+5), K) < F("5.4")**2, "q")
    print("PASS: infinite tails, corner D, y, bulk q")


def sqrt_up(x):
    return F(isqrt((x * S**2) // 1) + 1, S)


def uniform(n, h, main, caps):
    z, alpha = F("1.645"), F(".305")
    r = sum(F(1, i*i) for i in range(1, n+1))
    harmonic = s = F(0)
    for i in range(1, n+1):
        s += harmonic / i**2
        harmonic += F(1, i)
    require(harmonic < h and 1/(2*r) < alpha, "harmonic bounds")
    require(5*s/z**2 > main, "main term")
    require(2*(z-1) < F("1.14")**2, "endpoint step")
    require(32*(z-1) < F("4.55")**2, "commutator")
    require((2*alpha*z)**2 + (2*alpha)**2 < F("1.2")**2, "delta")
    require(max(alpha*(z+1), (1+2*alpha)/2) < F(".81"), "even correction")
    correction = (alpha*(sqrt_up(F(2*n))*F("5.4") + 2*sqrt_up(F(2))*h)
                  + F("4.55")*F("1.2")) / (n-1)
    bounds = {}
    for name, di, yi, c, b, w in CORNER:
        dd, yy = F(di, 1000), F(yi, 1000)
        c, b, w = map(F, (c, b, w))
        base = (alpha*sqrt_up(2*(dd**2+2*z*c**2/K)+2*c**2*(2*h/(n+1))**2)
                + w*2*alpha*F("1.14")/n)
        ynorm = alpha*sqrt_up(2*(yy**2 + b**2/K) + 4*b**2*h/n)
        odd = sqrt_up(F(2))*(ynorm + alpha*(b+w)*sqrt_up(F(1, n)))
        even = sqrt_up(F(2))*(ynorm + F(".81")*sqrt_up(F(n))/(n-1))
        if name in ("d", "v"):
            bounds[name] = (base, odd)
        if name in ("d", "e"):
            bounds["f" if name == "d" else "e"] = (base + correction, even)
    require(caps.keys() == bounds.keys(), "source list")
    for name, (x, y) in caps.items():
        caps[name] = (F(x), F(y))
        require(all(a < b for a, b in zip(bounds[name], caps[name])), "norm "+name)
        print("PASS: residual", name, "<", x, y)
    return caps


def endpoint(caps, a, limit, weights):
    def penalty(pair, weight):
        x, y = caps[pair[0]]
        z, w = caps[pair[1]]
        return (weight*(x*x+a*a*y*y) + (z*z+a*a*w*w)/weight
                + 2*a*(x*w+y*z))/(4*a)
    cost = penalty("fv", weights[0]) + penalty("ed", weights[1])/2
    require(cost < limit, "endpoint")
    print("PASS: cost/a at", a, "=", cost, "<", limit)


if __name__ == "__main__":
    head()
    for n, h, main, lo, weights, caps in (
        (186, "5.81", "2.15", "0.11", (F(7, 8), F(19, 100)),
         {"f": (".50", ".41"), "v": (".43", ".14"),
          "e": ("1.44", ".57"), "d": (".265", ".26")}),
        (212, "5.94", "2.16", "0.10", (F(7, 8), F(19, 100)),
         {"f": (".469", ".314"), "v": (".422", ".131"),
          "e": ("1.406", ".470"), "d": (".259", ".250")}),
        (320, "6.35", "2.17", "0.09", (F(1), F(1, 5)),
         {"f": (".419", ".296"), "v": (".420", ".118"),
          "e": ("1.355", ".447"), "d": (".254", ".244")}),
        (768, "7.23", "2.20", "0.08", (F(6, 5), F(1, 5)),
         {"f": (".350", ".269"), "v": (".418", ".098"),
          "e": ("1.286", ".414"), "d": (".251", ".235")}),
        (3072, "8.61", "2.21", "0.07", (F(3, 2), F(1, 5)),
         {"f": (".296", ".245"), "v": (".418", ".083"),
          "e": ("1.231", ".386"), "d": (".250", ".228")}),
    ):
        bounds = uniform(n, F(h), F(main), caps)
        for a in (F(lo), F(19)):
            endpoint(bounds, a, F(main) - F(".03"), weights)
        print(f"PASS: Delta F / a > 0.03 for n >= {n}, {lo} <= a <= 19")
