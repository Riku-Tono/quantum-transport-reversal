"""Check the finite scalar calculations in small_gradient.md with integers."""
from fractions import Fraction as F
from math import comb


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def check():
    g = [1] + [2] * 15 + [1]
    p = [0] * 65
    p[0], p[16], p[32] = 2 * 16**3, 249 * 16**3, -125 * 16**3
    for i, value in enumerate(multiply(multiply(g, g), g)):
        p[i] -= 50 * value
        p[i + 16] += 50 * value
    c = [sum(p[i] * comb(64-i, j-i) for i in range(j+1)) for j in range(65)]
    assert min(c) == 8142
    print("Equation 11, all 65 transformed coefficients positive, minimum", min(c))

    alpha = F(1,20)
    pi_upper = F(22,7)
    n,m = 30,31
    assert F(m*(m*m+2),12*n**3) < F("0.31")**2
    assert 16*F(n+1,2*n) < F("2.88")**2
    assert F("0.31")*F("2.88") < F("0.90")
    E=F("1.53")
    assert (1-F(".9")*alpha)/F(".62")>E
    rt=F("5.47")
    assert rt**2<n
    assert (3/E+4/rt)*alpha/E<F(".09")
    assert 3/(F("1.91")*E)+4/rt<F("1.76")
    assert F("1.76")*alpha/E<F(".06")
    assert (1-F(".9")*alpha)/F(".62")-F("1.76")*alpha/2>F("1.48")
    assert 1-4*alpha/(rt*F("1.48"))>F(".97")
    t=F(".94")
    assert (1+t*t)/(2*t*t)*(1+4*alpha/(E*t*rt))<F("1.10")
    assert F(m*m,6*n*n) < F(".2")
    assert (4-pi_upper**2/n**2)*(1-alpha/n**2)/2>F("1.99")
    assert pi_upper**2*m<2*n**2
    u=1-pi_upper**2/(8*n**2)
    z=F("2.001")
    assert 2/(1-alpha/n**2)<z and ((2+z)/2)**3/(2*(1-z/4))<9
    lower=F(".99")*F(".97")/(1+F(".9")*alpha)**2*4*(n*u/m)**2/pi_upper**2
    upper=F(13,18)*4*F("1.1")/(1-F(".9")*alpha)**2*(
        F(".04")+F("2.5")*m/(2*n*n)+9*alpha/n**3)
    assert lower>F(".331") and upper<F(".290")
    print("Ground term lower coefficient",float(lower))
    print("Opposite terms upper coefficient",float(upper))
    print("Proved difference coefficient exceeds",0.041)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O")
    check()
