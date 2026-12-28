"""Reuse the certified m=1024 edge data at new endpoints (rational arithmetic)."""
from ast import literal_eval
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


def check(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


def root(x):
    """Upper bound with absolute error at most 1e-15."""
    return F(isqrt(int(F(x)*10**30))+1, 10**15)


def lower_main():
    unit = 10**20
    h = s = 0
    for j in range(1, 10001):
        s += h//(j*j)
        h += unit//j
    return 5*F(s, unit)/F('1.645')**2


def read_edge():
    path = Path(__file__).resolve().parents[1]/'residual_proof'/'verify.txt'
    line, = [r for r in path.read_text(encoding='utf-8-sig').splitlines()
             if r.startswith('m = 1024 upper bounds x 100000:')]
    upper = literal_eval(line.split(':', 1)[1])
    check(upper == [[24355, 5502643, 15991, 3443],
                    [9649, 1005289, 6290, 1344],
                    [6988, 2257575, 4452, 1165]])
    return [[F(v, 100000) for v in row] for row in upper]


def bounds(n, coeff):
    # edge.md (3),(4), with the original k and a rounded-up harmonic sum.
    m, k = 1024, F('.305')
    unit = 10**12
    h = F(sum((unit+j-1)//j for j in range(1, n+1)), unit)
    w = F('5.4')*k*root(2*n)/(n-1)
    g = (2*k*root(2)*h+F('5.46'))/(n-1)

    def cap(i, even):
        x, y, _, tail = coeff[i]
        om, b, c = [(1, 1, F('5.5')), (0, F('.5'), F('2.75')),
                    (F('.5'), F('.5'), F('2.167'))][i]
        l = 2*k*om*F('1.14')/n
        if even:
            j = F('.81')*root(2*n)/(n-1)
            sign = 6 if i == 0 else F('-5.5')
            X = root((k*x)**2 + w*w + 4*k*k*sign/(n-1) + 4*k*tail*w) + l + g
        else:
            j = k*(b+om)*root(F(2, n))
            X = k*x + l
        Y = root(2)*k*y+j
        E = l+k*root(2)*c/m+(g if even else 0)
        J = 2*k*b*root(F(2, m-1))+j
        return X, Y, E, J

    def pair(i, j, a):
        x, y, e, f = cap(i, True)
        z, w, g, h = cap(j, False)
        loss = root((x*x+a*a*y*y)*(z*z+a*a*w*w))/a
        return (loss + e*w+x*h+g*y+z*f)/2

    def margin(micro):
        a = F(micro, 10**6)
        return F('2.219') - pair(1, 2, a) - pair(0, 1, a)/2
    return margin


def main():
    low = lower_main()
    print('M(n), n >= 10000, lower bound x 1e6:', int(low*10**6))
    check(low > F('2.219'))
    coeff = read_edge()
    spans = [(12000, 500), (13500, 490), (13775, 485), (13917, 482),
             (14000, 481), (16384, 475), (20000, 465), (24000, 460),
             (32000, 450), (65536, 435), (131072, 425)]
    right, end = 550, 12272
    for n, left in spans:
        check(n >= 10000 and 0 < left < right)
        margin = bounds(n, coeff)
        values = [margin(x) for x in (left, right)]
        print('n >=', n, 'a x 1e6 in', [left, right],
              'margins x 1e6 (floor)', [int(v*10**6) for v in values])
        check(min(values) > F('.01'), n, values)
        if n <= end+1:
            end = max(end, 6750000//left)
        right = left
    check(end == 14033)
    print('PASS: all positive gradients for 14 <= N <=', end+1)


if __name__ == '__main__':
    main()
