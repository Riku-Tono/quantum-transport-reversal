"""Rational upper bounds for the combined adjacent correction, for m >= 6652."""
from fractions import Fraction as Q
from math import isqrt


def root(x):
    """Nonnegative square root, rounded upwards to a multiple of 10**(-18)."""
    unit = 10**18
    y = Q(x) * unit**2
    return Q(1 + isqrt(y.numerator // y.denominator), unit)


def check(test, *data):
    if not test:
        raise ArithmeticError(data)


def main():
    m = Q(6652)
    L = m-1
    alpha = Q('.305')
    zeta = Q('1.645')
    check(root(1+3*zeta/4) < Q('1.495'))
    check(Q('.303') < 1/(2*zeta) < 1/(2*(Q('1.644')-1/m)) < alpha)
    check(2*Q('.303')*m/(m+1) > Q('.605'))
    check(3*Q('.303')*m/(m+1) > Q('.5'))
    check(zeta*zeta*Q(2)/5-1 < Q('.083'))  # zeta(4) = (2/5) zeta(2)^2
    check(Q('2.373')-2*Q('.303')*(1-1/m)+2*zeta*alpha**2 < Q('1.442')**2)
    check(Q('.70')+Q('.005')*root(2*zeta) < Q('.710'))
    check(Q('.86')+Q('.0075')*root(2*zeta) < Q('.875'))
    coef = root(Q(1,8)) + root((1+1/L)*(2+1/L)/216+1/(36*L**2)+zeta/(144*L**3))
    check(coef < Q('.45'))
    print('m >= 6652; upper bounds rounded up at 1e-9')
    print('    diff     off_full  rectangle    linear   linear_new    comm_m   boundary_off   boundary_full')
    for s, row, caps in [
        ('b', ('1', '1', '1', '1.916', '.83', '.057', '1.442'),
         ('.071', '.158', '.0055', '.0083', '.0078', '.224', '.0043', '.0087')),
        ('d', ('.5', '0', '.5', '.70', '.208', '.035', '.710'),
         ('.0397', '.0882', '.0031', '.0041', '.002', '.125', '.0022', '.0044')),
        ('v', ('.5', '.5', '1/3', '.78', '.35', '.045', '.875'),
         ('.0521', '.116', '.0040', '.005', '.0036', '.162', '.0022', '.0044')),
    ]:
        b, omega, c, B, A, off_v, v = map(Q, row)
        a1 = {'b': zeta+1, 'd': Q('.356'), 'v': Q('1.5')*zeta-Q('1.5')}[s]
        check(alpha*root(a1*a1+4*Q('.083')) < A)
        check({'b': 1+3*alpha, 'd': Q('.395')+alpha,
               'v': Q('.415')+alpha*(2*c+Q('.5'))}[s] <= B)
        lead = root(m)*Q('1.495')*off_v
        rem = m*B/L**2 + alpha*c*root(Q(1,3))/m
        diff = root(m)/L*(root(Q(1,2))*lead+A) + rem
        off = root(3*zeta)*diff
        rect = root(18*m/L**3)*(lead+A) + root(3*zeta/2)*rem
        linear = (root(2)*alpha*(4*b+omega)+Q('.45')*root(m)*v)/L
        new_v = Q({'b':'1.338', 'd':'.323', 'v':'.620'}[s])
        new_linear = (root(2)*alpha*(4*b+omega)+Q('.45')*root(m)*new_v)/L
        end = alpha*b*root(1/m)
        comm = root(4+3*zeta)*(diff+end)
        out = (diff, off, rect, linear, new_linear, comm, root(2*(zeta-1))*end, root(2*(zeta+1))*end)
        check(all(x < bound for x, bound in zip(out, map(Q, caps))), s, out)
        print(s, *('0.%09d' % (-(-x * 10**9 // 1)) for x in out))
    print('PASS')


if __name__ == '__main__':
    main()
