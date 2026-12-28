"""Integer checks for the universal slope bound b=1/5. Standard library only."""
from fractions import Fraction as Q
from math import isqrt

D = 10**8


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def root5(a, b):
    """Floor of D*(a/b)^(1/5), without trusting the floating-point seed."""
    m = int(D*(a/b)**0.2)
    while m**5*b > D**5*a:
        m -= 1
    while (m+1)**5*b <= D**5*a:
        m += 1
    return m


def finite(limit=512):
    # Bound R_q(0), R_q(1) by integers at scale D.
    f0, f1 = [0], [0]
    record = (Q(1), 0)
    for n in range(1, limit+1):
        a = b = 0
        for p in range(1, n):
            r = root5(n, p)
            # Scale 25*n*D^2 here. Use the lower bound on r in subtractions.
            u = 28*n*((r+1)**2-D**2)
            v = max(0, u-50*(n-p)*r*D)
            a += u*u
            b += v*v
        den = 625*n**3*D**3
        f0.append(a//den+1)
        f1.append(b//den+1)
        if n == 1:
            continue

        # M >= n^(-3/5) - n^(-1).
        M = Q((root5(1,n)+1)**3, D**3)-Q(1,n)
        # Upper bound on variance of ((p/n)^(-2/5))_p.
        g = [root5(n,p) for p in range(1,n+1)]
        V = Q(n*sum((v+1)**4 for v in g)-sum(v*v for v in g)**2, n*n*D**4)
        C = Q(9,5)*Q(isqrt(V.numerator*D**2//V.denominator)+1, D)
        # Convex interpolation at y=q/n. Use 4*(1.12-.72)=8/5.
        loss = Q(5*sum((root5(q,n)+1)**3*((n-q)*f0[q]+q*f1[q])
                       for q in range(1,n+1)), 8*n*n*D**4)
        lower = (Q(n-1,2*n)-C*M)/(1+M)-loss
        require(lower > Q(1,10), (n, lower))
        record = min(record, (lower,n))
    print("2..%d H > 1/10; min computed lower >= %d/10^6 at n=%d" %
          (limit,record[0]*10**6//1,record[1]))


def large(m=512, k=1024):
    # Upper bounds for Pi(i/k) at scale D.
    # Common denominator 25*k^7 for the positive part on each interval.
    terms = [(28*(k*k-j*j)*k**5, 50*j*(k**5-(j+1)**5)) for j in range(k)]
    pi = [5*D*sum(max(0,a-i*b)**2 for a,b in terms)//(k*(25*k**7)**2)+1
          for i in range(k+1)]
    # x=y^(1/5) in (i/m,(i+1)/m], z in [j/m,(j+1)/m].
    values = []
    for i in range(m):
        r = i+1
        best = D
        for j in range(i,m):
            gain = D*(m**5-r**5)*max(r,j)//(m**5*r)
            cost = 25*r**3*(j+1)**2*pi[k*i**4*j//m**5]//(42*m**5)+1
            best = min(best,gain-cost)
        values.append(best)
    integral = Q(sum(((i+1)**5-i**5)*v for i,v in enumerate(values)), m**5*D)
    variation = Q(sum(max(0,prev-nxt) for prev,nxt in zip(values,values[1:])),D)
    require(integral-variation/512 > Q(1,50), (integral,variation))
    print("n>=512 envelope: integral >= %d/10^6, downward variation <= %d/10^6" %
          (integral*10**6//1, variation*10**6//1+1))


def constants():
    require(Q(125,100)**5 < Q(72,100)**5 * 2**4, "Jensen")
    require(Q(25,36)+Q(5,72*13) <= Q(7,10), "trapezoids")
    require(Q(25,16)**5*2 < Q(9,5)**5, "shift prefactor")
    require(Q(9,5)**2*Q(20,9) < Q(27,10)**2, "variance")
    require(Q(44,100)**5*64 >= 1 and Q(29,100)**5*512 >= 1,"first interval")
    lam = Q(28,25)
    J = lam*(1-Q(44,100)**2/3)-Q(29,100)
    require((5*J**2-lam**2)*Q(25,42) > Q(9,10), "deficit")
    require(Q(9,10)*Q(63,128) > Q(34,10)*Q(29,100)**2, "absorption")


if __name__ == '__main__':
    constants()
    finite()
    large()
    print("PASS b=1/5: H > 1/50 for all n>=2")
