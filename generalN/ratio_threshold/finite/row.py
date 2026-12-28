"""Certify a row inequality by exact integer comparisons. Python 3.10+."""
from fractions import Fraction as F
from functools import lru_cache

D = 10**9
K = 16384


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def root(x, exponent):
    """Floor D*x**exponent. Verify the seed by exact integer powers."""
    if not x:
        return 0
    p, q = exponent.numerator, exponent.denominator
    a = x.numerator**p * D**q
    b = x.denominator**p
    m = int(D*float(x)**float(exponent))
    while m**q*b > a:
        m -= 1
    while (m+1)**q*b <= a:
        m += 1
    return m


@lru_cache(maxsize=8)
def grid(b):
    """Bounds lo[i] <= D*(i/K)**b <= hi[i]."""
    lo = [root(F(i,K), b) for i in range(K+1)]
    hi = [0] + [v+1 for v in lo[1:]]
    return lo, hi


def envelope(b, c):
    # T(x) <= T_i on ((i-1)/K, i/K]. The correction is increasing
    # in r=min(1,(1-x)/x); round r upward to the next mesh point.
    lo, hi = grid(b)
    t = 1-b
    U = []
    for i in range(1,K+1):
        j = K+1-i
        l = K if i <= K//2 else min(K,(j*K+i-2)//(i-1))
        r = F(l,K)
        rt = r*D/lo[l]
        C = rt*(1/t - 2*r/(1+t) + r*r/(2+t))/8
        T = F(hi[i]*j,K*lo[j])/t + F(i*i*D,K*K*lo[i])*C
        z = lo[i-1] if T > c else hi[i]
        require(z>0,(i,T))
        # Upper bound on D*x^(-2b)*(T(x)-c).
        U.append(-((c-T)*D**3//(z*z)))
    return U


def certify(b, c, minimum, cutoff=512, nmin=128):
    U = envelope(b,c)
    # Directly check all suffixes up to cutoff-1.
    for L in range(minimum,cutoff):
        acc = 0
        for d in range(L-1,0,-1):
            acc += U[(d*K-1)//L]
            require(acc<0,("discrete",b,c,L,d,acc))
    # For larger L: all cells after 3/4 are negative.
    U[:K//64] = [max(v,0) for v in U[:K//64]]
    J = 3*K//4
    require(max(U[J:])<0,("end",b,c))
    tail = best = sum(U[J:])
    for v in reversed(U[:J]):
        tail += v
        best = max(best,tail)
    up = sum(max(0,v-u) for u,v in zip(U,U[1:]))
    upper = F(best,K*D)+F(up-U[-1],cutoff*D)
    require(upper<0,("integral",b,c,cutoff,float(upper)))
    # Small rows use Jensen and the prefactor (L/n)^(2-3b).
    require(2*(1-b) >= 1 and 1/(1-b) < F(13,10), b)
    require(F(13,10)*(minimum-1)/nmin < c, ("short row",minimum,c))
    label = f" L={minimum}..{cutoff-1} all suffixes < 0." if minimum<cutoff else ""
    print(f"b={b} c={c}{label}"
          f" L>={cutoff} last quarter negative,"
          f" earlier suffix means (normalizing by L) < {upper*10**6//1+1}/10^6."
          f" Row inequality for n>={nmin}.")


if __name__ == '__main__':
    for b, c in [(F(23,100), F(62,100)),
                 (F(9,40), F(615,1000)),
                 (F(11,50), F(61,100))]:
        certify(b,c,60)
    for b, c in [(F(23,100), F(613,1000)),
                 (F(9,40), F(61,100)),
                 (F(11,50), F(607,1000))]:
        certify(b,c,2048,2048,8192)
