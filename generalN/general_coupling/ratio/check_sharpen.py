"""Exact constants of sharpen.md. Requires the estimates proved by check.py."""
from fractions import Fraction as Q

b0, b = Q(1, 5), Q(401, 2000)
s0, s = 2*b0, 2*b
t, a = 1-b, 1-s
lam = Q(28, 25)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def pi_zero(x):
    return lam**2*(1/(1-4*x)-2/(1-2*x)+1)


def main():
    # Bound constants needed in sections 2-3 of the original ratio proof.
    require(1 < (Q(18, 25)*t)**2000*2**1599, "Jensen")
    require(1/(t*(1+t))+(1/(1+t)-Q(1, 2))/(511*t) < Q(7, 10), "trapezoids")
    require(2**401 < (Q(9, 5)*t**2)**2000, "shift factor")
    require((Q(9, 5)*s/a)**2 < Q("2.71")**2*(1-2*s), "sd")
    require(1/(t*(t+1)) < Q("0.70"), "boundary")
    # Simultaneous upper bound for increments in h^a and y^a.
    d = (s-s0)/a
    w = 1/(1-2*s)-2/(1-s-s0)+1/(1-2*s0)
    require(0 <= w < Q("0.016")**2, "perturbation of standard deviation")
    change = pi_zero(b) - pi_zero(b0)
    extra = d*pi_zero(b0)
    finite = Q("0.1")-Q(5, 8)*(extra+change)-4*d-Q(9, 5)*Q("0.016")
    require(finite > Q(1, 50), "finite n")
    # Reuse the integral and variation from the certificate for b0.
    prior = Q("0.033216") - Q("1.622994")/512
    require(Q("3.41")**1000 < (Q(9, 10)*Q(63, 128))**1000*512**399, "absorption")
    big = prior-Q(25, 42)*(extra+change*(1/(1+a)+Q(1, 512)))
    require(big > Q(1, 200), "large n")
    require(a*a/100 > Q("0.0035"), "normalization")
    print("2..512: H >", finite*10**6//1, "/ 10^6")
    print("n>=512: H >", big*10**6//1, "/ 10^6")
    print("PASS b=401/2000, H > 1/200")


if __name__ == "__main__":
    main()
