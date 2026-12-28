"""Verify cut-kernel interpolation constants exactly and test the finite identities."""

from fractions import Fraction as Q
from itertools import product


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def interpolation():
    h = Q(1, 2**18)
    delta = Q(1, 4096)
    s = Q(111, 250)
    alpha = 1 - s
    power = 250
    bounds = [
        h**389 / (2 * alpha * delta * (1 - delta)) ** power,
        (s * h * h / 2) ** power / (delta / 2 - h) ** 361,
        (s * h * h / (4 * delta)) ** power / (Q(1, 4) - h) ** 361,
    ]
    limits = [Q(14, 10**6), Q(2, 10**6), Q(5, 10**8)]
    require((1 + alpha) * power == 389 and (1 + s) * power == 361,
            "wrong exponents")
    for j, (value, limit) in enumerate(zip(bounds, limits), 1):
        require(value < limit**power, "interpolation bound")
        require(limit < Q(1, 25000), "common error")
        print(f"relative_error_case_{j} < {limit} < 1/25000 (rational powers OK)")


def check_finite(n, s, levels):
    """Rational test data obey k[j]/k[j+1] <= 1+s/(j+1) <= (1+1/j)^s."""
    h = Q(1, n)
    k = [Q(1)] * (n + 1)
    for j in reversed(range(1, n)):
        k[j] = k[j + 1] * (1 + levels[j - 1] * s / (2 * (j + 1)))
    rho = h * sum(k[1:])
    eta = [k[j] - k[j + 1] for j in range(1, n)]
    # Test the cumulative-ratio comparison by raising positive ratios to
    # the denominator of alpha. Test a nonconstant positive gradient too.
    alpha = 1 - s
    test_gradient = [Q(j, n + j) for j in range(1, n)]
    f = [Q(0)] + [sum(test_gradient[p - 1:], Q(0)) for p in range(1, n + 1)]
    sum_a = Q(0)
    for i in range(1, n):
        left_mass = h * sum(k[1:i + 1]) / rho
        require(left_mass**alpha.denominator <= (i * h)**alpha.numerator, "CDF")
        H = h * sum(k[p] - rho for p in range(1, i + 1))
        gh = Q(0)
        a = Q(0)
        for j in range(1, n):
            m, ell = sorted((i, j))
            g = m * (n - ell) * h * h
            mat = h * h * sum(
                k[q-p] for p in range(1, m+1) for q in range(ell+1, n+1)
            )
            require(mat >= m * h * h * sum(k[ell+1:]), "M lower bound")
            gh += g * eta[j - 1]
            a += (g - mat / rho) * eta[j - 1]
        require(gh == H, "G eta != H")
        direct = h * h * sum(
            (1 - k[q-p]/rho) * (k[p] - k[q])
            for p in range(1, i+1) for q in range(i+1, n+1)
        )
        require(a == direct, "two forms of A differ")
        sum_a += a * test_gradient[i - 1]
    cov = h * sum((k[p] - rho) * f[p] for p in range(1, n + 1))
    energy = h * h * sum(
        k[q-p] * (k[p] - k[q]) * (f[p] - f[q])
        for p in range(1, n) for q in range(p+1, n+1)
    )
    require(cov == energy / rho + sum_a, "bilinear identity")


if __name__ == "__main__":
    interpolation()
    for b in (Q(220, 1000), Q(221, 1000), Q(222, 1000)):
        count = 0
        for n in range(2, 7):
            for levels in product(range(3), repeat=n-1):
                check_finite(n, 2*b, levels)
                count += 1
        print(f"b={b} n=2..6 rational_profiles={count} finite_identities=OK")
