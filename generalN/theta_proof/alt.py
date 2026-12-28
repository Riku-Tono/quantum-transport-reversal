"""Uniform one-column approximation of P, with outward-rounded Arb arithmetic."""
import sys
from pathlib import Path

for parent in Path(__file__).resolve().parents:
    packages = parent / '.codex_math_dependencies'
    if packages.is_dir():
        sys.path.insert(0, str(packages))
        break

from flint import arb as A, ctx

ctx.prec = 112
m0 = A(6652)
t0 = m0.log()
L0 = m0-1
R0 = A('1.642')
one = A(1)


def check(test, *values):
    if not test:
        raise ArithmeticError(values)


def phi(x):
    return one if x.is_zero() else x/(1-(-x).exp())


def inv_d(x):
    raw = 2*t0+A('1.15')-x
    u = max(A('1.15').lower(), raw.lower()).union(max(A('1.15').upper(), raw.upper()))
    d = 1/u+A('3.29')/u**3
    return min(A('.9').lower(), d.lower()).union(min(A('.9').upper(), d.upper()))


def basic():
    a = A('1.15')
    integral = (1-(-a).exp())/a+A('1.645')*(2-(-a).exp()*(a*a+2*a+2))/a**3
    check(integral < A('.9'))
    check(A(4).log() < A('1.387') and t0 < 10)
    check(A.pi()**2/6-1/m0 > R0)
    check(sum(one/k for k in range(1, 501))-A(500).log() < A('.58'))
    check(t0+A('.58') < A('9.39'))
    check((t0+A('.58'))/(m0+1) * 2/R0 < A('.002'))
    check(A('1.34')/m0 < A('.0024'))


def maxima():
    # lambda in [-1.387,20], rounded down on a mesh of step 1/256.
    # Beyond 20, bound the polynomials times the exponential at 20.
    largest = [A(0), A(0)]
    for j in range(-356, 20*256+1):
        x, y = A(j)/256, A(j+1)/256
        u = (-x).exp()*inv_d(y)
        bounds = (u*(A('1.147')/phi(x)+A('.0024')), u*phi(y)**3/R0**2)
        for k, bound in enumerate(bounds):
            largest[k] = max(largest[k], bound.upper())
    for k, cap in enumerate(('.71', '.197')):
        check(largest[k] < A(cap)**2, largest[k])
        check(A(-20).exp()*21**3 < A(cap)**2)
        print('bd'[k], 'sup |g| <', largest[k].sqrt().upper())


def mass():
    # Integrate the two monotone excess functions by summation over superlevel sets.
    B = A(1)
    base = inv_d(B)
    low = [base, A('1.002')*base]
    previous = [A(0), A(0)]
    for j in range(100, 2000):
        x, y = A(j)/100, A(j+1)/100
        e = (-x/2).exp()
        tail = min((e/2+2/m0).upper(), (2*e).upper())
        weights = (A('1.147')/phi(B)+A('.0024'), phi(y)/R0)
        for k, w in enumerate(weights):
            nxt = (inv_d(y)-base)*w
            # Enclose each difference individually before taking its upper endpoint.
            check(nxt >= previous[k] or (nxt-previous[k]).contains(0))
            low[k] += 2*tail*(nxt-previous[k]).upper()
            previous[k] = nxt
    low[1] += 8*A(-10).exp()*A('.9')/R0
    for k, cap in enumerate(('.062', '.086')):
        print('bd'[k], 'even mass <', low[k].upper())
        check(low[k] < A(cap), low[k])


def estimates():
    err = []
    for cap, w in (('.71', '.062'), ('.197', '.086')):
        a = A(w)
        err.append((2/L0*(5*a/6+A(cap)*(1+A('9.39')*a)/12)).sqrt())
    err.append(err[0]/2+err[1])
    for k, s in enumerate('bdv'):
        delta = A(('.265', '.083', '.090')[k])
        coeff = A(('.828', '.253', '.281')[k])
        check(coeff/(t0+(one/2 if k == 1 else one)).sqrt() < delta)
        eta = delta+err[k]
        error = (err[k]**2+eta**2/m0).sqrt()
        weighted = error*(A(3)/2).sqrt()
        print(s, 'sqrt(E) <', err[k].upper(), 'eta norm <', eta.upper())
        print(s, 'matrix error <', error.upper(), 'weighted <', weighted.upper())
        check(err[k] < A(('.0067', '.0056', '.0089')[k]))
        check(eta < A(('.272', '.089', '.099')[k]))
        check(error < A(('.0075', '.0057', '.0090')[k]))
        check(weighted < A(('.0092', '.007', '.0111')[k]))


if __name__ == '__main__':
    basic()
    maxima()
    mass()
    estimates()
    print('PASS')
