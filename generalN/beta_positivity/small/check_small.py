"""Finite-n part of Lemma A. Requires numpy and python-flint.

All accepted inequalities use integers. Floating point produces candidate
integer sub- and supersolutions only. No checks rely on Python assert.
"""
from fractions import Fraction
from itertools import accumulate
from math import ceil
import sys

import numpy as np
from flint import fmpz_poly

Q = 1 << 40
CUTS = (0, 25, 35, 40, 46)  # bounds for 100*s = 200*beta


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def power_floor(j, r):
    """Certified floor of Q*j**r for a rational r >= 0."""
    estimate = int(Q * j**float(r))
    rhs = (j**r.numerator) * Q**r.denominator
    while estimate**r.denominator > rhs:
        estimate -= 1
    while (estimate + 1)**r.denominator <= rhs:
        estimate += 1
    return estimate


def bounds(powers, n):
    """Outward integer bounds at scale Q for t_j=(n/j)^beta and k_j=t_j^2."""
    if powers[1] == Q:  # beta=0 exactly for the cuts here
        return ([Q]*n,)*4
    z = powers[n-1]
    lo = [z * Q // (x + 1) for x in powers[:n]]
    hi = [(z + 1) * Q // x + 1 for x in powers[:n]]
    return lo, hi, [x*x // Q for x in lo], [x*x // Q + 1 for x in hi]


def toeplitz(positive, negative=None):
    """Return the integer Toeplitz product with zero main diagonal."""
    if negative is None:
        negative = positive
    m = len(positive) + 1
    kernel = fmpz_poly(negative[::-1] + [0] + positive)

    def product(v):
        coeff = (kernel * fmpz_poly(v)).coeffs()
        out = [int(c) for c in coeff[m-1:2*m-1]]
        return out + [0]*(m - len(out))

    return product


def candidates(diag, k, shift, rhs, upper):
    """Propose two comparison vectors. Accuracy is irrelevant to validity."""
    n = len(diag) + 1
    d = np.array(diag, dtype=float)[:,None] / Q
    r = np.array(rhs, dtype=float).T / Q
    z = np.array(shift, dtype=float)[:,None] / Q
    length = 1 << (2*n - 1).bit_length()
    kernel = np.zeros(length)
    if n > 2:
        kernel[1:n-1] = np.array(k[:n-2]) / Q
        kernel[-(n-2):] = kernel[1:n-1][::-1]
    transform = np.fft.rfft(kernel)[:,None]
    x = r / d
    for _ in range(48):
        con = np.fft.irfft(transform * np.fft.rfft(x, n=length, axis=0), axis=0)[:n-1]
        left = np.cumsum(x, axis=0) - x
        right = np.cumsum(x[::-1], axis=0)[::-1] - x
        x = (r + con - z*left - z[::-1]*right) / d
    if upper:
        x = x * 1.001 + 1e-7
    else:
        x = x * 0.999 - 1e-7
    return [[max(0, int(t*Q)) for t in v] for v in x.T]


def certificate(n, low, high, upper):
    # diag larger & off-diagonal magnitudes smaller for a subsolution.
    _, _, ka0, ka1 = low
    _, _, kb0, kb1 = high
    if upper:
        diagonal, k, shift = ka0, kb1, kb0[:-1]
    else:
        diagonal, k, shift = kb1, ka0, ka1[:-1]
    partial = list(accumulate(diagonal[:-1]))
    diag = [l+r for l,r in zip(partial,partial[::-1])]
    rhs = [[n * (k[j]-shift[j+1]) for j in range(n-2)] +
           [n * (k[n-2] - (kb0[-1] if upper else ka1[-1]))],
           [0]*(n-2) + [n * sum(k)]]
    if not upper:
        rhs[0] = [max(0, u) for u in rhs[0]]

    proposed = candidates(diag, k, shift, rhs, upper)
    op = toeplitz(k[:n-2])
    for kind, (v, target) in enumerate(zip(proposed, rhs)):
        convolution = op(v)
        left, right = 0, sum(v)
        for j, x in enumerate(v):
            require(x >= 0, 'negative gradient')
            right -= x
            residual = diag[j]*x - convolution[j] + shift[j]*left + shift[-1-j]*right - Q*target[j]
            if (upper and residual < 0) or (not upper and residual > 0):
                raise ArithmeticError((n,upper,kind,j,residual))
            left += x
    return [list(accumulate(v,initial=0)) for v in proposed]


def compare(n, low, high, b):
    f, h = certificate(n, low, high, True)
    r, z = certificate(n, low, high, False)
    # Loss numerator, denominator Q^5 * n^2 * (1-b/200)
    t = high[1]
    w = [j*t[j-1] for j in range(n,0,-1)]
    y = [wi*(fi+hi) for wi,fi,hi in zip(w,f,h)]
    op = toeplitz(t[:-1])
    loss = sum(fi*(yi*tw - wi*ty) for fi,yi,wi,tw,ty in zip(f,y,w,op(w),op(y)))
    # Exit lower numerator, denominator Q^4 * n
    t = low[0]
    weights = [j*t[j-1] for j in range(1,n)]
    signed = toeplitz(weights, [-a for a in weights])(t)
    gain = sum(ti*(2*ri+zi)*si for ti,ri,zi,si in zip(t,r,z,signed))
    num, den = 200*loss, (200-b)*Q*n*gain
    require(0 <= num < den, (n,b,num,den))
    normalized = Fraction(2*(den-num), (200-b)*n*n*Q**3*sum(high[3])**2)
    require(normalized > Fraction(1,32), (n,b,normalized))
    return Fraction(num,den), normalized


def main(last=1024):
    powers = {b:[power_floor(j,Fraction(b,200)) for j in range(1,last+1)] for b in CUTS}
    records = {b:(Fraction(-1),0) for b in CUTS[1:]}
    lower = {b:(Fraction(100),0) for b in CUTS[1:]}
    require(last >= 2 and all(powers[b][1] > Q for b in CUTS[1:]), 'cut check')
    for n in range(2,last+1):
        lo = bounds(powers[0],n)
        for b in CUTS[1:]:
            hi = bounds(powers[b],n)
            ratio, normalized = compare(n,lo,hi,b)
            records[b] = max(records[b], (ratio,n))
            lower[b] = min(lower[b], (normalized,n))
            lo = hi
        if n % 128 == 0:
            print('checked n through', n, flush=True)
    for a,b in zip(CUTS,CUTS[1:]):
        ratio,n = records[b]
        print('s in [%d/100, %d/100] max loss/gain <= %d/1000000 at n=%d' %
              (a,b,ceil(ratio*1000000),n))
        normalized,n = lower[b]
        print('  min normalized bound >= %d/1000000 at n=%d' %
              (normalized*1000000 // 1,n))
    print('PASS n=2..%d, c_N/n^(1+beta) > 1/32'%last)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1024)
