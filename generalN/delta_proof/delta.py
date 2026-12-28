"""Certified bounds for the odd columns. See report.md for the derivation.

Reuse the interval enclosure of the limiting symbol in residual_proof/limit.py.
Only dyadic rationals are passed as Python floats. No numerical eigenvectors.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'residual_proof'))
import limit as sym
from flint import arb as A

ONE, PI, R = A(1), A.pi(), A.pi()**2/6
M, START, N = 8192, 8, 1852
SHIFT = (ONE, ONE/2, ONE)


def require(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def coefficients(q, r):
    return (1/q, q/r, 1/(2*q) - q/r)


def symbol_cells():
    inner, err = sym.prepare(96)
    out = {}
    q0 = sym.integrate(START/M, inner, err)[0]
    for j in range(START, M):
        a, b = j/M, (j+1)/M
        q1 = sym.integrate(b, inner, err)[0]
        q = q1.union(q0)
        q0 = q1
        c0, lam0 = sym.node(a)[:2]
        c1 = sym.node(b)[0]
        z = 2-2*c0.union(c1)
        require(q > 0 and z > 0)
        out[j] = (q, lam0.upper(), z*(2-z/2))
    return out


def leading(cells):
    # The omitted angle interval has z <= 1/20000. See section 4.
    w = A(START)/M
    total = [A(0).union(w*A('.012')/4) for _ in range(3)]
    for q, _, weight in cells.values():
        for i, y in enumerate(coefficients(q, R)):
            total[i] += weight*y*y/(4*M)
    return [x.sqrt() for x in total]


def uniform(cells):
    t0 = A(N).log()
    h = sum(ONE/k for k in range(1, 501))
    require(h-A(501).log() > A('.575'))
    require(2*A('.575') + A(4).log() > A('2.53'))
    require((PI*(ONE/1024 + 2*ONE/N))**2 < ONE/20000)
    require(A(20000).log() > A('9.9'))
    require(2*A('-9.9').exp()*A('10.9')**2 < A('.012'))
    require(2*A('-9.9').exp()*A('10.9')**2*A('9.9') < A('.12'))
    r = (R-ONE/N).union(R)
    data = {}
    for j, (q, lam, weight) in cells.items():
        # q_- <= q, 1/q_- <= 1/q+1.34/m, m>=N.
        qodd = (1/(1/q + A('1.34')/N)).union(q)
        u = max(A('2.53').lower(), (2*t0+A('1.15')-lam).lower())
        out = []
        for shift, y in zip(SHIFT, coefficients(qodd, r)):
            mult = ONE/2 + max(A(0), (shift-A('.575')+lam/2).upper())/u
            bound = weight.upper()*abs(y).upper()**2*mult*(1+A('3.29')/u**2)
            require(bound.is_finite() and bound >= 0)
            out.append(bound.upper())
        data[j] = out
    # Each even index i occupies [(i-2)/m,i/m]. Enlarge by 1/m and 2/m.
    left, right = (M+N-1)//N, (2*M+N-1)//N
    totals = [A(0)]*3
    for k in range(M):
        lo, hi = k-left, min(k+right+1, M)
        rows = [data[j] for j in range(max(lo, START), hi)]
        if lo < START:
            rows.append([A('.12').upper()]*3)
        for i, column in enumerate(zip(*rows)):
            totals[i] += max(column)/(2*M)
    return [x.sqrt() for x in totals]


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to preserve symbol quadrature checks.')
    cells = symbol_cells()
    limits = leading(cells)
    upper = uniform(cells)
    # b, d, v. All endpoints in the report are strict.
    caps = [
        ('.8160', '.8167', '.828', '.284', '.269'),
        ('.2442', '.2446', '.253', '.090', '.085'),
        ('.2724', '.2729', '.281', '.097', '.092'),
    ]
    for i, name in enumerate('bdv'):
        lo, hi, scaled, first, second = map(A, caps[i])
        require(lo < limits[i] < hi and upper[i] < scaled)
        print(name, 'limit coefficient', limits[i].lower(), limits[i].upper())
        print('scaled bound', upper[i])
        for m, cap in ((N, first), (5000, second)):
            bound = scaled/(A(m).log()+SHIFT[i]).sqrt()
            require(bound < cap)
            print('m >=', m, 'norm <', bound)
    print('PASS')


if __name__ == '__main__':
    main()
