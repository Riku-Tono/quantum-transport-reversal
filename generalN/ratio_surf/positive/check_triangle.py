"""Independent integer checks for triangle.py at every upper pivot.

Direct cell sums for I and each of the three gradient terms use no convolution
or reflection. All suffix starts and all lower pivots are then checked with
Python integers using the supplied rows. This is an audit of the main checker.
"""
from fractions import Fraction
from math import isqrt
import triangle as tr
import argparse

N, Y, D, S, R = 4096, 2176, 50000, 10**6, 10**8
PIVOTS = (760, 860, 960, 1000)


def check(ok, data):
    if not ok:
        raise ArithmeticError(data)


def upper(n, d):
    return (n + d - 1) // d


def primitive(j):
    # Integer bisection, independent of the approximate root in triangle.py.
    a = j**tr.t.numerator * 10**(12*tr.t.denominator)
    b = N**tr.t.numerator
    lo, hi = 0, 10**12 + 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m**tr.t.denominator * b <= a:
            lo = m
        else:
            hi = m
    return lo


def exact_powers():
    tr.setup()
    check((tr.N, tr.Y, tr.D, tr.S, tr.Z, tr.gamma) ==
          (N, Y, D, S, 1000, 320000) and tr.b in (Fraction(113, 500), Fraction(31, 137)), "parameters")
    p = [primitive(j) for j in range(N + 1)]
    pa, pk, rat = (list(map(int, v)) for v in (tr.pow_a, tr.pow_k, tr.rat))
    for j in range(N + 1):
        if j:
            a,b = tr.b.numerator,tr.b.denominator
            d,e = tr.s.numerator,tr.s.denominator
            check(pa[j]**b * j**a <= N**a * R**b < (pa[j]+1)**b * j**a,
                  ("point amplitude", j))
            check(pk[j]**e * j**d <= N**d * S**e < (pk[j]+1)**e * j**d,
                  ("point square", j))
        check(rat[j]**tr.b.denominator * Y**tr.b.numerator <= max(j,Y)**tr.b.numerator * R**tr.b.denominator < (rat[j]+1)**tr.b.denominator * Y**tr.b.numerator,
              ("pivot multiplier", j))
    check(max(pk) < 44*S, "square cap")
    check(1200*N*S**2 < 2**63 and 20*N**2*D**2 < 2**63, "sum caps")
    return p, pa, pk, rat


def profile(k, p, pa, rat):
    # Check directed rounding from the primitive of x^(-b) and the
    # nondecreasing multiplier min(1,sqrt(k/1000)*max(1,x/Y)^b).
    c = isqrt(k * 10**13)
    a, A, f, F = (list(map(int, v)) for v in tr.arrays(k))
    cap = R**2 // D
    for j in range(N + 1):
        low = min(R, c*rat[j] // R)
        high = min(R, upper((c+1)*(rat[j]+1), R))
        if j:
            check(f[j] == pa[j]*low // cap and F[j] == upper((pa[j]+1)*high, cap),
                  ("endpoints", k, j))
            mean = upper((p[j]-p[j-1]+1)*N*tr.t.denominator, tr.t.numerator*10**4)
            check(A[j-1] == upper(mean*high, cap), ("upper average", k, j))
        if j < N:
            mean = (p[j+1]-p[j]-1)*N*tr.t.denominator // (tr.t.numerator*10**4)
            check(a[j] == mean*low // cap, ("lower average", k, j))
    # Sum of squares bounds the valid full, partial and shifted correlations.
    check(sum(t*t for t in A) < 2*N*D**2 and
          sum(t*t for t in F[2:])+D**2 < 2*N*D**2, ("Cauchy", k))
    return a, A, f, F


def direct(data, i, stops):
    a, A, f, F = data
    # x is the target in cell i. Include the last diagonal in I by
    # extending the upper endpoint profile beyond 1 by the value 1.
    total = 0
    for j in range(N - i):
        d = i + j + 2
        top = F[d] if d <= N else D
        total += (i+1 + 2*(j+1))*A[j]*top
    integral = upper(total*A[i]*S**2, N**2*D**3)
    # x is fixed, y in cell j, and the full rectangle lies within x+y <= 1.
    first = sum((i+2*j)*a[j]*f[i+j+2] for j in range(N-i-1))
    # For both remaining cases x varies in cells j >= stop.
    # With y fixed the lowest weight is j+2*i. With x+y fixed it is
    # 2*i-j-1, while the largest possible y is (i+1-j)/N.
    second = third = 0
    gradient = {}
    for j in range(N-1, min(stops)-1, -1):
        if i+j+2 <= N:
            second += (j+2*i)*a[j]*f[j+i+2]
        if j+1 <= i:
            third += (2*i-(j+1))*a[j]*f[i+1-j]
        if j in stops:
            g0 = (first+second+third) // N**2
            gradient[j] = g0*S // (D*F[i])
    return integral, gradient


def suffix(k, l, c, pk, blocks):
    # Scalar suffix recurrence in arbitrary precision for all starts in
    # [4,3072]. Both adjacent estimates are checked at shared endpoints.
    t = isqrt(l * 10**9)
    co = (t*t + t*S + S*S) // (3*(S+t))
    ll = [max(S, l*d // 1000) for d in pk[1:]]
    bounds = []
    for i in range(4, N):
        right = min(pk[i+1], k*max(pk[i+1], pk[Y]) // 1000)
        left = min(pk[i]+1, upper(k*(max(pk[i], pk[Y])+1), 1000))
        large = max(0, left-ll[i])
        small = max(0, right-max(S, upper(k*(pk[i]+1), 1000))) if i >= Y else 0
        phi = upper((i+1-640)*S,2*N) if 640<=i<Y else 0
        bounds.append((right, large, small, left, phi))
    count = 0
    for lo, hi, grad, integral in blocks:
        gm = 320000 * sum(ll[hi:]) // (N*S)
        mass=upper(sum(q[3] for q in bounds[lo-4:]),N)
        # Start at z=1 with the full extra cost to the left. Change
        # each successive cell to its suffix bound as z moves left.
        charge=[upper(mass*q[4],S) for q in bounds]
        remainder=4*N*S+sum(w*q[1] for w,q in zip(charge,bounds))
        for i in range(N-1, lo-1, -1):
            low,big,small,_,_ = bounds[i-4]
            v=charge[i-4]
            slope = c - (co*grad[i] // S) + v
            penalty = slope*big if slope >= 0 else -min(-slope, gm)*small
            remainder += integral[i]-c*low+penalty-v*big
            if i <= hi:
                check(remainder < 0, ("suffix", k, l, i, hi, remainder))
                count += 1
    return count


def audit():
    p, pa, pk, rat = exact_powers()
    coeff = tr.load()
    print("PASS integer powers at all endpoints and integer sum caps")
    cases=rows=points=pairs=0
    for k in sorted({u for u,_,_ in coeff}):
        data = profile(k, p, pa, rat)
        blocks = []
        last = 4
        for lo, hi, g, integral in tr.rows(k):
            check(last == lo and lo < hi <= 3072, ("coverage", lo, hi))
            blocks.append((lo, hi, list(map(int, g)), list(map(int, integral))))
            last = hi
        check(last == 3072, "coverage end")
        stops = {h for _, h, _, _ in blocks}
        samples = {4, 5, Y-1, Y, Y+1, N-2, N-1}
        for j in stops:
            samples.update((j-1, j, j+1, N-j-2, N-j-1, N-j))
        samples.update(range(7, N, 251))
        if k not in PIVOTS:
            samples={4,639,640,641,Y-1,Y,Y+1,N-1}
        for i in sorted(samples):
            integral, gradient = direct(data, i, stops)
            for lo, hi, vec, val in blocks:
                check(val[i] == integral, ("I", k, i, hi))
                check(vec[i] == gradient[hi], ("grad", k, i, hi))
        count = sum(suffix(k, l, c, pk, blocks) for u,l,c in coeff if u == k)
        cases+=count
        rows+=len(samples)
        pairs+=len(blocks)*len(samples)
        points+=1
    print("pivots",points,"table rows",len(coeff),"direct I rows",rows,"gradient pairs",pairs,"suffix tests",cases)
    print("PASS sampled direct cell sums and all integer scalar suffix checks")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--plus",action="store_true")
    if parser.parse_args().plus:
        tr.configure(Fraction(31,137))
    print("b =",tr.b)
    audit()
