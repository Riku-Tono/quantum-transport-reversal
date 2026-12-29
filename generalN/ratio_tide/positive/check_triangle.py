"""Independent integer checks for triangle.py at every upper pivot.

Direct cell sums for I and each of the three gradient terms use no convolution
or reflection. All suffix starts and all lower pivots are then checked with
Python integers using the supplied rows. This is an audit of the main checker.
"""
from fractions import Fraction
from math import isqrt
import triangle as tr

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
          (N, Y, D, S, 1000, 320000) and tr.b == Fraction(229,1000), "parameters")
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
    check(max(pk) < 46*S, "square cap")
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
            gradient[j] = (g0*S // (D*F[i]), (second//N**2)*S//(D*F[i]))
    return integral, gradient



def suffix(k,l,c,pk,blocks,record):
    # Scalar recurrence in arbitrary precision. Keep prefix maxima
    # on either side of the suffix start and join only when testing.
    ll=[max(S,l*d//1000) for d in pk[1:]]
    delta=N//1024
    lower=[0]*N
    left=[0]*N
    hiL=[0]*N
    loL=[0]*N
    co=[0]*N
    phi=[0]*N
    for j in range(delta,N):
        lower[j]=min(pk[j+1],k*max(pk[j+1],pk[Y])//1000)
        left[j]=min(pk[j]+1,upper(k*(max(pk[j],pk[Y])+1),1000))
        loL[j]=max(S,k*pk[j+1]//1000)
        hiL[j]=max(S,upper(k*(pk[j]+1),1000))
        square=(l*S//k if j<Y else max(S*S//left[j],l*S//1000))
        t=isqrt(square*S)
        co[j]=(t*t+t*S+S*S)//(3*(t+S))
        phi[j]=upper(7*(j+1-640)*S,10*N) if 640<=j<Y else 0
    eps=upper(320000*sum(max(0,a-b) for a,b in zip(left[Y:],loL[Y:])),N*S)
    count=0
    for lo,hi,g,g2,integral in blocks:
        mass=upper(sum(left[lo:]),N)
        gm=320000*(sum(lower[hi:Y])+sum(loL[Y:]) if hi<=Y else sum(ll[hi:]))//(N*S)
        if hi>Y: add=0
        else:add=eps
        p=best=0; left_late=-10**40
        onleft=[(0,0,-10**40)]*N
        for j in range(delta,min(hi,Y)):
            a=upper(mass*phi[j],S)-co[j]*g2[j]//S
            p+=max(a*pk[j+1],a*(pk[j]+1))
            best=max(best,p)
            if j+1>=1024:left_late=max(left_late,p)
            onleft[j+1]=(p,best,left_late)
        positive=late=0
        q=0
        for j in range(N-1,lo-1,-1):
            a=c+upper(mass*phi[j],S)-co[j]*g[j]//S
            q+=integral[j]-c*lower[j]
            if j>=Y:
                wide=max(0,left[j]-ll[j])
                thin=max(0,lower[j]-hiL[j])
                penalty=max(a*wide,a*thin,-gm*thin)
                if hi<=Y:
                    narrow=max(0,lower[j]-max(S,upper(l*(pk[j]+1),1000)))
                    penalty=max(penalty,max(a*wide,a*narrow)+eps*max(0,hiL[j]-ll[j]))
                q+=penalty
            else:
                a+=add
                term=max(a*pk[j+1],a*(pk[j]+1))
                positive=max(0,positive+term)
                late=positive if j>=1024 else late+term
            if j<=hi:
                p,best,lateleft=onleft[min(j,Y)]
                tau=max(0,21000-105*(k-l))
                envelope=max(p+positive,best,max(lateleft,p+late)+tau*mass*N)
                margin=min(65000*N,max(0,190000*(j+1)-12350*N),240000*(N-j+1))
                score=q+upper(envelope*(k-l),1000)+S*margin
                check(score<0,("suffix",k,l,c,j,hi,score))
                # The two records give lower bounds at heights k-l and 0.
                # Test each end directly, including nodes shared by blocks.
                check(q+upper(envelope*(k-l),1000)+N*S*record[0][j-delta]<=0,
                      ("full height",k,l,j))
                check(q+N*S*record[1][j-delta]<=0,("zero height",k,l,j))
                count+=1
    return count

def audit():
    p, pa, pk, rat = exact_powers()
    coeff = tr.load()
    stored = tr.node_data()[1]
    check((tr.FIRST,tr.LAST)==(4,3072),"grid limits")
    check(stored.shape==(len(coeff),2,3069),"table shape")
    print("PASS integer powers at all endpoints and integer sum caps")
    cases=rows=points=pairs=0
    for k in sorted({u for u,_,_ in coeff}):
        data = profile(k, p, pa, rat)
        blocks = []
        last = 4
        for lo, hi, g, g2, integral in tr.rows(k):
            check(last == lo and lo < hi <= 3072, ("coverage", lo, hi))
            blocks.append((lo, hi, list(map(int, g)), list(map(int,g2)), list(map(int, integral))))
            last = hi
        check(last == 3072, "coverage end")
        stops = {h for _, h, _, _, _ in blocks}
        samples = {4, 5, Y-1, Y, Y+1, N-2, N-1}
        for j in stops:
            samples.update((j-1, j, j+1, N-j-2, N-j-1, N-j))
        samples.update(range(7, N, 251))
        if k not in PIVOTS:
            samples={4,639,640,641,Y-1,Y,Y+1,N-1}
        for i in sorted(samples):
            integral, gradient = direct(data, i, stops)
            for lo, hi, vec, vec2, val in blocks:
                check(val[i] == integral, ("I", k, i, hi))
                check((vec[i],vec2[i]) == gradient[hi], ("grad", k, i, hi))
        count = sum(suffix(k,l,c,pk,blocks,stored[pos].tolist())
                    for pos,(u,l,c) in enumerate(coeff) if u == k)
        cases+=count
        rows+=len(samples)
        pairs+=len(blocks)*len(samples)
        points+=1
    print("pivots",points,"table rows",len(coeff),"direct I rows",rows,"gradient pairs",pairs,"suffix tests",cases)
    print("PASS sampled direct cell sums and all integer scalar suffix checks")
    print("PASS saved margins at both endpoint heights",2*cases)


if __name__ == "__main__":
    print("b =",tr.b)
    audit()
