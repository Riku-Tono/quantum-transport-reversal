"""Certified positive H on integer size ranges, for all admissible sequences.

Only Python's standard library is required. All non-integer powers used
for bounds are verified by integer comparisons. Run row.py as well.
"""
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

from row import D, root, require


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


def sqrt_up(x):
    return F(1+isqrt(floor(x*D**2)),D)


def small(limit=384):
    b = F(23,100)
    t = 1-b
    require(F(77,100)*t > F(root(F(1,2),t)+1,D), "Jensen")
    require(2*t*t > F(root(F(2),b)+1,D), "shift")
    # Earlier proof, finite-sum branch. Powers (p/n)^(-b)
    # on a fine grid are not needed, just directed exact roots.
    R0, R1 = [0], [0]
    best = (F(1),0)
    for n in range(1,limit+1):
        lf = F(28,25) if n<128 else F(24,25)
        c = F(77,100) if n<128 else F(31,50)
        if n==128:
            R0, R1 = [0], [0]
        def coeffs(q):
            row = [root(F(q,p),b) for p in range(1,q+1)]
            s0 = s1 = 0
            for p,w in enumerate(row,1):
                a = lf.numerator*q*((w+1)**2-D**2)
                v = max(0,a-2*lf.denominator*(q-p)*w*D)
                s0 += a*a
                s1 += v*v
            den = lf.denominator**2*q**3*D**3
            R0.append(1+s0//den)
            R1.append(1+s1//den)
            return row
        if n==128:
            for q in range(1,n):
                coeffs(q)
        row = coeffs(n)
        if n==1:
            continue
        M = F((row[0]+1)**2-D**2,n*D**2)
        var = (F(sum((x+1)**4 for x in row),n*D**4)
               -F(sum(x*x for x in row),n*D**2)**2)
        shift = 2*sqrt_up(var)
        # (q/n)^(1-s) <= (q/n)*(row[q-1]+1)^2/D^2.
        loss = F(sum(q*(w+1)**2*((n-q)*R0[q]+q*R1[q])
                     for q,w in enumerate(row,1)), n**3*D**3)/(4*(lf-c))
        bound = (F(n-1,2*n)-shift*M)/(1+M)-loss
        require(bound>F(1,1000), ("small",n,float(bound)))
        best = min(best, (bound,n))
    print(f"b=23/100 n=2..{limit} H > {floor(best[0]*10**6)}/10^6"
          f" (minimal bound at n={best[1]})")


@lru_cache(maxsize=50000)
def power(x,b):
    w = root(x,b)
    return F(w,D), F(w+1,D)


def primitive(x,b,lf,up):
    """Directed bounds at scale D on the quadratic coefficients of the
    integrated untruncated square, from r=0 to x. Use x^(k-jb)=x^k/(x^b)^j.
    """
    l,h = power(x,b)
    if not up:
        l,h = h,l
    def v(k,j,positive):
        return x**k/(l if positive else h)**j/(k-j*b)
    A = lf**2*(v(1,4,True)-2*v(1,2,False)+x)
    B = 4*lf*(-v(1,3,False)+v(2,3,True)+v(1,1,True)-v(2,1,False))
    C = 4*(v(1,2,True)-2*v(2,2,False)+v(3,2,True))
    rounding = ceil if up else floor
    return tuple(rounding(coef*D) for coef in (A,B,C))


@lru_cache(maxsize=8)
def endpoints(b,lf,M):
    # Find an upper endpoint of the positive region of Psi.
    # Store u thresholds, rounded up to D; use increasing u order.
    val = [(0,F(1))]
    for j in range(M-1,0,-1):
        x = F(j,M)
        w = power(x,b)[0]
        threshold = ceil(lf*(1-w*w)*D/(2*w*(1-x)))
        if threshold>D:
            break
        val.append((threshold,x))
    val.sort()
    threshold = [u for u,x in val]
    data = [(x,primitive(x,b,lf,True)) for u,x in val]
    return threshold, data


def cost_table(b,lf,c,nmax,cut,mesh):
    # Lower endpoints for all p and for p above the split.
    table = []
    for i in range(1,mesh+1):
        y = F(i,mesh)
        r = F(1,nmax)/y
        a = min(F(1),3*r/2)
        d = min(F(1),cut/y)
        v = power(y,b)[0]
        factor = ceil(D*y/(4*(lf-c)*v*v))
        l,h = power(r,b)
        first = (ceil(D*lf*(1/l**2-1)),floor(2*D*(1-r)/h),r)
        table.append((factor,(a,primitive(a,b,lf,False)),
                      (d,primitive(d,b,lf,False)),first))
    return table


def eval_upper(u,hi,lo):
    # u at scale D. Output >= D times the integral above lo.
    x,(a,b,c) = hi
    y,(f,g,h) = lo
    if x<=y:
        return 0
    return a-f + ((b-g)*D*u + (c-h)*u*u)//(D*D)+1


def block(b,c,nmin,nmax,mesh=512,parts=256):
    lf = F(49,50)
    cut = F(1,128)
    cap = cut+F(1,nmin)
    require(1< nmin <= nmax and mesh<=nmax and nmin>=128,
            ("block",nmin,nmax))
    threshold, end = endpoints(b,lf,1024)
    table = cost_table(b,lf,c,nmax,cut,mesh)
    inv = [floor(D/power(max(cap,F(i,mesh)),b)[1]) for i in range(mesh+1)]
    t = 1-b
    # Uniform sd bound and B <= 1/t, so B+C <= 1/t + 2*sd.
    require(2*t*t > power(F(2),b)[1], "shift")
    sd = sqrt_up(1/(1-4*b)-1/(1-2*b)**2)
    mu = (power(F(nmin),b)[1]**2 - 1)/nmin
    require((1-2*b)*power(F(nmin),b)[0]**2>1,"decreasing mu")
    shift = (1/t+2*sd)*mu
    best = (F(1),0)
    for j in range(parts):
        # j/parts <= z <= (j+1)/parts.
        gain = [max(D,j*v//parts) for v in inv]
        area = down = prev = 0
        w = (j+1)**2
        for i,(factor,lo,alt,(a,v,r)) in enumerate(table):
            u = min(D,i*gain[i]//mesh)
            hi = end[bisect_right(threshold,u)-1]
            term = max(0,a-u*v//D)
            total = eval_upper(u,hi,lo) + 1 + term**2*r.numerator//(r.denominator*D)
            tail = eval_upper(u,hi,alt)
            loss = factor*(w*total+(parts*parts-w)*tail)//(parts*parts*D)+1
            value = gain[i+1]*gain[mesh-i]//(2*D)-loss
            area += value
            if i:
                down += max(0,prev-value)
            prev = value
        bound = F(area,mesh*D)-F(2*down+gain[0],2*nmin*D)-shift
        best = min(best,(bound,j))
    print(f"b={b} c={c} n={nmin}..{nmax} H > {floor(best[0]*10**6)}/10^6"
          f" (minimal bound at z cell {best[1]}/{parts}, mesh={mesh})")
    require(best[0]>F(1,1000),("block",nmin,nmax,float(best[0])))


if __name__ == "__main__":
    small()
    for nmin,nmax in [(384,768),(768,3072),(3072,8192)]:
        block(F(23,100),F(31,50),nmin,nmax)
    block(F(23,100),F(613,1000),8192,16384)
    block(F(23,100),F(613,1000),16384,32768,1024,512)
    block(F(9,40),F(61,100),32768,131072,1024,512)
    block(F(111,500),F(61,100),131072,393216,1024,512)
    block(F(221,1000),F(61,100),393216,589824,1024,512)
    block(F(11,50),F(607,1000),589824,1048576,1280,640)
