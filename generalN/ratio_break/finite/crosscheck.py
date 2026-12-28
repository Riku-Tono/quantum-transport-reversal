"""Cross-check two finite witnesses for b=.230 using NumPy and verify.py.
Adapted from ../../ratio_next/large/crosscheck.py.

Alternative band integrals and coverage, Python-integer matrix products,
and the conditional scalar bound recomputed over a common dyadic denominator.
Shared inputs include the amplitude and cut envelopes from verify.py.
"""
import csv
from fractions import Fraction as Q
import numpy as np
import verify as V

L = 1024
T = 10**17
P = 10**9
S = 10**5
a_num, den = 27, 50
A = Q(a_num, den)


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def floor_power(i):
    """Exact floor of T*(i/L)^A with A=27/50."""
    left = i**a_num * T**den
    right = L**a_num
    z = int(T*(i/L)**float(A))
    while z**den * right > left:
        z -= 1
    while (z+1)**den * right <= left:
        z += 1
    return z


def check_bands(pp):
    def J(t,d,high):
        # Integral from 0 to d/L of (x-t/L)_+ x^(A-1) dx, scaled by 10^15.
        if t >= d:
            return 0
        f = d*a_num - (a_num+den)*t
        val = (pp[d] + (int(high) if f>=0 else int(not high)))*f
        val += (pp[t]+int(high))*t*den
        top = val*den*10**15
        bottom = a_num*(a_num+den)*L*T
        return -((-top)//bottom) if high else top//bottom

    def difference(hi,lo):
        return [np.array([J(i,hi,h)-J(i,lo,not h) for i in range(L+1)],dtype="int64")
                for h in [False,True]]

    x = np.arange(1,L,dtype="int64")[:,None]
    y = V.cuts
    x0, y0 = np.minimum(x,y), np.maximum(x,y)
    # For 0<=p<=l, r<=q<=1, the density of q-p is
    # (d-r+l)_+ - (d-(1-l))_+ - (d-r)_+ + (d-1)_+.
    low, high = difference(L,0)
    raw = high[y0-x0]-low[L-x0]-low[y0]+high[L]
    z = 1000 if V.n0 == 2**15 else 10000
    slack = V.cm0.astype(object)*z*10**6 - raw.astype(object)*(z+1)
    need(slack.min()>=0, "pure kernel")
    print("minimum base kernel integer slack",slack.min())
    last = count = 0
    need(len(V.red)==len(V.units)==21, "number of bands")
    for k,(red,unit) in enumerate(zip(V.red,V.units),12):
        top = 32*k-1
        low, high = difference(top,last)
        last = top
        lower = np.maximum(0,low[y0-x0+2]-high[L-x0+1]-high[y0+1]+low[L])
        need((red*10**6<=lower).all() and red.min()>=0, ("band integral",k))
        need(Q(int(unit),10**6)**50 >= Q(k,12)**23, ("band discount",k))
        count += int((red>0).sum())
    print("independent direct band integrals",len(V.red)*V.cm0.size,"entries,",count,"positive")


def coverage(rows):
    # Every unit square with lower-left indices i<=j is contained in a box.
    # The boxes are closed, so this also covers grid lines and the diagonal.
    covered = np.zeros((1000,1000),dtype=bool)
    for r in rows:
        l,m,p,q = map(int,r[:4])
        need(0<=l<=m<=1000 and 0<=p<=q<=1000, "box order")
        covered[l:m,p:q] = True
    need(covered[np.triu_indices(1000)].all(), "coverage")
    print("closed coverage 500500/500500 ordered unit boxes")


def isum(z):
    # Multiply the integral of the 20 dyadic bands by 2048 * 2^20.
    sums = z.reshape((20,2048)).sum(axis=1)
    return sum(int(t)*2**(19-i) for i,t in enumerate(sums))


def check_scores(rows):
    # The first-cell loss and tail both use h_min^(2/25).
    # Bound it independently by bisecting [0,1].
    def bounds(n):
        a, b = 0, 10**20
        while b - a > 1:
            mid = (a+b)//2
            if mid**25 * n**2 <= 10**500:
                a = mid
            else:
                b = mid
        return Q(a,10**20), Q(b,10**20)

    h_lo, _ = bounds(V.n1)
    _, eta_hi = bounds(2**20)
    need(V.Tail >= (25*eta_hi-23*h_lo)/2, "finite tail")
    need(Q(int(V.coefs[0][0]),P) >= Q(23**2,27*4)*(1-h_lo), "first cut")
    ci = 613
    amp_scale = 1968 if V.n0 == 2**15 else 1998
    loss = Q(1,25) if V.n0 == 2**15 else Q(1,125)
    best = slack = None
    empty = gains = 0
    for no,r in enumerate(rows):
        l,m,p,q = map(int,r[:4])
        v = np.array(list(map(int,r[5:])),dtype="int64")
        amp,upper,cf = V.data([l,p],[m,q])
        R,B = V.gains(amp,cf)
        cm = V.matrix(q)
        need(v.min()>=0, ("negative dual",no))
        prod = cm.astype(object) @ v.astype(object)
        margin = int(min(R[:-1].astype(object)*10**8-prod))
        slack = margin if slack is None else min(slack,margin)
        need(margin>=0 and R[-1]>=0, ("dual",no))
        vec = V.dual(R,v,cm)
        score = V.finish(amp,upper,vec,B,[m,q])
        low = np.maximum((amp**2)*amp_scale*S//(1280**2*2000),S)
        mean = int(low.sum())//L
        low = low[V.xx]
        W = vec[V.xx]
        if score is None:
            need((low>upper).any() and r[4]=="empty", ("empty",no))
            empty += 1
            continue
        D = B-loss-Q(1,1000)-Q(isum(np.maximum(-W*low,-W*upper)),S**2*2**31)
        gc = max(0,D*S**2//mean)
        if gc>0:
            gains += 1

        def cost(k):
            return ((ci*(k-mean)**2+1000*mean-1)//(1000*mean)
                    + (S-1-W*k)//S + (S-1-gc*(k-mean))//S)

        outer = Q(isum(np.maximum(cost(low),cost(upper))),S*2**31)
        cap, c, avg = Q(m,1000), Q(ci,1000), Q(mean,S)
        rest = (c+Q(gc,S))*avg/2**20+c*cap**2*V.Tail/avg
        need(score==B-loss-outer-rest, ("conditional lower bound",no))
        need(int(score*10**6)==int(r[4]) and score>Q(1,1000), ("score",no))
        if best is None or best[0]>score:
            best = (score,l,m,p,q)
    print("total",len(rows),"empty",empty,"gain active",gains)
    print("minimum dual integer slack",slack)
    print("minimum conditional bound",float(best[0]),best[1:])


if __name__ == "__main__":
    powers = [floor_power(i) for i in range(L+1)]
    for block, n0, n1 in [("a", 2**15, 2**20), ("b", 2**20, 2**24)]:
        print("n",n0,"..",n1)
        V.prepare(block)
        need((V.L,V.S,V.P,V.b,V.n0,V.n1,V.c)==(L,S,P,Q(23,100),n0,n1,613), "scheme")
        with (V.BASE/("witness230"+block+".csv")).open(encoding="ascii") as f:
            rows = list(csv.reader(f))[1:]
        coverage(rows)
        check_bands(powers)
        check_scores(rows)
    print("PASS")
