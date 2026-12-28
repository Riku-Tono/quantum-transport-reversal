"""Cross-check large-case witnesses at b=23/100 with f(1)/f(n) <= 50.
Adapted from ../../ratio_break/large/crosscheck.py.

Alternative band integrals and coverage, Python-integer matrix products,
and the conditional scalar bound recomputed over a common dyadic denominator.
Shared inputs include the amplitude and cut envelopes from verify.py.
"""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
import verify as V


L = 1024
T = 10**17
P = 10**9
S = 10**5


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def floor_power(i):
    """Exact floor of T*(i/L)^A with A=1-2b."""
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
    z = 25000
    slack = V.cm0.astype(object)*z*10**6 - raw.astype(object)*(z+1)
    need(slack.min()>=0, "pure kernel")
    print("minimum base kernel integer slack",slack.min())
    last = count = 0
    need(len(V.red)==len(V.units)==16, "number of bands")
    for k,(red,unit) in enumerate(zip(V.red,V.units),17):
        top = 32*k
        low, high = difference(top,last)
        last = top
        lower = np.maximum(0,low[y0-x0]-high[L-x0]-high[y0]+low[L])
        need((red*10**6<=lower).all() and red.min()>=0, ("band integral",k))
        need(Q(int(unit),10**6)**den >= Q(k,17)**s_num, ("band discount",k))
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


@lru_cache(None)
def roots(x, n, scale=P, denominator=None):
    """Independent floor of scale * x^(n/denominator), 0 <= x <= 1."""
    l, u = 0, scale+1
    if denominator is None:
        denominator = den
    rhs = x.numerator**n * scale**denominator
    lhs = x.denominator**n
    while u-l > 1:
        mid = (l+u)//2
        if mid**denominator*lhs <= rhs:
            l = mid
        else:
            u = mid
    return Q(l,scale)


def check_mesh():
    # Reconstruct the sorted switching cells in units of 1/2^31.
    left = [(2048+j)*2**(20-i) for i in range(1,21) for j in range(2048)]
    ids = [i for i,x in enumerate(left) if 2**21 <= x < 2**28]
    ids.sort(key=left.__getitem__)
    need(ids == V.sel.tolist(), "switching window")
    xb = [left[i] for i in ids]+[2**28]
    need(V.xw.tolist() == [b-a for a,b in zip(xb,xb[1:])], "weights")
    need(V.xx.tolist() == [x//2**21 for x in left], "slab indices")
    # X in [x_left,x_right+1/n0]. Test the power bounds directly.
    rhs = S**den * 2**(31*s_num)
    for i,(l,u) in enumerate(zip(V.kl.tolist(),V.ku.tolist())):
        need(0 <= l <= u < 25*S, ("factor range",i))
        need(l**den*(xb[i+1]+2**7)**s_num <= rhs <= u**den*xb[i]**s_num, ("envelope",i))
    print("checked monotone window",len(ids),"cells")
    # Bound the combined grid and interpolation excess, using the
    # pure-power kernel. The 1/25000 margin also includes the grid shift.
    h, delta = Q(1,2**24), Q(1,L)
    extra = s*h/Q(17,32)
    err = max((roots(h,den+a_num,10**20)+Q(1,10**20))/(2*A*delta*(1-delta)),
              s*h*h/(2*roots(delta/2-h,den+s_num,10**20)),
              s*h*h/(4*delta*roots(Q(1,4)-h,den+s_num,10**20)))
    need(extra+(1+extra)*err < Q(1,25000), "interpolation")
    return np.array(ids,dtype=np.int64)


def weighted_sum(x):
    need(int(np.max(np.abs(x))) < 2**63//(2**28), "switch sum range")
    return int(x @ V.xw)


def switch_total(low,high):
    # For each boundary, add the lower-endpoint prefix to the
    # upper-endpoint suffix. No prefix of differences is used.
    weighted_sum(low)
    weighted_sum(high)
    a = np.r_[0,np.cumsum(low*V.xw)]
    b = np.r_[np.cumsum((high*V.xw)[::-1])[::-1],0]
    return int((a+b).max())


def check_scores(rows,sel):
    best = slack = None
    empty = gains = tails = switches = 0
    eta = Q(1,2**20)
    need(V.Tail >= (roots(eta,r_num,10**20)+Q(1,10**20))/r_exp, "tail")
    for no,r in enumerate(rows):
        l,m,p,q = map(int,r[:4])
        v = np.array(list(map(int,r[5:])),dtype="int64")
        ci = 613
        amp,upper,cf = V.data([l,p],[m,q])
        R,B = V.gains(amp,cf)
        cm = V.matrix(q)
        need(v.min()>=0, ("negative dual",no))
        prod = cm.astype(object) @ v.astype(object)
        margin = int(min(R[:-1].astype(object)*10**8-prod))
        slack = margin if slack is None else min(slack,margin)
        need(margin>=0 and R[-1]>=0, ("dual",no))
        vec = V.dual(R,v,cm)
        score,_ = V.check([l,p],[m,q],v)
        low = np.maximum((amp**2)*9999*S//(1280**2*10000),S)
        mean = int(low.sum())//L
        low = low[V.xx]
        W = vec[V.xx]
        if score is None:
            need((low>upper).any() and r[4]=="empty", ("empty",no))
            empty += 1
            continue
        # First-cut interpolation cost, exponent a+r.
        correction = Q(ci*m*q,10**9)*s**2/(A**2*(A+r_exp))*Q(L,L-1)
        B -= correction*(roots(Q(1,L),a_num+r_num)+Q(1,P))
        loss = Q(1,700)
        D = B-loss-Q(1,1000)-Q(isum(np.maximum(-W*low,-W*upper)),S**2*2**31)
        gc = max(0,D*S**2//mean)
        if gc>0:
            gains += 1

        def cost(k, w=W):
            return ((ci*(k-mean)**2+1000*mean-1)//(1000*mean)
                    + (S-1-w*k)//S + (S-1-gc*(k-mean))//S)

        def boundary(z):
            return np.maximum(cost(V.kl*z//1000,W[sel]),
                              cost((V.ku*z+999)//1000,W[sel]))

        ordinary = np.maximum(cost(low),cost(upper))
        window = weighted_sum(ordinary[sel])
        switched = switch_total(boundary(l),boundary(q))
        if switched < window:
            switches += 1
        outer = Q(isum(ordinary)-window+min(switched,window),S*2**31)
        cap, c, avg = Q(m,1000), Q(ci,1000), Q(mean,S)
        # Integrate the clipped power independently. For x0=(u1/M^2)^(1/s),
        # x0^r = (u1/M^2)^(r_num/s_num). Use a precision of 20 digits.
        eps = Q(1,10**20)
        z = cap/2500
        need(z**den<=eta**s_num,"transition inside tail")
        first = (roots(eta,a_num,10**20)-s*(roots(z,a_num,10**20,s_num)+eps))/A
        second = (roots(eta,r_num,10**20)+eps-
                  (1-r_exp)*roots(z,r_num,10**20,s_num))/r_exp
        rest = (c+Q(gc,S))*avg*eta+c*cap**2*second/avg
        vv = 2*c+Q(int(vec[0])+gc,S)
        # eta^(-s) = 2^(20*s_num/den).
        if cap and (c*cap)**den * 2**(20*s_num) >= (avg*vv)**den:
            tails += 1
            rest -= vv*cap*first
        need(score<=B-loss-outer-rest, ("conditional lower bound",no))
        need(int(score*10**6)==int(r[4]) and score>Q(1,1000), ("score",no))
        if best is None or best[0]>score:
            best = (score,l,m,p,q)
    print("total",len(rows),"empty",empty,"gain active",gains,"switch active",switches,"tail active",tails)
    print("minimum dual integer slack",slack)
    print("minimum conditional bound",float(best[0]),best[1:])


if __name__ == "__main__":
    exponent = Q(23,100)
    V.prepare(exponent)
    need(V.M==50 and V.c==613, "cap, coefficient")
    print("b =",V.b)
    s = 2*V.b
    A, r_exp = 1-s, 1-2*s
    s_num, den = s.numerator, s.denominator
    a_num, r_num = den-s_num, den-2*s_num
    need((V.L,V.S,V.P,V.b,V.n0)==(L,S,P,exponent,2**24), "scheme")
    need(V.pivots==[Q(1,L),Q(17,32)], "pivots")
    filename = "witness.csv"
    with (V.BASE/filename).open(encoding="ascii") as f:
        rows = list(csv.reader(f))[1:]
    coverage(rows)
    check_bands([floor_power(i) for i in range(L+1)])
    check_scores(rows,check_mesh())
    print("PASS")
