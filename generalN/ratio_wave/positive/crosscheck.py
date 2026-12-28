"""Cross-check large-case witnesses using NumPy, verify.py and rows.SCHEDULE.
Adapted from ../../ratio_break/large/crosscheck.py.

Alternative band integrals and coverage, Python-integer matrix products,
and the conditional scalar bound recomputed over a common dyadic denominator.
Rebuild cut ratios, suffix adjustment, score, and dual potential separately.
Shared inputs include amplitudes, scalar envelopes, and positive convolution
terms from verify.py. The triangle constants are checked in triangle.py.
"""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
import verify as V
from rows import SCHEDULE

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
def roots(x, n, scale=P):
    """Independent floor of scale * x^(n/den), 0 <= x <= 1."""
    l, u = 0, scale+1
    rhs = x.numerator**n * scale**den
    lhs = x.denominator**n
    while u-l > 1:
        mid = (l+u)//2
        if mid**den*lhs <= rhs:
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
        need(0 <= l <= u < 23*S, ("factor range",i))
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


# Independent all-knot check of both cut ratios. Use 10^11 for
# coefficients and evaluate the affine form in Lambda and beta directly.
C = 10**11
E = 10**20
M = 10**6


def up(z):
    return -((-z)//1)


def cut_tables():
    def lo(x,k):
        return roots(x,k,E)

    def hi(x,k):
        return roots(x,k,E)+Q(1,E)

    h,d = Q(1,2**24),Q(1,2)
    Y = Q(17,32)
    K = s*s/(A*r_exp)
    X = [Q(j,L) for j in range(L)]
    full = [K*(1-lo(x,r_num)) for x in X]

    def tail(y):
        return s*((1-lo(y,r_num))/r_exp-(1-hi(y,a_num))/A)

    def right(y):
        # Integrate from the pivot y to 1, upper-rounded at each knot.
        # For x>=y, x^(-s)=x^alpha / x.
        vals = [tail(y) if x<=y else v-s/A*(lo(x,a_num)/x-1)*lo(y,a_num)
                for x,v in zip(X,full)]
        return np.array([up(C*t) for t in vals],dtype="int64")

    first,second = right(Q(1,L)),right(Y)
    plain = np.array([up(C*v) for v in full],dtype="int64")

    # D_new = u*(t0 + Lambda*t1 + beta*t2) + (1-u)*J + error.
    # Compare to the expression used in shift.py, where differences
    # relative to the old bound are calculated and damped.
    t0 = up(C*(K-s*lo(d,r_num)/r_exp))
    err = up(C*(h+hi(h,a_num)))
    c0 = A*s/(2*(2-s))+A/4+A*s*s/6*(1/(3-s)+1/(1+2*s))
    c1 = A*hi(d,r_num)/(4*d)
    c2 = A*s*s*hi(d,r_num)/(6*(1+2*s)*d*d)
    t1 = [s*hi(d,r_num)/r_exp-(K+c0)*lo(x,r_num)+c1*x+c2*x*x
          for x in X[:L//2-1]]
    t2 = [hi(x,a_num)/(2-s)-x*lo(d,a_num)/(2*d)
          for x in X[:L//2-1]]
    T1,T2 = (np.array([up(C*y) for y in v],dtype="int64") for v in [t1,t2])
    for v in [first,second,plain,T1,T2]:
        need(0<=v.min()<=v.max()<=5*C,"cut crosscheck range")
    need(abs(t0)+err<3*C, "cut constant range")
    return first,second,plain,t0,err,T1,T2


@lru_cache(None)
def prefix_cap(q):
    u = Q(q,1000)
    if u**den < Q(17,32)**s_num:
        return M
    # u^(1/s), rounded downward by bisection.
    left, right = 0, E+1
    goal = u**den * E**s_num
    while left+1<right:
        mid = (left+right)//2
        if mid**s_num<=goal:
            left=mid
        else:
            right=mid
    return min(M,up(M*max(Q(19,20),u/(A+s*Q(left,E)))))


def check_cut(tables,cf,amp,m,q):
    first,second,plain,t0,err,t1,t2 = tables
    prev = np.minimum(m*plain+(1000-m)*first, q*plain+(1000-q)*second)
    mass = Q(sum(int(f)**2 for f in amp)*9999,L*1280**2*10000)
    beta = min(M,up(M*max(Q(13,20),Q(10,9)/mass)))
    lam = prefix_cap(q)
    combined = (t1*lam+t2*beta+M-1)//M
    later = (t0+combined)*q+second[0]*(1000-q)+1000*err
    prev[:len(later)] = np.minimum(prev[:len(later)],later)
    # cf[0] is overwritten with cf[1] before use.
    need((cf[1:]*(1000*C//P) >= prev[1:]).all(), ("cut upper bound",m,q))


def dual_potential(v):
    # Evaluate the exact suffix potential, then floor once at scale S.
    entries = dict(zip(V.cuts.tolist(),v.tolist()))
    offset = sum(y*n for y,n in entries.items())
    total = 0
    result = [0]*L
    for j in range(L,0,-1):
        total += entries.get(j,0)
        result[j-1] = (total*L-offset)*S//(L*10**8)
    return np.array(result,dtype="int64")


def check_scores(rows,sel):
    tables = cut_tables()
    best = slack = None
    empty = gains = tails = switches = fits = 0
    eta = Q(1,2**20)
    need(V.Tail >= (roots(eta,r_num,E)+Q(1,E))/r_exp, "tail")
    with (V.BASE/("coefficients_plus.csv" if plus else "coefficients.csv")).open(encoding="ascii") as f:
        triangles = [tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    for no,r in enumerate(rows):
        l,m,p,q = map(int,r[:4])
        v = np.array(list(map(int,r[5:])),dtype="int64")
        ci = int(plus)+next(ci for u,ci in SCHEDULE if u>=q)
        V.c = ci
        amp,upper,cf = V.data([l,p],[m,q])
        cf = V.cutshift.improve(cf,amp,q,V.coefs)
        check_cut(tables,cf,amp,m,q)
        R,B = V.gains(amp,cf)
        cm = V.matrix(q)
        need(v.min()>=0, ("negative dual",no))
        prod = cm.astype(object) @ v.astype(object)
        margin = int(min(R[:-1].astype(object)*10**8-prod))
        slack = margin if slack is None else min(slack,margin)
        need(margin>=0 and R[-1]>=0, ("dual",no))
        vec = dual_potential(v)
        need((vec==V.dual(R,v,cm)).all(), ("potential",no))
        score,_ = V.check([l,p],[m,q],v)
        low = np.maximum((amp**2)*9999*S//(1280**2*10000),S)
        mean = int(low.sum())//L
        low = low[V.xx]
        W = vec[V.xx]
        if score is None:
            need((low>upper).any() and r[4]=="empty", ("empty",no))
            empty += 1
            continue
        need((low<=upper).all(), ("envelopes",no))
        # First-cut interpolation penalty uses the original coefficient.
        K = s**2/(A*r_exp)
        correction = Q(ci*m*q,10**9)*(K+Q(6,25))*r_exp/(A*(A+r_exp))*Q(L,L-1)
        B -= correction*(roots(Q(1,L),a_num+r_num)+Q(1,P))
        loss = Q(1,950)
        D = B-loss-Q(1,1000)-Q(isum(np.maximum(-W*low,-W*upper)),S**2*2**31)

        # Choose the strongest eligible rounded triangle coefficient.
        # The mean-dependent eligibility comparison is over fractions.
        available = [up(Q(value+1,1000)) for y,z,value in triangles if y>=q and z<=l]
        cb = min(available+[ci])
        fit = cb<ci and Q(cb,1000)>=Q(8,25)*Q(mean,S)
        if fit:
            fits += 1
        else:
            cb = ci
        need((cb,fit)==V.select([l,p],[m,q],mean,ci), ("coefficient",no))
        gc = max(0,(D*Q(cb,ci)/Q(mean,S))*S//1)
        if gc>0:
            gains += 1
        # The exempt suffix is wholly in the first dyadic band [1/2,1].
        # Its first cell starts at (1/2)+(128/4096) = 17/32.
        coeff = np.full(len(low),gc,dtype="int64")
        adjust = Q(0)
        if fit:
            coeff[128:2048] = 0
            suffix = sum(int(z) for z in low[128:2048])-1920*mean
            adjust = Q(gc*suffix,S**2*4096)

        def cost(k, w=W, g=coeff):
            return ((cb*(k-mean)**2+1000*mean-1)//(1000*mean)
                    + (S-1-w*k)//S + (S-1-g*(k-mean))//S)

        def boundary(z):
            return np.maximum(cost(V.kl*z//1000,W[sel],gc),
                              cost((V.ku*z+999)//1000,W[sel],gc))

        ordinary = np.maximum(cost(low),cost(upper))
        window = weighted_sum(ordinary[sel])
        switched = switch_total(boundary(l),boundary(q))
        if switched < window:
            switches += 1
        outer = Q(isum(ordinary)-window+min(switched,window),S*2**31)
        cap, c, avg = Q(m,1000), Q(cb,1000), Q(mean,S)
        rest = (c+Q(gc,S))*avg*eta+c*cap**2*V.Tail/avg
        vv = 2*c+Q(int(vec[0])+gc,S)
        # eta^(-s) = 2^(20*s_num/den).
        if cap and (c*cap)**den * 2**(20*s_num) >= (avg*vv)**den:
            tails += 1
            rest -= vv*cap*roots(eta,a_num,E)/A
        need(score<=B-loss-outer-rest+adjust, ("conditional lower bound",no))
        need(int(score*10**6)==int(r[4]) and score>Q(1,1000), ("score",no))
        if best is None or best[0]>score:
            best = (score,l,m,p,q)
    print("cut ratios",len(rows)*(L-1),"entries")
    print("total",len(rows),"empty",empty,"triangle active",fits,
          "gain active",gains,"switch active",switches,"tail active",tails)
    print("minimum dual integer slack",slack)
    print("minimum conditional bound",float(best[0]),best[1:])


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--plus",action="store_true")
    plus=parser.parse_args().plus
    exponent = Q(61,271) if plus else Q(9,40)
    V.prepare(exponent)
    print("b =",V.b)
    s = 2*V.b
    A, r_exp = 1-s, 1-2*s
    s_num, den = s.numerator, s.denominator
    a_num, r_num = den-s_num, den-2*s_num
    need((V.L,V.S,V.P,V.b,V.n0)==(L,S,P,exponent,2**24), "scheme")
    need(V.pivots==[Q(1,L),Q(17,32)], "pivots")
    with (V.BASE/("witness_plus.csv" if plus else "witness225.csv")).open(encoding="ascii") as f:
        rows = list(csv.reader(f))[1:]
    coverage(rows)
    check_bands([floor_power(i) for i in range(L+1)])
    check_scores(rows,check_mesh())
    print("PASS")