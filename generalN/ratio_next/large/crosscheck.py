"""Cross-check the .223 witness. Uses NumPy, Python 3.10+, verify.py and ../row/results.txt.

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
a_num, den = 277, 500
A = Q(a_num, den)


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def floor_power(i):
    """Exact floor of T*(i/L)^A with A=277/500."""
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
    slack = V.cm0.astype(object)*25000*10**6 - raw.astype(object)*25001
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
        need(Q(int(unit),10**6)**500 >= Q(k,12)**223, ("band discount",k))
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


def check_scores(rows,pp):
    with (V.BASE.parent/"row"/"results.txt").open(encoding="utf-8") as f:
        schedule = [tuple(map(int,line.split()[3:5])) for line in f if line.startswith("223/1000")]
    need(Q(V.Tail*Q(54,500))**500 >= Q(1,2**(20*54)), "tail moment")
    best = slack = None
    empty = tail = gains = 0
    for no,r in enumerate(rows):
        l,m,p,q = map(int,r[:4])
        v = np.array(list(map(int,r[5:])),dtype="int64")
        ci = next(ci for u,ci in schedule if u>=q)
        V.c = ci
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
        low = np.maximum((amp**2)*1999*S//(1280**2*2000),S)
        mean = int(low.sum())//L
        low = low[V.xx]
        W = vec[V.xx]
        if score is None:
            need((low>upper).any() and r[4]=="empty", ("empty",no))
            empty += 1
            continue
        D = B-Q(1,200)-Q(isum(np.maximum(-W*low,-W*upper)),S**2*2**31)
        gc = max(0,D*S**2//mean)
        if gc>0:
            gains += 1

        def cost(k):
            return ((ci*(k-mean)**2+1000*mean-1)//(1000*mean)
                    + (S-1-W*k)//S + (S-1-gc*(k-mean))//S)

        outer = Q(isum(np.maximum(cost(low),cost(upper))),S*2**31)
        cap, c, avg = Q(m,1000), Q(ci,1000), Q(mean,S)
        rest = (c+Q(gc,S))*avg/2**20+c*cap**2*V.Tail/avg
        vv = 2*c+Q(int(vec[0])+gc,S)
        if cap and (c*cap)**500 * 2**(20*223) >= (avg*vv)**500:
            tail += 1
            # (1/2^20)^A >= [floor(T*(1/1024)^A)/T]^2.
            rest -= vv*cap*Q(pp[1],T)**2/A
        need(score<=B-Q(1,250)-outer-rest, ("conditional lower bound",no))
        need(int(score*10**6)==int(r[4]) and score>Q(1,1000), ("score",no))
        if best is None or best[0]>score:
            best = (score,l,m,p,q)
    print("total",len(rows),"empty",empty,"tail active",tail,"gain active",gains)
    print("minimum dual integer slack",slack)
    print("minimum conditional bound",float(best[0]),best[1:])


if __name__ == "__main__":
    V.prepare()
    need((V.L,V.S,V.P,V.b,V.n0)==(L,S,P,Q(223,1000),2**20), "scheme")
    with (V.BASE/"witness223.csv").open(encoding="ascii") as f:
        rows = list(csv.reader(f))[1:]
    coverage(rows)
    powers = [floor_power(i) for i in range(L+1)]
    check_bands(powers)
    check_scores(rows,powers)
    print("PASS")
