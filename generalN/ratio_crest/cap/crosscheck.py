"""Cross-check large-case witnesses using NumPy and the directed main checker.
Adapted from ../../ratio_wave/positive/crosscheck.py.

Alternative band integrals and coverage, Python-integer matrix products,
and the conditional scalar bound recomputed over a common dyadic denominator.
Rebuild cut ratios, suffix adjustment, score, and dual potential separately.
Shared inputs include amplitudes, scalar envelopes, and positive convolution
terms from verify.py, and the bonus parameters from refine.coeff. The triangle constants are checked in triangle.py.
"""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
import verify as V
from rowref import SCHEDULE
from math import isqrt
import refine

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
    den=denominator or globals()['den']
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
        need(0<=v.min()<=v.max()<=6*C,"cut crosscheck range")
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



def inspect_slack_mesh():
    need(np.array_equal(np.nonzero(V.xx==0)[0],refine.first),"first slab")
    # Confirm all directed floors directly by integral powers.
    R=10**8
    target=R**den*L**s_num
    for i,v in enumerate(V.lofac.tolist(),1):
        need(v**den*i**s_num<=target<(v+1)**den*i**s_num, ("power",i))
    need(V.lofac[0]<25*R,"envelope maximum")
    print("checked 1024 grid powers and first-cell mesh")

def slack_direct(vec,lo,hi,fit,D,ci):
    factor=10**8//S
    cap=V.lofac
    left=np.r_[cap[0],cap[:-1]]
    # Distance i/L receives an upper bound on k from the left endpoint,
    # a lower bound on the envelope from the right endpoint.
    U=np.minimum((left+factor)//factor,
                 (np.maximum(left+1,cap[543]+1)*hi+1000*factor-1)//(1000*factor))
    floorR=np.minimum(cap,np.maximum(cap,cap[543])*hi//1000)
    Y=floorR*(2**19-1)//(factor*2**19)
    # Each distance band has the same count of terms as the two sliced vectors.
    small=[0]
    for j in range(1,31):
        d=32*j
        n=L-d-32
        x=np.maximum(0,vec[:n]-vec[d:d+n]-1)
        y=np.maximum(0,lo[:n]-U[d:d+n])
        need(int(x.max())*int(y.max())*n<2**63,"slack products")
        small.append((int(x@y)//S)*25//(64*L))
    small.append(0)
    charge=np.repeat(np.asarray(small,dtype="int64"),32)
    if fit:
        paid=max(0,D*1000*S//ci)
        idx=np.arange(544-160,dtype="int64")
        charge[160:544]+=paid*idx*7//(10*L)
    adj=Q(int(charge@Y),L*S**2)
    actual,val=refine.slack(vec,lo,hi,V.lofac,fit,D,ci)
    need(adj==val and np.array_equal(actual+charge,vec),"matrix slack and triangle charge")
    return vec-charge,adj,any(small)

def bonus(k,params):
    kap,K,B,zeta,eta=params
    # Rebuild both floors from checked integer roots.
    z=k*S
    f=np.sqrt(z).astype("int64")
    need((f*f<=z).all() and ((f+1)*(f+1)>z).all(),"reward square root")
    need(k.min()>=max(K,4*S) and K>=0 and 0<kap<M and k.max()<600*S,"reward domain")
    a=(f-B)*kap//M
    b=zeta*k//M-(eta*S+M-1)//M
    return (a*(k-K))//S+(b*k)//S

def tail(params,c,avg,cap,v,g,eta):
    # The main code supplies the parameters and the decision whether
    # the refined integral is active. Rebound it at precision 10^-20.
    if params is None or refine.tail_bound(params,c,avg,cap,v,g) is None:
        return None
    kap,K,B,zeta,eta0=params
    f=Q(kap,M)
    y=Q(K,S)
    t=Q(B,S)
    e=c/avg-Q(zeta,M)
    m=2*c+v+g-f*t-Q(eta0,M)
    const=(c+g)*avg-f*t*y
    need(2*e>f/2 and m>=0 and f>0,"refined convexity")
    sq=Q(isqrt(cap.numerator*E**2//cap.denominator),E)
    ep=Q(1,E)
    s0=roots(eta,s_num,E)
    need(e*cap/(s0+ep) >= f*(sq+ep)/roots(Q(1,2**10),s_num,E)+m,"tail end")
    i2=(roots(eta,r_num,E)+ep)/r_exp
    i1=roots(eta,a_num,E)/A
    i3=roots(Q(1,2**10),2*den-3*s_num,E)/(1-3*V.b)
    i0=(roots(Q(1,2**10),2*den-s_num,E)+ep)/(1-V.b)
    cp=cap/refine.CAP**2
    i2-=2*s*roots(cp,r_num,E,s_num)/r_exp
    i3-=3*V.b*(roots(cp,2*den-3*s_num,E,2*s_num)+ep)/(1-3*V.b)
    i1-=s*(roots(cp,a_num,E,s_num)+ep)/A
    return e*cap**2*i2-f*cap*sq*i3-m*cap*i1+f*y*(sq+ep)*i0+const*eta

def check_pairs(R,B,f,lower):
    # Use a complete square array, with pair integrals collected by row and column.
    points=np.array([x for x in range(1025) if x<16 or x<64 and x%2==0
                     or x<128 and x%4==0 or x%8==0],dtype="int64")
    u=points[:-1,None];v=points[None,1:]
    i=points[:-1];j=points[1:]
    scale=10**6
    left=f[j-1]*29999*scale//(1280*30000)
    dist=f[np.maximum(0,v-u-1)]*29999*scale//(1280*30000)
    k=left**2//scale
    area=(((u*16384)-1)*i*scale)//(1024*2**24)
    geom=area*left[:,None]//scale*left//scale*dist//scale
    def ratio(a):
        y=Q(1024-a,1024)+Q(1,2**24)
        return min(960000,int(scale*(1-y)*(1+y*(41-10*y)/100)))
    r=np.array([max(0,ratio(int(x))) for x in i],dtype="int64")
    factor=(r[:,None]*lower//scale-150)
    w=(geom+factor*(dist*dist//scale)//scale)//10
    w=np.where((u>0)&(u<i),w,0)
    t=((k[:,None]-k)*7//10+(i-u)*250000//1024)//1000
    widths=j-i
    q=w*widths*widths[:,None]*t
    loss=int(((q*t+999)//1000).sum())
    flow=2*(q.sum(axis=1).cumsum()-q.sum(axis=0).cumsum())
    cut=np.r_[0,flow]
    ix=np.repeat(np.arange(len(i)),widths)
    dx=np.arange(1,1025)-i[ix]
    value=(cut[ix]*widths[ix]+flow[ix]*0+(cut[ix+1]-cut[ix])*dx)*10//(widths[ix]*1024**2)
    answer=R+value,B-Q(loss,10**8*1024**2)
    actual=V.tangent.improve(R,B,f,lower)
    need((answer[0]==actual[0]).all() and answer[1]==actual[1],"row tangent")
    return answer

def check_scores(rows,sel):
    inspect_slack_mesh()
    tables = cut_tables()
    best = slack = None
    empty = gains = tails = switches = fits = special = matrix_terms = 0
    eta = Q(1,2**20)
    need(V.Tail >= (roots(eta,r_num,E)+Q(1,E))/r_exp, "tail")
    with (V.triangle.BASE/("coefficients_plus.csv" if plus else "coefficients.csv")).open(encoding="ascii") as f:
        triangles = [tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    for no,r in enumerate(rows):
        l,m,p,q = map(int,r[:4])
        v = np.array(list(map(int,r[5:])),dtype="int64")
        ci = next(ci for u,ci in SCHEDULE if u>=q)
        V.c = ci
        amp,upper,cf = V.data([l,p],[m,q])
        cf = V.cutshift.improve(cf,amp,q,V.coefs)
        check_cut(tables,cf,amp,m,q)
        R,B = V.gains(amp,cf)
        initial_low=np.maximum((amp**2)*9999*S//(1280**2*10000),S)
        initial_cb,initial_fit=V.select([l,p],[m,q],int(initial_low.sum())//L,ci)
        cmn=initial_cb*1000-(91*(q-l) if initial_fit else 0)
        R,B=check_pairs(R,B,amp,cmn)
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
        coarse = low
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
        loss = Q(1,700)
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

        vec,adj,active=slack_direct(vec,coarse,q,fit,D,ci)
        matrix_terms+=active
        W=vec[V.xx]
        a0=amp[::-1]*(S*2//5)//1280
        a0[:544]=0
        fee=Q(int(a0@((amp**2*S+1280**2-1)//1280**2)),L*S**2)
        vec=vec+a0
        W=vec[V.xx]
        adjust+=adj-fee
        par=refine.coeff(l,q,amp,cb,fit,int(coarse[0]),int(vec[0]),gc)
        cap,c,avg=Q(m,1000),Q(cb,1000),Q(mean,S)
        refined=tail(par,c,avg,cap,Q(int(vec[0]),S),Q(gc,S),eta)
        def cost(k, w=W, g=coeff):
            return ((cb*(k-mean)**2+1000*mean-1)//(1000*mean)
                    + (S-1-w*k)//S + (S-1-g*(k-mean))//S)

        def boundary(z):
            return np.maximum(cost(V.kl*z//1000,W[sel],gc),
                              cost((V.ku*z+999)//1000,W[sel],gc))

        a,b=cost(low),cost(upper)
        if refined is not None:
            special+=1
            a[refine.first]-=bonus(low[refine.first],par)
            b[refine.first]-=bonus(upper[refine.first],par)
        ordinary=np.maximum(a,b)
        window = weighted_sum(ordinary[sel])
        switched = switch_total(boundary(l),boundary(q))
        if switched < window:
            switches += 1
        outer = Q(isum(ordinary)-window+min(switched,window),S*2**31)
        cap, c, avg = Q(m,1000), Q(cb,1000), Q(mean,S)
        rest = (c+Q(gc,S))*avg*eta+c*cap**2*V.Tail/avg
        cp=cap/refine.CAP**2
        rest-=c*cap**2*2*s*roots(cp,r_num,E,s_num)/r_exp/avg
        vv = 2*c+Q(int(vec[0])+gc,S)
        # eta^(-s) = 2^(20*s_num/den).
        if cap and (c*cap)**den * 2**(20*s_num) >= (avg*vv)**den:
            tails += 1
            rest -= vv*cap*(roots(eta,a_num,E)-s*(roots(cp,a_num,E,s_num)+Q(1,E)))/A
        if refined is not None:
            rest=refined
        total=B-loss-outer-rest+adjust
        need(score<=total, ("conditional lower bound",no,float(score),float(total)))

        need(int(score*10**6)==int(r[4]) and score>Q(1,1000), ("score",no))
        if best is None or best[0]>score:
            best = (score,l,m,p,q)
    print("first cell refined",special,"matrix correction",matrix_terms)
    print("cut ratios",len(rows)*(L-1),"entries")
    print("total",len(rows),"empty",empty,"triangle active",fits,
          "gain active",gains,"switch active",switches,"old tail criterion met",tails)
    print("minimum dual integer slack",slack)
    print("minimum conditional bound",float(best[0]),best[1:])


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser()

    plus=False
    exponent = Q(23,100)
    V.prepare(exponent)
    print("b =",V.b)
    s = 2*V.b
    A, r_exp = 1-s, 1-2*s
    s_num, den = s.numerator, s.denominator
    a_num, r_num = den-s_num, den-2*s_num
    need((V.L,V.S,V.P,V.b,V.n0)==(L,S,P,exponent,2**24), "scheme")
    need(V.pivots==[Q(1,L),Q(17,32)], "pivots")
    with (V.BASE/("witness.csv")).open(encoding="ascii") as f:
        rows = list(csv.reader(f))[1:]
    coverage(rows)
    check_bands([floor_power(i) for i in range(L+1)])
    check_scores(rows,check_mesh())
    print("PASS")
