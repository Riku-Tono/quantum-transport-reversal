"""Audit the short-range coefficients over every box in witness226.csv.

Recompute the moment bounds from their closed forms, verify all power
intervals by integer inequalities, and combine the quadratic support
lines before rounding. This check shares the witness and the reference
choice of box envelopes with verify.py. See README.md for the proof.
"""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
import verify as main
import refine as bonus

L, S, F, T, Z, N, R = 1024, 10**5, 1280, 10**6, 1000, 2**24, 10**8
Y = Q(17,32)
cuts = [Q(1,d) for d in (1024,512,128,32,16)]


def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


@lru_cache(None)
def power(q,e):
    """Verify both integer powers around a denominator-10^12 bracket."""
    D = 10**12
    if e<0:
        q,e = 1/q,-e
    m,n = e.numerator,e.denominator
    low = q.numerator**m * D**n
    high = q.denominator**m
    v = int(float(q)**float(e)*D)
    while (v+1)**n*high<=low:
        v+=1
    while v**n*high>low:
        v-=1
    check(v**n*high<=low<(v+1)**n*high,("root",q,e))
    return Q(v,D),Q(v+1,D)


def integer_power_bounds(q,e,l,u,d):
    """Check l/d <= q**e <= u/d without a root extraction."""
    if e<0:
        q,e = 1/q,-e
    m,n = e.numerator,e.denominator
    check(l>=0 and l**n*q.denominator**m<=d**n*q.numerator**m<=u**n*q.denominator**m,
          ("power interval",q,e,l,u,d))


def check_mesh():
    check(main.b==s/2 and main.n0==N and list(bonus.first)==list(range(10*2048,20*2048)),
          "exponent or first coarse cell")
    for i,v in enumerate(main.lofac.tolist(),1):
        integer_power_bounds(Q(i,L),-s,v,v+1,R)
    data = list(zip(*[x.tolist() for x in
                    (bonus.dmin,bonus.dmax,bonus.dcap,bonus.dweight)],strict=True))
    check(len(data)==12*64,"distance partition")
    spans=[]
    for i,(lw,uw,cap,size) in enumerate(data):
        j = i%64+64
        q = 2**(i//64+11)
        x,y = Q(j,q),Q(j+1,q)
        integer_power_bounds(max(y,Q(1,L)),-s,lw,lw+1,T)
        integer_power_bounds(x,-s,uw-1,uw,T)
        integer_power_bounds(y,a,(cap-2)*a.numerator,cap*a.numerator,T*a.denominator)
        check(size==N//q-1 and size>=0,"covered distance")
        spans.append((x,y))
    spans.sort()
    check(spans[0][0]==Q(1,2**16) and spans[-1][1]==Q(1,16)
          and all(u[1]==v[0] for u,v in zip(spans,spans[1:])),"bands")
    # Pure upper bounds used for G_d, degree, and row discount in the proof.
    X = Q(5,32)
    psi = ((power(Y,1+a)[1]-power(X,1+a)[0])/(1+a)
           -X*(power(Y,a)[0]-power(X,a)[1])/a)/2
    check(1/(2*a)<1-Q(1,32) and psi<Q(65,1000),"short distances")
    print("checked coarse powers",L,"distance bands",len(data))
    return data


@lru_cache(None)
def moment_check(q):
    caps=bonus.caps(q)
    if caps is None:
        return None
    u = Q(q,Z)
    check(u**s.denominator>=Y**s.numerator,"feasible pivot")
    mass,mom,d0,K=caps
    # Since c=z^(-s), the two truncated power integrals simplify.
    z = Y*power(u,-1/s)[0]
    c = u*power(Y,-s)[0]
    def moment(j):
        # j times the integral of x^(j-1) U(x).
        return (j - s*c*(max(Y,z)**j-Y**j))/(j-s)
    check(mass>=moment(1) and mom>=moment(2)+2*mass/N,("moments",q))
    rates = [1/(mass+u*power(t,a)[1]/a) for t in cuts]
    check(1/rates[0]==d0 and all(w>v>0 for w,v in zip(rates,rates[1:])),"degree")
    # Expanded telescoping sum over the five thresholds. The code uses
    # an upper bound on k at each threshold, even if it is off-grid.
    end = [u*power(t,-s)[1] for t in cuts]
    telescope = rates[0]*end[0] + sum(v*(y-x) for v,x,y in zip(rates[1:],end,end[1:]))
    check(K*rates[0]>=telescope,("threshold sum",q))
    check((mass*T).denominator==(mom*T).denominator==1,"moment scales")
    return rates[0],K,int(mass*T),int(mom*T)


@lru_cache(None)
def amp_bound(j,k):
    # Build each of the two lower amplitude envelopes independently.
    f=main.lofac.tolist()
    return tuple(isqrt(min(v,f[j-1])*k*F**2//(R*Z)) for v in f)


@lru_cache(None)
def weights(l,p):
    amp = tuple(max(F,u,v) for u,v in zip(amp_bound(1,l),amp_bound(544,p)))
    mean = sum(max(S,k*k*(S*9999)//(10000*F*F)) for k in amp)//L
    total = sum((j-2)*amp[j]**2 for j in range(64,L))
    return amp,mean,Q(total,L*L*F*F)


@lru_cache(None)
def supports(l,q,c,fit,mass,mom):
    clow = c*1000-(65*(q-l) if fit else 0)
    check(500000<=clow<=610000,"short row coefficient")
    ac=bc=count=0
    for lower,upper,cap,size in grid:
        w = lower*l//Z
        d = mass+(cap*q+Z-1)//Z
        X = (q*upper+Z-1)//Z
        # Reconstruct the nonnegative multiplier in the verifier and
        # certify it directly by squaring, without a rounded square root.
        r = max(0,(clow*w-mom*(isqrt(T*w)+1))//T)
        v = (r*T//d)*T//d
        if not v or X>=120*T:
            continue
        diff = clow*w*T-v*d*d
        check(diff>=0 and diff*diff>=mom*mom*w*T**3,"quadratic multiplier")
        # Work over one common denominator; no rounding per band.
        # y=1/k, X/T bounds k_d. Tangency at y=1/120 gives p-q*y.
        ac += size*v*((120*T)**2-X*X)
        bc += size*v*2*X*(120*T-X)
        count += 1
    return ac,bc,count


def audit():
    path=main.BASE/("witness_plus.csv" if plus else "witness226.csv")
    with path.open(encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    check(rows,"empty file")
    used=quad=nominal=0
    worst=None
    for row in rows:
        l,p,q = (int(row[key]) for key in ("lo1","lo2","hi2"))
        m = int(row["hi1"])
        amp,mean,wt = weights(l,p)
        low0 = max(S,amp[0]**2*(S*9999)//(10000*F*F))
        cref=next(c for y,c in main.schedule if y>=q)
        cb,fit=main.select([l,p],[m,q],mean,cref)
        supplied=main.data([l,p],[m,q])[0]
        check(tuple(supplied.tolist())==amp,"amplitude")
        result = bonus.coeff(l,q,supplied,cb,fit,low0,0,0)
        if result is None:
            continue
        kap,threshold,first,zeta,eta=result
        rate,K,mass,mom = moment_check(q)
        check(0<Q(kap,T)<=2*Q(9997,10000)*wt*rate,"linear weight")
        check(Q(threshold,S)+Q(49*T,100*kap)>=K and 0<=threshold<=low0,
              "linear threshold")
        check(first*F>=amp[0]*S and low0>=4*S,"amplitude threshold")
        ac,bc,count = supports(l,q,cb,fit,mass,mom)
        check(zeta*N*(120*T)**2<=ac,"quadratic intercept")
        check(eta*N*120*T**2>=bc,"quadratic slope")
        check(zeta>=0 and eta>=0,"coefficient signs")
        curvature=2*(Q(cb*S,1000*mean)-Q(zeta,T))-Q(kap,2*T)
        check(curvature>0,"convexity on k>=4")
        worst=curvature if worst is None else min(worst,curvature)
        used+=1
        nominal+=len(grid)
        quad+=count
    check(used>0 and quad>0,"no improvements")
    print("boxes",len(rows),"coeff sets before tail check",used)
    print("bands across boxes",nominal,"positive supports",quad)
    print("minimum curvature margin",float(worst))
    print("PASS short-range coefficient audit")


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plus",action="store_true")
    plus=parser.parse_args().plus
    s=Q(62,137) if plus else Q(113,250)
    a=1-s
    main.prepare(s/2)
    print("b =",main.b)
    grid=check_mesh()
    audit()
