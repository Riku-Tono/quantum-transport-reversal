"""Improvement to the cut loss A_i. See shift.md for the proof.
Bounds are computed with integers and fractions. T is the scale for
dimensionless multipliers and P the scale for upper bounds on A_i/x_i.
"""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np

T = 10**6
EXTRA = Q(6,25)


def require(cond, message):
    if not cond:
        raise ArithmeticError(message)


def ceil(x, y=1):
    return -((-x)//y)


@lru_cache(None)
def down(x, exponent):
    """A lower bound on x**exponent, with error < 10**-14."""
    D = 10**14
    if exponent < 0:
        return down(1/x, -exponent)
    p, q = exponent.numerator, exponent.denominator
    u = x.numerator**p * D**q
    v = x.denominator**p
    z = int(float(x)**float(exponent)*D)
    while z**q*v > u:
        z -= 1
    while (z+1)**q*v <= u:
        z += 1
    return Q(z,D)


def up(x, exponent):
    return down(x,exponent)+Q(1,10**14)


def prepare(exponent, mesh, amplitude, scale, pivot_scale, n_min, Y):
    global L, F, P, Z, s, alpha, beta_cap, base, bend, back, taper, correction, Y2
    L,F,P,Z,Y2 = mesh, amplitude, scale, pivot_scale, Y
    beta_cap = Q(13,20)
    h = Q(1,n_min)
    delta = Q(1,L)
    d = Q(1,2)
    s = 2*exponent
    alpha = a = 1-s
    r = 1-2*s
    K = s*s/(a*r)
    require(0<s<Q(1,2) and r<a and d+h<=Y<=1, "shift exponents")
    require(L%2==0 and 16<=L<=8192 and 0<h<delta, "shift mesh")
    require(0<F<=10000 and 0<Z<=10000 and 0<P<=10**9, "shift scales")

    # Profile-independent inequalities used in the proof.
    lam_min = Q(19,20)
    require(1-down(1-d,a) <= a*(d+d*d/3), "suffix")
    require(lam_min*(1-a-a*s/2) >= (1-beta_cap)*up(d,s), "increasing branch")
    require(lam_min*down(d,-s)>=1, "falling branch")
    require(s*up(d-h,-1-s)<2, "one jump")
    c0 = a/2*(s/(2-s)+Q(1,2)) + a*s*s/6*(1/(3-s)+1/(1+2*s))
    c1 = a/4*up(d,-2*s)
    c2 = a*s*s/(6*(1+2*s))*up(d,-1-2*s)
    d0 = 1/(2-s)
    d1 = down(d,-s)/2
    require(c0<=EXTRA and c1<=beta_cap*d1, "coefficients")
    require(a*d0*up(d,s)+2*c2*up(d,2-r) <= lam_min*r*(K+c0), "decreasing ratio")
    require(a*d0*down(delta,-s) >= up(d,-s)/2, "first interval")

    # Entries X,Y,Zeta from shift.md, at left endpoints (i-1)/L.
    grid = [Q(i,L) for i in range(L//2)]
    base = np.array([P*s*(down(d,r)/r-up(x,r)*(1/r-1/a))//1
                     for x in grid], dtype=np.int64)
    bend = np.array([P*(c0*down(x,r)-c1*x-c2*x*x)//1
                     for x in grid], dtype=np.int64)
    back = np.array([ceil(P*(d0*up(x,a)-d1*x)) for x in grid], dtype=np.int64)
    taper = np.array([T*(1-((x+delta)/d)**6)//1 for x in grid], dtype=np.int64)
    correction = ceil(P*(up(h,a)+h))
    for vec in (base,bend,back):
        require(max(abs(int(v)) for v in vec)<=6*P, "shift array")
    require(taper.min()>=0 and taper.max()<=T and taper[-1]==0, "cutoff")


@lru_cache(None)
def numerator_cap(u, s, Y):
    if u < up(Y,s):
        return T
    return ceil(T*max(Q(19,20),u/(1-s+s*down(u,1/s))))


def improve(cf, amp, hi2, coefs):
    """Return an improved upper array for A_i/x_i. Call before gains()."""
    u = Q(int(hi2),Z)
    lam = numerator_cap(u,s,Y2)
    # rho >= A. One uniform shift per factor, as in the main code.
    A = Q(int(amp@amp)*9999, 10000*F**2*L)
    beta = min(T,ceil(T*max(beta_cap,Q(10,9)/A)))
    require(0<=u<=1 and 0<lam<=T and 0<beta<=T, "multipliers")
    bound, points, pad = coefs
    require(pad==0 and len(bound)==L and points[1][1]>=L//2, "cut data")
    tail = points[1][0]
    require(0<=tail<=10*P and min(bound)>=0 and max(bound)<=10*P, "power bounds")
    m = L//2
    baseline = ceil(bound[:m]*int(hi2)+tail*(Z-int(hi2)),Z)
    discount = ((T-lam)*base+lam*bend-beta*back)//T
    shifted = baseline - discount*int(hi2)//Z + correction
    # Both bounds work on the two cells adjacent to the knot.
    out = cf.copy()
    gap = np.maximum(0,out[:m]-shifted)
    out[:m] -= (gap*taper)//T
    require(out.min()>=0 and (out<=cf).all(), "shift sign")
    return out


if __name__=="__main__":
    b=Q(23,100)
    prepare(b,1024,1280,10**9,1000,2**24,Q(17,32))
    print("b",b,"grid",L,"rounding reserve / P",correction)
    print("arrays",[(int(v.min()),int(v.max())) for v in (base,bend,back,taper)])
    print("caps x 1e6",[(i,numerator_cap(Q(i,1000),s,Y2)) for i in (755,800,825,850,875,900,950,1000)])
    print("PASS shift constants")
