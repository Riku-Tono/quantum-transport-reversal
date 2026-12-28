"""Rigorous enclosures for the continuum coefficient via a residual bound."""
import sys
from pathlib import Path
from functools import lru_cache

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / '.codex_math_dependencies'))
from flint import arb as A, arb_poly as P, fmpq as Q, arb_mat, ctx

N = 190  # number of terms in each hypergeometric expansion


def beta(p, q):
    return A(p).gamma() * A(q).gamma() * A(p + q).rgamma()


class Series:
    """z = 2x in [0,1]. Sum z^a d[a](z) with error <= e z^order."""
    def __init__(self, d=None, e=0, order=0):
        self.d = d or {}
        self.e = A(e)
        self.order = order

    def __add__(self, other):
        d = self.d.copy()
        for a, p in other.d.items():
            d[a] = d[a] + p if a in d else p
        return Series(d, self.e+other.e, min(self.order, other.order))

    def __sub__(self, other):
        return self + (-1)*other

    def norm(self):
        return sum((abs(c) for p in self.d.values() for c in p), A(0))

    def __rmul__(self, scalar):
        return Series({a:p*scalar for a,p in self.d.items()}, self.e*abs(scalar), self.order)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return self.__rmul__(other)
        d = {}
        for a,p in self.d.items():
            for b,t in other.d.items():
                c = a+b
                u = p*t
                if c >= 1:
                    c -= 1
                    u = u.left_shift(1)
                d[c] = d[c]+u if c in d else u
        e = self.e * (other.norm() + other.e) + other.e*self.norm()
        return Series(d, e, self.order + other.order)

    def int(self):
        if self.order <= -1:
            raise ValueError('nonintegrable bound')
        total = A(0)
        for a,p in self.d.items():
            c = A(1+a)
            total += sum(h/(c+k) for k,h in enumerate(p))
        return (total + A(0, self.e/A(1+self.order)))/2

    def value(self, z):
        # Fitting only. The verification integrates the full enclosures instead.
        return sum(p(z) * z**A(a) for a,p in self.d.items())


@lru_cache(None)
def expand(p, u, v, w):
    """Series of x^p 2F1(u,v;w;x)."""
    # For k>=N each term ratio <= 1/2 * (1+1/10)^2/(1-1/10) < 3/4.
    if not (10*max(abs(u), abs(v), abs(w)) <= N and p+N >= 0):
        raise ValueError("increase N")
    h = A(2)**A(-p)
    terms = []
    U,V,W = A(u),A(v),A(w)
    for k in range(N):
        terms.append(h)
        h = h*(U+k)*(V+k)/((W+k)*(2*k+2))
        if h.is_zero():
            break
    shift = max(int(Q(p).floor()),0)
    return Series({p-shift:P(terms).left_shift(shift)},4*abs(h),min(p,0))


def mon(p, q=0):
    return expand(p, -q, 1, 1)


def conv(p, q, t):
    """T_t[x^p (1-x)^q] on the left half. Nonresonant exponents."""
    a = 1+p-t
    if Q(a).denominator == 1:
        raise ValueError("resonant exponent")
    return (beta(a, 1+q)*expand(0, t, -a-q, 1-a)
            + (beta(1+p,1-t)+beta(-a,1-t))*expand(a, 1+p, -q, 1+a))


def edge(l, p, q):
    return (p,q) if l==0 else (q,p)


def assemble(data, fn):
    out = Series()
    for c,p,q in data:
        out += c*fn(p,q)
    return out


def fit(s, J, D):
    r = 1-s
    trial = [(k,0) for k in range(1,D+1)]
    for j in range(1,J+1):
        trial += [(j*r-1+k,0) for k in range(int(j==1),D+1)]
        trial += [(0,j*r+1+k) for k in range(D)]
    base = (-s,0)
    c0 = -A(r)**2
    # Overdetermined collocation, used only to select a trial function.
    M = 3*len(trial)
    nodes = [(A(k+1)/M)**10 for k in range(M)]
    mat, rhs = [], []
    for l in (0,1):
        def L(p,q):
            i,j = edge(l,p,q)
            return (mon(i+r,j)+mon(i,j+r))*A(1/r) - conv(i,j,s)
        F = mon(0) - A(r)*mon(*edge(l,-s,0)) - c0*L(*base)
        columns = [L(*v) for v in trial]
        for z in nodes:
            weight = z**A("0.45")
            mat.append([weight*f.value(z) for f in columns])
            rhs.append([weight*F.value(z)])
    B = arb_mat(mat).mid()
    Bt = B.transpose()
    X = (Bt*B).solve(Bt*arb_mat(rhs).mid(),algorithm='approx')
    return [(c0,*base)] + [(h.mid(),*pq) for h,pq in zip(X.entries(),trial)]


def certify(b, J=3, D=3, verbose=False):
    if not isinstance(b, Q) or not 0 < b < Q(1,4):
        raise ValueError('expected an exact rational beta in (0,1/4)')
    s = 2*b
    r, q = 1-s,1-b
    f = fit(s, J, D)
    f1 = sum(c for c,p,h in f if h==0)
    R1 = sum(c*(A(1/r if h==0 else 0)-beta(1+p,1+h-s)) for c,p,h in f) - A(s)
    R2, F1, F2, F3 = [A(0)]*4
    for l in (0,1):
        def w(p,h=0):
            return mon(*edge(l,p,h))
        def T(p,h,t):
            return conv(*edge(l,p,h),t)
        phi = assemble(f,w)
        rho = assemble(f,lambda p,h:w(h,p))
        err = ((w(r)+w(0,r))*A(1/r)*phi - assemble(f,lambda p,h:T(p,h,s))
               - w(0) + A(r)*w(-s))
        R2 += (err*err).int()
        F1 += (w(q,-b)*(f1*w(0)-phi)).int()/A(q)
        H = T(q,0,b)
        def E(v, rev):
            V = assemble(f, lambda p,h:T(q+h,p,b) if rev else T(q+p,h,b))
            return (w(q)*v*(H*v-V)).int()
        F2 += 2*(E(phi,False)-E(rho,True))/A(q)
        F3 += (w(-b)*(2*phi-rho)*(w(1)*T(-b,0,b) - H)).int()
    K = 2*A(r)*(F1 + F3 + A(r)*beta(q+1,q)) + F2
    eps = abs(R2).abs_upper().sqrt()
    root = A(1-2*s).sqrt()
    h = 1/(A(q)*A(r).sqrt())
    d1 = A(r)*(abs(R1)+eps/root)*beta(q+1,q)/A(q) + eps*h
    d2 = 2*eps*(2*A(s)/root+eps)/A(q)
    d3 = 3*eps*h
    error = 2*A(r)*(d1+d3) + d2
    if not (K.is_finite() and error.is_finite()):
        raise ArithmeticError('nonfinite enclosure')
    if verbose:
        print("beta", b, "basis", len(f), "eps", eps.str(5), "R1", R1.str(5))
        print("Ktrial",K.str(14), "K", (K+A(0,error)).str(14))
    return K + A(0,error)


def panel(lo, hi, derivative=False):
    # b=c+h*t, -1<=t<=1. All endpoints in thousandths.
    c, h = Q(lo+hi,2000), Q(hi-lo,2000)
    if c-4*h < Q(-45,1000) or c+4*h > Q(245,1000) or h>Q(15,1000):
        raise ValueError('circle outside strip')
    m = 10
    xs = [Q(2*i+1-m,m) for i in range(m)]
    omega = P.from_roots([A(t) for t in xs])
    domega = omega.derivative()
    mid = P()
    errors = []
    for t in xs:
        level = 3 if derivative else 2
        y = certify(c+h*t,level,level)
        expand.cache_clear()
        L = P.from_roots([A(u) for u in xs if u!=t]) * (1/domega(A(t)))
        mid += L*y.mid()
        errors.append((L.derivative() if derivative else L,y.rad()))
    ran = None
    if derivative:
        mid = mid.derivative()
    # Evaluate the interpolant, node errors and analytic remainder on intervals.
    for i in range(256):
        z = A(Q(i-128,128)).union(A(Q(i-127,128)))
        rem = A(1200*4)/3**(m+1)
        if derivative:
            rem *= abs(domega(z))+abs(omega(z))/3
        else:
            rem *= abs(omega(z))
        e = rem + sum(abs(L(z))*rad for L,rad in errors)
        v = mid(z)+A(0,e)
        if derivative:
            v /= A(h)
        ran = v if ran is None else ran.union(v)
    print(lo,hi, "K'" if derivative else "K", ran.lower().str(6),ran.upper().str(6),flush=True)
    return ran


if __name__ == "__main__":
    print("Endpoint units 0.001, then quantity, lower and upper bounds.")
    ctx.dps = 70
    N = 145
    bounds = [0,30,60,90,120,150,170,190,210,220,230]
    for a,b in zip(bounds,bounds[1:]):
        val = panel(a,b,a==220)
        if not (val < -28 if a==220 else val > A('0.54')):
            raise ArithmeticError('panel estimate failed')
    ctx.dps = 95
    N = 190
    for c in (2298032773285294,2298032773285295,2298033000000000):
        y = certify(Q(c,10**16),4,4,True)
        expand.cache_clear()
        if not (y > 0 if c==2298032773285294 else y < 0):
            raise ArithmeticError('pointwise sign failed')
        if c==2298033000000000 and not A('-1.914e-6') < y < A('-1.913e-6'):
            raise ArithmeticError('rounded input check failed')
    print('PASS')
