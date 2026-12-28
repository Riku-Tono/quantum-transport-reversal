"""Interval certificate for the small-gradient bound.  Python 3 and python-flint."""
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    packages = parent / '.codex_math_dependencies'
    if packages.is_dir():
        sys.path.insert(0, str(packages))
        break
from flint import arb as R, ctx

ctx.prec = 256
N, M, K = 3516, 128, 4096
pi = R.pi()
one = R(1)
log4 = R(4).log()
tau, w, u = R('6.75'), R(6), R(19)
norm_factor = R('2.235')
Rbox = R('1.6446').union(R('1.645'))
cf, cv, cd = R('1.778'), R('.45'), R('.30')


def exact(t):
    return R(t.numerator) / t.denominator


def upper_max(*v):
    assert all(x.is_finite() for x in v)
    return max(x.upper() for x in v)


# Jensen upper sums for log((x-z)/(log x-log z)).
sin_nodes = [(pi*i/M).sin() for i in range(M+1)]
nodes = [2 - 2*M*(b-a)/pi for a,b in zip(sin_nodes, sin_nodes[1:])]
logs = [x.log() for x in nodes]


def rmax(z, lam):
    return (sum(((x-z)/(logx+lam)).log() for x, logx in zip(nodes, logs))/M).exp()


def trial(z, lam, last=False):
    # Minimum energy over polynomials of degree 8 with constant term one.
    a = one/2 if last else (z/2-1).acos()/(z*(4-z)).sqrt()
    coeffs = [a, (1-z/2)*a-lam/2]
    for j in range(1,8):
        coeffs.append(one/j + (2-z)*coeffs[-1] - coeffs[-2])
    p = [one]
    energy = a
    for j in range(1,9):
        cross = sum(b*coeffs[j-i] for i,b in enumerate(p))
        h = cross / energy
        p = [x-h*y for x,y in zip(p+[R(0)],[R(0)]+p[::-1])]
        energy *= 1-h*h
        assert energy > 0
    return energy


@lru_cache(None)
def endpoint(t):
    z = 4*(pi*exact(t)/2).sin()**2 if t < 1 else R(4)
    lam = -z.log()
    y = lam+log4
    h = (y-1+z/4)/(y*y) if t<1 else one/2
    qhi = trial(z,lam,t==1)
    rhi = rmax(z,lam)
    assert qhi > 0 and rhi > 0 and h > 0
    return z,lam,qhi,rhi,h


def diagonal(a,d,e,f,lam):
    v = a/2 + d - cv*lam
    D = d - cd*lam
    return (
        ((f-w*v)**2 + (norm_factor-1)*f*f + tau*tau*d*d)/(4*w)
        + ((e+u*D)**2 + (norm_factor-1)*e*e + tau*tau*a*a)/(8*u)
        + R('2.4')*d + R('.9')*(lam*a-1) + R('1.1')*(lam*d-1)
    )


def bound(t0,t1):
    z0,lhi,qhi,_,hlo = endpoint(t0)
    z1,llo,_,rhi,_ = endpoint(t1)
    if lhi-llo > R('.06'):
        mid=(t0+t1)/2
        return upper_max(bound(t0,mid), bound(mid,t1))
    delta = (R('1.34') * min((one/N).upper(),z1.sqrt().upper()) * qhi).upper()
    assert 0 < delta < R('.1')
    bmin = ((1-one/N)*hlo).lower()
    bmax = min((R('.72')*(1+delta/N)/(1-delta)).upper(),(R('2.5')*rhi*(1+delta)).upper())
    assert bmax>bmin
    lam = llo.union(lhi)
    r = (1/qhi).union(rhi)
    cmin = (1-z1/2-(2-z1/2)/(N+1)).lower()
    cmax = (1-z0/2).upper()
    eps = (-delta).union(delta)
    vals=[]
    for b in (bmin,bmax):
        for c in (cmin,cmax):
            a = r*((1-eps*eps)*c+(1-eps)**2*(1+c)*b)
            d = (c-(1+c)*b)/(r*Rbox)
            e = 2*(1+c)*r*(1-eps)-2
            f = 2*(1+c)/(r*(1-eps)*Rbox)-2-cf*lam
            vals.append(diagonal(a,d,e,f,lam))
    return upper_max(*vals)


def integrate():
    mesh = sorted([Q(j,K) for j in range(1,K+1)] + [Q(1,K*2**j) for j in range(1,21)])
    tail = exact(mesh[0])
    y = 2*(2/tail).log()+2
    total = 100*tail*(y*y+4*y+8)
    for x,y in zip(mesh,mesh[1:]):
        lo = max(x/4, x-Q(1,N))
        if x>Q(1,N):
            lo=max(lo,x/2)
        hi = min(y+Q(1,N),Q(1))
        total += bound(lo,hi)*exact(y-x)
    return total


def check_constants():
    n = R(N)
    h = sum(one/j for j in range(1,N+1))
    r = sum(one/(j*j) for j in range(1,N+1))
    assert h < R('8.75') and r > R('1.6446')
    assert r+1/n < R('1.645')
    assert 1+pi*pi/8 < norm_factor
    assert (R('2.56').sqrt()*n+2)/(n-1) < 2
    assert R('1.45').sqrt()+(2+cf*R('3.29').sqrt())/n < 2

    # Cauchy-Schwarz in the complement of the position weight.
    assert 1-2*h/(n*r) > R('.996') and 1-1/n > R('.996')
    assert one/3 + R('1.55')/(3*(6*n).sqrt()) < R('.337')
    assert R('3.29')*(2+1/(n*n))/3 < R('2.194')
    loss = (R('.996')-R('.337'))**2/R('2.194')
    for eps, cap, sq, saving in ((-1,'1.55','2.373','.154'),(1,'.88','.774','.183')):
        v = R(cap)
        assert R(sq)<v*v
        y = R(2).sqrt()/(n+eps)*(one/2+(1+eps)/(2*r)+(n/8).sqrt()*v)
        k = n/(n-1) if eps==-1 else one
        assert loss-((k*v+y)**2-v*v) > R(saving)

    # Off-diagonals in the C-eigenbasis.
    le,lf,vb,vd = map(R,('.764','.321','.050','.025'))
    assert (n/(n-1))**2*(R('.752')+R('.076')*500/n) < le
    assert R('.294')+R('.183')*500/n < lf
    assert R(4).cosh() < R('27.4')
    coef = R('6.6')**2
    assert R('.752')/16 + (2+(coef-4)*R('1.645')/16)/n < vb
    assert R('.294')/16 + coef*R('.51')/n < vd
    assert (1+(2*h/(n*r))**2)/2 < R('.51')

    # Source and trace corrections, and all terms outside the integral.
    adj = (
        w/4*(vd+vb/4) + u/8*vd
        + (norm_factor*lf+tau**2*(vd-R('.183')))/(4*w)
        + (norm_factor*le+tau**2*(vb-R('.154')))/(8*u)
        + (lf*vb).sqrt()/4 + norm_factor*vd + 1/n
        + R('.9')/n + R('1.1')*2*h/(n*r)
    )
    print('terms outside diagonal integral',adj)
    assert adj < R('-.082')


def check_coverage():
    # Re-evaluate the lower bound used by the earlier corollary.
    h, r, s = R(0), R(0), R(0)
    for j in range(1,N+1):
        s += h/(j*j)
        h += one/j
        r += one/(j*j)
    low = 2*s*(3-4*h/(N*r))/(r+2*one/(2*N+1))**2
    print('m_1 lower bound',low)
    assert low > R('2.6539')
    assert R('2.6539') - (R('2.711')-R('.082')) > R('.024')
    for m, rate in [(4095,'.00064'), (8191,'.00062'), (12272,'.00055')]:
        assert m*R(rate) < tau
    assert 12273*R('.00055') > tau


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check_constants()
    check_coverage()
    diag = integrate()
    print("diagonal integral",diag)
    assert diag < R('2.711')
    print("PASS: n >= 3516, 0 < an <= 6.75, Delta F / a > .024")

