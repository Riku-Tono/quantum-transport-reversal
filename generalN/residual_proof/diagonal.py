"""Interval checks for diagonal.md, using python-flint Arb balls.

Run from this directory with python -X utf8 -B diagonal.py.
"""
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

for parent in Path(__file__).resolve().parents:
    packages = parent / '.codex_math_dependencies'
    if packages.is_dir():
        sys.path.insert(0, str(packages))
        break
from flint import arb as R, ctx

ctx.prec = 112
N, M = 500, 256
pi = R.pi()
log4 = R(4).log()
one = R(1)


def exact(t):
    return R(t.numerator) / t.denominator


def z_at(t):
    return 4 * (pi * t / 2).sin()**2


nodes = [z_at(R(i)/M) for i in range(1, M+1)]
node_logs = [x.log() for x in nodes]


def rmax(z, lam, same=0):
    """Upper geometric-mean bound on the first diagonal of W^{-1}."""
    total = R(0)
    for i, (x, logx) in enumerate(zip(nodes, node_logs), 1):
        if i == same:
            total += logx
        else:
            total += ((x - z) / (logx + lam)).log()
    return (total / M).exp()


def checked_max(*v):
    assert all(x.is_finite() for x in v)
    return max(x.upper() for x in v)


def checked_min(*v):
    assert all(x.is_finite() for x in v)
    return min(x.upper() for x in v)


def w0(z):
    return (z/2 - 1).acos() / (z * (4-z)).sqrt()


def slopes():
    """Check both derivative bounds over [−log(4),20]."""
    step = one / 150
    growth = step.exp()
    ymax = R(20) + log4
    max_rel = max_abs = R(0)
    count = 0
    while count * step < ymax:
        y = count * step
        lam = y - log4
        z = 4 * (-y).exp()
        w = w0(z) if count else one/2
        wd = (1+(2-z)*w)/(4-z) if count else one/3
        w1 = w * (1-z/2) - lam/2
        wd1 = wd * (1-z/2) + z*w/2 - one/2
        v = w1/w if lam < 4 else one
        t = w * (1+v*v) - 2*v*w1
        td = wd * (1+v*v) - 2*v*wd1
        if lam < 4:
            extra = ((1-v)**2/(N-1) + R(2)/(N-1)**3) / z
        else:
            extra = one/N
        # The endpoint energy and derivative obey upper bounds at
        # the left endpoint, then grow by at most exp(step).
        trial_lo = (t-extra).lower()
        top = (growth * (t+extra)).upper()
        td_top = (growth * (td+extra)).upper()
        eps = R('1.34') * checked_min(one/N, z.sqrt())
        r = rmax(z, lam, M if count == 0 else 0)
        bottom = (1/(r+eps)).lower()
        h = (1/(y+step) - 1/((y+step).exp()-1)).lower()
        assert 0 < h < one/2 and trial_lo > 0 and top > bottom > 0
        rel = td_top / trial_lo + (1-h) * (1-bottom/top).sqrt()
        diff = top-bottom
        absolute = td_top + 2*((1-h)*(td_top-h*trial_lo)*diff).sqrt() + (1-2*h)*diff
        max_rel = checked_max(max_rel, rel)
        max_abs = checked_max(max_abs, absolute)
        assert rel < R('.72') and absolute < R('2.5'), (lam, rel, absolute)
        count += 1
    assert count*step > ymax
    print('lambda intervals:', count, 'q prime / q <=', max_rel, 'q prime <=', max_abs)
    # Analytic tail in section 3.
    assert R('3.29')/20 + R('.68')*20*R('-6.5').exp() + R('1.34')*400*R(-10).exp() < R('.22')
    assert 2*R(-10).exp() + R(-10).exp() < R('.001')
    assert (R('1.001').sqrt() + R('.221').sqrt())**2 < R('2.5')


@lru_cache(None)
def endpoint(t):
    z = z_at(exact(t))
    lam = -z.log()
    if t == 1:
        w = h = one / 2
    else:
        w = w0(z)
        y = lam + log4
        h = (y - 1 + z/4) / y**2
    w1 = w * (1-z/2) - lam/2
    q_top = w - w1**2/w
    k = t * M
    r_top = rmax(z, lam, k.numerator if k.denominator == 1 else 0)
    assert q_top > 0 and r_top > 0
    return z, lam, q_top, h, r_top


def bounds(t0, t1):
    z0, lhi, qhi, hlo, _ = endpoint(t0)
    z1, llo, _, _, rhi = endpoint(t1)
    if lhi-llo > R('.12'):
        mid = (t0+t1)/2
        return [checked_max(a, b) for a,b in zip(bounds(t0,mid), bounds(mid,t1))]
    d = (R('1.34') * checked_min(one/N, z1.sqrt()) * qhi).upper()
    assert 0 < d < R('.1')
    b_lo = ((1-one/N)*hlo).lower()
    b_hi = checked_min(R('.72')*(1+d/N)/(1-d), R('2.5')*rhi*(1+d))
    assert b_hi > b_lo
    lam = llo.union(lhi)
    rad = R('1.64').union(R('1.645'))
    r = (1/qhi).union(rhi)
    assert r > 0
    cbox = (1-z1/2-(2-z1/2)/(N+1)).union(1-z0/2)
    e = (-d).union(d)
    vals = []
    for b in (b_lo, b_hi):
        for c in (cbox.lower(), cbox.upper()):
            a = r*((1-e*e)*c + (1-e)**2*(1+c)*b)
            d0 = (c-(1+c)*b) / (r*rad)
            v = a/2 + d0
            za = 2*(1+c)*r*(1-e)
            zb = 2*(1+c)/(r*(1-e)*rad)
            combo_f = (2*(1+c)/(1-e) - R('1.5')*(c-(1+c)*b))/(r*rad) - R('.75')*a
            vals.append([x*x for x in (d0, v, za-2+3*d0-R('.35')*lam,
                                      combo_f-2-R('1.4')*lam, za-2, zb-2-R('1.78')*lam, a)])
    return [checked_max(*col) for col in zip(*vals)]


def integrate():
    s1, s2, s3 = [sum(one/i**k for i in range(1,N+1)) for k in [1,2,3]]
    assert s1 < R('6.8') and s2 > R('1.6429')
    assert s2+one/N < R('1.645') and s3+one/(2*N**2) < R('1.2021')
    assert R(8)*R('1.2021')/R('1.6429') < R('5.856')
    k = 4*N
    cuts = sorted([Q(i,k) for i in range(1,k+1)] + [Q(1,k*2**j) for j in range(1,16)])
    delta = exact(cuts[0])
    y = 2*(2/delta).log()+2
    assert 49*delta*(y*y+4*y+8) < R('.002')
    totals = [R('.002')]*7
    for x,y in zip(cuts,cuts[1:]):
        t0 = max(x/4, x-Q(1,N))
        if x > Q(1,N):
            t0 = max(t0, x/2)
        t1 = min(y+Q(1,N), Q(1))
        vals = bounds(t0, t1)
        totals = [s+v*exact(y-x) for s,v in zip(totals,vals)]
    for name, value, cap in zip(('d', 'v', 'e+3d', 'f-1.5v', 'e', 'f', 'a'),
                                totals, ('.695', '1.30', '5.30', '2.49', '1.43', '.65', '2.27')):
        print(name, value)
        assert value < R(cap)
    # Trace shifts.  <C,C>/n <= 3.29, <C,d>/n >= .983, <C,v>/n >= 1.482.
    # <C,f>/n <= 5.856.
    assert R('.695') - R('.60')*R('.983')+R('.30')**2*R('3.29') < R('.405')
    assert R('1.30') - R('.90')*R('1.482')+R('.45')**2*R('3.29') < R('.634')
    assert R('5.30') - R('1.10')*3*R('.983')+(R('.90')**2-R('.35')**2)*R('3.29') < R('4.32')
    assert R('2.49') + R('.59')*(R('5.856')-R('1.5')*R('1.482')) - (R('1.4')**2-R('1.105')**2)*R('3.25') < R('2.24')


if __name__ == '__main__':
    slopes()
    integrate()
