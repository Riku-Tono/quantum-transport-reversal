"""Certified limiting norms and mixed products. Needs python-flint."""
from pathlib import Path
import sys
for parent in Path(__file__).resolve().parents:
    p = parent / '.codex_math_dependencies'
    if p.is_dir():
        sys.path.insert(0, str(p))
        break

from flint import arb as A, acb as C, ctx
from functools import lru_cache
ctx.prec = 96
one = A(1)
pi = A.pi()
R = pi**2 / 6
alpha = 1 / (2*R)
J = 40
tail = one / 2**J


@lru_cache(None)
def node(t):
    # t is dyadic and is converted exactly.
    u = A(t)
    assert u.is_exact() and 0 < u <= 1
    theta = pi * u
    sn = (theta/2).sin()
    cs = (theta/2).cos()
    cl = C(0, theta).exp().polylog(2).imag
    return theta.cos(), -2*(2*sn).log(), cs/sn, cl


def grid(m):
    for j in reversed(range(1, J+1)):
        count = max(1,m >> ((j-1)//2))
        for k in range(count):
            yield (1+k/count)/2**j
    yield 1.


def pieces(m):
    nodes = list(grid(m))
    assert nodes[0] == 2.**(-J) and nodes[-1] == 1.
    return list(zip(nodes,nodes[1:]))


def prepare(m):
    cells = []
    err = A(0)
    for a,b in pieces(m):
        c0,l0,cot0,s0 = node(a)
        c1,l1,cot1,s1 = node(b)
        w = A(b) - A(a)
        mean = 2*(s1-s0)/(pi*w)
        cells.append((w,mean))
        err += w*(l0-l1)**2/32
    print('inner bins',len(cells),'Taylor error',err)
    return cells,err


def integrate(t,cells,err):
    lam = node(t)[1]
    qlog,h = A(0),A(0)
    for w,mean in cells:
        d = lam-mean
        if d.contains(0):
            assert abs(d) < A('1e-12')
            qlog += w*A(0,'1e-12')
            h += w*A('.5','1e-12')
        else:
            e = d.expm1()
            qlog += w*((d/e).log()+d)
            h += w*(1/d-1/e)
    # Inner omitted interval and quadrature error.
    radius = err + tail*(2*J + 4)
    return (qlog+A(0,radius.upper())).exp(), h+A(0,(err+tail).upper())


def main(m=64,k=4096):
    cells,err = prepare(m)
    # Common bound 12*(1+log(1/t))^2 on every expression on 0<t<tail.
    u = 1+J*A(2).log()
    exterior = 144*tail*(u**4+4*u**3+12*u**2+24*u+24)
    intervals = pieces(k)
    print('outer bins',len(intervals),'tail',exterior)
    sums = [exterior]*7
    extra = [4*exterior]*7
    moments = [A(0,(8*exterior).upper()) for _ in range(6)]
    qa,ha=integrate(intervals[0][0],cells,err)
    for a,b in intervals:
        qb,hb=integrate(b,cells,err)
        c0,l0,cot0,s0 = node(a)
        c1,l1,cot1,s1 = node(b)
        q,h = qa.union(qb),ha.union(hb)
        qa,ha = qb,hb
        c,lam,cot = c0.union(c1),l0.union(l1),cot0.union(cot1)
        ds = (A(b)-A(a))*pi/2
        cl = s0.union(s1) if l1>0 or l0<0 else s0+ds*A('.5','.5')*lam
        S = 2*alpha*cot*cl
        Kb,Kd = (1+c)/q,(1+c)*q/R
        Vb,Vd = (c+(1+c)*h)/q, (c-(1+c)*h)*q/R
        vals = (S-Kb,S-Kd,3*S/2-Kd-Kb/2,Vb-alpha*lam,Vd-alpha*lam,
                Vb/2+Vd-3*alpha*lam/2,2*S-alpha*lam**2)
        for i,v in enumerate(vals):
            sums[i] += (A(b)-A(a))*abs(v).upper()**2
        db,dd,_,yb,yd,yv,raw=vals
        q0=raw-1
        e,f=q0-2*db,q0-2*dd
        e1,f1=2*Kb-2,2*Kd-2-A('1.778')*lam
        for i,v in enumerate([e,f,q0,e1,f1,Vb,Vd]):
            extra[i]+=(A(b)-A(a))*abs(v).upper()**2
        for i,v in enumerate([dd*yd,q0*(yv-yd/2),f*yv-e*yd/2,q0*db,q0*dd,f1*yv-e1*yd/2]):
            moments[i]+=(A(b)-A(a))*v
    for name,s,limit in zip(('S-Kb','S-Kd','combo K','Vb','Vd','combo V','Q'),sums,
                            ('1.33','.55','.38','1.18','.22','.49','2.5')):
        print(name,s.sqrt(),limit,s.sqrt()<A(limit))
    assert all(s.sqrt()<A(lim) for s,lim in zip(sums,('1.33','.55','.38','1.18','.22','.49','2.5')))
    print("e,f,q0,e1,f1,Vb,Vd norms", [s.sqrt() for s in extra])
    print("products",[(v.lower(),v.upper()) for v in moments])
    assert all(s.sqrt()<A(lim) for s,lim in zip(sums,('1.321','.532','.366','1.171','.218','.481')))
    assert all(s.sqrt()<A(lim) for s,lim in zip(extra,('3.77','1.88','2.26','1.155','.555','1.294','.594')))
    assert A('-.076')<moments[0]<A('-.071') and A('.494')<moments[1]<A('.502')
    assert A('.38')<moments[2]<A('.43')
    assert moments[3]>A('-.444') and moments[4]>A('.707')
    assert A('-.039')<moments[5]<A('-.035')
    t=A('6.4')
    small=(A('.481')*(A('.555')**2+t*t*A('.594')**2/3).sqrt()
           +A('.109')*(A('1.155')**2+t*t*A('1.294')**2/3).sqrt()+A('.039'))/2
    def slope(p):
        return A('2.26')**2-4*A(p)
    def envelope(d,v,p=None):
        u=A(8)*A(d)**2/3+t*t*A(v)**2/10
        if p is not None:
            u+=slope(p)/2
        return u.sqrt()
    af,av=envelope('.532','.218','.707'),envelope('.366','.481')
    ae,ad=envelope('1.321','1.171','-.444'),envelope('.532','.218')
    derivative=(slope('.707')*av/(2*af)+slope('-.444')*ad/(4*ae))/t-A('.494')/3
    large=(af*av+ae*ad/2)/t-A('.071')-A('.494')/6
    print('derivative at 1/2:',derivative)
    print('joint limit penalty bounds (small vs m1, large vs M):',small,large)
    assert derivative>A('.046') and small<A('.833') and large<A('.387')
    assert 6*A(3).zeta()/R**2>A('2.665') and A('.44')<A(3).zeta()/R**2<A('.445')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    main()



