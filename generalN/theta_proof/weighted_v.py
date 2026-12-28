"""Weighted norms of the linear terms. Interval bounds for every m >= 6652."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'residual_proof'))
import limit as sym
from flint import arb as A, ctx
ctx.prec = 112
O, N, gap = A(1), 6652, A(5)
t, rho, pi = A(N).log(), A('1.6447'), A.pi()
log4=A(4).log()


def phi(x):
    return O if x.is_zero() else x / -(-x).expm1()


def far():
    # delta_proof/leak.md 4, with the stronger odd block estimate from delta_proof/report.md 2.
    L=1000
    def z(j):
        return 4*(pi*min(j,L)/(2*L)).sin()**2
    def inv4(d):
        return 1/d**4 + A('.72')*sum((j+1)/(gap**(4-j)*d**(2+j)) for j in range(4))
    assert z(3)<A(-9).exp() and inv4(A('1.2')*9-A('.85')) < 1/gap**4
    scale=7*A('1.1')*9/gap**4+A('4.5').exp()*A('3.3')/gap**4
    out=[4*A(-9).exp()*scale/L * b**2 for b in (O,A('9.32')/rho)]
    for j in range(2,L+1):
        zl,zh=z(j-1),z(j+2)
        d=2*t-A('.85')+zl.log()
        assert d>4
        dp=A('3.5') if zl>=A('.01') else A(7)
        u=d+2
        dm=1/u+A('3.29')/u**3
        scale=dp*t*inv4(d)+dm*A('3.3')/gap**4
        for s, b in enumerate((A('1.147')/phi(-zh.log())+A('.0024'), (phi(-zl.log())+A('.277'))/rho)):
            out[s]+=zh*(2-zl/2)*b*b*scale/L
    return out


def near():
    # y=lambda+log4. Each pair of bins counts both parity blocks.
    K=20
    ticks=list(range(7*K))+[j*K//2 for j in range(14,31)]
    y=[O*j/K for j in ticks]
    M=len(y)-1
    theta=[O]+[2*(-u/2).exp().asin()/pi for u in y[1:]]
    logphi=[A(0)]+[phi(u).log() for u in y[1:]]
    mass=[[],[]]
    for j in range(M):
        w=(theta[j]-theta[j+1])/2+3*O/(2*N)
        c=2-2*(-y[j+1]).exp()
        mass[0].append(w*c*(A('1.147')/phi(y[j]-log4)+A('.0024')))
        mass[1].append(w*c*(phi(y[j+1]-log4)+A('.277'))/rho)
    # y>=15, lambda <= 2log(m/i) from spectral bracketing
    h=2*(-y[M]/2).exp()
    mass[0].append(2*h)
    mass[1].append(2*h*(y[M]-log4+2+A('.32'))/rho)
    out=[A(0),A(0)]
    for j in range(M+1):
        for i in range(j,M+1):
            if j<M and ticks[i]-ticks[j+1]>=5*K:  # half-open bins
                break
            g=min(y[i+1]-y[j],gap) if i<M else gap
            slope=O if j==M else 1-(phi(y[j+1]+g).log()-logphi[j+1])/g
            for s, x in enumerate((O,slope)):
                b=4*((g*x).cosh()-1)/g**2
                out[s]+=(2 if i==j else 4)*mass[s][i]*mass[s][j]*b*b/N
    return out


off=list(map(A,('.057','.035','.045','.067')))

def offdiag():
    assert rho < pi*pi/6-1/A(N)
    f, c = far(),near()
    for u in f,c:
        u.append(u[1]+u[0]/4)
    for s, name in enumerate('bdv'):
        assert (f[s]+c[s]).sqrt()<off[s]
        print(name, 'far',f[s], 'near',c[s], 'offdiag', (f[s]+c[s]).sqrt())
    assert (off[0]**2+off[1]**2).sqrt()<off[3]

R,alpha=pi**2/6,3/pi**2
A1=[A('.55'),A('.50'),A('.38'),A('.50')]
A2=[A('2.5'),A('.25'),A('1.35'),A('2.70')]
diag=list(map(A,('.019','.059','.062','.066')))

def q_bounds():
    # Bounds for the first two derivatives and the slopes of the symbols.
    cells,err=sym.prepare(32)
    for k in range(-45,24*32):
        lo,hi=O*k/32,O*(k+1)/32
        c=1-(-lo.union(hi)).exp()/2
        cp=1-c
        qlog,h,kappa=A(0),A(0),A(0)
        for w,x in cells:
            y=lo-x
            e=y.expm1()
            qlog+=w*((y/e).log()+y)
            h+=w*(1/y-1/e)
            kappa+=w*((1+e)/e**2-1/y**2)
        q=(qlog+A(0,(err+sym.tail*90).upper())).exp()
        q=q.union(q*(O/32).exp())
        b=h+A(0,(err+sym.tail).upper())-A(0).union(O/(12*32))
        bp=kappa+A(0,(err+sym.tail+O/(12*32)).upper())
        bb=q*(b*b+bp)
        assert q*b<A('1.1') and abs(bb)<A('.18'),(lo,q,b,bp,bb)
        pb=(cp*(1+b)-b*c+(1+c)*(bp-b*b))/q-alpha
        pd=q*(cp*(1-b)+b*c-(1+c)*(b*b+bp))/R-alpha
        for j,der in enumerate([pb,pd,pb/2+pd,pb+pd]):
            assert abs(der)<A1[j]+A2[j]*2*cp,(j,lo,der)
    x=A(24)
    fac=O+A('.00001')
    p=A('.34')*(-x*A('.225')).exp()
    hq=fac*(1+A('3.29')/(A('.55')*x*x)+x*p)
    assert phi(x)<fac*x and hq<A('1.05')
    p=A('.34')*(-x*A('.175')).exp()
    assert fac*(1/(x*A('.65')**2)+x*p/12)<A('.111')
    assert (x/(x+log4)-x/((x+log4).exp()-1))/A('1.147')>A('.82')
    assert -A('.16')<(A('.81')-A('.12'))/R-alpha
    assert (A('1.051')+2*A('.111'))/R-alpha<A('.48')
    assert 6*(A('1.147')/x)**2<A('.014')
    assert A('1.1')**2*A('1.147')/x<A('.06')
    print('symbol slopes OK')


def diag_bin(lo,hi):
    tt=max(t.lower(),(lo/2).lower())
    m=tt.exp()
    z=(-hi).exp()
    b=2-z/2
    q=phi(hi)+A('.277')
    r=A('1.147')/phi(lo)
    u=max(A('1.15').lower(),(2*tt+A('1.15')-hi).lower())
    dm=1/u+A('3.29')/u**3
    dp=A('3.5') if z>=A('.01') else A(7)
    m2=4*(q/z).sqrt()/(m-1)*max(((tt+1)*dm.sqrt()).upper(),(dp*tt).sqrt().upper())
    c=A(2) if lo<0 else A('1.1') if lo<6 else A('.65') if hi<15 else A('2.35')
    y=phi(hi+1)
    e1=3*2*c*y*y/(m-2*c*y)+A('.0011')
    e2=A('2.68')*(2*phi(hi)**2+2*phi(hi)+2*tt+2)/(m-A('2.68')*(2*tt+1))
    eta=A('.09')*m2.sqrt()+e1+max(A(0),(e2-e1).upper())*min(O,(4*m2).upper())
    eta=min(eta.upper(),A('2.5').upper())
    eps=A('1.34')*q/m
    # A=r*(1-eps^2)c + r^2*(1-eps)*(1-eps^2)(1+c)(1-1/m) B
    # d=(c/r - (1+c)*(1+eps)*(1-1/m) B)/R_m
    assert eps<A('.01')
    da=A('1.34')/m+r*(eps**2+b/m)
    da+=b*r*r*((1+eps)*eta+A('1.1')*(A('1.02')*eps+2/m))
    da+=b*A('1.1')*2*r*A('1.34')/m
    dd=(q*(eps+b/m)+b*((1+eps)*eta+A('1.1')*(eps+2/m)))/rho
    dd+=(q+b*A('1.1'))/(rho**2*m)
    ce=max(abs(lo).upper(),abs(hi).upper())/(2*rho**2*m)
    return [(da+ce).upper(),(dd+ce).upper()]


def diagonal():
    # Uniform constants in the diagonal proof.
    assert 2*A('-.6').exp()>A('1.097')
    assert 1/(A('1.5')*(A('1.5')-A('.25').exp()/A('1.097')))<A('2.35')
    assert 1/(A('1.5')*(A('1.5')-A(8).exp()/N))<A('.65')
    assert 1/(1-A('3.5').exp()/N)<A('1.1')
    gam=A('.5').exp().acosh()/(A(1).exp()-1).sqrt()
    assert 1/(gam*(gam-A('.5').exp()/N))<2
    assert A('3.6')*A('.5').exp()/(30*4**4)<A('.0011')
    assert -2*(pi*(O/N+O/2**17)).log()>15
    assert A('1.34')*(2*t+A('1.277'))**2/N<A('.08')
    assert (2*t+A('1.277'))/N<A('.003')
    K=32
    rows=[diag_bin(O*j/K,O*(j+1)/K) for j in range(-45,24*K)]
    end=O/2**17
    totals=[end*x*x for x in (O,4,5,5)]
    theta=lambda x:-2*(2*(pi*x/2).sin()).log()
    for a,b in sym.pieces(256):
        if A(b)<=end: continue
        a=max(A(a),end.lower())
        lo=theta(min(O,A(b)+O/N))
        hi=min((-2*a.log()).upper(), theta(a-1/A(N)).upper()) if a>1/A(N) else -2*a.log()
        i=max(0,int(float(lo)*K)+43)
        j=min(len(rows),int(float(hi)*K)+48)
        assert lo>=(i-45)*O/K and hi<=(j-45)*O/K and i<j
        for s in range(4):
            upper=max((r,d,r/2+d,r+d)[s].upper() for r,d in rows[i:j])
            totals[s]+=upper**2*(A(b)-a)
    assert all(x.sqrt()<a for x,a in zip(totals,diag))
    print('diag', [v.sqrt() for v in totals])

def final():
    # Third column = v, fourth column = b+d.
    n=A(N)
    L=n-1
    mu=(2*L+1)*(3*L**2+3*L-1)/(30*L**3)
    bounds=[('b','1.171','.118','.642','1.338'),
            ('d','.218','.074','.172','.323'),
            ('v','.481','.099','.314','.620'),
            ('b+d','1.389','.145','.766','1.593')]
    for (name,s,e0,m0,n0),d,o,b,c in zip(bounds,diag,off,A1,A2):
        proj=b*((2*t+4)/n).sqrt()+c*(6/n).sqrt()
        e=((d*d+o*o).sqrt()+proj)/A(2).sqrt()
        assert e<A(e0) and e+mu.sqrt()*A(s)<A(m0) and A(2).sqrt()*e+A(s)<A(n0)
        print(name,'projection',proj,'weighted discrepancy',e,'weighted norm',e+mu.sqrt()*A(s))

    print('PASS: all m >= 6652')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    offdiag()
    diagonal()
    q_bounds()
    final()

