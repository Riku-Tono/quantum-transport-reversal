"""Finite-size estimates for the constant term, including the rank-one subtraction."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'residual_proof'))
import limit as sym
from flint import arb as A, ctx
ctx.prec=112
one, m, R, gap=A(1),A(6652),A('1.6447'),A('2.75')
t=m.log()
L=m-1

def check(test,*info):
    if not test:
        raise ArithmeticError(info)

def phi(z):
    return z.log()/(z-1)

def bound_d():
    # s=ceil(b/8), b=m+1. Upper bound on t*c(b)/(bz).
    u=2*t+A('1.15')-4*A(2).log()-A(4).log()-2*A(2).log()
    c0=(one/8+1/m)*t/(t-3*A(2).log()-A('1.2'))+7*t/8*(1+ A('3.29')/u**2)/u
    print('D/t at z>=1/4',7/(8*t/(2*t+2*(8+8/m).log()+A('1.16'))-c0))
    check(c0>0 and u>10 and 7/(8*t/(2*t+2*(8+8/m).log()+A('1.16'))-c0)<A('3.08'))

def far():
    N=2000
    def z(j):
        return 4*(A.pi()*min(j,N)/(2*N)).sin()**2
    check(z(6)<A(-9).exp())
    # Small angles: lambda>=9, 1/D<=.9, t M<=1.1 lambda/gap^2.
    b=A('9.32')/R
    sf=7*A('1.1')*9/gap**2
    check((1+A('.72')*(1/gap**2+2/(gap*A('9.95'))))/A('9.95')**2<1/gap**2)
    init=5*A(-9).exp()*A('1.005')/N
    total=[[init*w*sf for w in (one,b*b,(b+one/2)**2)],
           [init*w*2*(sf+A('.9')) for w in (one,b*b,(b+one/2)**2)]]
    for j in range(5,N+1):
        zl, zh=z(j-1),z(j+2)
        d=2*t-A('.85')+zl.log()
        check(d>2*gap)
        a=A('3.08') if zl>=one/4 else A('3.5') if zl>=A('.01') else A(7)
        moment=(1+A('.72')*(1/gap**2+2/(gap*d)))/d**2
        r=max((a*t/d).upper(),(a/2).upper())
        residue=((r-1)**2+A('.72')*((r/gap)**2+2*(r-1)*r/(d*gap)))/(a*t)
        lo=phi(zh)/A('1.147')
        hi=phi(zl)*A('1.005')
        coeff=[1/lo,hi/R,max((1/(2*lo)-lo/A('1.645')).upper(),(hi/R-1/(2*hi)).upper())]
        for row,factor in zip(total,(a*t*moment,residue)):
            for s,v in enumerate(coeff):
                row[s]+=A('1.005')*zh*(2-zl/2)*v**2*factor/(2*N)
    return total

def offdiag():
    bound_d()
    even,rem=far()
    out=[]
    for i,name in enumerate('bdv'):
        scale=A('1.5') if i==2 else one
        odd=A(('.265','.083','.090')[i])*A('3.3').sqrt()/gap
        # Forward and reversed pair errors, ordered pairs on both parity blocks.
        rest=2*scale/gap*(A('.501')/m).sqrt()
        near=2*(((gap.exp()-1)/gap)**2+1)*A('.501')/m
        if i==2:
            near*=A('1.25')
        e=(even[i]+odd**2+near).sqrt()+rest
        v=(rem[i]+odd**2+near).sqrt()+rest+(0 if i==0 else A('.017')*A('.089'))
        if i==2:
            v=(rem[i]+odd**2).sqrt()+near.sqrt()+rest+A('.017')*A('.089')
        print(name,'even,odd,near,rest',even[i].sqrt(),odd,near.sqrt(),rest)
        print('offdiag',e,'rank residue',rem[i].sqrt(),'adjusted',v)
        out.append((e,v))
    return out

def smooth():
    # k'_s-c_s is bounded in absolute value by a_s+b_s*z.
    a=[A('.70'),A('.84'),A('.86')]
    b=[A('1.26'),A(0),A('.63')]
    for j in range(-356,256*20):
        x,y=A(j)/256,A(j+1)/256
        z=(-x.union(y)).exp()
        def q0(x):
            return -x/(-x).expm1() if not x.is_zero() else one
        qmin,qmax=q0(x)/A('1.147'),q0(y)
        check(1/(2*qmin)<b[0] and (2-z)/qmin<2*a[0],j)
        v=(z*qmax/2+(2-z/2)*min(qmax.upper(),A('1.1').upper()))/R
        check(v<2*a[1],j,v)
        check(qmin*qmin>A('1.645')/2 or (2-z)/(2*qmin)<b[2]*z+z*qmin/A('3.29'),j)
    check((2*t+1)*A('2.68')/m<A('.008'))
    check((2*t+A('1.277'))*A('1.34')/m<A('.005'))
    check(A('10.2')*A('2.68')/m<A('.0042'))
    check(A.pi()**2/6-1/m>R)
    # Sum of (1+lambda_+)^j <= integral of (1+2 log(1/x))^j.
    k2=A(13).sqrt()
    k4=A(633).sqrt()
    eps=A('2.68')/m
    c=A('1.009')
    diag_b=2*eps+4*A('2.49')/m
    diag_d=2/R*(c*k4*eps+2*c*k2/m+c*k2/(m*R))
    diag=[diag_b,diag_d,diag_d+diag_b/2]
    D=2*t+A('3.16')
    kerr=[(u*D.sqrt()+v*A(6).sqrt())/m.sqrt() for u,v in zip(a,b)]
    print('k compression',kerr,'diagonal',diag)
    # truncate the nonlinear part of S at degree 4
    Z=A.pi()**2/6
    coef=[(2*(Z-sum(one/j**2 for j in range(1,i)))-one/i**2-2*one/i)/Z for i in range(1,5)]
    check(all(x>0 for x in coef) and sum(coef)<A('.22'))
    tail=(one/(10*4**5)).sqrt()/(3*Z)
    trunc=tail+sum((j+1)**2*x for j,x in enumerate(coef))*A('1.23')/m.sqrt()
    print('S compression',trunc)
    result=[]
    for i in range(3):
        scale=A('1.5') if i==2 else one
        result.append((diag[i]+kerr[i]+scale*3/(R*m),kerr[i]+scale*trunc))
    return result

def constant_terms(off,errors):
    for i,s in enumerate('bdv'):
        v,w=off[i]
        e,r=errors[i]
        scale=A('1.5') if i==2 else one
        D=A(('1.321','.532','.366')[i])
        # sup norm of the diagonal approximant to T(D)
        M=A(('1.22','1.22','.62')[i])*t+A(('1.22','1.22','2.0')[i])
        g=A(('.71','.197','.552')[i])
        p=A(('.0092','.007','.0111')[i])
        mu=(2*L+1)/(6*L)
        comm=(m*(m+1)/(6*L**2)).sqrt()
        base=3*mu*D**2
        def val(o,rank):
            cross=6*M*(scale*2*(gap.exp()-1)/(4*gap*m)+comm*v/(gap*m.sqrt()))
            if rank:
                cross+=6*M*g/(2*m)
            sq=base+3*o**2/2+cross+3*r*o
            return sq.sqrt()+(A(3)/2).sqrt()*e+(p if rank else 0)
        print(s,'e,r',e,r,'d(S-K)',val(v,False),'d(theta)',val(w,True))
        print(s,'weighted error / lead',A(2).sqrt()*(e+v))
        check(val(v,False)<A(('1.611','.714','.635')[i]))
        check(val(w,True)<A(('1.522','.697','.631')[i]))
        check(A(2).sqrt()*(e+v)<A(('.738','.327','.384')[i]))
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    constant_terms(offdiag(),smooth())
    print('PASS')
