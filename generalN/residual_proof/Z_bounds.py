"""Rational certificate of the Z bounds (n >= 500). Python standard library only."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import factorial, isqrt

M = 2000
scale = 10**15
pi0 = F(3141592653589793, scale)
pi1 = pi0 + F(1,scale)
R0 = F(1642,1000)
R1 = F(1645,1000)
slope = F(889,1000)

def floor(v):
    return F((v*scale).__floor__(),scale)

def ceil(v):
    return -floor(-v)

def log_interval(v):
    # The argument here is a positive decimal with at most 18 significant digits.
    with localcontext() as ctx:
        ctx.prec = 40
        d = Decimal(v.numerator)/Decimal(v.denominator)
        assert F(d) == v
        u = F(d.ln())
        assert abs(u)<10
        return floor(u - F(1,10**36)), ceil(u + F(1,10**36))

def z_bounds(k):
    # 2-2cos(pi k/M), Taylor series, argument perturbation < 1e-15.
    theta = pi0*k/M
    t = theta**2
    val = F(0)
    for j in reversed(range(1,16)):
        val = t*(val + F(2*(-1)**(j-1),factorial(2*j)))
    err = 2*pi1**32/factorial(32) + F(2,scale)
    return floor(val-err), min(F(4),ceil(val+err))

def phi_bounds(z):
    if z==1:
        return F(1),F(1)
    lo,hi = log_interval(z)
    return floor(min(lo/(z-1),hi/(z-1))),ceil(max(lo/(z-1),hi/(z-1)))

def interval_tables():
    z = {k:z_bounds(k) for k in range(20,M+1)}
    da,db,ap,am,bp,bm = [{} for _ in range(6)]
    for k in range(20,M):
        zl,zh=z[k][0],z[k+1][1]
        ll=log_interval(zl)[0]
        lh=log_interval(zh)[1]
        ri=ceil(F(1147,1000)/phi_bounds(zh)[0]+F(12,5000))
        q=ceil(phi_bounds(zl)[1]+F(277,1000))
        w=(2-zl/2)
        v=(2-zh/2)*F(500,501)
        da[k]=ceil(4*max((v*F(499,500)/q-1)**2,(w*ri-1)**2))
        db[k]=ceil(4*max((v/ri/R1-1+slope*ll)**2,
                          (w*q*F(501,500)/R0-1+slope*lh)**2))
        D=F(2)*F(621,100)-F(85,100)+ll
        assert D>3
        weight=(1+F(72,100)*(F(1,9)+2/(3*D)))/D**2
        if zl>=F(1,4):
            dp,dm=4,F(1,5)
        else:
            dp,dm=7,F(scale,isqrt((zl*scale**2).__floor__()))
        plus=dp*F(621,100)*weight
        minus=dm*F(33,10)/9
        ap[k]=ceil(zh*w*ri**2*plus)
        am[k]=ceil(zh*w*ri**2*minus)
        bp[k]=ceil(zh*w*(q/R0)**2*plus)
        bm[k]=ceil(zh*w*(q/R0)**2*minus)
    return da,db,ap,am,bp,bm

def envelope(t,width,extra=0):
    return sum(max(t[j] for j in range(k-width,min(M,k+1+width)))
               for k in range(20+width,M+extra))/M

def main():
    assert __debug__
    da,db,ap,am,bp,bm = interval_tables()
    tail=F(12,1000)
    a_diag=envelope(da,4)+4*tail
    b_diag=envelope(db,4)+4*tail*((F(666,1000)*(1+F(4424,1000))-F(1,2))**2+F(666,1000)**2)
    a_far=envelope(ap,8,4)+envelope(am,8)+F(14,1000)*F(1,5)
    b_far=envelope(bp,8,4)+envelope(bm,8)+F(14,1000)*2
    c=(F(1002,100)/3)**2   # sinh(3)<10.02
    a_near=F(8,500)*(1+F(33,10)*(c-1)/9)
    b_near=F(8,500)*F(102,100)*c
    for name,d,f,g,target in [
            ('A',a_diag,a_far,a_near,F(256,100)),
            ('B/R',b_diag,b_far,b_near,F(145,100))]:
        print(name, 'diag,far,near,sum (ceil 1e-6):',
              [(x*10**6).__ceil__() for x in (d,f,g,d+f+g)])
        assert d+f+g<target-F(1,10000)
if __name__ == '__main__':
    main()

