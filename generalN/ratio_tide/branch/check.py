"""Rational sign test for the b derivative along every power/constant profile."""
from fractions import Fraction as R
from math import isqrt
def need(cond):
    if not cond:raise ArithmeticError('certificate failed')
def sqrt(x):
    return R(isqrt(int(x*10**20))+1,10**10)

# All powers below are bounded by rational comparisons.
s=R(46,100);a=1-s;q=1-s/2;r=1-2*s
V=1/q-q/(1+q)
I0=V/q
T2=(1/a-1/(a+1))/q**2
E2=6/(a*(1+a)**3*(2+a)*(3+a))+V**2/(3+2*a-s)
F0=sqrt(T2+(s*s/r-1)*I0**2)+3*sqrt(E2)
need(V<R('.87') and I0<R('1.122') and F0<R('4.25'))
# Pure-power I and bounds on its derivative and on the incoming row.
b=R('.228');Q=1-b
need(R('.585')**250< R(1,2)**193)
coef=R(1);B=0
for j in range(5):
    B+=coef*R('.585')/(2**j*(Q+j)*Q)
    coef*=(j+b)/(j+1)
need(B>R('1.043') and R(3,2)*b/Q>R('.44'))
need(2**23 < (R('1.8')*q)**50)
need(R('1.8')*(R('1.4')+1/q)<5)
need(5/(2*q)+R('1.8')/(2*q*q)<5)
need(R('2.5')+R('2.7')/(R('2.5')*R('1.31'))<R('3.6'))
need(1+R('.7')+R('.7')**2/2+R('.7')**3/6>2)
need(2/q**2+(R('.002')/a+1/(1+a))/q<R('4.4'))
need(3*I0<R('3.4') and s/(1-R('.001'))**2<R('.5'))
# tau=1/1000. log(1000)>6.9 by atanh(9/11) for log 10.
tau=R(1,1000)
need(6*sum(R(9,11)**(2*j+1)/(2*j+1) for j in range(32))>R('6.9'))
need(tau**77<R('.005')**100 and tau**54<R('.024')**100)
need(R('.998')<1-R('.5')*tau/R('.456'))
# Use the same lower bound on the last power throughout the mesh.
def test(b,h,v,z):
    # b <= exponent <= h,  v <= breakpoint <= z.
    s=2*b;a=1-s;r=1-2*s;q=1-b;p=1-3*b
    K=s/a;H=2*h/(1-2*h)
    A=1+v*K
    c=2/((1-2*h)**2*A)
    c0=2/(a*a*(1+z*H))
    need(z*c<R(1,1)/h)
    lower=R('.5')+R('.543')*v*v*v+R('.44')*v*(1-z*z)-R('4.4')*R('.005')-R('3.4')*tau
    m=1+z*(H+R('.024')/R('.54')-tau)
    need(lower>0 and R('13.8')>z*c)
    need(R('.544')**125<tau**11)  # tau^0.088
    good=2*lower/m**2*R('.544')*((R('13.8')-z*c)*(1/r-2/a+1)+2/r**2-2/a**2)*R('.998')
    Z2=H**2*z/A**2*(1/(1-4*h)+(2*H*z+(H*z)**2)/(2-6*h))+H**2*z*(1-v)
    Z=sqrt(Z2)
    Qz=Z/R('.77')*sqrt(1/R('2.54'))
    w=(R('4.25')+2*Qz)*Z*c+R('.605')*z*c*H
    J=R('.5')+z*z*h/(2-2*h)
    ut=2*c+2*J*(2/(1-3*h)**2-v*c0*(1/p-1/(1-h)))
    direct=1/R('.77')**3+5*H+2*J*(1/(1-3*h)**2-1/q**2)+4*z*z/(2-2*h)**2*(1/(1-3*h)-1/q)+R('3.6')*H
    return good-w-ut-direct
rows=[(test(R(j,10000),R(j+1,10000),R(i,200),R(i+1,200)),j,i)
          for j in range(2280,2300) for i in range(200)]
worst=min(rows)
print('minimum margin (rounded down, scale 10^6), b*10000, v*200')
print(int(worst[0]*10**6),*worst[1:])
need(worst[0]>8)
print('PASS 4000 closed boxes, derivative strictly less than -8v')





# One-breakpoint values at .229. Only [0.229,b_*] is needed here.
def lower(i):
    v=R(i,200); z=v+R(1,200)
    gap=max(0,v-R('.666198'),R('.666197')-z)
    return gap**2/25+v*R('.0006348')*min(val for val,j,k in rows if k==i and j>=2290)
value,idx=min((lower(i),i) for i in range(200))
print('one-breakpoint floor at .229, scale 10^8',int(value*10**8),'interval',idx)

need(value>R(".01107"))
t=s/a
Z=sqrt(s*s*(1/r+(2*t+t*t)/(r+a)))
lam=R("4.25")+2*Z*sqrt(1/R("2.54"))/q
S=3*(R(".605")*R("2.332")**2+(R(".86")/q)**2+R(".018"))+(R("3.54")+R("2.332"))*lam+2*R("1.122")
need(Z<R("1.864") and lam<R("7.29") and S<59)
need(R(".01107")-59*R(".00017")>R(".001"))
need(R(".04")*R(".667")**2<R(".018"))
print("PASS all profiles: |S|<59 at low nonnegative H; radius .00017 at b=.229")
