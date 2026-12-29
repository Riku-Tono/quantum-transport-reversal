"""Rational checks for the uniform transfer remainder and the large amplitude ratio."""
from fractions import Fraction as F
def need(ok,reason):
    if not ok:raise ArithmeticError(reason)
b=F(".23")
s=2*b
a=1-s
q=1-b
r=1-2*s
need(1/a<F("1.852") and 1/r<F("12.51") and 1/q<F("1.3"),"moments")
need(F(1,2)/F("1.852")**2>F(".145") and 1/(1-4*F(".226"))-1>9,"lower credit")
need(F(2)**23<(2*q**2)**100 and (1/q)**2*4<3**2 and (1/q)**2*2<2**2,"W,T rows")
need(1/(1+2*a-2*s)+s**2/(1-2*s)<9,"weighted delta")
need(2+6+14+2+64<=88 and 2+7*88+8+5*(4+32)+8*64<1350,"regular remainder")
need(4/q<6 and 2/q<3 and 6+4+3<=13 and 4*4+2*(13+6)<=60,"kernel")
need(F("1.3")*6+120<=130 and F("1.3")*5+120<=130,"W,T")
need(2**2*2*12**2<=34**2 and 1/(1-3*b)+2<F("5.3"),"F weighted")
need(F("1.3")**2*3<6 and F("1.3")**2*90+17*F("7.3")<300,"linear I")
need(2*3*88+F("1.3")*7<540 and F("1.3")*2*F("5.3")<14,"linear II")
terms=(10,130*100+2*88+F("1.3")*8+2*1350,300+540,260*16+3*8*90+2*(68*2+88*12)+480,6*200+6*4*3)
need(sum(terms)==F("27192.4")<30000 and F("22.6")<24,"total")
print("total coefficients",sum(terms),F("22.6"))
x=F(180)
mu=F(".145")*9
need(2*mu*x>24 and mu*x**2-30000-24*x==7962,"comparison")
print("PASS tau >= 180, lower excess > 7962 h tau^2")
