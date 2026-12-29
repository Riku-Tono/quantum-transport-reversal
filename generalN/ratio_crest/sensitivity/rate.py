"""Exact constant checks for rate.md, using only the standard library."""
from fractions import Fraction as Q
def need(ok):
    if not ok:raise ArithmeticError("constant check")
delta=Q(1,2**38)
b=Q(23,100)
q=1-b
need(Q(2)**23 < (2*q*q)**100)
need(Q("3.54")**2*Q(".08")>1)
need(1/(1-2*b)<Q("1.852"))
def power_le(x,e,y):
    need(e>0 and x>0 and y>0)
    need(x**e.numerator < y**e.denominator)
power_le(delta,Q(".04"),Q(".349"))
power_le(delta,Q(".54"),Q(".000001"))
power_le(delta,q,Q(".00000001"))
need((1+Q(".349")**2)/Q(".08")<16)
need(Q("3.54")*Q(".349")+33*Q(1,2**19)<Q("1.3"))
need(Q(1,2)-20*Q("1e-8")>Q(".499"))
need(217+Q("2.6")*50-Q(".998")*(2500-18)/Q("1.86")<-Q(".39")*2500)
need(2*2*Q("1.3")*103+2*(Q("1.3")*101+6)<850)
need(Q("2.6")*(1+Q("1e-8"))<3)
need(850+96*delta+90*(1+Q("1e-8"))<1100)
bound=-2*Q(".39")/Q("1.86")+Q(410,50**2)+Q(3,50)+Q(1102,50**3)
need(bound<-Q(".18"))
cut=delta*(2*50**4/Q(".08")+3*50**3/Q(".31")+505*50**2/Q(".54")+1102*50/Q(".77"))
need(cut<Q(".0006"))
need(7962*180**2*delta>Q(".0009"))
need(Q(".145")*9-Q(30000,180**2)-Q(24,180)>Q(".245"))
alpha=Q(".245")*50**4
power_le(1/delta,Q(".92"),alpha/Q(".00004"))
print("upper D/F^4",float(bound))
print("upper short-distance cost",float(cut))
print("PASS coefficient 4e-5 and all arithmetic comparisons in the endpoint estimates")
