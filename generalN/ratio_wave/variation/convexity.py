"""Exact arithmetic checks for convexity.md. All non-rational input bounds are proved there."""
from fractions import Fraction as F
def check(test,message):
    if not test:raise ArithmeticError(message)
def prod(xs):
    p=1
    for x in xs:p*=x
    return p

# Reference deformation. sin(.26)>.25, cos(x)>=1-x^2/2,
# with a tighter alternating Taylor estimate at .65.
theta=F(".26")
check(theta-theta**3/6>F(".25"),"angle")
c=F(".65")
co=1-c*c/2+c**4/24-c**6/720
check(F(".75")**4*co**2>F("1.25")*F(".4")**2,"coercivity")
check((F("1.8")*F(".75")*(1-(3*theta/2)**2/2))**2>F("1.25")*F("1.1")**2,"lower A")
j=F("1.25")
P=F("1.155")
M=F("3.61")
f=F("1.19")
check(M*M>13 and F(".75")*P**2>1 and F(".75")*f**4>F("1.1")**4,"norms")
A=F("2.89")
check(2*j*P<A and j*P*M+A/4<6,"functional")
check(P*F("1.21")+A+j*P*M*15<76*F("1.1"),"endpoint")
q=F(".77")
b=1-q
g0=f*b*j*j/(q*(1+q))
G=F("3.5")
check(max(j*j/q,g0+f*j*j/q,g0+f*f*j*j*(1+b/(1+q)+b/q))<G,"G")
check(j*f**3/(2*F(".54"))<2 and j*f*G<6 and j**3*f**3/q<6 and 2*j*j*f*G<14,"weights")
check(2+6*(76/q+60/F(".73"))+14*15**2<5000,"H")

# Previous certificates for H_u at b0 plus the shifted center at bd.
ns=[F("-7.3"),F(0),F("2.7"),F(2*10**6,3)-F("666197.3")]
dist=[27,19,22,490]
shift=24000*F("1.015e-6")
bounds=[("-7.022","-6.974"),(F(".0077")-shift,F(".0081")+shift),("2.575","2.623"),("449.55","449.61")]
errors=[F(".034"),F(".033"),F(".032"),F("1.1")]
total=0
for i,x in enumerate(ns):
    check(19+abs(x)<dist[i] if i!=1 else x==0,"radii")
    check(max(abs(F(y)-F(".96")*x) for y in bounds[i])<=errors[i],"node error")
    den=prod(abs(x-t) for t in ns if t!=x)
    upper=sum(prod(dist[k] for k in range(4) if k!=i and k!=l) for l in range(4) if l!=i)/den
    total+=errors[i]*upper
check(total<F(".17"),"polynomial error")
omega=prod(dist)*F("1e-24")
domega=sum(prod(dist)//x for x in dist)*F("1e-18")
R=F(".04")
remainder=5000*(5*domega/R**5+6*omega/R**6)
check(remainder<F(".19"),"remainder")
print("interpolation and remainder <",.17,.19)
check(F(".96")-total-remainder>F(".59") and F(".96")+total+remainder<F("1.33"),"H_uu")

radius=F("19e-6")
check(F("1.452e-10")+F("3.3e-8")*radius+F("1.33")*radius**2/2<F("3.9e-10"),"H at b0")
check(F("3.9e-10")<125*F("4e-12"),"zero drift")
check(129-24000*radius-1400000*F("4e-12")>125 and F("155.2")+24000*radius+1400000*F("4e-12")<156,"slope b")
h=F("1e-6")
check(24000*F("4e-12")/h+24*5000*h**2/(3*R**4)<F(".12"),"H_uu drift")
check((F("3.3e-8")+F("1.33")*radius+24000*F("4e-12"))/125<F("2.05e-7"),"root slope")
check(48000*F("2.05e-7")+1400000*F("2.05e-7")**2<F(".01"),"mixed terms")
check(F(".46")/156>F(".0029") and F("1.46")/125<F(".012"),"convexity")
print("PASS 0.0029 < beta'' < 0.012")

# Use the independent upper/ verification to move the two nearby derivatives.
d=F("8.5e-9")
extra=F("8.42e-11")*d+F(".012")*d*d/2
bd=F(".229634852894985")
gap=max(abs(F(z)-bd) for z in (".22963485289499052",".22963485289499095"))
check(extra<F("1.2e-18") and 24000*(gap+extra)<F("1.43e-10"),"root translation")
print("PASS root translation < 1.43e-10")

# New certificates. Use a deliberately rounded enclosure of each printed H_u ball.
from pathlib import Path
import re
folder=Path(__file__).resolve().parent
def enclose(filename,lo,hi):
    txt=(folder/filename).read_text(encoding="utf8")
    rg=r"\[([-0-9.e+]+) \+/- ([-0-9.e+]+)\]"
    m=re.search(r"H_u lower "+rg+" upper "+rg,txt)
    check(m is not None,"derivative result")
    check(F(lo)<F(m[1])-F(m[2]) and F(m[3])+F(m[4])<F(hi),"rounded derivatives")
enclose("results.txt","7.865e-9","7.9572e-9")
enclose("left_results.txt","-2.924e-10","-2.002e-10")
enclose("right_results.txt","1.876e-10","2.796e-10")
check(-F("2.002e-10")+F("1.43e-10")<0<F("1.876e-10")-F("1.43e-10"),"minimum location")
raw=folder.parents[0].joinpath("upper","results.txt").read_text(encoding="utf8")
m=re.search(r"continuous local zero .*?\] \[([0-9.]+) \+/- ([0-9.e+-]+)\]",raw)
check(m is not None,"upper file")
start=F(m[1])+F(m[2])
check(start<F(".22963485289499094190504"),"right endpoint rounding")
u0=F(".6661973")
right=F(".666197292")
width=u0-right
t=F("5e-6")
third=(F("1.45")-F(".47"))/(2*t)+t*24*5000/(2*R**4)
check(third<220000,"third derivative")
T=220000*width**2/8
low=width*((F("7.865e-9")+F("1.876e-10"))/2-F("1.43e-10")-T)
high=width*((F("7.9572e-9")+F("2.796e-10"))/2+F("1.43e-10")+T)
check(F("3.1052e-17")<low<high<F("3.4106e-17"),"change in H")
check(F("141.1988")-24000*width>F("141.198") and F("143.0736")+24000*width<F("143.074"),"local H_b")
gain=F("2.17e-19")
check(F("3.1052e-17")/F("143.074")>gain,"gain")
check(F("3.4106e-17")/F("141.198")+F(".012")*F("5e-10")**2/2<F("2.44e-19"),"upper gain")
bound=F(".22963485289499094190504")-gain
bcap=F(".229634852894990941689")
margin=125*(bcap-bound)
check(margin>F("1.19e-19"),"finite transfer")
print("PASS 2.17e-19 < beta(u0)-min beta < 2.44e-19")
print("PASS finite upper at u=.666197292 and b=.229634852894990941689")
