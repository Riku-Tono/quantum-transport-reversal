"""Exact rational checks for location.md; input bounds from the previous two supplements."""
from fractions import Fraction as F
from pathlib import Path
from re import search
base=Path(__file__).resolve().parent
def need(v,w):
    if not v:raise ArithmeticError(w)
q=F(".77")
C=F("1.1")
c=F("1.09")
A=F("1.8")
V=F("3.2")
need(c**50<F(3,2)**11,"lower plateau")
need(4*C**2*F(".334")<F("1.62"),"L_t")
need(C/q<F("1.43") and (4*C**2/q)**2*2<9**2 and
     C**3/q*(1/q-q/(1+q))<F("1.5"),"weights")
E=[V/c]
X=[E[0]/c]
for i in range(3):
    if i==0:d=F("1.4")+F("1.62")*X[0]
    if i==1:d=126+32*X[0]
    if i==2:d=F("1.2")+2*X[0]+F("1.62")*X[2]+32*X[1]
    E.append(d/c)
    X.append(E[-1]/c)
Y=[(1+V*X[0])/A]
Y.append((F("2.42")+F(".81")+V*X[1]+F("1.4")*X[0]+F(".81")*Y[0])/A)
Y.append((1+8+V*X[2]+126*X[0]+8*Y[0])/A)
Y.append((2+1+V*X[3]+F("1.2")*X[0]+Y[0]+126*X[1]+8*Y[1]+F("1.4")*X[2]+F(".81")*Y[2])/A)
D=lambda i: 9*X[i]+F("1.5")*Y[i]
Q=lambda i,j:F("1.43")*E[i]*E[j]
S=lambda i: 3*(Y[i]/F(".62")+4*X[i]/F(".48"))
R=lambda i,j:3*E[i]*E[j]
Ht=2*(2+D(0)+Q(0,0))+D(1)+2*Q(0,1)
Hbt=(2*(3+S(0)+R(0,0))+S(1)+2*R(0,1))/F(".4")+2*(D(2)+2*Q(0,2))+D(3)+2*(Q(0,3)+Q(2,1))
print("H_t, H_bt upper bounds (display only)",float(Ht),float(Hbt))
need(Ht<205 and Hbt<21600 and (205+F(".23")*21600)/F(".666")<7800,"mixed derivative")
print("PASS |H_bu| < 7800")
bd=F(".229634852894985")
de=F("5.733e-15")
need(7800*de<F("4.48e-11"),"exponent shift")
line=(base/"first.txt").read_text(encoding="ascii")
pattern=r"\[([-0-9.e+]+) \+/- ([-0-9.e+]+)\]"
m=search(r"continuous branch at u "+pattern+" "+pattern,line)
prior=F(".006")*F("2.5e-10")**2
need(m and bd+prior<F(m[1])-F(m[2]) and F(m[3])+F(m[4])+prior<bd+de,"branch prior")
for file,low,high in (("left_results.txt","-2.924e-10","-2.002e-10"),
                      ("right_results.txt","1.876e-10","2.796e-10"),
                      ("results.txt","7.865e-9","7.9572e-9")):
    summ=(base.parents[1]/"ratio_wave"/"variation"/file).read_text("ascii")
    m=search("H_u lower "+pattern+" upper "+pattern,summ)
    need(m and F(low)<F(m[1])-F(m[2]) and F(m[3])+F(m[4])<F(high),"H_u inputs")
h=F("2.5e-10")
M=F(".985")
lo=F("1.554e-10")
hi=F("1.428e-10")
need((F("7.9572e-9")-F("1.876e-10")+2*F("4.48e-11"))/F("8e-9")
     +220000*F("8.5e-9")<M,"curvature")
need(lo/M>F("1.57e-10") and hi/M>F("1.44e-10"),"optimum")
need(h*(min(lo,hi)-M*h/2)>F("4.9e-21"),"profile gap")
need(F(".006")*F("1.06e-10")**2<F("6.75e-23"),"root gap")
need(F("4.9e-21")-156*F("1.5e-23")>F("2.5e-21"),"joint interval")
print("PASS 0.666197291657 < u_* < 0.666197291856")
print("PASS H difference > 4.9e-21 at both previous endpoints")
print("PASS 0 <= beta(u)-beta(u_*) < 6.75e-23")
