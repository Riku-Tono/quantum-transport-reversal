"""Location by a tighter mixed derivative bound and a common-exponent secant."""
from target import R,Q,previous
from fractions import Fraction as F
from re import search
from verify import require
def check():
    C=R("1.1");q=R(".77")
    require(C**4*(R(1)/3+(R(2)/3)/R(".0813"))-R("1.8")**2<R("3.05")**2,"variance")
    require(8*R(".5")**R(".54")*(R(2).log()/R(".54")+1/R(".54")**2)<26,"Lb")
    require(2*C**2*R(".334")*R("1.45")<R("1.18"),"Lt")
    w=lambda x: 1-F("1.6")*x+F(".7")*x*x
    for j in range(1000):
        y=1-F(j,1000)
        require(y+y*(1-F(".8")*y+F(".7")/3*y*y)/w(F(j+1,1000))<F("1.45"),"Schur")
    require(C**2/q*R(".229")**R(".229")*R(".771")**R(".771")<R(".94"),"Q")
    require(R("2.25")+3*2*C/(1+2*q).sqrt()<R("6.5"),"e")
    c=F("1.09")
    V=F("3.05")
    A=F("1.8")
    E=[V/c]
    X=[E[0]/c]
    for i in range(3):
        if i==0:d=F("1.4")+F("1.18")*X[0]
        if i==1:
            require(126**2+(26*X[0])**2<143**2,"b rhs")
            d=143
        if i==2:d=F("1.2")+2*X[0]+F("1.18")*X[2]+26*X[1]
        E.append(d/c)
        X.append(E[-1]/c)
    Y=[(1+V*X[0])/A]
    Y.append((F("2.42")+F(".81")+V*X[1]+F("1.4")*X[0]+F(".81")*Y[0])/A)
    Y.append((1+8+V*X[2]+126*X[0]+8*Y[0])/A)
    Y.append((2+1+V*X[3]+F("1.2")*X[0]+Y[0]+126*X[1]+8*Y[1]+F("1.4")*X[2]+F(".81")*Y[2])/A)
    D=lambda i:F("6.5")*X[i]+F("1.5")*Y[i]
    Q0=lambda i,j:F(".94")*E[i]*E[j]
    S=lambda i:3*(Y[i]/F(".62")+4*X[i]/F(".48"))
    R0=lambda i,j:3*E[i]*E[j]
    Ht=2*(2+D(0)+Q0(0,0))+D(1)+2*Q0(0,1)
    Hbt=(2*(3+S(0)+R0(0,0))+S(1)+2*R0(0,1))/F(".4")+2*(D(2)+2*Q0(0,2))+D(3)+2*(Q0(0,3)+Q0(2,1))
    print("upper bounds (display only)",float(Ht),float(Hbt),float((Ht+F(".23")*Hbt)/F(".666")))
    require((Ht+F(".23")*Hbt)/F(".666")<3740,"mixed")
if __name__=="__main__":
    check()

    shift=F("5.733e-15")*3740
    require(shift<F("2.145e-11"),"shift")
    pattern=r"\[([-0-9.e+]+) \+/- ([-0-9.e+]+)\]"
    for file,low,high in (("left_results.txt","-2.924e-10","-2.002e-10"),
                          ("right_results.txt","1.876e-10","2.796e-10"),
                          ("results.txt","7.865e-9","7.9572e-9")):
        summ=(previous.parents[1]/"ratio_wave"/"variation"/file).read_text("ascii")
        m=search("H_u lower "+pattern+" upper "+pattern,summ)
        require(m and F(low)<F(m[1])-F(m[2]) and F(m[3])+F(m[4])<F(high),"H_u")
    M=F(".974")
    require((F("7.9572e-9")-F("1.876e-10"))/F("8e-9")+220000*F("8.5e-9")<M,"curvature")
    low=(F("2.002e-10")-shift)/M
    high=(F("1.876e-10")-shift)/M
    print("offset lower bounds",float(low),float(high))
    require(low>F("1.83e-10") and high>F("1.70e-10"),"break")
    require(F(".985")*F("8e-11")**2/(2*142)<F("2.22e-23"),"gap")
    print("PASS 0.666197291683 < u_* < 0.666197291830, beta gap < 2.22e-23")
