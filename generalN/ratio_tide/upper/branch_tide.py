"""The local critical branch is the only one in the wider rectangle."""
from source import R, Q, require
from fractions import Fraction as F


def check():
    # Bounds uniform on [0.65,0.682] x [0.22963,0.22964].
    lo, hi = R(".65"), R(".682")
    b0, b1 = R(".22963"), R(".22964")
    cap = R("1.105")
    require(R("1.09") < hi**(-b0) and lo**(-b1) < cap and -lo.log() < R(".44"), "C")
    def moment(u, b, j):
        return u**(-j*b)*(1-u+u/(1-j*b))
    require(R("1.88") < moment(hi, b0, 2) and moment(lo, b1, 2) < R("1.9"), "A")
    require(moment(lo, b1, 4)-R("1.88")**2 < 9, "V")
    # P and its changes. L_t has the triangular kernel; use its weighted row norm.
    require(8/R(".0814")**3+4*R(".44")**2*cap**4 < 123**2 and 1-4*b1>R(".0814"), "P_b,2")
    require(2/R(".54")**2+2*R(".44")*cap**2 < 8 and 2*R(".44")*cap**2 < R("1.1"), "P_b")
    require(2*cap**2*R(".35") < R(".86") and 2*cap**2*R(".35").sqrt()<R("1.45")
            and 2*cap**2 < R("2.45"), "P_t")
    require(2*R(".44")*R("1.45") < R("1.3") and 2*R(".44")*R("2.45") < R("2.2"), "P_bt")
    require(8*R(".5")**R(".54")*(R(2).log()/R(".54")+1/R(".54")**2)<26, "L_b")
    w = lambda x: 1-F("1.6")*x+F(".7")*x*x
    for j in range(1000):
        y = 1-F(j, 1000)
        require(y+y*(1-F(".8")*y+F(".7")/3*y*y)/w(F(j+1,1000)) < F("1.45"), "Schur")
    require(2*cap**2*R(".35")*R("1.45") < R("1.24") and
            2*R(".44")*R("1.24") < R("1.1"), "L_t and L_bt")
    q = R(".77")
    require(cap**3/q < 2 and cap**3/q/(R("2.54")*R(".54")).sqrt() < R("1.5"), "B,I")
    require(cap**3/q/R(".54").sqrt()+3*cap*R("1.9")/R("2.54").sqrt() < R("6.5"), "ell")
    require(cap**2/q*R(".229")**R(".229")*R(".771")**R(".771") < R(".95"), "Q")
    require(lo**(-R(".38")) < R("1.2") and R("1.2")**3/R(".62") < 3
            and R(".48")**2 < R(".24") and R(".15")*R(1).exp() > R(".4"), "raised")
    c, A, V = F("1.09"), F("1.88"), 3
    E = [V/c]
    X = [E[0]/c]
    for j in range(3):
        if j == 0:
            rhs = F("1.45")+F("1.24")*X[0]
        elif j == 1:
            require(123**2+(26*X[0])**2 < 141**2, "monotonicity")
            rhs = 141
        else:
            rhs = F("1.3")+F("1.1")*X[0]+F("1.24")*X[2]+26*X[1]
        E.append(rhs/c)
        X.append(E[-1]/c)
    Y = [(1+V*X[0])/A]
    Y.append((F("2.45")+F(".86")+V*X[1]+F("1.45")*X[0]+F(".86")*Y[0])/A)
    Y.append((F("1.1")+8+V*X[2]+123*X[0]+8*Y[0])/A)
    Y.append((F("2.2")+1+V*X[3]+F("1.3")*X[0]+Y[0]+123*X[1]+8*Y[1]
              +F("1.45")*X[2]+F(".86")*Y[2])/A)
    D = lambda i: F("6.5")*X[i]+F("1.5")*Y[i]
    W = lambda i, j: F(".95")*E[i]*E[j]
    S = lambda i: 3*(Y[i]/F(".62")+4*X[i]/F(".48"))
    T = lambda i, j: 3*E[i]*E[j]
    ht = 2*(2+D(0)+W(0,0))+D(1)+2*W(0,1)
    hbt = ((2*(3+S(0)+T(0,0))+S(1)+2*T(0,1))/F(".4")
           +2*(D(2)+2*W(0,2))+D(3)+2*(W(0,3)+W(2,1)))
    bu = (ht+F(".23")*hbt)/F(".65")
    require(ht<130 and hbt<10130 and bu < 3800, "mixed estimate")
    print("bounds for H_t, H_bt, H_bu", *(R(Q(x.numerator,x.denominator)).str(11) for x in (ht,hbt,bu)))
    # Use the branch only over K, where the stationarity estimate holds.
    bc = R(".22963485289499073204934")
    require(max(bc-b0, b1-bc) < R("5.2e-6"), "b_b range")
    err = 3800*R(".015")+1400000*R("5.2e-6")
    require(R("142.13485")-err > 77 and R("142.13504")+err < 207, "exponent slope")
    width = R(".01501")
    require(bc-R("2e-23")>b0 and b1-bc-R("2e-23")>R("5e-6")
            and R(".55")*width**2<77*R("5e-6"), "existence")
    require(R(".4145")/207>R(".002") and R(".55")/77<R(".0072"), "gap")
    swing = 3800*R(".0072")*width
    require((R(".829")-swing)/207>R(".002") and (R("1.1")+swing)/77<R(".02"), "branch slope")
    print("PASS critical branch on K, quadratic gap and strict derivative signs")


if __name__ == "__main__":
    check()
