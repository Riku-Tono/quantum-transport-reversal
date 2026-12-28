"""Enclose one zero of the third correction. No numerical derivative is used to certify signs."""
from expansion import A, Q, third_term, third_bracket, core, BASE, ctx
import csv


def main():
    ctx.dps=105
    core["certify"].__globals__["N"]=210
    den=10**16
    def value(j):
        core["expand"].cache_clear()
        y=third_term(Q(j,den))
        if not y.is_finite():
            raise ArithmeticError("third coefficient")
        print(j,y.str(16),flush=True)
        return y
    a,b=12*10**14+13,19*10**14+7
    c,d=float(value(a).mid()),float(value(b).mid())
    for _ in range(12):
        # Floating point proposes rational endpoints only.
        j=round(b-d*(b-a)/(d-c))
        if j==b:
            break
        if not den//10 < j < den//5:
            raise ArithmeticError("secant escaped")
        a,b,c,d=b,j,d,float(value(j).mid())
    with (BASE/"results"/"third_zero.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["beta_numerator","beta_denominator","third_ball"])
        for j in [b-1,b+1]:
            y=value(j)
            if not ((j-b)*y>0):
                raise ArithmeticError("sign")
            w.writerow([j,den,y.str(18)])
    left=Q(2298032773285294,10**16)
    right=Q(2298032773285295,10**16)
    core["expand"].cache_clear()
    S=third_bracket((left+right)/2)+A(0,A(10**5*(right-left)/2))
    root=A(left).union(A(right))
    C3=-2*(2*root).zeta()*(1-2*root)**3*S
    if not A("1.9494856899") < C3 < A("1.9494856902"):
        raise ArithmeticError(("critical term",C3))
    with (BASE/"results"/"third_critical.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["beta_lo","beta_hi","S_ball","A3_ball"])
        w.writerow([left,right,S.str(18),C3.str(18)])
    print("PASS opposite signs and 1.9494856899 < A3(beta_*) < 1.9494856902", C3)


if __name__ == "__main__":
    main()
