"""Compare the printed endpoints, the unrounded ratio, and the midpoint."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F

context = run_path(str(Path(__file__).resolve().parents[2] / "beta_positivity/root/critical.py"))
A, Q = context["A"], context["Q"]
context["core"]["ctx"].dps = 95
b, step = Q(2298032773285294,10**16), Q(1,10**16)
root = A(b).union(A(b+step))
slope = context["slope"](b,step)
def terms(x):
    t = 1-x
    first = 2*(1-2*x)**4*context["beta"](t+1,t)/t*context["z_series"](4*x)
    second = 2*(1-2*x)**3*(3*x).zeta()/t
    return first, second

c1,c2 = terms(root)
ratio = -c1/slope
lo = F("2.117515282630") / F("84.4063100")
hi = F("2.117515282631") / F("84.4063096")
print("Coarse quotient using only the displayed numbers", lo, hi, float(lo), float(hi))
if not (lo < F("0.02508716808") and hi > F("0.02508716814")):
    raise ArithmeticError("coarse bounds")
print("certified slope",slope.str(18))
print("A1(root)",c1.str(18),"A2(root)",c2.str(18))
print("ratio, directly from the full balls",ratio.str(18))
if not (A("0.02508716808") < ratio < A("0.02508716814")):
    raise ArithmeticError("critical ratio")
x = A(b+step/2)
first,second = terms(x)
if not (A("2.11751528263035")<first<A("2.11751528263037")
        and A("-1.09230185708438")<second<A("-1.09230185708436")):
    raise ArithmeticError("midpoint")
print("bracket midpoint",first.str(20),second.str(20))
print("PASS")
