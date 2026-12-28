"""Exact interval arithmetic from the three recorded signs. See narrow.md."""
from fractions import Fraction as Q
from pathlib import Path
import re

base = Path(__file__).resolve().parent
b0 = Q("0.229634852896")
old = Q("0.229635")
u0 = Q("0.6661973")
u1 = Q(2,3)


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def bounds(line):
    vals = re.findall(r"\[([+\-.0-9e]+) \+/- ([+\-.0-9e]+)\]", line)
    need(len(vals) == 2, "expected two Arb balls")
    (l, le), (h, he) = [(Q(x),Q(y)) for x,y in vals]
    need(l<h and min(le,he)>=0, "orientation")
    return l-le, h+he


def read_interval(text, label, prefix):
    sections = text.split(label)
    need(len(sections)==2, ("unique input",label))
    block = sections[1].split("\nb = ",1)[0]
    lines = [x for x in block.splitlines() if x.startswith(prefix)]
    need(len(lines)==1, ("one output",label,prefix))
    return bounds(lines[0])


def new_interval(u):
    text = (base/"upper/results.txt").read_text(encoding="utf-8-sig")
    return read_interval(text,f"b = {b0} u = {u} m = 2^ 1500","H lower ")


def main():
    record = (base.parent/"ratio_next/verification.txt").read_text(encoding="utf-8")
    prev = read_interval(record,f"b = {old} m = 2^ 850","H bounds ")
    center, ref = new_interval(u0), new_interval(u1)
    need(Q("-2.102e-5") < prev[0] < prev[1] < Q("-2.0589e-5"), "old H")
    need(Q("1.05433e-7") < ref[0] < ref[1] < Q("1.05438e-7"), "reference H")
    need(Q("-1.452e-10") < center[0] < center[1] < Q("-1.407e-10"), "center H")
    lo = (Q("1.05433e-7")+Q("2.0589e-5"))/(old-b0)
    hi = (Q("1.05438e-7")+Q("2.102e-5"))/(old-b0)
    need(Q("140.67") < lo < hi < Q("143.61"), "secant bounds")
    e = Q("1.5e-7")
    need(old-b0+Q("2e-12") < e, "range")
    # The derivative constants come from variation/branch.md.
    db = e*1400000
    du = (u1-u0)*24000
    need(Q("140.67")-db>140 and Q("143.61")+db<144, "reference derivative")
    need(Q("140.67")-db-du>129 and Q("143.61")+db+du<Q("155.2"), "center derivative")
    print("140 < -H_b(b,2/3) < 144 and 129 < -H_b(b,0.6661973) < 155.2")
    transfer = Q(427704,2**61)
    need(1500*(Q(1,2)-2*old)>61 and transfer<Q("1.86e-13"), "transfer")
    for u, (l,h), (slo,shi), left, right in [
            (u0,(Q("-1.452e-10"),Q("-1.407e-10")),(129,Q("155.2")),
             "0.22963485289487","0.2296348528951"),
            (u1,(Q("1.05433e-7"),Q("1.05438e-7")),(140,144),
             "0.229634853628","0.229634853650")]:
        bl, br = Q(left), Q(right)
        need(b0-Q("2e-12") <= bl < br <= old, "interval")
        margin_left = l+min((b0-bl)*s for s in (slo,shi))-transfer
        margin_right = h+max((b0-br)*s for s in (slo,shi))+transfer
        need(margin_left>0>margin_right, ("signs",u))
        print(f"u={u}  {left} < b(u) < {right}")
        print("  m=2^1500, left H_m >", margin_left, "right H_m <", margin_right)
        if u==u0:
            need(margin_left>Q("3.8e-13") and margin_right<Q("-8e-13"), "center margins")
        else:
            need(l>transfer, "reference also positive at the new counterexample exponent")
            text = (base/"variation/verification.txt").read_text(encoding="utf-8-sig")
            ul,uh = read_interval(text,f"b = {b0} u = 2/3","H_u lower ")
            need(Q("4.4955e-4") < ul < uh < Q("4.4961e-4"), "reference partial")
            drift = 24000*(br-b0)
            need((Q("4.4955e-4")-drift)/144 > Q("2.99e-6"), "slope lower")
            need((Q("4.4961e-4")+drift)/140 < Q("3.35e-6"), "slope upper")
    print("2.99e-6 < b'(2/3) < 3.35e-6")
    print("PASS b_sup < 0.2296348528951")


if __name__ == "__main__":
    main()
