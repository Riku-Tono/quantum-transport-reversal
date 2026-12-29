"""Audit the row tangents and reflected B correction on eight witness boxes.

The reference calculation uses Python integers, builds its own graded mesh,
and distributes each rectangle directly to the 1024 uniform cells. Both ends
of the allowed coefficient interval are tested. This is a sampled audit.
"""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

import numpy as np
import tangent

BASE = Path(__file__).resolve().parent
S, T, L, H, F = 10**5, 10**6, 1024, 2**24, 1280


def need(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def ceil(v, d):
    return -((-v) // d)


def positions():
    # Exclude the first cell, which uses a different estimate.
    nodes = []
    p = 1
    while p < L:
        width = 1 if p < 16 else 2 if p < 64 else 4 if p < 128 else 8
        nodes.append((p, p + width))
        p += width
    need(p == L and len(nodes)*(len(nodes)-1)//2 == 13861, "mesh")
    return nodes


def ratio(x):
    return min(Q(24, 25), x*(131-x*(21+10*x))/100)


def constants():
    need(1100**11 < 17**11*16**17, "small m")
    need(Q(32, 2**20//4-24) < Q(123, 10**6), "finite error")
    for left in range(1, L):
        x = Q(left, L) - Q(1, H)
        need((1-ratio(x))**100 >= (1-x)**131, ("power", left))
        need(ratio(x) == tangent.weight(left), ("weight", left))
    need(Q(2, 5)*Q(12, 5) < (1-Q(1, 8300))*(1-Q(1, 30000)), "B slope")
    print("PASS power bound at all 1023 positive mesh positions and B slope")


def powers(b):
    need(2-3*b >= Q(131, 100) and 1-b >= Q(17, 22) and 2*b > Q(4, 9),
         "exponents")
    # Bound both a and its reference amplitude by 6/5 at x >= 17/32.
    need(Q(32, 17)**b.numerator < Q(6, 5)**b.denominator, "long amplitude")
    s = 2*b
    D = 10**8
    p, q = s.numerator, s.denominator
    target = D**q * L**p
    result = []
    for i in range(1, L+1):
        # The estimate only proposes a floor. Check both endpoints exactly.
        v = int((L/i)**float(s)*D)
        need(v**q * i**p <= target < (v+1)**q * i**p, ("grid power", b, i))
        result.append(v)
    return result


def check_tail(amp):
    actual, fee = tangent.tail(np.array(amp, dtype="int64"))
    total = 0
    for i, v in enumerate(amp):
        a = 0 if i < 544 else amp[L-i-1]*2*S//(5*F)
        need(a == int(actual[i]), ("tail", i))
        total += a*ceil(S*v*v, F*F)
    need(fee == Q(total, L*S*S), "tail fee")


def rectangle_sum(nodes, amp, cm):
    inc = [0]*L
    loss = count = 0
    f = [v*29999*T//(30000*F) for v in amp]
    for idx, (x, X) in enumerate(nodes):
        v = Q(x, L) - Q(1, H)
        boost = int(ratio(v)*T)*cm//T - 150
        for y, Y in nodes[idx+1:]:
            area = int(v*y*T/L)
            af, bf, df = f[X-1], f[Y-1], f[Y-x-1]
            g = area*af//T*bf//T*df//T
            w = (g+(df*df//T)*boost//T)//10
            h = (7*(af**2//T-bf**2//T)//10+(y-x)*T//(4*L))//1000
            cost = w*h*h*(X-x)*(Y-y)
            need(0 <= cost+999 < 2**63, "individual loss")
            loss += ceil(cost, 1000)
            for a in range(x, X):
                inc[a] += 2*w*h*(Y-y)
            for a in range(y, Y):
                inc[a] -= 2*w*h*(X-x)
            count += 1
    current = largest = 0
    vals = []
    for item in inc:
        current += item
        need(current >= 0, "cut sign")
        largest = max(largest, current)
        vals.append(current*10//L**2)
    need(current == 0 and largest*80 < 2**63 and loss < 2**63, "accumulation")
    actual, constant = tangent.improve(
        np.zeros(L, dtype="int64"), Q(0), np.array(amp, dtype="int64"), cm)
    need(vals == list(map(int, actual)), ("all cuts", cm))
    need(-constant == Q(loss, S*1000*L**2), ("constant", cm))
    return count, largest*80, loss


def main():
    constants()
    nodes = positions()
    checks = cases = maxloss = cut_bound = 0
    for name, b in [("witness227.csv", Q(227, 1000)),
                    ("witness_plus.csv", Q(47, 207))]:
        grid = powers(b)
        with (BASE/name).open(encoding="ascii") as fp:
            rows = [r for r in csv.DictReader(fp) if r["lower_1e6"] != "empty"]
        chosen = (rows[0], rows[len(rows)//2], rows[-1],
                  min(rows, key=lambda r: int(r["lower_1e6"])))
        print("b", b, "nonempty boxes", len(rows))
        for row in chosen:
            lo, hi, m, q = (int(row[key]) for key in ("lo1", "hi1", "lo2", "hi2"))
            print("  box", lo, hi, m, q)
            amp = [max(F, isqrt(max(lo*v, m*min(v, grid[543]))*F**2//10**11))
                   for v in grid]
            check_tail(amp)
            for cm in (500000, 610000):
                count, peak, loss = rectangle_sum(nodes, amp, cm)
                checks += count
                cases += 1
                maxloss = max(maxloss, loss)
                cut_bound = max(cut_bound, peak)
    need(cases == 16 and checks == 221776, "number of cases")
    print("coefficient endpoints 500000 610000, cases", cases, "pair checks", checks)
    print("largest cut times 80", cut_bound, "largest total rounded loss", maxloss)
    print("PASS direct integer sums for 1024 cuts per case, constants and reflected B")


if __name__ == "__main__":
    main()
