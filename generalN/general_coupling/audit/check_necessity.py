"""Exact finite and tail inequalities for the two examples in necessity.md."""
import csv
from pathlib import Path
from fractions import Fraction as F
from runpy import run_path

HERE = Path(__file__).resolve().parent
kernel = run_path(str(HERE / "check.py"))
pair_sum = kernel["pair_sum"]
require = kernel["require"]


def main():
    eps = F(1, 100)
    m, M = 1-eps, 1+eps
    ell = 2*eps/m**2
    # Below, m^(3/2) >= m^2 and M^(3/2) <= M^2.
    close = m**2/(4*M**2) - M**2*(8*ell**2 + 4*ell/m + 3*ell/m)
    require(close > F(1, 20), "close to flat")
    print(f"near-constant: c_N/(2n) >= {close} > 1/20")
    n = 40
    a = F(n, n-1)
    v = F(n, n-4)
    internal = 2*v**2/(n-1)
    jump = a*(F(1, n-1) + 4*v/n + 2*v/n)
    exit_loss = 6*v/(n-1)
    exit_jump = F(1,2) - F(13,8*n)
    sparse = exit_jump - internal - jump - exit_loss
    require(sparse > F(1, 40), "one defect")
    print(f"n>=40: c_N/(2n) >= {sparse} > 1/40")
    rows = []
    for hole in [F(0), F(-1,8)]:
        for n in range(2, 40):
            seq = [hole if i == 3 else F(1) for i in range(1,n+1)]
            c = sum(pair_sum(seq))
            require(c > F(n, 20), (hole,n,c))
            rows.append((hole,n+1,c,c/(2*n)))
    with (HERE/"defects.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["f3", "N", "c_N", "c_N_over_2n"])
        out.writerows(rows)
    print(f"PASS {len(rows)} one-defect cases, min c_N/(2n)={min(a[-1] for a in rows)}")


if __name__ == "__main__":
    main()
