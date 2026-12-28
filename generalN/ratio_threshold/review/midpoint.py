"""Repeat the finite lattice calculation at a rational near the pure-power root."""
import csv
from pathlib import Path
import sys

base = Path(__file__).resolve().parents[2] / "research_zeta_asymptotics"
sys.path.insert(0, str(base / "src"))
from direct import A, Q, lattice

def main():
    with (base / "results/direct.csv").open(encoding="utf-8") as fp:
        rows = [r for r in csv.DictReader(fp)
                if r["beta"] == "0.22980327732852945" and r["series"] == "n"]
    if [int(r["n"]) for r in rows] != [2**j for j in range(4, 12)]:
        raise ValueError("unexpected grid")
    for row in rows:
        n = int(row["n"])
        c, residual = lattice(n, Q(22980327732852945, 10**17), 66)
        if not c.overlaps(A(row["C_ball"])) or not c > 0:
            raise ArithmeticError((n, c))
        print(n, c.str(19), residual.str(5), "overlap OK")
    print("PASS")

if __name__ == "__main__":
    main()
