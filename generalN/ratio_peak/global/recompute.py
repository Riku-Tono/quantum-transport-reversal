"""Rerun the full sensitivity mesh in memory and compare the input to check.py."""
from pathlib import Path
import csv
import sys

base = Path(__file__).resolve().parents[2]/"ratio_crest"/"sensitivity"
sys.path.insert(0,str(base))
import verify

n=8192
verify.tail_checks(n)
D=verify.triangle(n)
verify.certify(D,n,False)
with (base/"density.csv").open(encoding="ascii") as f:
    rows=csv.reader(f)
    next(rows)
    for i in range(2,n-3):
        expect=[i,*map(int,D[i,:4]),sum(map(int,D[i,:4])),int(D[i,4])]
        if list(map(int,next(rows)))!=expect:raise ArithmeticError(i)
    if next(rows,None) is not None:raise ArithmeticError("extra rows")
print("PASS all 8187 density rows regenerated, exact match")
