"""Repeat the reference row proof with exponent 113/500."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_break"/"large"))
import rows

EXPONENT = Q(113,500)
SCHEDULE = [(y,c+2) for y,c in rows.SCHEDULE]
if __name__ == "__main__":
    if "--plus" in sys.argv:
        EXPONENT=Q(31,137)
    print("b K pivot 1000*u 1000*c ceil(10^6*upper)")
    caps, constants = zip(*SCHEDULE)
    rows.prove(EXPONENT, 1000, caps, constants)
    print("PASS rows for n >= 65536 with Y = 17/32")
