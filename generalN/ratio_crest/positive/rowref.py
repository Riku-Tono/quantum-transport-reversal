"""Check a common weighted-square row schedule for 227/1000 and 47/207."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"ratio_break"/"large"))
import rows

EXPONENT = Q(227,1000)
SCHEDULE = [
    (755,560), (770,565), (785,570), (800,574), (805,575),
    (810,576), (815,577), (820,578), (825,579), (830,580),
    (835,581), (840,582), (845,583), (850,584), (860,586),
    (865,586), (870,587), (880,589), (885,589), (895,590),
    (900,591), (910,592), (920,593), (940,595), (960,597),
    (1000,600),
]
if __name__ == "__main__":
    if "--plus" in sys.argv:
        EXPONENT=Q(47,207)
    print("b K pivot 1000*u 1000*c ceil(10^6*upper)")
    caps, constants = zip(*SCHEDULE)
    rows.prove(EXPONENT, 1000, caps, constants)
    print("PASS rows for n >= 65536 with Y = 17/32")
