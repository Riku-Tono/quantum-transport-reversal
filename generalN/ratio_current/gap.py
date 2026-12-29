"""Use the reported lower bounds to separate stationary values from zero."""
from fractions import Fraction as Q
from pathlib import Path

def need(expr):
    if not expr:
        raise ArithmeticError("stationary gap")

def check(near,central):
    # The near report gives lower bounds floored in units of 1e-6.
    ends={"H":15,"stationary":15}
    margins=[]
    for line in near:
        if not line.split() or line.split()[0] not in ends:continue
        key,a,b,c,d=line.split()
        a,b,c,d=map(int,(a,b,c,d))
        need(ends[key]==a<b and c>0 and d>0)
        ends[key]=b
        if key=="H" and b>70:
            lo=Q(max(70,a),10000)
            hi=Q(b,10000)
            # z=exp(3(P-L)) >= exp(-3L) >= 1 - (3/2)s
            margins.append((1-Q(3,2)*hi)*lo**2*min(c,d))
    need(ends=={"H":660,"stationary":70} and min(margins)>6)
    rows=[r.split() for r in central if r.startswith("RESULT ")]
    need(len(rows)==36 and any(r.startswith("PASS 31 of 31") for r in central))
    # Display is rounded to eight significant digits. The guard exceeds
    # the largest possible rounding error near the threshold.
    need(all(Q(r[-1])>Q(91,10**7) for r in rows))
    need(Q(29,1000)<Q(319,10000))
    # (1+s) <= exp(2(L+P)), hence s>.066 forces L+P>.029.
    need(1/(1-2*Q(29,1000))<1+Q(66,1000))
    # Original central exponent distance for arbitrary low values.
    need((Q(".561")**2/Q(".175"))**625 > 1024**51)
    need(Q(7,1986)+Q(6,10**6)/(Q(".01")*Q(".175")) < Q(".007"))
    print("PASS H > 6e-6 at all stationary points except F_*")
    print("Near lower bound in units of 1e-6:",min(margins), "central > 9")

if __name__=="__main__":
    here=Path(__file__).resolve().parent
    def lines(p):return (here/p).read_text(encoding="ascii").splitlines()
    check(lines("near/results.txt"),lines("central/replay.txt"))
