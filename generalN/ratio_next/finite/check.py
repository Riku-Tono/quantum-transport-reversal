"""Integer and rational certificate for the center-cut gain. Python 3.10+."""
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "ratio_threshold" / "finite"))
from finite import D, require, floor, sqrt_up, power, endpoints, cost_table, eval_upper


def center(b, nmin, cap, mu):
    """Certify gain >= .66 max(0, Z^2 p - q), less the shift in Dv."""
    h = F(1, nmin)
    s, t = 2*b, 1-b
    a = 1-s
    y0 = F(1, 2)-h
    require(0 < cap < y0 and 0 < b <= F(9, 40), "cut range")
    require(s*power(F(2), s)[1]*2 < 2, "tail of v")
    M = (1-power(F(1,2),a)[0])/(a*(1+a)*y0)
    require((1-mu)*(1-h) >= 2*M*F(33,50), "central cut")
    r = power(y0,a)[0]
    p = (r-s*power(cap,a)[1]-a*h/power(cap,s)[0])/(2*a)
    q = (1-r)/(2*a)
    require(p>0, "right endpoint correction")
    return p,q,(2*mu+2*h)/t**2


def block(b,c,nmin,nmax,mesh=1024,parts=512):
    lf = F(49,50)
    cut = F(1,128)
    cap = cut+F(1,nmin)
    require(131072<=nmin<=nmax and mesh<=nmax and c==F(61,100),
            ("block",nmin,nmax))
    threshold, end = endpoints(b,lf,1024)
    table = cost_table(b,lf,c,nmax,cut,mesh)
    inv = [floor(D/power(max(cap,F(i,mesh)),b)[1]) for i in range(mesh+1)]
    t = 1-b
    # Uniform sd bound and B <= 1/t, so B+C <= 1/t + 2*sd.
    require(2*t*t > power(F(2),b)[1], "shift")
    sd = sqrt_up(1/(1-4*b)-1/(1-2*b)**2)
    mu = (power(F(nmin),b)[1]**2 - 1)/nmin
    require((1-2*b)*power(F(nmin),b)[0]**2>1,"decreasing mu")
    p,q,extra = center(b, nmin, cap, mu)
    shift = (1/t+2*sd)*mu + extra
    best = (F(1),0)
    for j in range(parts):
        # j/parts <= z <= (j+1)/parts.
        gain = [max(D,j*v//parts) for v in inv]
        area = down = prev = 0
        w = (j+1)**2
        for i,(factor,lo,alt,(a,v,r)) in enumerate(table):
            u = min(D,i*gain[i]//mesh)
            hi = end[bisect_right(threshold,u)-1]
            term = max(0,a-u*v//D)
            total = eval_upper(u,hi,lo) + 1 + term**2*r.numerator//(r.denominator*D)
            tail = eval_upper(u,hi,alt)
            loss = factor*(w*total+(parts*parts-w)*tail)//(parts*parts*D)+1
            value = gain[i+1]*gain[mesh-i]//(2*D)-loss
            area += value
            if i:
                down += max(0,prev-value)
            prev = value
        bound = F(area,mesh*D)-F(2*down+gain[0],2*nmin*D)-shift
        bound += F(33,50)*max(0,F(j,parts)**2*p-q)
        best = min(best,(bound,j))
    print(f"b={b} c={c} n={nmin}..{nmax} H > {floor(best[0]*10**6)}/10^6"
          f" (minimal bound at z cell {best[1]}/{parts}, mesh={mesh})")
    require(best[0]>F(1,1000),("block",nmin,nmax,float(best[0])))


if __name__ == "__main__":
    block(F(9,40),F(61,100),131072,2**19)
    block(F(223,1000),F(61,100),2**19,2**20)
    block(F(111,500),F(61,100),2**20,2**21)
