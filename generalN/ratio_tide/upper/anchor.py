"""Additional H_u anchor near the old nominal breakpoint."""
from pathlib import Path
import json
import sys
from time import perf_counter
from types import FunctionType, SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "ratio_peak" / "upper"))
import tilt
from tilt import R, Q, require, profile

OUTER = (895, R(Q(142, 1000)))
INNER = (430, R(Q(211, 1000)))


def setup(u0=Q(66619734175, 10**11), tables=None):
    # Fresh module instance. The integrands use this instance's globals.
    p = profile()
    p.u0 = u0
    p.u = u = R(p.u0)
    p.l, p.h = 1-u, 2*u-1
    p.width = (p.l, p.h, p.l)
    p.C = C = u**(-p.b)
    p.C2 = C2 = C*C
    p.A = A = C2*(u/p.a+1-u)
    p.M4 = C2**2*(u/(1-2*p.s)+1-u)
    p.mult1 = C*p.b/((2-p.b)*p.q)
    p.mult2 = p.b*u*u/(2-p.b)
    p.mult3 = p.b*u/p.q
    p.r0 = -2*C2*p.l/A
    if tables is None:
        tables = json.loads((HERE / "anchor.json").read_text("ascii"))
    base, tangent = tables
    for table in (base, tangent):
        require(len(table) == 3 and all(len(row) == 71 and sum(map(abs, row)) < 20*10**18
                                        and all(type(z) is int for z in row) for row in table), "coefficients")
    p.coefs = list(map(p.make, base))
    p.dc = list(map(p.make, tangent))
    # Reuse exactly the folded triangles already checked in ratio_peak.
    keys = "h l u C C2 q b zero mult1".split()
    args = {key: getattr(p, key) for key in keys}
    args.update(p=p, O=p.zero)
    for name in ("point", "build_dist", "Gpair", "inner"):
        args[name] = FunctionType(getattr(tilt, name).__code__, args)
    return SimpleNamespace(**args)


def outer(x, i, t, r, entry, reflected):
    p = x.p
    X, rows = entry
    xx, rx, fx, gx, v, rv, hx, kx, w, rw = X
    z, zd, j, jd, h, hd = (a[i]+b[i+3] for a, b in zip(rows, reflected))
    diag = p.degree(xx[i], i)+p.degree(rx[i], 2-i)
    ddiag = 2*p.C2*p.l*(r, R(0), t)[i]
    V = diag*v[i]-z+p.A-fx[i]**2
    D = diag*w[i]+ddiag*v[i]-zd+2*p.C2*(p.l-(i == 2))
    B = p.C*fx[i]*gx[i]*(1+(i != 1))/2
    g0 = ((p.h*t if i == 1 else p.h+p.l*t)*p.u)**p.q/p.q if i else R(0)
    g = p.G1(xx[i], rx[i], hx[i], i, t)
    T = gx[i]*g
    Td = gx[i]*((1+(i == 0))*g-g0+(p.C2*(xx[i]-p.u*(p.u+rx[i])) if i == 2 else R(0)))
    E = fx[i]*((jd+(i == 2)*j)*(2*v[i]-rv[i])+j*(2*w[i]-rw[i]))
    W = 2*w[i]*h+v[i]*hd
    return (V*V, D*D, B, Td*(v[i]-x.v1)+T*(w[i]-x.w1), E, W, T, Td, xx[i]**(-2*p.s))


def evaluate(x=None, outer_grid=OUTER, inner_grid=INNER):
    start = perf_counter()
    if x is None:
        x = setup()
    p = x.p
    nodes = list(p.mesh(*outer_grid))
    rule = list(p.mesh(*inner_grid))
    x.v1, x.w1 = (p.trial(c[2], p.one, p.zero, p.fr(p.one), p.fr(p.zero)) for c in (p.coefs, p.dc))
    V1 = p.A*x.v1-p.C2+p.A
    D1 = p.A*x.w1+2*p.C2*(p.l*x.v1-1+p.l)
    for t, r, wt in rule:
        X = x.point(t, r)
        for i, width in enumerate(p.width):
            m = wt*width*X[3][i]**2
            V1 -= m*X[4][i]
            D1 -= m*(X[8][i]+2*(i == 0)*X[4][i])
    totals = [R(0)]*9
    for k in range(outer_grid[0]+1):
        pair = (k, len(nodes)-1-k) if k < outer_grid[0] else (k,)
        entries = []
        for index in pair:
            t, r, wt = nodes[index]
            X = x.point(t, r)
            entries.append((X, x.inner(t, r, X, rule)))
        for a, index in enumerate(pair):
            t, r, wt = nodes[index]
            for i, width in enumerate(p.width):
                parts = outer(x, i, t, r, entries[a], entries[-1-a][1])
                totals = [old + wt*width*part for old, part in zip(totals, parts)]
        if k % 50 == 0:
            print("pairs", k, "seconds", round(perf_counter()-start, 2), flush=True)
    keys = "V2 D2 B T E W I Id X2 V1 D1".split()
    values = dict(zip(keys, [v.str(34) for v in [*totals, V1, D1]]))
    if outer_grid is OUTER and inner_grid is INNER:
        descriptor = "outer 895 0.142 inner 430 0.211"
    else:
        require(outer_grid[0] == 255 and outer_grid[1].contains(R(Q(242, 1000))) and
                inner_grid[0] == 156 and inner_grid[1].contains(R(Q(327, 1000))), "survey grid")
        descriptor = "outer 255 0.242 inner 156 0.327"
    return (f"b {p.b0} u {p.u0}\n{descriptor}\n"
            + "".join(f"{key} {values[key]}\n" for key in keys))


if __name__ == "__main__":
    result = evaluate()
    print(result, end="")
    if "--save" in sys.argv:
        (HERE / "anchor.txt").write_text(result, encoding="ascii", newline="\n")
