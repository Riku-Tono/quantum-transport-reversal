"""Squared L2 norm of a corrected derivative of the adjoint source."""
from pathlib import Path
from time import perf_counter
import sys

HERE = Path(__file__).resolve().parent
PEAK = HERE.parents[1] / "ratio_peak" / "upper"
sys.path.insert(0, str(PEAK))
import tilt
from refined import p
from tilt import R, Q, require, Ad, r0

# These rounded enclosures are checked against the saved mass sums in certify_tide.py.
I = R("1.098951342678496402107562", R("1e-23"))
M = R("0.085022640248111274305306", R("5e-20"))
GAMMA = M / I
OUTER = (448, R(Q(195, 1000)))
INNER = (210, R(Q(27, 100)))


def row(t, r, X, rule):
    xx, rx, fx, gx, v, rv, hx, kx, w, rw = X
    # Combine the two terms with the common weight W before summing.
    J, U, L = [[R(0)] * 6 for _ in range(3)]
    for a, b, wt in rule:
        d = r * a
        y, yr = t + d, r * b
        Y = tilt.point(y, yr)
        yy, ry, fy, gy, z, rz, hy, ky, zz, rzz = Y
        tab = tilt.build_dist(t, r, d, t + r*b, y, yr)
        # Only the outer pair at distance above u enters dot L.
        L[0] += 2 * wt * p.l * p.C2 * p.adjoint(y, yr, Y)[2]
        L[5] += 2 * wt * p.l * p.C2 * p.adjoint(yr, y, (ry[::-1], yy[::-1], gy[::-1], fy[::-1]))[0]
        for i in range(3):
            for j in range(3):
                dist, _, fd, ef, m, g0 = tab[i][j]
                if j >= i:
                    g1, h1 = tilt.Gpair(xx[i], yy[j], hx[i], hy[j], i, j, dist, m, g0)
                    g2, h2 = tilt.Gpair(ry[j], rx[i], ky[j], kx[i], 2-j, 2-i, dist, m, g0)
                else:
                    g1, h1 = tilt.Gpair(yy[j], xx[i], hy[j], hx[i], j, i, dist, m, g0)
                    g2, h2 = tilt.Gpair(rx[i], ry[j], kx[i], ky[j], 2-i, 2-j, dist, m, g0)
                    ef = -ef
                tail = int(j - i == 2)
                wt1 = wt * p.width[j]
                J[i] += wt1 * ef * fy[j] * (tail + (i == 2) + (j == 2) - GAMMA)
                J[5-i] -= wt1 * ef * gy[j] * (tail + (i == 0) + (j == 0) - GAMMA)
                k = wt1 * fd * (g2 - g1)
                kd = wt1 * fd * (h2 - h1) + (tail - GAMMA) * k
                U[i] += kd * (v[i] - z[j]) + k * (w[i] - zz[j])
                U[5-i] -= kd * (rv[i] - rz[j]) + k * (rw[i] - rzz[j])
    return [[a*r for a in table] for table in (J, U, L)]


def point_source(i, t, r, X, rows, rev):
    xx, rx, fx, gx, v, rv, hx, kx, w, rw = X
    lam = p.adjoint(t, r, X)
    j, u, l = (a[i] + b[i+3] for a, b in zip(rows, rev))
    jr = rev[0][2-i] + rows[0][5-i]
    x, y = xx[i], rx[i]
    g0 = ((p.h*t if i == 1 else p.h + p.l*t)*p.u)**p.q / p.q if i else R(0)
    g = p.G1(x, y, hx[i], i, t)
    td = gx[i] * ((1+(i == 0)-GAMMA)*g - g0 +
                  (p.C2*(x - p.u*(p.u+y)) if i == 2 else R(0)))
    return (td + 2*fx[i]*j - gx[i]*jr - 2*u
            + (r0 - 2*(i == 0))*I*gx[i]**2/p.A
            - Ad*(r, R(0), t)[i]*lam[i] + l
            - r0*(I-p.I0)/p.A*(2*x**(-p.s)+y**(-p.s)))


def evaluate():
    start = perf_counter()
    nodes = list(p.mesh(*OUTER))
    rule = list(p.mesh(*INNER))
    total = R(0)
    for k in range(OUTER[0]+1):
        pair = (k, len(nodes)-1-k) if k < OUTER[0] else (k,)
        entries = []
        for index in pair:
            t, r, wt = nodes[index]
            X = tilt.point(t, r)
            entries.append((X, row(t, r, X, rule)))
        for a, index in enumerate(pair):
            t, r, wt = nodes[index]
            X, rows = entries[a]
            for i, width in enumerate(p.width):
                z = point_source(i, t, r, X, rows, entries[-1-a][1])
                total += width * wt * z**2
        if k % 40 == 0:
            print("pairs", k, "seconds", round(perf_counter()-start, 2), flush=True)
    return (f"b {p.b0} u {p.u0}\n"
            f"outer {OUTER[0]} 0.195 inner {INNER[0]} 0.27\n"
            f"S {total.str(20)}\n")


if __name__ == "__main__":
    result = evaluate()
    print(result, end="")
    if "--save" in sys.argv:
        (HERE / "source.txt").write_text(result, encoding="ascii", newline="\n")
