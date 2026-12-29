"""Optional least-squares search for the anchor. It never changes certified files."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "ratio_peak" / "upper"))
from fit import Clip, grid, np


def propose(b, u, n=100, h=.22, k=420, d=.19):
    p = Clip(b, u, 14, 4, 7)
    a, s, c, A = p.a, p.s, p.C, p.A
    widths = p.D
    Ad = 2*c*(1-u)
    X, rhs, w = p.matrix(n, h, k, d)

    def solve(rhs):
        cols = np.linalg.lstsq(w[:, None]**.25 * X, w**.25 * rhs, rcond=3e-15)[0]
        print("estimated residual", (w @ (X @ cols - rhs)**2)**.5, file=sys.stderr)
        table = np.rint(cols.reshape(3, -1) * 1e18).astype("int64")
        print("coefficient norms", np.abs(table / 1e18).sum(axis=1), file=sys.stderr)
        return table

    base = solve(rhs)
    v = base / 1e18
    z, r, _ = grid(n, h)
    t, hv, wt = grid(k, d)
    for i in range(3):
        for m, (x, y) in enumerate(zip(z, r)):
            row = i*len(z)+m
            dd = Ad * (y, 0, x)[i]
            rhs[row] = (i == 2)*2*c - Ad - dd*(v[i] @ p.basis(x, y))
            if i == 0:
                xp = widths[0]*x
                rhs[row] += (xp**a/a-c*xp)*xp**(-s)*Ad/A**2 + 2*c*xp**a/A
            for j in range(3):
                for sign in (1, -1):
                    if sign == 1:
                        l, q, dt, wt1 = x+y*t, y*hv, y*t, y*wt
                    else:
                        l, q, dt, wt1 = x*hv, y+x*t, x*t, x*wt
                    if i == j:
                        dist = widths[i]*dt
                    elif i < j:
                        dist = widths[i]*y + widths[j]*l + (widths[1] if j-i == 2 else 0)
                    else:
                        dist = widths[i]*x + widths[j]*q + (widths[1] if i-j == 2 else 0)
                    ww = np.minimum(dist, u)**(-s)*wt1*widths[j]
                    if j == 0:
                        rhs[row] -= ww @ (widths[0]*l)**(-s) * Ad/A**2
                    if (j-i)*sign == 2:
                        rhs[row] += 2*ww @ (v[j] @ p.basis(l, q)+(widths[0]*l)**(-s)/A*(j == 0))
    return [base.tolist(), solve(rhs).tolist()]


if __name__ == "__main__":
    print(json.dumps(propose(.22963485289499074, .66619734175)))
