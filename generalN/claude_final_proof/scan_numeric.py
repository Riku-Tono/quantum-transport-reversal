"""Floating-point survey (NOT a proof): Delta F / a, the exact main term m1, the flow bound,
and the B criterion over the formerly unproven region  1/(20 n^3) < a < 0.3, for n up to 2048.

    python scan_numeric.py [n1,n2,...]
"""
import os, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
from core import model, sources, main_term_coeff

def survey(n, a):
    K, t = model(n, a)
    w, V = np.linalg.eigh(K)
    P = V**2
    R = t@t
    L = np.eye(n) - P.T@P + np.ones((n, n))/n
    ovL, ovR = V.T@t, V.T@t[::-1]
    fL, fR = ovL**2/R, ovR**2/R
    eR, eL = P[-1], P[0]
    sf, se, df, de = fR+fL, eR+eL, fR-fL, eR-eL
    sv = df + 0.5*de
    cen = lambda x: x - x.mean()
    Y = np.linalg.solve(L, np.column_stack([cen(sf), cen(se), cen(sv), cen(df)]))
    Y -= Y.mean(0)
    G = lambda i, x: float(Y[:, i]@cen(x))
    dF = G(0, sv) - 0.5*G(1, df)
    # K-direction and the optimal flow bound (m=1)
    wc = w - w.mean()
    nC = wc@(wc - P.T@(P@wc))
    Gp = lambda i, x, y: G(i, y) - (wc@x)*(wc@y)/nC
    gff, gvv, gfv = Gp(0, sf, sf), Gp(2, sv, sv), Gp(0, sf, sv)
    gee, gdd, ged = Gp(1, se, se), Gp(3, df, df), Gp(1, se, df)
    bound = (wc@sf)*(wc@sv)/nC - 0.5*(np.sqrt(gff*gvv) - gfv) - 0.25*(np.sqrt(gee*gdd) + ged)
    Bdn, Bup = float(np.sum(eR/ovL**2)), float(np.sum(eL/ovR**2))
    return dF/a, bound/a, Bdn, Bup, float(np.abs(ovL).min())

if __name__ == "__main__":
    ns = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [33, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024]
    print("n | m1 | min dF/a (at a) | max dF/a | min optimal-flow bound/a (at a) | min (Bup-Bdn)/Bdn (at a) | min |t.v_j| downhill | points")
    for n in ns:
        t0 = time.time()
        alo = 1/(20*n**3)
        grid = np.exp(np.linspace(np.log(alo), np.log(0.3), 28))
        rows = [(a,)+survey(n, a) for a in grid]
        m1 = main_term_coeff(n)
        i1 = min(range(len(rows)), key=lambda i: rows[i][1])
        i2 = min(range(len(rows)), key=lambda i: rows[i][2])
        i3 = min(range(len(rows)), key=lambda i: (rows[i][4]-rows[i][3])/rows[i][3])
        print("%d | %.4f | %.4f (a=%.2e) | %.4f | %.4f (a=%.2e) | %.3e (a=%.2e) | %.2e | %d  [%.0fs]" % (
            n, m1, rows[i1][1], rows[i1][0], max(r[1] for r in rows), rows[i2][2], rows[i2][0],
            (rows[i3][4]-rows[i3][3])/rows[i3][3], rows[i3][0], min(r[5] for r in rows), len(rows), time.time()-t0), flush=True)
