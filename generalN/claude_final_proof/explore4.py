"""Galerkin with span{K,...,K^m}: remainder and Cauchy-Schwarz bound."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from explore1 import model

def run(n, a, mmax=4):
    K, t = model(n, a)
    w, V = np.linalg.eigh(K)
    P = V**2
    R = t@t
    L = np.eye(n) - P.T@P
    Li = np.linalg.pinv(L + np.ones((n, n))/n) - np.ones((n, n))/n
    fL = (V.T@t)**2/R; fR = (V.T@t[::-1])**2/R
    eR = P[-1]; eL = P[0]
    sf, df, de, se = fR+fL, fR-fL, eR-eL, eR+eL
    tot = sf@Li@df + 0.5*sf@Li@de - 0.5*df@Li@se
    ws = (w - w.mean())/ (w.max()-w.min())
    res = []
    for m in range(1, mmax+1):
        B = np.column_stack([ws**k - np.mean(ws**k) for k in range(1, m+1)])
        Gm = B.T@L@B
        proj = B@np.linalg.solve(Gm, B.T)       # Galerkin approx of L^+
        Gp = Li - proj
        main = sf@proj@df + 0.5*sf@proj@de - 0.5*df@proj@se
        # optimal CS over pairing: rho = Gp(sf, df+de/2) + Gp(-se/2, df)
        u = [sf, -se/2]; v = [df+de/2, df]
        Guu = np.array([[x@Gp@y for y in u] for x in u]); Gvv = np.array([[x@Gp@y for y in v] for x in v])
        # best bound = sum of singular values of Guu^{1/2} Gvv^{1/2} (nuclear norm)
        eu, Qu = np.linalg.eigh(Guu); ev, Qv = np.linalg.eigh(Gvv)
        Su = Qu@np.diag(np.sqrt(np.maximum(eu, 0)))@Qu.T; Sv = Qv@np.diag(np.sqrt(np.maximum(ev, 0)))@Qv.T
        cs = np.linalg.svd(Su@Sv, compute_uv=False).sum()
        res.append((main/a, (tot-main)/a, cs/a))
    return tot/a, res

if __name__ == "__main__":
    for n in (33, 128, 512):
        print("n", n)
        for a in (1e-5, 1e-3, 1e-2, 0.03, 0.1, 0.3):
            tot, res = run(n, a)
            print("  a=%.0e tot/a=%.4f | " % (a, tot) + " | ".join("m=%d main=%.3f rem=%+.3f CS=%.3f" % (m+1, r[0], r[1], r[2]) for m, r in enumerate(res)))
        sys.stdout.flush()
