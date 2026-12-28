"""Float prototype of the Thomson-flow certificate; how wide can an a-interval be?"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from core import model, sources, main_term_coeff, deltaF

def flow(n, astar, S):
    """Near-optimal antisymmetric A for source S at gradient astar (float)."""
    K, _ = model(n, astar)
    w, V = np.linalg.eigh(K)
    P = V**2
    L = np.eye(n) - P.T@P
    mu = np.trace(S)/n
    s = np.einsum('ij,ij->j', V, S@V) - mu
    y = np.linalg.solve(L + np.ones((n, n))/n, s)
    Y = V@np.diag(y)@V.T
    Nm = Y - np.diag(np.diag(Y)) - S + mu*np.eye(n)
    Nh = V.T@Nm@V
    d = w[:, None]-w[None, :]
    np.fill_diagonal(d, 1.0)
    Ah = Nh/d
    np.fill_diagonal(Ah, 0.0)
    A = V@Ah@V.T
    return (A-A.T)/2

def M_parts(n, S, A):
    C, _ = model(n, 0.0)
    i = np.arange(1, n+1, dtype=float)
    B = C@A - A@C
    M0 = S + B
    diag_err = np.abs(np.diag(M0) - np.trace(S)/n).max()
    M0 = M0 - np.diag(np.diag(M0))
    M1 = (i[:, None]-i[None, :])*A
    return M0, M1, diag_err

def bound(n, astar, alist):
    s = sources(n)
    Sv = s["df"]+0.5*s["de"]
    fl = {k: M_parts(n, S, flow(n, astar, S)) for k, S in (("f", s["sf"]), ("v", Sv), ("e", s["se"]), ("d", s["df"]))}
    m1 = main_term_coeff(n)
    out = []
    for a in alist:
        M = {k: v[0]+a*v[1] for k, v in fl.items()}
        nf, nv, ne, nd = (np.linalg.norm(M[k]) for k in "fved")
        h = m1*a - 0.5*(nf*nv - np.sum(M["f"]*M["v"])) - 0.5*ne*nd
        out.append(h/a)
    return m1, out, max(v[2] for v in fl.values())

if __name__ == "__main__":
    n = int(sys.argv[1])
    ratios = (0.25, 0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0, 4.0)
    for astar in (1/(20*n**3), 1e-6, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3):
        m1, out, de = bound(n, astar, [astar*r for r in ratios])
        print("n=%d a*=%.2e m1=%.3f true dF/a=%.3f | certified h/a at a/a*=%s: %s (diag err %.1e)" % (
            n, astar, m1, deltaF(n, astar)/astar, ratios, " ".join("%+.3f" % x for x in out), de))
