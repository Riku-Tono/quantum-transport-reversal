"""Float prototype, improved bound: K-direction removed exactly (and optionally K^2)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from core import model, sources, main_term_coeff, deltaF
from proto_flow import flow, M_parts

def bound2(n, astar, alist, use_K2=False):
    s = sources(n)
    Sv = s["df"]+0.5*s["de"]
    fl = {k: M_parts(n, S, flow(n, astar, S)) for k, S in (("f", s["sf"]), ("v", Sv), ("e", s["se"]), ("d", s["df"]))}
    C, _ = model(n, 0.0)
    m1 = main_term_coeff(n)
    out = []
    for a in alist:
        K, _ = model(n, a)
        basis = [C]
        if use_K2:
            K2 = K@K; basis.append(K2-np.diag(np.diag(K2)))
        Bm = np.array([b.ravel() for b in basis]).T
        def perp(M):
            c = np.linalg.lstsq(Bm, M.ravel(), rcond=None)[0]
            return M - (Bm@c).reshape(n, n), c
        Mp = {}; co = {}
        for k, v in fl.items():
            Mp[k], co[k] = perp(v[0]+a*v[1])
        nf, nv, ne, nd = (np.linalg.norm(Mp[k]) for k in "fved")
        rem1 = 0.5*(nf*nv - np.sum(Mp["f"]*Mp["v"]))
        rem2 = 0.25*(ne*nd + np.sum(Mp["e"]*Mp["d"]))
        if use_K2:
            Gm = Bm.T@Bm
            # Galerkin part with exact pairings kappa = Gm c  (true for exact potentials; here use c from flows as proxy)
            gal = (co["f"]@Gm@co["v"]) - 0.5*(co["e"]@Gm@co["d"])
            out.append((gal - rem1 - rem2)/a)
        else:
            out.append((m1*a - rem1 - rem2)/a)
    return m1, out

if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1].split(",")]:
        for astar in (1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3):
            ratios = (0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0)
            m1, out = bound2(n, astar, [astar*r for r in ratios])
            m1, out2 = bound2(n, astar, [astar], True)
            print("n=%d a*=%.0e m1=%.3f true=%.3f | h/a at a/a*=%s: %s | with K^2 at a*: %+.3f" % (
                n, astar, m1, deltaF(n, astar)/astar, ratios, " ".join("%+.3f" % x for x in out), out2[0]))
        sys.stdout.flush()
