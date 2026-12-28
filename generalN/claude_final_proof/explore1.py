"""Exploration: B, F, F_c differences in the gap region. Float only."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys

def model(n, h):
    i = np.arange(1, n+1, dtype=float)
    t = 1/i
    C = 1/(abs(i[:, None]-i) + np.eye(n)) - np.eye(n)
    return C + np.diag(h*i), t

def quantities(n, a):
    """Return B(a),B(-a),F(a),F(-a) and F_c for some c using one diagonalisation of K(a)."""
    K, t = model(n, a)
    w, V = np.linalg.eigh(K)
    P = V**2
    R = t@t
    L = np.eye(n) - P.T@P
    out = {}
    for name, tt, e in (("dn", t, P[-1]), ("up", t[::-1], P[0])):
        ov = V.T@tt
        f = ov**2/R
        out["B"+name] = float(np.sum(e/ov**2))
        for c in (0.0, 0.1, 1.0, 10.0, 100.0):
            Df = np.diag(f)-np.outer(f, f)
            x = np.linalg.solve(L + c*Df + np.ones((n, n))/n, f-e)
            out["F%g" % c + name] = float(f@x)
    return out

if __name__ == "__main__":
    for n in (33, 64, 128, 256):
        print("n", n)
        for an3 in (0.05, 0.3, 1, 3, 10, 30, 100, 300, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6):
            a = an3/n**3
            if a > 0.31: continue
            q = quantities(n, a)
            dB = q["Bup"]-q["Bdn"]
            s = " ".join("%+.3e" % (q["F%gup" % c]-q["F%gdn" % c]) for c in (0.0, 0.1, 1.0, 10.0, 100.0))
            print("  a=%.3e an3=%8.2g  Bdn=%.4e Bup=%.4e dB/B=%+.3e | dF_c: %s" % (a, an3, q["Bdn"], q["Bup"], dB/q["Bdn"], s))
        sys.stdout.flush()
