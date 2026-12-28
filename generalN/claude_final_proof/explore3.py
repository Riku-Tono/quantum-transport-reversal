"""F criterion: K-direction main term versus remainder; Cauchy-Schwarz sizes."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from explore1 import model

def parts(n, a):
    K, t = model(n, a)
    w, V = np.linalg.eigh(K)
    P = V**2
    R = t@t
    L = np.eye(n) - P.T@P
    Li = np.linalg.pinv(L + np.ones((n, n))/n) - np.ones((n, n))/n
    fL = (V.T@t)**2/R; fR = (V.T@t[::-1])**2/R
    eR = P[-1]; eL = P[0]
    sf, df, de, se = fR+fL, fR-fL, eR-eL, eR+eL
    G = lambda x, y: x@Li@y
    wc = w - w.mean()
    nC = wc@L@wc
    Gp = lambda x, y: G(x, y) - (wc@x)*(wc@y)/nC
    tot = G(sf, df) + 0.5*G(sf, de) - 0.5*G(df, se)
    main = (wc@sf)*(wc@df)/nC + 0.5*(wc@sf)*(wc@de)/nC - 0.5*(wc@df)*(wc@se)/nC
    rem = [Gp(sf, df), 0.5*Gp(sf, de), -0.5*Gp(df, se)]
    diag = dict(sfsf=Gp(sf, sf), dfdf=Gp(df, df), dede=Gp(de, de), sese=Gp(se, se))
    return tot, main, rem, diag

if __name__ == "__main__":
    for n in (33, 64, 128, 256, 512):
        print("n", n)
        for a in (1e-7, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3):
            tot, main, rem, d = parts(n, a)
            cs = np.sqrt(d["sfsf"]*d["dfdf"]) + 0.5*np.sqrt(d["sfsf"]*d["dede"]) + 0.5*np.sqrt(d["dfdf"]*d["sese"])
            print("  a=%.0e tot/a=%.4f main/a=%.4f rem/a=[%+.4f %+.4f %+.4f] | Gp: sf=%.3e df/a2=%.3e de/a2=%.3e se=%.3e CS/a=%.3f" % (
                a, tot/a, main/a, rem[0]/a, rem[1]/a, rem[2]/a, d["sfsf"], d["dfdf"]/a**2, d["dede"]/a**2, d["sese"], cs/a))
        sys.stdout.flush()
