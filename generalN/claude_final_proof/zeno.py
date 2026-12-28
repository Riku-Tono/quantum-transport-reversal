"""Exit-Zeno limit (x -> infinity) at finite internal dephasing g.
F_g(h) = tr W / n,  (i/g)[K,W] + off W = E_n - T/R,  t^T W t = 0.
Real part W_r solves (off + g^-2 ad_K^2) W_r = S.  Woodbury reduction to n x n.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from explore1 import model

class Zeno:
    def __init__(self, n, a, g):
        self.n, self.a, self.g = n, a, g
        K, t = model(n, a)
        self.K, self.t = K, t
        self.w, self.V = np.linalg.eigh(K)
        d = self.w[:, None]-self.w[None, :]
        self.rho = 1/(1+(d/g)**2) if g > 0 else np.eye(n)
        V = self.V
        Q = np.empty((n, n))
        for i in range(n):
            B = V*V[i][None, :]          # B[i',j] = V[i,j] V[i',j]
            Q[i] = np.einsum('aj,aj->a', B@self.rho, B)
        self.Q = Q
    def Rop(self, S):
        V = self.V
        return V@((V.T@S@V)*self.rho)@V.T
    def solve(self, S):
        """Return W (real part) with N W = S (S traceless symmetric), tr-free gauge fixed later."""
        n = self.n
        RS = self.Rop(S)
        d = np.linalg.lstsq(np.eye(n)-self.Q + np.ones((n, n))/n, np.diag(RS), rcond=None)[0]
        return RS + self.Rop(np.diag(d))
    def G(self, S1, S2):
        return float(np.sum(S1*self.solve(S2 - np.trace(S2)/self.n*np.eye(self.n))) )

def deltaF(n, a, g):
    z = Zeno(n, a, g)
    t = z.t; R = t@t
    T = np.outer(t, t)/R; Tp = np.outer(t[::-1], t[::-1])/R
    E1 = np.zeros((n, n)); E1[0, 0] = 1
    En = np.zeros((n, n)); En[-1, -1] = 1
    Fdn = z.G(T, T-En); Fup = z.G(Tp, Tp-E1)
    return Fup-Fdn, Fdn, Fup

if __name__ == "__main__":
    ns = [int(x) for x in sys.argv[1].split(",")]
    for n in ns:
        for a in (1e-4, 1e-2, 0.1, 0.3):
            row = []
            for g in (1e-6, 0.01, 0.03, 0.1, 0.3, 1, 2, 3, 5, 10, 30):
                d, _, _ = deltaF(n, a, g)
                row.append("%+.3f" % (d/a))
            print("n=%d a=%g  dF_g/a over g=(1e-6,.01,.03,.1,.3,1,2,3,5,10,30): %s" % (n, a, " ".join(row)))
            sys.stdout.flush()
