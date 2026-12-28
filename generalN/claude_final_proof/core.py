"""Core numerics (float) for the exit-Zeno criterion.  beta = 1.

Indices: exit = 0 (eliminated), internal sites 1..n, entrance = n, N = n+1.
K(h) = C + h diag(1..n),  C_ij = 1/|i-j|,  t_i = 1/i,  R = t.t
h = +a : downhill,  h = -a : uphill.

G_g(S1,S2) = <S1, N_g^+ S2>,  N_g = off + g^-2 ad_K^2   (g = 0: commutant limit)
F_g(h)     = G_g(T/R, T/R - E_n)
Delta F_g  = F_g(-a) - F_g(a)   (> 0  =>  downhill wins at this g for all large r)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


def model(n, h):
    i = np.arange(1, n+1, dtype=float)
    C = 1/(abs(i[:, None]-i) + np.eye(n)) - np.eye(n)
    return C + np.diag(h*i), 1/i


def sources(n):
    """Matrix sources.  Returns dict of n x n symmetric matrices."""
    i = np.arange(1, n+1, dtype=float)
    t = 1/i
    R = t@t
    T = np.outer(t, t)/R
    Tp = T[::-1, ::-1].copy()
    E1 = np.zeros((n, n)); E1[0, 0] = 1
    En = np.zeros((n, n)); En[-1, -1] = 1
    return dict(T=T, Tp=Tp, E1=E1, En=En,
                sf=Tp+T, se=E1+En, df=Tp-T, de=En-E1)


def main_term_coeff(n):
    """M_1 / a = u (4 z + n - 1) / ||C||_F^2  (exact closed form, float evaluation)."""
    i = np.arange(1, n+1, dtype=float)
    t = 1/i
    R = t@t
    C, _ = model(n, 0.0)
    u = t@C@t/R
    z = (n+1)/2 - np.sum(1/i)/R
    return u*(4*z+n-1)/np.sum(C*C)


class Form:
    """Bilinear form G_g for K = K(a).  g = 0 is the commutant (F-criterion) limit."""
    def __init__(self, n, a, g=0.0):
        self.n = n
        K, self.t = model(n, a)
        self.K = K
        self.w, self.V = np.linalg.eigh(K)
        V = self.V
        if g > 0:
            d = self.w[:, None]-self.w[None, :]
            self.rho = 1/(1+(d/g)**2)
        else:
            self.rho = np.eye(n)
        if g > 0:
            Q = np.empty((n, n))
            for i in range(n):
                B = V*V[i][None, :]
                Q[i] = np.einsum('aj,aj->a', B@self.rho, B)
        else:
            P = V**2
            Q = P@P.T
        self.Q = Q

    def Rop(self, S):
        V = self.V
        return V@((V.T@S@V)*self.rho)@V.T

    def potential(self, S):
        """W with N_g W = S - (tr S/n) I, tr W = 0."""
        n = self.n
        S0 = S - np.trace(S)/n*np.eye(n)
        RS = self.Rop(S0)
        d = np.linalg.solve(np.eye(n)-self.Q + np.ones((n, n))/n, np.diag(RS))
        W = RS + self.Rop(np.diag(d))
        return W - np.trace(W)/n*np.eye(n)

    def G(self, S1, S2):
        return float(np.sum(S1*self.potential(S2)))


def deltaF(n, a, g=0.0):
    f = Form(n, a, g)
    s = sources(n)
    return f.G(s["sf"], s["df"]+0.5*s["de"]) - 0.5*f.G(s["se"], s["df"])


def F_single(n, h, g=0.0):
    """F_g(h) = G(T, T - E_n) for K(h)."""
    f = Form(n, h, g)
    s = sources(n)
    return f.G(s["T"], s["T"]-s["En"])
