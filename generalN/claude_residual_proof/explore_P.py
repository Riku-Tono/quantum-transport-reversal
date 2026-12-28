"""数列 P_n (../residual_proof/reduction.md §1) と偏極版の浮動小数点による再現。証明ではない。

使い方:  python -X utf8 -B explore_P.py 1024 3516
出力の記号: |M|_* = ||M||_F / sqrt(n)。
  Vv = |V_v - 1.5 alpha_n C|_*,  Vd = |V_d - alpha_n C|_*,
  f0 = |n R_{f,0}|_*, e0 = |n R_{e,0}|_*, f1 = |R_{f,1}|_*, e1 = |R_{e,1}|_*,
  P_n(tau)  = Vv sqrt(f0^2 + tau^2 f1^2) + Vd sqrt(e0^2 + tau^2 e1^2)/2,
  C*        = <n R_{f,0}, R_{v,1}>/n - <n R_{e,0}, R_{d,1}>/(2n),
  Phat(tau) = (P_n(tau) + P_n(0))/2,   Ptilde(tau) = (P_n(tau) + |C*|)/2   (報告 §2)。
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import sys
import time
import numpy as np
from math import sqrt


def Pn(n, taus=(2.25, 6.4, 12.8), verbose=True):
    t0 = time.time()
    x = np.arange(1, n+1, dtype=np.float64)
    r = x[:, None] - x
    C = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    t = 1/x
    R = t @ t
    L, V = np.linalg.eigh(C)
    q = (t @ V)/V[0]
    S = V[1:].T @ V[:-1]
    U = (S - S.T)/(q[:, None] + q)
    A = V @ U @ V.T
    B = V @ (q[:, None]*U*q) @ V.T/R
    del U, S, V
    xc = x - (n+1)/2
    alpha = 1/(2*R)
    nv = np.linalg.norm
    sq = sqrt(n)
    Rv1 = r*B + r*A/2 - 1.5*alpha*C
    Rd1 = r*B - alpha*C
    vals = dict(Vv=nv(Rv1)/sq, Vd=nv(Rd1)/sq)
    flows = {}
    for name, Um, eps in (('e', A, -1), ('f', B, 1)):
        Vf = (xc[:, None] + xc[None, :])*Um/(n + eps)
        CV = C @ Vf
        M = CV + CV.T
        if name == 'e':
            M[0, 0] += 1
            M[-1, -1] += 1
        else:
            M += (np.outer(t, t) + np.outer(t[::-1], t[::-1]))/R
        M[np.diag_indices(n)] -= 2/n
        y = np.cumsum(np.diag(M)/2)[:-1]
        Y = np.diag(y, 1)
        Y = Y - Y.T
        CY = C @ Y
        M0 = M + CY + CY.T
        np.fill_diagonal(M0, 0)
        flows[name] = (M0, r*(Vf + Y))
    del A, B
    Rf0 = flows['f'][0] - 1.778*C/n
    Re0 = flows['e'][0]
    vals.update(f0=nv(Rf0)*sq, e0=nv(Re0)*sq, f1=nv(flows['f'][1])/sq, e1=nv(flows['e'][1])/sq)
    cstar = float(np.sum(Rf0*Rv1) - np.sum(Re0*Rd1)/2)
    P = lambda tau: (vals['Vv']*sqrt(vals['f0']**2 + tau**2*vals['f1']**2)
                     + .5*vals['Vd']*sqrt(vals['e0']**2 + tau**2*vals['e1']**2))
    if verbose:
        print(f"n={n}  Vv={vals['Vv']:.5f} Vd={vals['Vd']:.5f} f0={vals['f0']:.5f} e0={vals['e0']:.5f} f1={vals['f1']:.5f} e1={vals['e1']:.5f}"
              f"  C*={cstar:+.5f}  P_n(0)={P(0):.5f}  ({time.time()-t0:.0f}s)")
        for tau in taus:
            print(f"    tau={tau}: P_n={P(tau):.5f}  Phat={(P(tau)+P(0))/2:.5f}  Ptilde={(P(tau)+abs(cstar))/2:.5f}", flush=True)
    return vals, cstar


if __name__ == '__main__':
    for n in map(int, sys.argv[1:]):
        Pn(n)
