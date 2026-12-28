"""Sanity check (floating point): Delta F from the definition versus the residual formulas."""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import numpy as np
from math import sqrt

def F_direct(n, a):
    x = np.arange(1, n+1, dtype=float)
    r = x[:, None] - x
    C = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    K = C + a*np.diag(x - (n+1)/2)
    lam, V = np.linalg.eigh(K)
    P = V**2
    t = 1/x; R = t @ t
    f = (t @ V)**2/R
    b = P[-1]
    Mx = np.eye(n) - P.T @ P
    return f @ (np.linalg.pinv(Mx, rcond=1e-11, hermitian=True) @ (f - b))

def flows(n):
    x = np.arange(1, n+1, dtype=float)
    r = x[:, None] - x
    C = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    t = 1/x; R = t @ t
    L, V = np.linalg.eigh(C)
    q = (t @ V)/V[0]
    S = V[1:].T @ V[:-1]
    U = (S - S.T)/(q[:, None] + q)
    A = V @ U @ V.T
    B = V @ (q[:, None]*U*q) @ V.T/R
    xc = x - (n+1)/2
    out = {}
    out['d'] = (np.zeros((n, n)), r*B)
    out['v'] = (np.zeros((n, n)), r*B + r*A/2)
    for name, Um, eps in (('e', A, -1), ('f', B, 1)):
        Vf = (xc[:, None] + xc[None, :])*Um/(n + eps)
        CV = C @ Vf
        M = CV + CV.T
        if name == 'e':
            M[0, 0] += 1; M[-1, -1] += 1
        else:
            M += (np.outer(t, t) + np.outer(t[::-1], t[::-1]))/R
        M[np.diag_indices(n)] -= 2/n
        y = np.cumsum(np.diag(M)/2)[:-1]
        Y = np.diag(y, 1); Y = Y - Y.T
        CY = C @ Y
        M0 = M + CY + CY.T
        np.fill_diagonal(M0, 0)
        out[name] = (M0, r*(Vf + Y))
    return C, R, out

def check(n, a):
    dF = F_direct(n, -a) - F_direct(n, a)
    C, R, fl = flows(n)
    x = np.arange(1, n+1, dtype=float)
    K = C + a*np.diag(x - (n+1)/2)
    lam, V = np.linalg.eigh(K)
    # orthonormal basis of span{off(v_k v_k^T)}
    basis = np.stack([np.outer(V[:, k], V[:, k]) - np.diag(V[:, k]**2) for k in range(n)]).reshape(n, -1)
    Qb, Rb = np.linalg.qr(basis.T)
    keep = np.abs(np.diag(Rb)) > 1e-9*np.abs(np.diag(Rb)).max()
    Qb = Qb[:, keep]
    proj = lambda Mx: Qb @ (Qb.T @ Mx.reshape(-1))
    M = {s: fl[s][0] + a*fl[s][1] for s in 'fevd'}
    G = lambda s, w: proj(M[s]) @ proj(M[w])
    dF_flow = G('f', 'v') - G('e', 'd')/2
    # one-direction decomposition
    c = C.reshape(-1)/np.linalg.norm(C)
    perp = lambda Mx: proj(Mx) - c*(c @ proj(Mx))
    H = np.cumsum(1/x)
    u = t = None
    tt = 1/x
    u0 = tt @ C @ tt/R
    m1 = u0*(3*n + 1 - 4*H[-1]/R)/np.linalg.norm(C)**2
    rho = perp(M['f']) @ perp(M['v']) - perp(M['e']) @ perp(M['d'])/2
    # polarised bound of Lemma A
    nv = np.linalg.norm
    alpha = 1/(2*R)
    Rv1 = fl['v'][1] - 1.5*alpha*C; Rd1 = fl['d'][1] - alpha*C
    Rf0 = fl['f'][0] - 1.778*C/n; Re0 = fl['e'][0]
    Rf = sqrt(nv(Rf0)**2 + a*a*nv(fl['f'][1])**2); Re = sqrt(nv(Re0)**2 + a*a*nv(fl['e'][1])**2)
    P_old = nv(Rv1)*Rf + nv(Rd1)*Re/2
    P_pol = (nv(Rv1)*(Rf + nv(Rf0)) + nv(Rd1)*(Re + nv(Re0))/2)/2
    Cstar = np.sum(Rf0*Rv1) - np.sum(Re0*Rd1)/2
    print(f"n={n} an={a*n:.3f}: dF/a direct={dF/a:.8f} flows={dF_flow/a:.8f} m1+rho/a={m1 + rho/a:.8f}  m1={m1:.5f} rho/a={rho/a:.5f}"
          f"  |rho|/a<=P_n-type {P_old:.4f}, polarised {P_pol:.4f}, C*/2={Cstar/2:.4f}, dim={Qb.shape[1]}")

for n in (13, 24, 40, 64):
    for tau in (0.5, 2.25, 6.4, 15.0):
        check(n, tau/n)
