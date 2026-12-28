"""delta_proof/small675.md（an <= 6.75 の小勾配評価）の各式を鎖全体の行列で確かめる（浮動小数。証明ではない）。

使い方:  python -X utf8 -B small_check.py 3516 [6000 ...]
"""
import os
import sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
import numpy as np
from math import sqrt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'claude_residual_proof'))
from direct import dF, m1


def run(n, tau=6.75):
    x = np.arange(1, n+1, dtype=np.float64)
    xc = x - (n+1)/2
    diff = x[:, None] - x
    C = 1/(np.abs(diff) + np.eye(n)) - np.eye(n)
    t = 1/x
    R = float(t @ t)
    lam, V = np.linalg.eigh(C)
    order = np.argsort(-lam)
    lam = lam[order]
    V = np.ascontiguousarray(V[:, order])
    V *= np.sign(V[0])
    p = V[0].copy()
    q = (t @ V)/p
    even = (V[-1]*V[0]) > 0
    Dl = lam[:, None] - lam
    mask = even[:, None] != even[None, :]
    Aeig = np.zeros((n, n))
    np.divide(2*np.outer(p, p), Dl, out=Aeig, where=mask)
    A = V @ Aeig @ V.T
    B = V @ (q[:, None]*Aeig*q) @ V.T
    del Aeig
    star2 = lambda M: float(np.sum(M*M))/n
    ip = lambda M1, M2: float(np.sum(M1*M2))/n
    comm = lambda a, b: a @ b - b @ a
    Tm = np.outer(t, t)/R
    E1 = np.zeros((n, n)); E1[0, 0] = 1
    Hs = {'b': E1, 'd': Tm}
    U = {'b': A, 'd': B/R}
    eps = {'b': -1, 'd': 1}
    Vs, L, Dg, G, W = {}, {}, {}, {}, {}
    for s in 'bd':
        Vs[s] = diff*U[s]
        anti = (xc[:, None]*U[s] + U[s]*xc[None, :])/(n + eps[s])
        L[s] = n*(Hs[s] + Hs[s][::-1, ::-1] + comm(C, anti)) - 2*np.eye(n)
        Dg[s] = np.diag(L[s]).copy()
        y = np.cumsum(Dg[s])[:-1]/(2*n)
        Y = np.diag(y, 1) - np.diag(y, -1)
        G[s] = n*comm(C, Y)
        W[s] = (xc[:, None]*Vs[s] + Vs[s]*xc[None, :])/(n + eps[s]) + diff*Y
        assert np.abs(np.diag(L[s] + G[s])).max() < 1e-8
    Vv = Vs['d'] + Vs['b']/2
    F_ = L['d'] - 1.778*C
    E_ = L['b']
    Vm = Vv - .45*C
    Dm = Vs['d'] - .30*C
    w_, u_, k_ = 6.0, 19.0, 2.235
    print(f"n={n}")
    # (2)
    for s in 'bd':
        for j in 'bd':
            lhs = ip(Vs[s], G[j])
            rhs = -(n + eps[s])/(2*n)*float(Dg[s] @ Dg[j])/n
            print(f"  (2) <V_{s},G_{j}>_* = {lhs:+.8f}   -(n+eps)/(2n)<D,D>_* = {rhs:+.8f}")
    # C 固有基底の非対角
    def offpart(M):
        Me = V.T @ M @ V
        d = np.diag(Me).copy()
        return float(np.sum(Me*Me) - d @ d)/n, d
    oE, dE = offpart(E_)
    oF, dF_ = offpart(F_)
    oVb, dVb = offpart(Vs['b'])
    oVd, dVd = offpart(Vs['d'])
    print(f"  §4  |O E|^2={oE:.4f} (<=.764)  |O F|^2={oF:.4f} (<=.321)  |O V_b|^2={oVb:.5f} (<=.050)  |O V_d|^2={oVd:.5f} (<=.025)")
    lhs3 = -.5*ip(Vm, G['d']) + .25*ip(Dm, G['b'])
    print(f"  (3) 左辺 {lhs3:+.6f} <= k|O V_d|^2 + 1/n = {k_*oVd + 1/n:.6f}   (kappa/2 |D_f|^2 - <D_e,D_f>/(4n) = {(n+1)/(4*n)*float(Dg['d'] @ Dg['d'])/n - float(Dg['b'] @ Dg['d'])/(4*n*n):+.6f})")
    print(f"  (4) |W_f|^2={star2(W['d']):.5f} <= |V_d|^2-.183 = {star2(Vs['d']) - .183:.5f}    |W_e|^2={star2(W['b']):.5f} <= |V_b|^2-.154 = {star2(Vs['b']) - .154:.5f}")
    print(f"      |V_b|^2={star2(Vs['b']):.5f} (<2.373)  |V_d|^2={star2(Vs['d']):.5f} (<.774)   |F+G_f|^2/|F|^2={star2(F_ + G['d'])/star2(F_):.4f}, |E+G_e|^2/|E|^2={star2(E_ + G['b'])/star2(E_):.4f} (<=2.235)")
    # §5: 対角の式
    vdiag = dVb/2 + dVd - .45*lam
    Ddiag = dVd - .30*lam
    I5 = ((dF_ - w_*vdiag)**2 + (k_ - 1)*dF_**2 + tau**2*dVd**2)/(4*w_) + ((dE + u_*Ddiag)**2 + (k_ - 1)*dE**2 + tau**2*dVb**2)/(8*u_) \
        + 2.4*dVd + .9*(lam*dVb - 1) + 1.1*(lam*dVd - 1)
    print(f"  §5  E I = {float(np.mean(I5)):.5f} (<2.711)   E d={np.mean(dVd):+.2e}  E(lambda A)={np.mean(lam*dVb):.6f} (1-1/n={1-1/n:.6f})  E(lambda d)={np.mean(lam*dVd):.6f}")
    # (1) の右辺を実際の行列で
    rhs1 = (star2(F_ + G['d'] - w_*Vm) + tau**2*star2(W['d']))/(4*w_) + (star2(E_ + G['b'] + u_*Dm) + tau**2*star2(W['b']))/(8*u_)
    val, *_ = dF(n, tau/n)
    mm = m1(n)
    print(f"  (1) 右辺（実際の行列）= {rhs1:.5f}  （証明の上界 2.629）   実際の -rho/a = {mm - val:.5f}   m_1={mm:.5f}  Delta F/a={val:.5f}")
    print(f"      {'OK' if mm - val <= rhs1 <= 2.629 else '<<<<<< 不整合'}", flush=True)


if __name__ == '__main__':
    for a in sys.argv[1:]:
        run(int(a))
