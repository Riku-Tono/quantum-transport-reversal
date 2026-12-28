"""共通の部品（浮動小数点。証明には使わない）。

記号は ../residual_proof の edge.md, taper.md, reduction.md と ../toeplitz_proof/finite.md に従う。
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
import numpy as np
from math import pi

Z2 = pi**2/6
Z3 = 1.2020569031595942


def tails(K):
    """h_i = sum_{r>=i} r^-2, p_i = sum_{r>=i} r^-3 (i = 1..K+2)。添字 0 は使わない。"""
    i = np.arange(1, K+3, dtype=np.float64)
    h = np.empty(K+4)
    p = np.empty(K+4)
    h[1:K+3] = Z2 - np.concatenate(([0.0], np.cumsum(i**-2)[:-1]))
    p[1:K+3] = Z3 - np.concatenate(([0.0], np.cumsum(i**-3)[:-1]))
    # 大きい i では桁落ちを避けてオイラー・マクローリン展開を使う
    hEM = 1/i + 1/(2*i**2) + 1/(6*i**3) - 1/(30*i**5) + 1/(42*i**7)
    pEM = 1/(2*i**2) + 1/(2*i**3) + 1/(4*i**4) - 1/(12*i**6) + 1/(12*i**8)
    big = i > 50
    h[1:K+3][big] = hEM[big]
    p[1:K+3][big] = pEM[big]
    h[0] = np.nan
    p[0] = np.nan
    h[K+3] = np.nan
    p[K+3] = np.nan
    return h, p


def wseq(kind, K, h, p):
    """端の列 w^d_i = i p_{i+1}, w^b_i = i p_{i+1} - h_{i+1} (i = 0..K, w_0 = 0)。"""
    k = np.arange(0, K+1)
    out = np.zeros(K+1)
    out[1:] = k[1:]*p[k[1:]+1]
    if kind == 'b':
        out[1:] -= h[k[1:]+1]
    return out


def edge_kernel(I, Jc, h, p, s):
    """端の核 D^s_{ij} (finite.md §3)。I は列ベクトル、Jc は行ベクトルの添字。対角はゼロ。"""
    i = np.minimum(I, Jc).astype(np.int64)
    j = np.maximum(I, Jc).astype(np.int64)
    r = j - i
    top = len(p) - 2

    def w(kind, k):
        k = np.asarray(k)
        kk = np.clip(k, 1, top - 1)
        out = np.where(k >= 1, kk*p[kk+1], 0.0)
        if kind == 'b':
            out = out - np.where(k >= 1, h[kk+1], 0.0)
        return out

    def Dw(kind):
        t1 = np.where(r > 1, (w(kind, j-1) - w(kind, i))/np.maximum(1, r-1), 0.0)
        t2 = (w(kind, i-1) - w(kind, j))/(r+1)
        return t1 + t2

    base = (h[i] - h[j])/np.maximum(1, r)
    if s == 'b':
        out = base + Dw('b')
    elif s == 'd':
        out = base - 2.0/(i*j) + Dw('d')
    else:
        out = (base - 2.0/(i*j) + Dw('d')) + (base + Dw('b'))/2
    return np.where(r == 0, 0.0, out)


def chain(m):
    """長さ m の鎖の厳密解 A, B（[C,A]=E_1-E_m, [C,B]=tt^T-t't'^T）を固有分解で作る。"""
    x = np.arange(1, m+1, dtype=np.float64)
    r = x[:, None] - x
    C = 1/(np.abs(r) + np.eye(m)) - np.eye(m)
    t = 1/x
    L, V = np.linalg.eigh(C)
    q = (t @ V)/V[0]
    S = V[1:].T @ V[:-1]
    U = (S - S.T)/(q[:, None] + q)
    A = V @ U @ V.T
    B = V @ (q[:, None]*U*q) @ V.T
    return x, r, C, t, L, V, q, A, B


def repair(C, H):
    """反対称行列 H に上隣接列 Y(cumsum z), z_i=(CH)_{ii} を加えて diag[C,H]=0 にする。"""
    z = np.sum(C*H.T, axis=1)
    y = np.cumsum(z)[:-1]
    Y = np.diag(y, 1)
    return H + Y - Y.T, z, y


# (c_s, b_s, omega_s, gamma, d)  edge.md §1, §3
CONST = {'b': (5.5, 1.0, 1.0, 2, 0), 'd': (2.75, .5, 0.0, 2, 2), 'v': (2.167, .5, .5, 3, 2)}


def edge_flows(m):
    """reduction.md §3 の候補 H_b, H_d, H_v（幅 m）。"""
    x, r, C, t, L, V, q, A, B = chain(m)
    Rm = t @ t
    alpha = 1/(2*Rm)
    J = np.sign(r)*C**2          # J/alpha
    f = (m - x)/(m - 1)
    Hs = {}
    for s, W in (('b', A/alpha), ('d', (B/Rm)/alpha)):
        Hs[s] = repair(C, f[:, None]*(W - J)*f)[0]
    Hs['v'] = Hs['d'] + Hs['b']/2
    return C, Hs, alpha


def w_of(s, m, h, p):
    if s == 'b':
        return wseq('b', m, h, p)
    if s == 'd':
        return wseq('d', m, h, p)
    return wseq('d', m, h, p) + wseq('b', m, h, p)/2
