"""数列 Q_m (../residual_proof/reduction.md §2-4) の浮動小数点による再現。証明ではない。

使い方:  python -X utf8 -B explore_Q.py 1024 5000
"""
import sys
import time
import numpy as np
from math import sqrt
from common import Z2, tails, edge_kernel, edge_flows, w_of, CONST


def Qm(m, verbose=True):
    t0 = time.time()
    C, Hs, alpha = edge_flows(m)
    K0 = 2*m
    h, p = tails(K0 + m + 5)
    k = .305
    n = 2*m
    Hn = float(np.sum(1/np.arange(1, n+1)))
    I = np.arange(1, m+1)[:, None]
    Jr = np.arange(1, m+1)[None, :]
    jj = np.arange(m+1, K0+1)[None, :]
    kk = np.arange(1, m+1)[:, None]
    Cout = 1.0/(jj - kk)
    # W_{kl} = sum_{j>K0} 1/((j-k)(j-l)), k,l = 0..m+1  (reduction.md §4)
    kl = np.arange(0, m+2)
    Hh = np.concatenate(([0.0], np.cumsum(1/np.arange(1, K0+2))))
    d2 = np.concatenate(([0.0], np.cumsum(1/np.arange(1, K0+2)**2.0)))
    with np.errstate(divide='ignore', invalid='ignore'):
        Wm = (Hh[K0 - kl[:, None]] - Hh[K0 - kl[None, :]])/(kl[None, :] - kl[:, None])
    Wm[kl, kl] = Z2 - d2[K0 - kl]
    out = {}
    for s in 'bdv':
        cs, bs, om, gam, dco = CONST[s]
        H = Hs[s]
        CH = C @ H
        A0 = edge_kernel(I, Jr, h, p, s) + CH + CH.T
        np.fill_diagonal(A0, 0.0)
        u = float(np.linalg.norm(A0))
        w = w_of(s, m, h, p)
        B0 = (I - Jr)*H
        idx = np.arange(m-1)
        B0[idx, idx+1] -= w[1:m]
        B0[idx+1, idx] -= w[1:m]
        yb = float(np.linalg.norm(B0))
        y = yb + 2*bs/sqrt(m-1)
        rect2 = float(np.sum((edge_kernel(I, jj, h, p, s) + H.T @ Cout)**2))
        a = np.zeros((m+2, m))
        a[1:m+1] = H
        ii = np.arange(1, m+1)
        a[0] -= dco/ii
        a[ii, ii-1] += gam*h[ii]/2
        a[ii+1, ii-1] -= w[ii]
        a[ii-1, ii-1] += w[ii-1]
        quad = max(float(np.sum(a*(Wm @ a))), 0.0)
        Lr = K0 - m - 1
        Utail = sqrt(quad) + sqrt(m)*(gam + 2*bs)/sqrt(3*Lr**3)
        t2 = 2*rect2 + 2*Utail**2 + cs**2/m**2
        x = sqrt(2*(u*u + 2*t2 + 2*u*cs/m))
        out[s] = dict(u=u, yb=yb, y=y, t=sqrt(t2), x=x, bs=bs, om=om)
    wq = 5.4*k*sqrt(2*n)/(n-1)
    g = (2*sqrt(2)*k*Hn + 5.46)/(n-1)

    def Z(s, even):
        o = out[s]
        l = 2*k*o['om']*1.14/n
        X = k*o['x'] + l + ((wq + g) if even else 0)
        j = (.81*sqrt(2*n)/(n-1)) if even else k*(o['bs'] + o['om'])*sqrt(2/n)
        Y = sqrt(2)*k*o['y'] + j
        return sqrt(m*X*X + 3.2**2*Y*Y/m)

    Zf, Ze, Zv, Zd = Z('d', True), Z('b', True), Z('v', False), Z('d', False)
    Q = (Zf*Zv + Ze*Zd/2)/3.199
    if verbose:
        print(f"m={m}  Q_m={Q:.5f}   Z_f={Zf:.4f} Z_v={Zv:.4f} Z_e={Ze:.4f} Z_d={Zd:.4f}   ({time.time()-t0:.0f}s)")
        for s in 'bdv':
            o = out[s]
            print(f"    {s}: sqrt(m)*u={sqrt(m)*o['u']:.4f}  sqrt(m)*t={sqrt(m)*o['t']:.4f}  sqrt(m)*x={sqrt(m)*o['x']:.4f}  |B_0|/sqrt(m)={o['yb']/sqrt(m):.4f}", flush=True)
    return Q, out


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        Qm(m)
