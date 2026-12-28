"""端の補正の鋭い評価 (../residual_proof/edge.md (2)-(4)) を幅 m で浮動小数点評価する。証明ではない。

候補は reduction.md §3 の H_s、無限和は j <= 8m を直接足し、残りを edge.md §3 の部分和で抑える。
丸めの管理と整数化はしていない。edge.md の余裕 10^-4 も足していない。
出力: 各 n/m に対し、am = tau での「M - 上界」（M = 2.19）。左が edge.md (4)、右が三角不等式だけの評価。
使い方:  python -X utf8 -B edge_sharp.py 1024
"""
import sys
import time
import numpy as np
from math import sqrt
from common import tails, edge_kernel, edge_flows, w_of, CONST


def constants(m, Kmult=8, verbose=True):
    t0 = time.time()
    C, Hs, alpha = edge_flows(m)
    K = Kmult*m
    h, p = tails(K + m + 5)
    I = np.arange(1, m+1)[:, None]
    Jr = np.arange(1, m+1)[None, :]
    kk = np.arange(1, m+1)[:, None]
    out = {}
    blocks = {}
    for s in 'bdv':
        cs, bs, om, gam, dco = CONST[s]
        H = Hs[s]
        CH = C @ H
        A0 = edge_kernel(I, Jr, h, p, s) + CH + CH.T
        np.fill_diagonal(A0, 0.0)
        core = float(np.linalg.norm(A0))
        w = w_of(s, m, h, p)
        B0 = (I - Jr)*H
        idx = np.arange(m-1)
        B0[idx, idx+1] -= w[1:m]
        B0[idx+1, idx] -= w[1:m]
        head = 0.0
        for a0 in range(m+1, K+1, m):
            jj = np.arange(a0, min(a0+m, K+1))[None, :]
            head += float(np.sum((edge_kernel(I, jj, h, p, s) + H.T @ (1.0/(jj - kk)))**2))
        a = np.zeros((m+2, m))
        a[1:m+1] = H
        ii = np.arange(1, m+1)
        a[0] -= dco/ii
        a[ii, ii-1] += gam*h[ii]/2
        a[ii+1, ii-1] -= w[ii]
        a[ii-1, ii-1] += w[ii-1]
        P = np.cumsum(a, axis=0)
        Lr = K - m - 1
        far = float(np.linalg.norm(P[-1]))/sqrt(Lr) + (sqrt(m+1)*float(np.linalg.norm(P[:-1])) + sqrt(m)*(gam + 2*bs))/sqrt(3*Lr**3)
        tail = sqrt(2*(head + far**2) + (cs/m)**2)
        out[s] = dict(x=sqrt(2*(core**2 + 2*tail**2 + 2*core*cs/m)), y=float(np.linalg.norm(B0)) + 2*bs/sqrt(m-1), core=core, tail=tail)
        blocks[s] = (A0, B0)
    dist = np.abs(I - Jr)
    Hh = np.concatenate(([0.0], np.cumsum(1/np.arange(1, m+1))))
    Q = 4*(h[dist+1] - Hh[np.maximum(0, dist-1)]/np.maximum(1, dist))
    np.fill_diagonal(Q, 0.0)
    dot = lambda u, v: float(np.sum(u*v))
    (b, Bb), (d, Bd), (v, Bv) = blocks['b'], blocks['d'], blocks['v']
    signs = (dot(b, Q), dot(d, Q), -2*dot(d, Bv) - 2*dot(v, Bd) + dot(b, Bd) + dot(d, Bb), 2*dot(Q, Bv) - dot(Q, Bd))
    if verbose:
        print(f"m={m} K={K} ({time.time()-t0:.0f}s)")
        for s in 'bdv':
            o = out[s]
            print(f"  {s}: sqrt(m)*(x, core, tail)=({sqrt(m)*o['x']:.4f}, {sqrt(m)*o['core']:.4f}, {sqrt(m)*o['tail']:.4f})  y/sqrt(m)={o['y']/sqrt(m):.4f}")
        print(f"  edge.md (2): <A_b,Q>={signs[0]:.3f} (>= -6)  <A_d,Q>={signs[1]:.3f} (>= 5.5)  mixed={signs[2]:.3f} (>= 0)  (2<Q,B_v>-<Q,B_d>)/m={signs[3]/m:.3f} (>= 0)", flush=True)
    return out, signs


def caps(n, m, c):
    Hn = float(np.sum(1/np.arange(1, n+1)))
    k = .305
    w = k*5.4*sqrt(2*n)/(n-1)
    g = (k*2*sqrt(2)*Hn + 5.46)/(n-1)
    res = {}
    for s in 'bdv':
        o = c[s]
        cs, bs, om, _, _ = CONST[s]
        lam = 2*k*om*1.14/n
        ey = k*2*sqrt(2)*bs/sqrt(m-1)
        Y = k*sqrt(2)*o['y']
        ex = lam + k*sqrt(2)*cs/m
        # 奇
        term = k*(bs + om)*sqrt(2/n)
        res[s, False] = (k*o['x'] + lam, Y + term, ex, ey + term)
        if s != 'v':
            term = .81*sqrt(2*n)/(n-1)
            X = sqrt((k*o['x'])**2 + w**2 + 4*k*k*(6 if s == 'b' else -5.5)/(n-1) + 4*k*o['tail']*w) + g + lam
            Xplain = k*o['x'] + lam + w + g
            res[s, True] = (X, Y + term, ex + g, ey + term, Xplain)
    return res


def sharp(n, m, c, a):
    r = caps(n, m, c)

    def pair(s, t):
        x, y, ex, ey = r[s, True][:4]
        z, ww, ez, ew = r[t, False]
        corr = ex*ww + x*ew + ez*y + z*ey
        return (sqrt((x*x + a*a*y*y)*(z*z + a*a*ww*ww))/a + corr)/2
    return pair('d', 'v') + pair('b', 'd')/2


def plain(n, m, c, a):
    r = caps(n, m, c)
    Z = lambda s, even: sqrt((r[s, True][4] if even else r[s, False][0])**2 + a*a*r[s, even][1]**2)
    return (Z('d', True)*Z('v', False) + Z('b', True)*Z('d', False)/2)/a


if __name__ == '__main__':
    m = int(sys.argv[1])
    c, signs = constants(m)
    M = 2.19
    taus = (.5, .6, .7, .8, 1.0, 1.18, 1.5, 2.25, 3.2, 5.0, 8.0, 12.0)
    print("  tau = a m:      " + "  ".join(f"{t:>13}" for t in taus))
    for ratio in (2, 3, 4, 8, 16):
        n = ratio*m
        print(f"  n >= {n:>6}: " + "  ".join(f"{M - sharp(n, m, c, t/m):+.3f}/{M - plain(n, m, c, t/m):+.3f}" for t in taus), flush=True)

    # 各ノルム (x, y, tail) を一律に kappa 倍したとき、上界が 2.18 に達する kappa（n = 2m）
    def inflate(fun, tau):
        lo, hi = 1.0, 4.0
        for _ in range(60):
            mid = (lo + hi)/2
            cc = {s: dict(x=mid*c[s]['x'], y=mid*c[s]['y'], tail=mid*c[s]['tail'], core=mid*c[s]['core']) for s in 'bdv'}
            if fun(2*m, m, cc, tau/m) <= 2.18:
                lo = mid
            else:
                hi = mid
        return lo
    print(f"  allowed uniform inflation (n = 2m): plain at am=3.2: {inflate(plain, 3.2):.3f}   sharp at am=3.2: {inflate(sharp, 3.2):.3f}   sharp at am=1.18: {inflate(sharp, 1.18):.3f}", flush=True)
