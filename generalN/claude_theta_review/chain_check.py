"""鎖全体（長さ n）で、端の補正（幅 m）を入れた流れの残差を実際に作り、
theta_proof/finish.md と residual_proof/edge.md の式を一つずつ照合する（浮動小数。証明ではない）。

照合する内容
  (a) 定義から直接求めた Delta F と、二方向を除いた分解
        Delta F / a = M(n) + (<Pi R_f, Pi R_v> - <Pi R_e, Pi R_d>/2)/a
  (b) edge.md (1) の主要項（符号を含む）と、省かれた項の上界 l_s, g, j_s
  (c) finish.md (3) の X_s, Y_s^* が、実測の u, w, y などを入れたとき実際のノルムの上界になっているか
  (d) finish.md §4 の混合項 C_* の主要式と誤差の上界
  (e) 偏極による下界が実際の Delta F / a 以下になっているか

使い方:  python -X utf8 -B chain_check.py n m am   （例: 1100 512 3.2）
"""
import os
import sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
import numpy as np
from math import pi, sqrt, log

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'claude_residual_proof'))
import common
from common import Z2, tails, edge_kernel, edge_flows, w_of, CONST

K305 = .305


def comm(a, b):
    return a @ b - b @ a


def flip(a):
    return a[::-1, ::-1]


def run(n, m, am, verbose=True):
    a = am/m
    X = np.arange(1, n+1, dtype=np.float64)
    xc = X - (n+1)/2
    r = X[:, None] - X
    C = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    t = 1/X
    R = float(t @ t)
    al = 1/(2*R)
    al_inf = 1/(2*Z2)
    T = np.outer(t, t)/R
    E1 = np.zeros((n, n)); E1[0, 0] = 1
    En = np.zeros((n, n)); En[-1, -1] = 1
    K = C + a*np.diag(xc)

    # ---- (a) 定義からの F
    def Fdef(aa):
        w_, V = np.linalg.eigh(C + aa*np.diag(xc))
        P = V*V
        f = (t @ V)**2/R
        b = P[-1]
        G = np.eye(n) - P.T @ P
        return float(f @ (np.linalg.pinv(G, rcond=1e-11, hermitian=True) @ (f - b)))
    dF = Fdef(-a) - Fdef(a)
    Hn = np.concatenate(([0.0], np.cumsum(1/X)))
    Mn = (5*n - 4)/((n - 1)*R*R)*float(np.sum(Hn[:-1]/X**2))

    # ---- 流れ
    Aex = np.zeros((n, n))
    iu = np.triu_indices(n, 1)
    Aex[iu] = -al/(iu[1] - iu[0])**2
    Aex = Aex - Aex.T
    Bex = (xc[:, None]*Aex + Aex*xc[None, :])/(n - 1)
    Cm, Hs, alm = edge_flows(m)
    Hbig = {}
    for s in 'bd':
        Hb = np.zeros((n, n)); Hb[:m, :m] = Hs[s]
        Hbig[s] = Hb
    Hbig['v'] = Hbig['d'] + Hbig['b']/2
    src = {'b': En - E1, 'd': flip(T) - T, 'e': E1 + En, 'f': T + flip(T)}
    Lflow = {'b': Aex + al*(Hbig['b'] - flip(Hbig['b'])),
             'd': Aex + al*(Hbig['d'] - flip(Hbig['d'])),
             'e': Bex - al*(Hbig['b'] + flip(Hbig['b'])),
             'f': Bex - al*(Hbig['d'] + flip(Hbig['d']))}
    R0, R1 = {}, {}
    offC2 = C @ C
    np.fill_diagonal(offC2, 0.0)
    xC = xc[:, None]*C + C*xc[None, :]
    for s in 'bdef':
        S = src[s] - np.trace(src[s])/n*np.eye(n)
        M0 = S + comm(C, Lflow[s])
        y = np.cumsum(np.diag(M0))[:-1]/2
        Y = np.diag(y, 1) - np.diag(y, -1)
        AS = Lflow[s] + Y
        M0 = S + comm(C, AS)
        M1 = xc[:, None]*AS - AS*xc[None, :]
        assert np.abs(np.diag(M0)).max() < 1e-10 and np.abs(np.diag(M1)).max() < 1e-10
        if s in 'bd':
            R0[s], R1[s] = M0, M1 - al*C
        else:
            R0[s], R1[s] = M0 - al*offC2/(n - 1), M1 - al*xC/(n - 1)
    R0['v'] = R0['d'] + R0['b']/2
    R1['v'] = R1['d'] + R1['b']/2
    # 偶奇の確認
    par = {'b': -1, 'd': -1, 'v': -1, 'e': 1, 'f': 1}
    for s in 'bdvef':
        assert np.abs(flip(R0[s]) - par[s]*R0[s]).max() < 1e-9
        assert np.abs(flip(R1[s]) + par[s]*R1[s]).max() < 1e-9

    # ---- 射影 Pi
    w_, V = np.linalg.eigh(K)
    P = V*V
    Ginv = np.linalg.pinv(np.eye(n) - P.T @ P, rcond=1e-11, hermitian=True)

    def proj_vec(Mx):
        return np.einsum('ij,ij->j', V, Mx @ V)

    Rfull = {s: R0[s] + a*R1[s] for s in 'bdvef'}
    gv = {s: proj_vec(Rfull[s]) for s in 'bdvef'}
    Gp = lambda s1, s2: float(gv[s1] @ (Ginv @ gv[s2]))
    rhs = Mn + (Gp('f', 'v') - Gp('e', 'd')/2)/a
    out = dict(n=n, m=m, am=am, dF=dF/a, rhs=rhs, Mn=Mn)
    if verbose:
        print(f"n={n} m={m} am={am} a={a:.6g}  n/m={n/m:.3f}  r_*=m/(n-1)={m/(n-1):.4f}")
        print(f" (a) 定義 Delta F/a = {dF/a:.8f}   分解 M(n)+残差/a = {rhs:.8f}   差 {abs(dF/a - rhs):.1e}   M(n)={Mn:.6f}")

    # ---- (b) edge.md (1) の主要項
    h, p = tails(2*n + 8)
    I = np.arange(1, n+1)[:, None]
    Jr = np.arange(1, n+1)[None, :]
    As, Bs = {}, {}
    for s in 'bd':
        As[s] = edge_kernel(I, Jr, h, p, s) + comm(C, Hbig[s])
        np.fill_diagonal(As[s], 0.0)
        w = w_of(s, n, h, p)
        Yw = np.diag(w[1:n], 1) - np.diag(w[1:n], -1)
        HY = Hbig[s] + Yw
        Bs[s] = X[:, None]*HY - HY*X[None, :]
    As['v'] = As['d'] + As['b']/2
    Bs['v'] = Bs['d'] + Bs['b']/2
    dist = np.abs(np.arange(n)[:, None] - np.arange(n))
    Q0 = 4*(h[dist+1] - Hn[np.maximum(0, dist-1)]/np.maximum(1, dist))
    np.fill_diagonal(Q0, 0.0)
    nrm = lambda Mx: float(np.linalg.norm(Mx))
    lead0 = {s: al*(As[s] - flip(As[s])) for s in 'bdv'}
    lead1 = {s: al*(Bs[s] + flip(Bs[s])) for s in 'bdv'}
    lead0['e'] = -al*(As['b'] + flip(As['b'])) + al*Q0/(n - 1)
    lead0['f'] = -al*(As['d'] + flip(As['d'])) + al*Q0/(n - 1)
    lead1['e'] = -al*(Bs['b'] - flip(Bs['b']))
    lead1['f'] = -al*(Bs['d'] - flip(Bs['d']))
    Hn_n = Hn[n]
    g = (2*sqrt(2)*K305*Hn_n + 5.46)/(n - 1)
    key = {'b': 'b', 'd': 'd', 'v': 'v', 'e': 'b', 'f': 'd'}
    ok = True
    if verbose:
        print(" (b) 主要項を引いた残り（実測 <= edge.md の上界）")
    for s in 'dvef':
        cs, bs, om, _, _ = CONST[key[s]]
        l_s = 2*K305*om*1.14/n
        even = s in 'ef'
        b0 = l_s + (g if even else 0)
        b1 = (.81*sqrt(2*n)/(n - 1)) if even else K305*(bs + om)*sqrt(2/n)
        e0 = nrm(R0[s] - lead0[s])
        e1 = nrm(R1[s] - lead1[s])
        ok &= e0 <= b0 + 1e-12 and e1 <= b1 + 1e-12
        if verbose:
            print(f"     {s}: 定数項 {e0:.3e} <= {b0:.3e}   一次項 {e1:.3e} <= {b1:.3e}   {'OK' if e0 <= b0 + 1e-12 and e1 <= b1 + 1e-12 else '<<<<<< 超過'}")
    out['edge1_ok'] = ok

    # ---- (c) finish.md (3) に実測の u, w, y, q_A を入れたもの
    xi = al/alm
    th = al/al_inf
    rs = m/(n - 1)
    sm = sqrt(m)
    L = m - 1
    Qt = al_inf*Q0[:m, :m]
    dot = lambda u_, v_: float(np.sum(u_*v_))/m
    Ah, Bh, u, wt, y, qA = {}, {}, {}, {}, {}, {}
    for s in 'bdv':
        Ah[s] = m*alm*As[s][:m, :m]
        Bh[s] = alm*Bs[s][:m, :m]
        u[s] = nrm(Ah[s])/sm
        y[s] = nrm(Bh[s])/sm
        rest = As[s].copy(); rest[:m, :m] = 0
        wt[s] = sm*alm*nrm(rest)          # 鎖の内側だけ（半無限の尾は含まない）
        qA[s] = dot(Qt, Ah[s])
    W = sm*al*nrm(Q0)/(n - 1)
    gN = sm*g
    X_, Ys_, E_, J_ = {}, {}, {}, {}
    if verbose:
        print(" (c) finish.md (3): 実測の u,w,y,<Q,A^> を入れた上界と実際のノルム")
    okc = True
    for s in 'fved':
        ks = key[s]
        cs, bs, om, _, _ = CONST[ks]
        even = s in 'ef'
        l_ = sm*2*K305*om*1.14/n
        j_ = ((.81*sqrt(2*n)/(n - 1)) if even else K305*(bs + om)*sqrt(2/n))/sm
        x2 = 2*(u[ks]**2 + 2*wt[ks]**2 + 2*u[ks]*K305*cs/sm)
        if even:
            x2 = x2 + W*W - 4*rs*xi*th*qA[ks] + 4*wt[ks]*W
        X_[s] = sqrt(x2) + l_ + (gN if even else 0)
        J_[s] = 2*sqrt(2)*K305*bs/sqrt(m*L) + j_
        Ys_[s] = sqrt(2)*y[ks] + J_[s]
        E_[s] = l_ + sqrt(2)*K305*cs/sm + (gN if even else 0)
        a0 = sm*nrm(R0[s])
        a1 = nrm(R1[s])/sm
        okc &= a0 <= X_[s] and a1 <= Ys_[s]
        if verbose:
            print(f"     {s}: sqrt(m)|R_0| = {a0:.5f} <= X = {X_[s]:.5f}    |R_1|/sqrt(m) = {a1:.5f} <= Y* = {Ys_[s]:.5f}   {'OK' if a0 <= X_[s] and a1 <= Ys_[s] else '<<<<<< 超過'}")
    out['finish3_ok'] = okc

    # ---- (d) 混合項
    ip = lambda u_, v_: float(np.sum(u_*v_))
    Cstar = ip(R0['f'], R1['v']) + ip(R1['f'], R0['v']) - (ip(R0['e'], R1['d']) + ip(R1['e'], R0['d']))/2
    main = -4*xi*xi*dot(Ah['d'], Bh['d']) + rs*xi*th*dot(Qt, Bh['b'] + Bh['d'])
    Lst = lambda s1, s2: E_[s1]*Ys_[s2] + X_[s1]*J_[s2] + E_[s2]*Ys_[s1] + X_[s2]*J_[s1]
    errb = Lst('f', 'v') + Lst('e', 'd')/2
    okd = abs(Cstar - main) <= errb
    if verbose:
        print(f" (d) C_* = {Cstar:+.6f}   主要式 -4 xi^2<A^_d,B^_d> + r xi theta<Q,B^_b+B^_d> = {main:+.6f}"
              f"   差 {abs(Cstar - main):.2e} <= L_fv+L_ed/2 = {errb:.3e}   {'OK' if okd else '<<<<<< 超過'}")
    out['mixed_ok'] = okd
    # ---- (e) 偏極の下界
    nf = {s: nrm(Rfull[s]) for s in 'fved'}
    low = Mn + (Cstar - (nf['f']*nf['v'] + nf['e']*nf['d']/2)/a)/2
    out.update(Cstar=Cstar, low=low, prod=(nf['f']*nf['v'] + nf['e']*nf['d']/2)/a)
    if verbose:
        print(f" (e) 偏極の下界 M(n) + [C_* - (|R_f||R_v|+|R_e||R_d|/2)/a]/2 = {low:.5f} <= Delta F/a = {dF/a:.5f}   {'OK' if low <= dF/a + 1e-9 else '<<<<<< 逆転'}")
        print(f"     ノルム積の和 /a = {out['prod']:.5f} （証明の上界 3.054、m>=6652）   -C_* = {-Cstar:+.5f} （証明の上界 .718）")
    return out


if __name__ == '__main__':
    n, m = int(sys.argv[1]), int(sys.argv[2])
    am = float(sys.argv[3]) if len(sys.argv) > 3 else 3.2
    run(n, m, am)
