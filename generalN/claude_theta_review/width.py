"""幅 m の厳密解から theta_proof の各表の量を直接測る（浮動小数。証明ではない）。

測った値を「全 m >= 6652 で成り立つ」とされる上界と並べる。上界より大きい実測値が
一つでも出れば、その表は誤りである。小さい値しか出なくても証明にはならない。

使い方:  python -X utf8 -B width.py 6652 [--lev]
  --lev を付けると、テプリッツ行列 W(z) の逆行列（レビンソン法）から奇符号の関数
  P_-, q_- を偶モードの固有値でも求め、alt.md と theta.md §2 の量も測る。
"""
import os
import sys
import time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
import numpy as np
from math import pi, sqrt, log

Z2 = pi**2/6
Z3 = 1.2020569031595942
GAP = 2.75


def tails(K):
    """h[i] = sum_{r>=i} r^-2, p[i] = sum_{r>=i} r^-3, i = 1..K（添字 0 は nan）。"""
    i = np.arange(1, K+1, dtype=np.float64)
    h = Z2 - np.concatenate(([0.0], np.cumsum(i**-2)[:-1]))
    p = Z3 - np.concatenate(([0.0], np.cumsum(i**-3)[:-1]))
    big = i > 50
    h[big] = (1/i + 1/(2*i**2) + 1/(6*i**3) - 1/(30*i**5) + 1/(42*i**7))[big]
    p[big] = (1/(2*i**2) + 1/(2*i**3) + 1/(4*i**4) - 1/(12*i**6) + 1/(12*i**8))[big]
    return np.concatenate(([np.nan], h)), np.concatenate(([np.nan], p))


def wcol(kind, K, h, p):
    """端の列 w^s_i (i = 0..K)。w^d_i = i p_{i+1}, w^b_i = i p_{i+1} - h_{i+1}。"""
    k = np.arange(0, K+1)
    out = np.zeros(K+1)
    out[1:] = k[1:]*p[k[1:]+1]
    if kind == 'b':
        out[1:] -= h[k[1:]+1]
    return out


def calD(w, I, Jc):
    """(D w)_{ij} = (w_{j-1}-w_i)/(r-1) + (w_{i-1}-w_j)/(r+1) (i<j)、対称、対角ゼロ。"""
    i = np.minimum(I, Jc)
    j = np.maximum(I, Jc)
    r = j - i
    t1 = np.where(r > 1, (w[j-1] - w[i])/np.maximum(1, r-1), 0.0)
    t2 = (w[i-1] - w[j])/(r+1)
    return np.where(r == 0, 0.0, t1 + t2)


def levinson(zs, n):
    """各 z について W_n(z)（次数 n のテプリッツ行列）の逆行列の先頭列の情報を返す。

    戻り値は次数 n-1 と n の (r, alpha, corner)。r = (W^-1)_{00}, alpha = 1^T W^-1 e_0,
    corner = (W^-1)_{0,last}。
    """
    zs = np.asarray(zs, dtype=np.float64)
    nz = len(zs)
    lam = -np.log(zs)
    W = np.empty((nz, n))
    arg = np.clip(zs/2 - 1, -1, 1)
    W[:, 0] = np.arccos(arg)/np.sqrt(zs*(4 - zs))
    W[:, 1] = (1 - zs/2)*W[:, 0] - lam/2
    for j in range(1, n-1):
        W[:, j+1] = 1.0/j - (zs - 2)*W[:, j] - W[:, j-1]
    a = np.zeros((nz, n))
    a[:, 0] = 1.0
    E = W[:, 0].copy()
    keep = {}
    for k in range(1, n):
        acc = np.einsum('ij,ij->i', a[:, :k], W[:, k:0:-1])
        kap = -acc/E
        rev = a[:, k-1::-1].copy() if k > 1 else a[:, :1].copy()
        a[:, 1:k+1] += kap[:, None]*rev
        E = E*(1 - kap*kap)
        if k >= n-2:
            keep[k+1] = (1/E, a[:, :k+1].sum(axis=1)/E, a[:, k]/E)
    return keep[n-1], keep[n]


def show(name, vals, bounds, fmt="{:.5f}"):
    flag = ""
    out = []
    for v, b in zip(vals, bounds):
        if b is None:
            out.append(fmt.format(v) + " (上界なし)")
            continue
        ok = v <= b
        if not ok:
            flag = "   <<<<<< 上界を超過"
        out.append(fmt.format(v) + " <= " + fmt.format(b) + f" [{v/b:5.3f}]")
    print(f"  {name:<42s} " + "   ".join(out) + flag, flush=True)


def run(m, lev, symflag=False):
    t0 = time.time()
    x = np.arange(1, m+1, dtype=np.float64)
    L = m - 1
    f = (m - x)/L
    t = 1/x
    Rm = float(t @ t)
    al = 1/(2*Rm)
    al_inf = 1/(2*Z2)
    tl = log(m)
    idx = np.arange(m)
    diff = x[:, None] - x
    dist = np.abs(idx[:, None] - idx)
    C = 1/(np.abs(diff) + np.eye(m)) - np.eye(m)
    lam, V = np.linalg.eigh(C)
    order = np.argsort(-lam)
    lam = lam[order]
    V = np.ascontiguousarray(V[:, order])
    V *= np.sign(V[0])
    p = V[0].copy()
    ell = t @ V
    q = ell/p
    even = (V[-1]*V[0]) > 0
    assert np.all(even[0::2]) and not np.any(even[1::2]), "反転符号が交互でない"
    one = np.ones(m)
    Hn = np.concatenate(([0.0], np.cumsum(1/x)))      # H_0..H_m
    eta_site = Hn[m - idx - 1] - Hn[idx]               # H_{m-j} - H_{j-1}, j = 1..m
    xi = np.where(even, one @ V, eta_site @ V)
    assert np.all(xi > 0), "x_i の符号"
    z = np.exp(-lam)
    print(f"m={m}  R_m={Rm:.6f} alpha_m={al:.6f}  eigh {time.time()-t0:.0f}s", flush=True)
    # ---- 一般的な前提の確認
    th = np.arccos(np.clip(1 - z/2, -1, 1))/pi
    ii = np.arange(1, m+1)
    print("  角度の挟み (i-1)/m <= theta_i/pi <= i/(m+1):", bool(np.all(th >= (ii-1)/m - 1e-12) and np.all(th <= ii/(m+1) + 1e-12)))
    mu_e = float(np.sum(xi[even]**2*lam[even])/m)
    var_e = float(np.sum(xi[even]**2*(lam[even]-mu_e)**2)/m)
    print(f"  偶の重み x_i^2/m: 総和/m={np.sum(xi[even]**2)/m:.6f}  平均={mu_e:.5f} (2H_m-2={2*Hn[m]-2:.5f})  分散={var_e:.5f} (<.72)")
    print(f"  奇: sum x_i^2/m={np.sum(xi[~even]**2)/m:.5f} (<3.3)   m q_i p_i^2 <= 2 - z/2: {bool(np.all(m*q*p*p <= 2 - z/2 + 1e-9))}")
    Phi = np.where(np.abs(lam) < 1e-9, 1.0, lam/(-np.expm1(-lam)))
    print(f"  Phi/1.147 <= q_i <= Phi+.277: {bool(np.all(q >= Phi/1.147) and np.all(q <= Phi + .277))}   min q={q.min():.4f}")

    # ---- 厳密解（固有基底）
    Dl = lam[:, None] - lam
    mask = even[:, None] != even[None, :]
    Aeig = np.zeros((m, m))
    np.divide(2*np.outer(p, p), Dl, out=Aeig, where=mask)
    A = V @ Aeig @ V.T
    B = V @ (q[:, None]*Aeig*q) @ V.T
    del Aeig
    E1 = np.zeros((m, m)); E1[0, 0] = 1; E1[-1, -1] = -1
    r1 = np.abs(C @ A - A @ C - E1).max()
    r2 = np.abs(C @ B - B @ C - (np.outer(t, t) - np.outer(t[::-1], t[::-1]))).max()
    print(f"  [C,A]=E_1-E_m の残差 {r1:.2e}   [C,B]=tt^T-t't'^T の残差 {r2:.2e}   ({time.time()-t0:.0f}s)", flush=True)

    h, pp = tails(4*m + 8)
    sgn = np.sign(diff)                       # sgn(i-j)
    Jm = al*sgn*C*C
    srow = al*np.concatenate(([2*Z2], 2*h[1:m] - 1/x[:m-1]**2))
    S = srow[dist]
    res = {}
    for s in 'bd':
        U = A if s == 'b' else B/Rm
        W = U - Jm
        lcol = -al*h[1:m+1] + (0 if s == 'b' else 2*al/x)
        cum = np.cumsum(U, axis=0)
        GU = 2*cum - U - cum[-1][None, :]     # (G U)_{ij} = sum_{k<i} U_kj - sum_{k>i} U_kj
        del cum
        K = -GU if s == 'b' else (np.outer(one, t + t[::-1]) - GU*Rm)/Rm
        del GU
        M = S - K
        delta = (U.T @ one) if s == 'b' else (U.T @ one - (t - t[::-1])/Rm)
        Vs = diff*W                           # [X,W]
        T = f[:, None]*W*f
        zc = np.sum(C*T.T, axis=1)            # [C,T]_{ii}/2
        cumz = np.cumsum(zc)
        # 合成列 h_k (k = 0..K2)。k >= m では alpha w_k。
        K2 = 4*m
        w = wcol(s, K2 + 2, h, pp)
        hc = al*w.copy()
        hc[1:m] += cumz[:m-1]
        res[s] = dict(W=W, K=K, M=M, delta=delta, Vs=Vs, T=T, cumz=cumz, hc=hc, lcol=lcol, w=w)
        print(f"  {s}: 構成 ({time.time()-t0:.0f}s)  sum z={cumz[-1]:.2e}", flush=True)
    del A, B, Jm

    def comb(key):
        b, d = res['b'][key], res['d'][key]
        return {'b': b, 'd': d, 'v': d + b/2}

    Fm = f
    star = lambda Mx: float(np.linalg.norm(Mx))/sqrt(m)

    def dfun(Mx):
        Y = Mx*Fm[None, :]
        Y = Y + Y.T
        return sqrt(3)/2*star(Y)

    # ---- theta.md 冒頭の表
    print("== theta.md: d(Theta), d(M) ==")
    Mall, dall = comb('M'), comb('delta')
    dM, dTh = [], []
    for s in 'bdv':
        Pm = -sgn*dall[s][None, :]
        dM.append(dfun(Mall[s]))
        dTh.append(dfun(Mall[s] + Pm))
        del Pm
    show("d(Theta_s)  (b,d,v)", dTh, (1.522, .697, .631))
    show("d(M_s)=d(S-K)", dM, (1.611, .714, .635))

    # ---- alt.md（eta = -(2F-I) delta を使う形）
    print("== alt.md ==")
    nd, mat, wgt = [], [], []
    for s in 'bdv':
        dl = dall[s]
        eta = -(2*f - 1)*dl
        Pm = -sgn*dl[None, :] - np.outer(one, eta)
        nd.append(float(np.linalg.norm(dl)))
        mat.append(star(Pm))
        wgt.append(dfun(Pm))
        del Pm
    show("||delta_s||_2", nd, (.265, .083, .090))
    show("|P - 1 eta^T|_*", mat, (.0075, .0057, .0090))
    show("d(P - 1 eta^T)", wgt, (.0092, .0070, .0111))
    bnd = [c/sqrt(tl + sgm) for c, sgm in ((.828, 1), (.253, .5), (.281, 1))]
    show("||delta|| <= c/sqrt(log m+sigma)", nd, bnd)

    # ---- weighted_v.md
    print("== weighted_v.md ==")
    Vall = comb('Vs')
    Vall['b+d'] = res['b']['Vs'] + res['d']['Vs']
    offV, fvf, vn = [], [], []
    Veig = {}
    for s in 'bd':
        Veig[s] = V.T @ res[s]['Vs'] @ V
    Veig['v'] = Veig['d'] + Veig['b']/2
    Veig['b+d'] = Veig['d'] + Veig['b']
    for s in ('b', 'd', 'v', 'b+d'):
        Ve = Veig[s]
        offV.append(sqrt(max(float(np.sum(Ve*Ve) - np.sum(np.diag(Ve)**2)), 0.0)/m))
        fvf.append(star(f[:, None]*Vall[s]*f))
        vn.append(star(Vall[s]))
    show("|O V_s|_* (b,d,v,b+d)", offV, (.057, .035, .045, .067))
    show("|F V_s F|_*", fvf, (.642, .172, .314, .766))
    show("|V_s|_*", vn, (1.338, .323, .620, 1.593))
    vdiag = {s: np.diag(Veig[s]).copy() for s in Veig}
    del Veig
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"results/eig_{m}.npy"),
            np.vstack([lam, p, q, xi, even.astype(float), vdiag['b'], vdiag['d']]))

    # ---- theta.md §1-3: 固有基底での K の非対角
    print("== theta.md §1-3 ==")
    Keig = {s: V.T @ res[s]['K'] @ V for s in 'bd'}
    Keig['v'] = Keig['d'] + Keig['b']/2
    kdiag = {s: np.diag(Keig[s]).copy() for s in Keig}
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"results/kdiag_{m}.npy"),
            np.vstack([kdiag['b'], kdiag['d']]))
    same = even[:, None] == even[None, :]
    hh = {'b': p, 'd': q*p/sqrt(Rm)}
    HH = {s: hh[s]/xi for s in 'bd'}
    eps = {'b': -1.0, 'd': 1.0}
    # 公式 O_ij = eps 2 x_i h_j (H_j - H_i)/Delta の検証
    for s in 'bd':
        pred = np.zeros((m, m))
        np.divide(eps[s]*2*np.outer(xi, hh[s])*(HH[s][None, :] - HH[s][:, None]), Dl, out=pred, where=same & (Dl != 0))
        Ko = Keig[s] - np.diag(kdiag[s])
        print(f"  {s}: 非対角の公式との差 {np.abs(Ko - pred).max():.2e}   異符号ブロックの最大 {np.abs(Ko[~same]).max():.2e}"
              f"   対角 (m-/+1) p^2 (q^2/R) との差 {np.abs(kdiag[s] - ((m-1)*p*p if s == 'b' else (m+1)*q*q*p*p/Rm)).max():.2e}")
        del pred, Ko
    far_fwd = same & (Dl > GAP)
    near = same & (np.abs(Dl) <= GAP) & (Dl != 0)
    ee = even[:, None] & even[None, :]
    oo = (~even[:, None]) & (~even[None, :])
    Jfar = {}
    for s in 'bd':
        Jf = np.zeros((m, m))
        np.divide(eps[s]*2*np.outer(xi, hh[s]*HH[s]), Dl, out=Jf, where=far_fwd)
        Jfar[s] = Jf
    Jfar['v'] = Jfar['d'] + Jfar['b']/2
    Jp, Jm_, Nn, Bb, Oo = [], [], [], [], []
    for s in 'bdv':
        Ko = Keig[s] - np.diag(kdiag[s])
        Jp.append(sqrt(float(np.sum(Jfar[s][ee]**2))/m))
        Jm_.append(sqrt(float(np.sum(Jfar[s][oo]**2))/m))
        Nn.append(sqrt(float(np.sum(Ko[near]**2))/m))
        rest = Ko - Jfar[s]
        rest[near] = 0
        Bb.append(star(rest))
        Oo.append(star(Ko))
        del Ko, rest
    c_near = ((np.exp(GAP) - 1)/GAP)**2 + 1
    Nb = [sqrt(2*c_near*.501/m), sqrt(2*c_near*.501/m), sqrt(1.25*2*c_near*.501/m)]
    Bbnd = [2*tau/GAP*sqrt(.501/m) for tau in (1, 1, 1.5)]
    Ib = [sqrt(3.3)*nd[i]/GAP for i in range(3)]
    show("J_+ (偶ブロックの遠い前向き)", Jp, (.377, .139, .143))
    show("I_s (奇ブロック) <= sqrt(3.3)|delta|/G", Jm_, Ib)
    show("N_s (近い対)", Nn, Nb)
    show("B_s (遠い対の残り)", Bb, Bbnd)
    show("|O_s|_* <= o_s", Oo, (.427, .170, .182))
    # 階数 1 を引いたもの（eta を使う。eta~ との差は alt.md の表）
    Orank = []
    etaeig = {}
    for s in 'bdv':
        dl = dall[s]
        eta = -(2*f - 1)*dl
        etaeig[s] = eta @ V
        Ko = Keig[s] - np.diag(kdiag[s])
        Ko = Ko - np.outer(one @ V, etaeig[s])
        Orank.append(star(Ko))
        del Ko
    show("|O_s - 1 eta^T|_* <= o'_s + |eta-eta~|", Orank, (.262 + .0067, .122 + .0056, .181 + .0089))

    lev_out = None
    if lev:
        tl0 = time.time()
        (r1_, a1_, c1_), (r2_, a2_, c2_) = levinson(z, m + 2)   # 次数 m+1, m+2
        # 検証: 偶モードで q_+ = q_i, P_+ = p_i/x_i。奇モードで q_- = q_i, P_- = p_i/x_i。
        qplus = 1/(r2_ + c2_)
        qminus = 1/(r2_ - c2_)
        Pminus = a1_/2
        Pplus = z*r1_/(2*a1_)
        Dinc = z*r1_/a1_**2
        Pi = p/xi
        e1 = np.abs(np.where(even, qplus, qminus)/q - 1).max()
        e2 = np.abs(np.where(even, Pplus, Pminus)/Pi - 1).max()
        print(f"== レビンソン法 ({time.time()-tl0:.0f}s): q_sigma の相対差 {e1:.2e}   P_sigma の相対差 {e2:.2e}")
        u = 2*Hn[m] + np.log(z)
        okD = bool(np.all(1/Dinc <= 1/u + 3.29/u**3 + 1e-12))
        astar = np.where(z >= .25, 3.08, np.where(z >= .01, 3.5, 7.0))
        print(f"  1/D <= 1/u+3.29/u^3: {okD} (最大比 {np.max((1/Dinc)/(1/u + 3.29/u**3)):.4f})"
              f"   D <= a_* t: {bool(np.all(Dinc <= astar*tl))} (最大比 {np.max(Dinc/(astar*tl)):.4f})"
              f"   D >= mu+log z: {bool(np.all(Dinc >= mu_e + np.log(z)))}")
        s0r = np.abs(c2_)/r2_
        print(f"  s_0/r の最大 {s0r.max():.5f} (<.005)   max|U_0,m+1| m = {np.abs(c2_).max()*m:.4f} (<=1.34)"
              f"   (q_+/q_-)^2-1 の最大 {np.max((qplus/qminus)**2 - 1):.5f} (<.017)")
        g = {'b': 2*Pminus, 'd': -2*qminus**2*Pminus/Rm}
        gp = {'b': 2*Pminus, 'd': -2*qplus**2*Pminus/Rm}
        g['v'] = g['d'] + g['b']/2
        gp['v'] = gp['d'] + gp['b']/2
        # delta の固有基底成分の公式
        for s in 'bd':
            de = dall[s] @ V
            pred = np.where(even, 0.0, p*g[s])
            print(f"  {s}: v_i^T delta = 1_odd p_i g_i の差 {np.abs(de - pred).max():.2e}")
        supg = [float(np.abs(g[s]).max()) for s in 'bdv']
        show("sup |g_s|", supg, (.71, .197, .552))
        mass = [float(np.sum((xi*p*np.abs(g[s]))[even])) for s in 'bd']
        show("偶の質量 sum mu_i a_i (b,d)", mass, (.062, .086))
        et, etn, pm, pw, jr, orank2 = [], [], [], [], [], []
        for s in 'bdv':
            coef = np.where(even, -p*g[s], 0.0)
            etat = V @ coef
            dl = dall[s]
            eta = -(2*f - 1)*dl
            et.append(float(np.linalg.norm(eta - etat)))
            etn.append(float(np.linalg.norm(etat)))
            Pm = -sgn*dl[None, :] - np.outer(one, etat)
            pm.append(star(Pm))
            pw.append(dfun(Pm))
            del Pm
            # theta.md §2: J_+ - U^+（偶ブロック全体、対角と近い対を含む）
            Up = np.zeros((m, m))
            Up[np.ix_(even, even)] = -np.outer(xi[even], (p*gp[s])[even])
            Jd = np.where(ee, Jfar[s], 0.0) - Up
            jr.append(star(Jd))
            del Jd
            Ko = Keig[s] - np.diag(kdiag[s])
            U1 = np.zeros((m, m))
            U1[np.ix_(even, even)] = -np.outer(xi[even], (p*g[s])[even])
            orank2.append(star(Ko - U1))
            del Ko, U1, Up
        show("||eta - eta~||", et, (.0067, .0056, .0089))
        show("||eta~||", etn, (.272, .089, .099))
        show("|P - 1 eta~^T|_*", pm, (.0075, .0057, .0090))
        show("d(P - 1 eta~^T)", pw, (.0092, .0070, .0111))
        show("J'_+ = |J_+ - U^+|_*", jr, (.174, .075, .074))
        show("|O_s - U_s|_* <= o'_s", orank2, (.262, .122, .181))
        lev_out = dict(Dinc=Dinc, qplus=qplus, qminus=qminus, Pminus=Pminus)
    del Keig, Jfar

    # ---- correction.md
    print("== correction.md ==")
    hall = comb('hc')
    K2 = 4*m
    I = np.arange(1, m+1)[:, None]
    Jr = np.arange(1, m+1)[None, :]
    qn, offD, rect, lin, dint, bnd_off = [], [], [], [], [], []
    Dh = {}
    for s in 'bdv':
        hcx = hall[s]
        qd = np.diff(hcx[:K2+1])                          # q_i = h_i - h_{i-1}, i = 1..K2
        qn.append(sqrt(m)*float(np.linalg.norm(qd)))
        D0 = calD(hcx, I, Jr)                              # 左上 m 点（h_m を含む）
        Dh[s] = D0
        # 長方形 i<=m<j<=K2 は帯ごとに
        r2sum = 0.0
        for a0 in range(m+1, K2 - 1, m):
            jj = np.arange(a0, min(a0 + m, K2 - 1))[None, :]
            r2sum += float(np.sum(calD(hcx, I, jj)**2))
        rect.append(sqrt(m*r2sum))
        offD.append(sqrt(m*(float(np.sum(D0*D0)) + 2*r2sum)))
        lin.append(sqrt(2/m)*float(np.linalg.norm(hcx[1:m])))
        hin = hcx.copy(); hin[m:] = 0
        Din = calD(hin, I, Jr)
        dint.append(sqrt(m*float(np.sum(Din*Din) + 4*np.sum(np.diff(hin[:m+1])**2))))
        bnd_off.append(sqrt(m)*float(np.linalg.norm(D0 - Din)))
        del Din
    show("sqrt(m)||q||", qn, (.071, .0397, .0521))
    show("sqrt(m)||off D|| (j<=4m まで)", offD, (.158, .0882, .116))
    show("sqrt(m)||D_{i<=m<j}|| (j<=4m まで)", rect, (.0055, .0031, .0040))
    show("|[X,Y(h)]_0|_*", lin, (.0078, .002, .0036))
    show("sqrt(m)||D^int|| (対角込み)", dint, (.224, .125, .162))
    show("sqrt(m)||off(D_0 - D^int)||", bnd_off, (.0043, .0022, .0022))

    # ---- finish.md (2): 片側の規格化した行列
    print("== finish.md (2) と §2 ==")
    Tall, lall = comb('T'), comb('lcol')
    Ahat, Bhat = {}, {}
    for s in 'bdv':
        lc = lall[s]
        Em = np.zeros((m, m))
        np.divide(lc[None, :] - lc[:, None], -diff, out=Em, where=diff != 0)   # (l_j - l_i)/(j-i)
        Tm = Tall[s]
        CT = C @ Tm
        Am = Em + CT + CT.T + Dh[s]
        np.fill_diagonal(Am, 0.0)
        Ahat[s] = m*Am
        del Em, CT, Am
        Bm = f[:, None]*Vall[s]*f
        hcx = hall[s]
        Bm[idx[:-1], idx[:-1]+1] -= hcx[1:m]
        Bm[idx[:-1]+1, idx[:-1]] -= hcx[1:m]
        Bhat[s] = Bm
    # 既報の定義 A_s = D^s + [C,H_s] と照合（b のみ、対角以外）
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'claude_residual_proof'))
    import common
    h2, p2 = common.tails(4*m + 5)
    for s in 'bd':
        Hs = (res[s]['T'] + np.diag(res[s]['cumz'][:m-1], 1) - np.diag(res[s]['cumz'][:m-1], -1))/al
        CH = C @ Hs
        A0 = common.edge_kernel(I, Jr, h2, p2, s) + CH + CH.T
        np.fill_diagonal(A0, 0.0)
        print(f"  {s}: m alpha_m (D^s+[C,H_s])_0 と off(E+[C,T]+[C,Y(h)])_0 の差 {np.abs(m*al*A0 - Ahat[s]).max():.2e}"
              f"   diag[C,H_s] の最大 {np.abs(np.sum(C*Hs.T, axis=1)).max():.2e}")
        # 長方形 i<=m<j<=4m（edge.md の t_s の主要部）
        kk = np.arange(1, m+1)[:, None]
        r2sum = 0.0
        for a0 in range(m+1, K2 + 1, m):
            jj = np.arange(a0, min(a0 + m, K2 + 1))[None, :]
            r2sum += float(np.sum((common.edge_kernel(I, jj, h2, p2, s) + Hs.T @ (1.0/(jj - kk)))**2))
        res[s]['rect2'] = r2sum
        res[s]['colsum'] = Hs.sum(axis=0)
        del Hs, CH, A0
    # v の長方形は線形結合のノルムなので別に測る
    Hb = (res['b']['T'] + np.diag(res['b']['cumz'][:m-1], 1) - np.diag(res['b']['cumz'][:m-1], -1))/al
    Hd = (res['d']['T'] + np.diag(res['d']['cumz'][:m-1], 1) - np.diag(res['d']['cumz'][:m-1], -1))/al
    Hv = Hd + Hb/2
    del Hb, Hd
    kk = np.arange(1, m+1)[:, None]
    r2v = 0.0
    for a0 in range(m+1, K2 + 1, m):
        jj = np.arange(a0, min(a0 + m, K2 + 1))[None, :]
        r2v += float(np.sum((common.edge_kernel(I, jj, h2, p2, 'v') + Hv.T @ (1.0/(jj - kk)))**2))
    del Hv
    cs = {'b': 5.5, 'd': 2.75, 'v': 2.167}
    r2 = {'b': res['b']['rect2'], 'd': res['d']['rect2'], 'v': r2v}
    # j > 4m の尾は edge.md §3 の部分和 P_{m+1,i} = sum_k a_{ki} で見積もる（先頭項、1.1 倍）
    gd = {'b': (2, 0), 'd': (2, 2), 'v': (3, 2)}
    colsum = {'b': res['b']['colsum'], 'd': res['d']['colsum']}
    colsum['v'] = colsum['d'] + colsum['b']/2
    wv = {'b': res['b']['w'], 'd': res['d']['w']}
    wv['v'] = wv['d'] + wv['b']/2
    tailw = []
    for s in 'bdv':
        gam, dco = gd[s]
        Pcol = colsum[s] - dco/x + gam*h[1:m+1]/2 - (wv[s][1:m+1] - wv[s][0:m])
        far2 = 1.1*float(Pcol @ Pcol)/(K2 - m - 1)
        tailw.append(sqrt(m)*al*sqrt(2*(r2[s] + far2) + (cs[s]/m)**2))
    u = [star(Ahat[s]) for s in 'bdv']
    y = [star(Bhat[s]) for s in 'bdv']
    show("|A^_s|_* <= u", u, (2.044, .938, .887))
    show("|B^_s|_* <= y", y, (.6498, .174, .3176))
    show("sqrt(m) alpha_m ||A - A_0|| <= w (j<=4m+粗い尾)", tailw, (.402, .210, .213))
    Hh = np.concatenate(([0.0], np.cumsum(1/np.arange(1, m+1))))
    Q0 = 4*(h[dist+1] - Hh[np.maximum(0, dist-1)]/np.maximum(1, dist))
    np.fill_diagonal(Q0, 0.0)
    Q = al_inf*Q0
    del Q0
    dot = lambda a, b: float(np.sum(a*b))/m
    qA = [dot(Q, Ahat['b']), dot(Q, Ahat['d'])]
    qB = dot(Q, Bhat['b'] + Bhat['d'])
    aB = dot(Ahat['d'], Bhat['d'])
    print(f"  <Q,A^_b>_* = {qA[0]:+.5f} (下界 -2.919)   <Q,A^_d>_* = {qA[1]:+.5f} (下界 -.447)"
          f"   {'OK' if qA[0] >= -2.919 and qA[1] >= -.447 else '<<<<<< 下界を下回る'}")
    print(f"  <Q,B^_b+B^_d>_* = {qB:+.5f} (下界 -.227)   {'OK' if qB >= -.227 else '<<<<<< 下界を下回る'}")
    print(f"  <A^_d,B^_d>_* = {aB:+.5f} (上界 .135)   {'OK' if aB <= .135 else '<<<<<< 上界を超過'}")
    print(f"  |Q|_* = {star(Q):.5f} (<= 2.26)")
    mixed = -2*dot(Ahat['d'], Bhat['v']) - 2*dot(Ahat['v'], Bhat['d']) + dot(Ahat['b'], Bhat['d']) + dot(Ahat['d'], Bhat['b'])
    print(f"  混合積の打ち消し: 四項の和 {mixed:+.6f} = -4<A^_d,B^_d> {-4*aB:+.6f}")
    if symflag:
        # ---- 極限記号のテプリッツ行列との比較（theta.md 第 3 列、weighted_v.md 第 2 列、finish.md e_A と §2）
        print("== 記号との比較 ==")
        import symbols as SY
        sy = SY.Symbols()
        G = SY.Grid(sy)
        cD = {'b': G.coef(G.Db, m), 'd': G.coef(G.Dd, m)}
        cD['v'] = cD['d'] + cD['b']/2
        cY = {'b': G.coef(G.Yb, m), 'd': G.coef(G.Yd, m)}
        cY['v'] = cY['d'] + cY['b']/2
        cY['b+d'] = cY['d'] + cY['b']
        e0, eA, un = [], [], []
        LTd = None
        qT = []
        for s in 'bdv':
            Ts = cD[s][dist]
            Dm = Mall[s] - Ts
            un.append(star(Dm))
            LT = Dm*f[None, :]
            e0.append(star(LT + LT.T))
            LTs = Ts*f[None, :]
            LTs = LTs + LTs.T
            eA.append(star(Ahat[s] - LTs))
            qT.append((dot(Q, LTs), dot(Q, Ts)))
            if s == 'd':
                LTd = LTs
            del Ts, Dm, LT
        show("|L(M_s - T_s)|_* (theta.md 第 3 列)", e0, (.738, .327, .384))
        show("|M_s - T_s|_* <= e_s + o_s", un, (.0796 + .427, .0614 + .170, .0828 + .182))
        show("|A^_s - L(T_s)|_* <= e_A", eA, (.922, .441, .538))
        eY = []
        TYbd = None
        for s in ('b', 'd', 'v', 'b+d'):
            TY = cY[s][dist]
            eY.append(star(f[:, None]*(Vall[s] - TY)*f))
            if s == 'd':
                FTd = f[:, None]*TY*f
            if s == 'b+d':
                TYbd = f[:, None]*TY*f
            del TY
        show("|F(V_s - T_m(Y_s))F|_* (b,d,v,b+d)", eY, (.118, .074, .099, .145))
        hq = log(m) + .58
        zst = sqrt(2*(4*.305)**2*(2*hq*hq + 2*hq + 2)/m)
        print(f"  <Q,L(T_s)>_* と <Q,T_s>_*: b {qT[0][0]:+.5f} {qT[0][1]:+.5f}   d {qT[1][0]:+.5f} {qT[1][1]:+.5f}"
              f"   (下界 -.444 - z_*·1.321 = {-.444 - zst*1.321:+.4f},  .707 - z_*·.532 = {.707 - zst*.532:+.4f})")
        v2 = dot(Q, TYbd)
        print(f"  <Q,F T(Y_b+Y_d) F>_* = {v2:+.5f}  (下界 .988/3 - m z_*/(2L)·1.389 = {.988/3 - m*zst/(2*L)*1.389:+.4f})")
        v3 = dot(LTd, FTd)
        print(f"  <L(T_d),F T(Y_d) F>_* = {v3:+.5f}  (上界 mu_3(.532·.218-.071) = {m/(4*L)*(.532*.218 - .071):+.5f})")
    np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"results/width_{m}.npz"),
             u=u, y=y, w=tailw, qA=qA, qB=qB, aB=aB, dM=dM, dTh=dTh, m=m)
    print(f"  合計 {time.time()-t0:.0f}s", flush=True)


if __name__ == '__main__':
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"), exist_ok=True)
    lev = '--lev' in sys.argv
    for a in sys.argv[1:]:
        if a.isdigit():
            run(int(a), lev, '--sym' in sys.argv)
