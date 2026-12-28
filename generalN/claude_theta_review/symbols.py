"""極限記号 q, beta, k_U, v_U, S, D_s, Y_s, Q_0 の数値計算（浮動小数。証明ではない）。

residual_proof/symbols.md (1),(2) と joint.md §1 の定義どおりに作り、joint.md の積分の表
（Codex の区間計算 limit.py の結果）を独立の求積で確かめる。テプリッツ係数も返す。

使い方:  python -X utf8 -B symbols.py          （表の照合を表示）
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import numpy as np
from math import pi, sqrt, log

Z2 = pi**2/6
ALPHA = 1/(2*Z2)


def _nodes():
    """[0, pi] 上の求積点。s -> 0 の対数特異性に合わせて等比の区間に分ける。"""
    xg, wg = np.polynomial.legendre.leggauss(24)
    S, Wt = [], []
    hi = pi
    for k in range(90):
        lo = hi/2
        S.append((hi + lo)/2 + (hi - lo)/2*xg)
        Wt.append((hi - lo)/2*wg)
        hi = lo
    return np.concatenate(S), np.concatenate(Wt)/pi


def logphi(y):
    """log(y/(1-exp(-y)))。y=0 で 0。"""
    out = np.empty_like(y)
    small = np.abs(y) < 1e-6
    big_neg = y < -30
    mid = ~small & ~big_neg
    out[small] = y[small]/2
    ym = y[mid]
    out[mid] = np.log(ym/(-np.expm1(-ym)))
    yb = y[big_neg]
    out[big_neg] = np.log(-yb) + yb - np.log1p(-np.exp(yb))
    return out


def hfun(y):
    """(log phi)'(y) = 1/y - 1/(e^y - 1)。y=0 で 1/2。"""
    out = np.empty_like(y)
    small = np.abs(y) < 1e-4
    out[small] = .5 - y[small]/12
    ym = y[~small]
    with np.errstate(over='ignore'):
        out[~small] = 1/ym - 1/np.expm1(ym)
    return out


class Symbols:
    def __init__(self, lam_max=60.0, step=.002):
        s, w = _nodes()
        self.logx = 2*np.log(2*np.sin(s/2))
        self.w = w
        grid = np.arange(-log(4) - .01, lam_max + step, step)
        lq = np.empty_like(grid)
        be = np.empty_like(grid)
        for a0 in range(0, len(grid), 2000):
            g = grid[a0:a0+2000]
            y = g[:, None] + self.logx[None, :]
            lq[a0:a0+2000] = logphi(y.ravel()).reshape(y.shape) @ w
            be[a0:a0+2000] = hfun(y.ravel()).reshape(y.shape) @ w
        self.grid, self.lq, self.be = grid, lq, be

    def q(self, lam):
        return np.exp(np.interp(lam, self.grid, self.lq))

    def beta(self, lam):
        return np.interp(lam, self.grid, self.be)

    # 固有値 lambda の関数として（cos theta = 1 - e^{-lambda}/2）
    def kb(self, lam):
        return (2 - np.exp(-lam)/2)/self.q(lam)

    def kd(self, lam):
        return (2 - np.exp(-lam)/2)*self.q(lam)/Z2

    def vb(self, lam):
        c = 1 - np.exp(-lam)/2
        return (c + (1 + c)*self.beta(lam))/self.q(lam)

    def vd(self, lam):
        c = 1 - np.exp(-lam)/2
        return (c - (1 + c)*self.beta(lam))*self.q(lam)/Z2

    def Yb(self, lam):
        return self.vb(lam) - ALPHA*lam

    def Yd(self, lam):
        return self.vd(lam) - ALPHA*lam


def tails(K):
    i = np.arange(1, K+1, dtype=np.float64)
    h = Z2 - np.concatenate(([0.0], np.cumsum(i**-2)[:-1]))
    big = i > 50
    h[big] = (1/i + 1/(2*i**2) + 1/(6*i**3) - 1/(30*i**5) + 1/(42*i**7))[big]
    return h   # h[j-1] = sum_{r>=j} r^-2


class Grid:
    """theta の中点格子上の記号と、そのフーリエ余弦係数。"""

    def __init__(self, sym, N=1 << 21):
        self.N = N
        th = pi*(np.arange(N) + .5)/N
        lam = -2*np.log(2*np.sin(th/2))
        self.th, self.lam = th, lam
        j = np.arange(1, N, dtype=np.float64)
        h = tails(N)[:N-1]
        astar = (2*h - 1/j**2 - 2/j)/Z2
        self.S = 1 + lam/Z2 + self.synth(np.concatenate(([0.0], astar)))
        self.kb, self.kd = sym.kb(lam), sym.kd(lam)
        self.Yb, self.Yd = sym.Yb(lam), sym.Yd(lam)
        self.Db, self.Dd = self.S - self.kb, self.S - self.kd
        self.Dv = self.Dd + self.Db/2
        self.Yv = self.Yd + self.Yb/2
        self.Q0 = 2*self.S - 1 - ALPHA*lam**2

    def synth(self, a):
        """sum_j a_j cos(j theta_k)（a_0 を含む、長さ <= N）。"""
        N = self.N
        c = np.zeros(2*N, dtype=np.complex128)
        jj = np.arange(len(a))
        c[:len(a)] = a*np.exp(1j*pi*jj/(2*N))
        return (np.fft.ifft(c)*2*N).real[:N]

    def coef(self, g, J):
        """g の第 0..J-1 フーリエ係数（e^{ij theta} の係数、偶関数）。"""
        N = self.N
        G = np.fft.fft(g, 2*N)[:J]
        return (np.exp(-1j*pi*np.arange(J)/(2*N))*G).real/N

    def mean(self, g):
        return float(np.mean(g))


def exact_coef_S(J):
    j = np.arange(1, J, dtype=np.float64)
    h = tails(J)[:J-1]
    return np.concatenate(([1.0], ALPHA*(2*h - 1/j**2)))


def main():
    sym = Symbols()
    G = Grid(sym)
    n2 = lambda g: sqrt(G.mean(g*g))
    ip = lambda a, b: G.mean(a*b)
    print("求積の自己点検: <k_b>, <k_d> (=1), <v_b>, <v_d> (=0), <S> (=1), <Q_0> (=0)")
    print("   ", G.mean(G.kb), G.mean(G.kd), G.mean(G.Yb + ALPHA*G.lam), G.mean(G.Yd + ALPHA*G.lam), G.mean(G.S), G.mean(G.Q0))
    cS = G.coef(G.S, 6)
    print("    S の係数（格子）", cS[:4], " 厳密", exact_coef_S(6)[:4])
    print("joint.md §1 の表との照合（実測 / 表の上界・区間）")
    rows = [
        ("||D_b||, ||D_d||, ||D_v||", (n2(G.Db), n2(G.Dd), n2(G.Dv)), "<= 1.321, .532, .366"),
        ("||Y_b||, ||Y_d||, ||Y_v||", (n2(G.Yb), n2(G.Yd), n2(G.Yv)), "<= 1.171, .218, .481"),
        ("||Y_b+Y_d||", (n2(G.Yb + G.Yd),), "<= 1.389"),
        ("||Q_0||", (n2(G.Q0),), "<= 2.26"),
        ("<D_d,Y_d>", (ip(G.Dd, G.Yd),), "in (-.076,-.071)"),
        ("<Q_0,Y_v-Y_d/2>", (ip(G.Q0, G.Yv - G.Yd/2),), "in (.494,.502)"),
        ("<Q_0,D_b>, <Q_0,D_d>", (ip(G.Q0, G.Db), ip(G.Q0, G.Dd)), ">= -.444, .707"),
        ("||V_b||, ||V_d|| (v_U - alpha lambda)", (n2(G.Yb), n2(G.Yd)), "(同上)"),
        ("||2K_b-2||, ||2K_d-2-1.778 lambda||", (n2(2*G.kb - 2), n2(2*G.kd - 2 - 1.778*G.lam)), "<= 1.155, .555"),
    ]
    for name, vals, ref in rows:
        print(f"  {name:<40s} " + "  ".join(f"{v:+.5f}" for v in vals) + "    " + ref)
    print("  5 zeta(3)/zeta(2)^2 =", 5*1.2020569031595942/Z2**2)


if __name__ == '__main__':
    main()
