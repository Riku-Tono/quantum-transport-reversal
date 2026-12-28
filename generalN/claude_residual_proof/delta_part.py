"""内側の残差から列和 delta の寄与を分離する。浮動小数点、証明ではない。

taper.md (1):  L R = (S-K)F + F(S-K)^T + 2 D_1 - (D_2 - D_2')/L   (左上 m 点)。
恒等式 (報告 §4.2):  (S-K)_{ij} = Theta_{ij} - sgn(j-i) delta_j,   delta = W^T 1 - l + l_rev。
ここでは Psi = S-K と Theta = Psi + sgn(j-i) delta_j について
  d(M) := sqrt(3/m) || M F + F M^T ||_F / 2     （極限では ||D_U||_2 になる量）
を比べる。極限値の上界は limit.md より ||D_b||_2 <= 1.320702, ||D_d||_2 <= 0.531477。
使い方:  python -X utf8 -B delta_part.py 256 1024 4096
"""
import sys
import numpy as np
from math import sqrt
from common import chain, tails


def run(m):
    x, r, C, t, L, V, q, A, B = chain(m)
    Rm = t @ t
    alpha = 1/(2*Rm)
    h, p = tails(m + 5)
    hh = h[1:m+1]
    f = (m - x)/(m - 1)
    J = alpha*np.sign(r)*C**2
    G = np.sign(r)
    one = np.ones(m)
    # S: Toeplitz, s_0 = 2 alpha zeta(2), s_r = alpha (2 h_r - r^-2)
    rr = np.abs(r).astype(int)
    srow = np.concatenate(([2*alpha*np.pi**2/6], alpha*(2*h[1:m] - 1/np.arange(1, m)**2.0)))
    S = srow[rr]
    sgn = np.sign(x[None, :] - x[:, None])          # sgn(j-i)
    print(f"m={m}")
    for name, U in (('b', A), ('d', B/Rm)):
        K = -G @ U if name == 'b' else (np.outer(one, t + t[::-1]) - G @ B)/Rm
        ell = -alpha*hh if name == 'b' else 1/(x*Rm) - alpha*hh
        W = U - J
        delta = W.T @ one - ell + ell[::-1]
        Psi = S - K
        # 検算: G W = S - K + 1 (l + l_rev)^T
        chk = float(np.abs(G @ W - Psi - np.outer(one, ell + ell[::-1])).max())
        Theta = Psi + sgn*delta[None, :]
        dval = lambda M: sqrt(3/m)*float(np.linalg.norm(M*f[None, :] + f[:, None]*M.T))/2
        glob = lambda M: float(np.linalg.norm(M))/sqrt(m)
        print(f"  {name}: |delta|_2={float(np.linalg.norm(delta)):.4f} |F delta|_2={float(np.linalg.norm(f*delta)):.4f}"
              f"   d(S-K)={dval(Psi):.5f}  d(Theta)={dval(Theta):.5f}   |S-K|_*={glob(Psi):.5f}  |Theta|_*={glob(Theta):.5f}   (identity check {chk:.1e})", flush=True)


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        run(m)
