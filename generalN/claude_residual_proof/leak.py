"""端の漏れ (../residual_proof/taper.md (2)) を三つの項に分けて大きさを見る。浮動小数点、証明ではない。

i <= m < j での R_{ij} = E_{ij} + [C_n,T]_{ij} は taper.md (2) で
  第一項 (l の組合せ) + 第二項 f_i^2 delta_i/(q+r) + 第三項 -(f_i q/(L(q+r))) sum_k (k-i) W_{ki}/(j-k)
と分かれる。ここでは第二項、第三項と、既存の上界
  第二項 <= |delta|_2/sqrt(2L),   第三項 <= sqrt(1/4+5/(8L)) |[X,W]|_F / L   (taper.md (3))
を比べる。値はすべて sqrt(m) を掛けて表示する。
使い方:  python -X utf8 -B leak.py 256 1024 2048
"""
import sys
import numpy as np
from math import sqrt
from common import chain


def run(m, Kmult=8):
    x, r, C, t, L, V, q, A, B = chain(m)
    Rm = t @ t
    alpha = 1/(2*Rm)
    J = alpha*np.sign(r)*C**2
    f = (m - x)/(m - 1)
    Lm = m - 1
    K = Kmult*m
    jj = np.arange(m+1, K+1)[None, :]
    kk = np.arange(1, m+1)[:, None]
    Cout = 1.0/(jj - kk)
    one = np.ones(m)
    i = np.arange(1, m+1)[:, None]
    qv = jj - m
    rv = m - i
    print(f"m={m} (j <= {K})")
    for name, U in (('b', A), ('d', B/Rm)):
        W = U - J
        delta = U.T @ one if name == 'b' else U.T @ one - (t - t[::-1])/Rm
        XW = r*W
        second = (f**2*delta)[:, None]/(qv + rv)
        third = -(f[:, None]*qv/(Lm*(qv + rv)))*(XW.T @ Cout)
        nd = float(np.linalg.norm(delta))
        s2 = sqrt(m)*float(np.linalg.norm(second))
        s3 = sqrt(m)*float(np.linalg.norm(third))
        xw = float(np.linalg.norm(XW))/sqrt(m)
        fxw = float(np.linalg.norm(f[:, None]*XW*f))/sqrt(m)
        print(f"  {name}: |delta|_2={nd:.4f} (x sqrt(log m) = {nd*sqrt(np.log(m)):.3f})   second={s2:.4f} (bound {nd/sqrt(2):.4f})"
              f"   third={s3:.4f} (bound (3): {sqrt(.25 + .625/Lm)*xw*sqrt(m)/Lm*sqrt(m):.4f})"
              f"   |[X,W]|_*={xw:.4f}  sqrt(5)|F[X,W]F|_*={sqrt(5)*fxw:.4f}", flush=True)


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        run(m)
