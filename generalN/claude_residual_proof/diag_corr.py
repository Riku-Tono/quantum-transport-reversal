"""幅 m のブロックの中で、対角補正（隣接列）が定数項の残差に与える寄与を測る。浮動小数点、証明ではない。

A_{s,0} = off( R^s/alpha_m ) + off[C, Y(c^s)] と分ける。
  R^s/alpha_m : 隣接補正を入れない残差（taper.md の R を alpha_m で割ったもの、非対角部分）
  c^s        : 合成された隣接列 w^s_j + sum_{i<=j} z_i  (reduction.md §3)
出力は sqrt(m) 倍のノルムと、交差項 2<main,corr> m、および ||diag(R/alpha)||_2 sqrt(m)。
使い方:  python -X utf8 -B diag_corr.py 1024 2048
"""
import sys
import numpy as np
from math import sqrt
from common import tails, edge_kernel, chain, repair, wseq


def run(m):
    x, r, C, t, L, V, q, A, B = chain(m)
    Rm = t @ t
    alpha = 1/(2*Rm)
    J = np.sign(r)*C**2
    f = (m - x)/(m - 1)
    h, p = tails(2*m + 5)
    I = np.arange(1, m+1)[:, None]
    Jr = np.arange(1, m+1)[None, :]
    i = np.minimum(I, Jr)
    j = np.maximum(I, Jr)
    rr = np.maximum(1, j - i)
    base = (h[i] - h[j])/rr
    print(f"m={m}")
    for s, W in (('b', A/alpha), ('d', (B/Rm)/alpha)):
        H0 = f[:, None]*(W - J)*f
        H, z, ycum = repair(C, H0)
        kern = base - (2.0/(I*Jr) if s == 'd' else 0.0)
        CH0 = C @ H0
        full = kern + CH0 + CH0.T            # R/alpha (対角も含む)
        # 対角: kernel の対角は E_ii/alpha に相当する。ここでは [C,H0] の対角だけを測る。
        diag_comm = 2*z
        main = full.copy()
        np.fill_diagonal(main, 0.0)
        CH = C @ H
        A0 = edge_kernel(I, Jr, h, p, s) + CH + CH.T
        np.fill_diagonal(A0, 0.0)
        corr = A0 - main
        w = wseq(s, m, h, p)
        comp = w[1:m] + ycum                 # 合成列 (j = 1..m-1)
        nm, nc, na = (sqrt(m)*float(np.linalg.norm(Mx)) for Mx in (main, corr, A0))
        cross = 2*m*float(np.sum(main*corr))
        print(f"  {s}: sqrt(m)|main|={nm:.4f}  sqrt(m)|corr|={nc:.4f}  sqrt(m)|A_0|={na:.4f}  cross term 2m<main,corr>={cross:+.4f}"
              f"  (m|main|^2={nm*nm:.3f}, m|corr|^2={nc*nc:.3f})   |composite column|_2/sqrt(m)={float(np.linalg.norm(comp))/sqrt(m):.4f}"
              f"  sqrt(m)|diff of composite|_2={sqrt(m)*float(np.linalg.norm(np.diff(np.concatenate(([0.0], comp, [w[m] if m < len(w) else 0.0]))))):.4f}", flush=True)


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        run(m)
