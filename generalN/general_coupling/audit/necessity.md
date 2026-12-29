# 必要性の反例　全サイズで正となる二つの族

[English](necessity.en.md) · **日本語**

以下は [一般式 (3)](README.md) に基づく独立した十分条件である。既報の $\beta_*$ を使わない。
$N\ge3,\ n=N-1$ とする。

1. 正の任意の列で $0.99\le f(j)^2\le1.01$ が全ての $j$ で成り立つとき、$c_N[f]>n/10$。
2. $f(3)=0$ または $-1/8$、その他の $j$ で $f(j)=1$ のとき、$c_N[f]>n/20$。

1 の例に奇数番で $1$、偶数番で $199/200$ とする列がある。この列は隣接比の上限 $1$ を破る。
また奇数 $j$ で $f(j+1)/f(j)=199/200$ なので、任意の固定 $b>0$ に対して十分大きい奇数で $(j/(j+1))^b$ という下限も破る。
二階差分も対数の二階差分も符号が交互に変わるため、離散凸性も対数凸性もない。非増加性がないため完全単調でもない。
$f(2j)/f(j)$ は偶奇で異なる二値をとり、正則変動性もない。
2 は正値性を仮定から外して実結合まで許した場合の反例である。
いずれも $f(1)=1$。無限遠での消滅を仮定に追加する場合にはこれらの例は使えない。

## 1　正規化の恒等式

[一般式](README.md) と同じ入口からの添字を用い、
$\rho=R/n,\ k_i=b_i^2,\ l_1=f(n)^2,\ l_i=f(i-1)^2\ (i>1)$ と置く。
$\mathcal L=L/n$ とし、平均ゼロで
$\mathcal L x=\mathbf1-k/\rho,\ \mathcal L z=l/\rho-\mathbf1$ を解く。
すると定数を除き $nv=x,\ n^2 u=x+z+(n/\rho)e_1$ である。これは
$\mathcal L(ne_1/\rho)=ne_1-l/\rho$ から従う。

$W'_{ij}=W_{ij}/n^2,\ E_{ij}=(j-i)T_{ij}b_i b_j/n$ とすると、
$\Delta g=g_i-g_j$ を各対について用いて

$$
\begin{aligned}
 \frac{c_N[f]}{2n}
 &=\frac1{n^2}\sum_{i<j}W'_{ij}\Delta x(\Delta x+\Delta z)
   +\frac1{n\rho}\sum_{j>1}W'_{1j}(x_1-x_j)\\
 &\quad+\frac1{n^2\rho}\sum_{i<j}E_{ij}(2\Delta x+\Delta z)
       +\frac1{n\rho^2}\sum_{j>1}E_{1j}. \tag{A}
\end{aligned}
$$

$\max|f|\le M^{1/2}$ なら $|W'|\le M^{3/2}$ である。
実際、$d=j-i$ として距離和 $G_d(n-j)-G_d(i-1)$ の重なる項を消し、
$\sum_{m=1}^k(2m+d)=k(k+1+d)\le n^2$ を使えばよい。
常に $|E|\le M^{3/2}$ でもある。

## 2　任意の小さな振動

$m=0.99,\ M=1.01,\ \epsilon=0.01$ と置く。平均への射影を $\Pi$ とすると
$\mathcal L+m\Pi$ は $mI$ に非負重み $(T_{ij}^2-m)/n$ のラプラシアンを足したものである。
最大・最小の成分を見ると逆作用素の無限大ノルムは $1/m$ 以下。従って

$$
 \|x\|_\infty,\|z\|_\infty\le H=2\epsilon/m^2.
$$

(A) 最終項は $E_{1j}\ge m^{3/2}(j-1)/n$ から $m^2/(4M^2)$ 以上である。
先頭三項の絶対値を $|\Delta x|,|\Delta z|\le2H$ で押さえ、$M^{3/2}\le M^2$ を用いると

$$
 \frac{c_N[f]}{2n}\ge
 \frac{m^2}{4M^2}-M^2\left(8H^2+\frac{4H}m+\frac{3H}m\right)>\frac1{20}.
$$

第一項の上界では緩い評価 $|W'|\le 2M^2$ を使った。これで 1 が従う。

## 3　距離 3 だけを消す、または符号を変える

$n\ge40$ とする。$\gamma=1-f(3)^2\in[0,1]$ とおくと $\rho=1-\gamma/n$。
$D$ を距離 3 の内部辺だけを残した無重みラプラシアンとする。
$\mathcal L=I-\Pi-\gamma D/n$ で、$D$ の各行・列の絶対和は $4$ 以下。
従って $p=1,2,\infty$ で $\|(I-\gamma D/n)^{-1}\|_{p\to p}\le V=n/(n-4)$。
$x,z$ の右辺はそれぞれ
$\gamma(e_{n-2}-\mathbf1/n)/\rho,\ -\gamma(e_4-\mathbf1/n)/\rho$ である。
通常の和のノルムで

$$
 \|x\|_1,\|z\|_1\le2V,\quad
 \|x\|_2,\|z\|_2\le V\sqrt{n/(n-1)},\quad
 \|x\|_\infty\le V,\quad |x_1|\le\frac1{n-1}+\frac{4V}n .
$$

最後は右辺の第一成分と $\gamma(Dx)_1/n$ の評価による。
(A) の第一項には $\sum_{i<j}(\Delta x)^2=n\|x\|_2^2$ と Cauchy–Schwarz、
第二項には $|x_1|+\|x\|_1/n$、第三項には $\sum_{i<j}|\Delta x|\le n\|x\|_1$ を使う。これらの絶対値の和は

$$
 \frac{2V^2}{n-1}+\frac{n}{n-1}\left(\frac1{n-1}+\frac{6V}n\right)
 +\frac{6V}{n-1}
$$

以下である。最終項は
$\sum_{d=1}^{n-1}d f(d) f(n-d)/(n^2\rho^2)$ で、$d=3,n-3$ で失う分は分子で高々 $9n/8$。
従って最終項は $1/2-13/(8n)$ 以上である。
この下界は増加し、損失の上界は減少する。$n=40$ で差が $366449/13141440>1/40$ となる。

$2\le n\le39$ は [check_necessity.py](check_necessity.py) が有限和を有理数で直接計算する。
[76 件の記録](defects.csv) で $c_N/(2n)$ の最小値は $664/5547>1/40$。以上で 2 が従う。
