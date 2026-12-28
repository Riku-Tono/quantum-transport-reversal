# 極限関数の二乗積分に対する上界

[English](../../../generalN/residual_proof/limit.md) · **日本語** · [研究概要](../../README.md)

## 1　記号と結論

$`\theta`$ を $`[0,\pi]`$ の一様分布とし、 $`\|\cdot\|_2`$ はこの確率測度に関するノルムとする。

$$
 c=\cos\theta,\quad \lambda=-\log(2-2c),\quad
 R=\pi^2/6,\quad \alpha=1/(2R),\quad \phi(y)=\frac{y}{1-e^{-y}} .
$$

$`\lambda'`$ は $`\lambda`$ と独立な同分布の変数で、

$$
 q=\exp\mathbb E_{\lambda'}\log\phi(\lambda-\lambda'),\qquad
 h=\mathbb E_{\lambda'} H(\lambda-\lambda'),\qquad
 H(y)=\frac1y-\frac1{e^y-1}
$$

とする。原点では $`\phi(0)=1,\ H(0)=1/2`$ である。次の関数を用いる。

$$
\begin{gathered}
 K_b=(1+c)/q,\qquad K_d=(1+c)q/R,\\
 V_b=(c+(1+c)h)/q,\qquad V_d=(c-(1+c)h)q/R,\\
 D(\theta)=\sum_{r\ge1}\frac{\sin(r\theta)}{r^2},\qquad
 S=2\alpha\cot(\theta/2)D(\theta),\qquad
 Q=2S-\alpha\lambda^2.
\end{gathered}
$$

**補題**　以下の七つの上界が成り立つ。小数は有理数とする。

| 関数 | $`\|\cdot\|_2`$ の厳密な上界 |
|---|---:|
| $`S-K_b`$ | 1.33 |
| $`S-K_d`$ | 0.55 |
| $`\tfrac32S-K_d-\tfrac12 K_b`$ | 0.38 |
| $`V_b-\alpha\lambda`$ | 1.18 |
| $`V_d-\alpha\lambda`$ | 0.22 |
| $`\tfrac12V_b+V_d-\tfrac32\alpha\lambda`$ | 0.49 |
| $Q$ | 2.50 |

同じフォルダーの limit.py が積分の上下限を外向きに丸め、上表の不等式を検証する。本補題は極限関数そのものを対象とする。有限次元の量に適用する際の収束は別途示す必要がある。

## 2　フーリエ表示と導関数

$`\cot(\theta/2)\sin(r\theta)=1+2\sum_{k=1}^{r-1}\cos(k\theta)+\cos(r\theta)`$ より

$$
 S=1+2\alpha\sum_{k\ge1}
 \left(2\sum_{r\ge k}r^{-2}-k^{-2}\right)\cos(k\theta).
$$

この等式は $`L^2`$ で成立する。実際、左辺の $D$ を第 $m$ 項で切ると、右辺の係数の差は $`k\le m`$ で $`O(1/m)`$、 $`k>m`$ で $O(1/k)$ なので二乗和がゼロに収束する。さらに左辺は $`\theta>0`$ で各点収束する。

$`D(\theta)=\operatorname{Im}\operatorname{Li}_2(e^{i\theta})`$ で、 $`0<\theta\le\pi`$ において

$$
 D'(\theta)=-\log(2\sin(\theta/2))=\lambda/2 .
$$

これは $`\sum_{j\ge1} e^{ij\theta}/j`$ の実部を取ることで従う。この級数は原点を離れた閉区間で一様収束する。またフーリエ係数から $`\mathbb E\lambda=0,\ \mathbb E\lambda^2=2R`$ が得られる。

$`L(y)=\log\phi(y)=-\log\int_0^1 e^{-sy}\,ds`$ と置く。 $L'=H$ は $`[0,1]`$ 上で $`e^{-sy}`$ に比例する密度のもとでの $s$ の平均、 $H'$ は分散の負値、 $H''$ は三次の中心モーメントとなる。従って

$$
 0\le H\le1,\qquad -1/4\le L''=H'\le0,\qquad |H''|\le1/4.
$$

最後の不等式では $`|s-\mathbb E s|^3\le |s-\mathbb E s|^2`$ を使った。特に $q$ は $`\lambda`$ の非減少関数、 $h$ は非増加関数である。

## 3　積分の端における評価

$`t=\theta/\pi,\ J=40,\ \epsilon=2^{-J}`$ とする。 $`0<t<\epsilon`$ では $`u=1+\log(1/t)`$ と置くと $`0\le\lambda\le 2\log(1/t)`$ である。凹性と前節の二階微分の評価で

$$
 L(\lambda)-R/4\le\log q\le L(\lambda).
$$

よって $`1/2\le q\le1+\lambda\le2u`$。また $`0\le D(\theta)\le \theta u`$、 $`\cot(\theta/2)\le2/\theta`$ より $`0\le S\le4\alpha u`$。これらと $`R>1,\ \alpha<1/2,\ 0\le h\le1`$ から表の七つの関数の絶対値はいずれも $`12u^2`$ 以下となる。従って外側の二乗積分の $`[0,\epsilon]`$ からの寄与は $`U=1+J\log2`$ と書いて

$$
 144\epsilon(U^4+4U^3+12U^2+24U+24)
$$

以下である。

外側で $`t\ge\epsilon`$ とし、内側の変数を $t'$ とする。 $`0<t'<\epsilon`$ なら $`\lambda'\ge\lambda\ge-\log4`$。 $`|L(\lambda-\lambda')|\le\lambda'+\log4`$ より内側の積分でこの区間を省く誤差は、 $`\log q`$ に対して $`\epsilon(2J+4)`$ 以下、 $h$ に対して $`\epsilon`$ 以下となる。

## 4　残りの区間の検証

$`[\epsilon,1]`$ の各区間 $`[2^{-j},2^{1-j}]`$ を
$`\max(1,\lfloor m/2^{\lfloor(j-1)/2\rfloor}\rfloor)`$ 等分する。内側は $m=64$ で全 280 区間、外側は $m=4096$ で全 16396 区間を使う。全ての分割点は二進有理数であり、プログラムでは正確に表現される。

**内側の積分**　各区間 $`[a,b]`$ で $`\lambda'`$ の平均

$$
 \overline\lambda_{ab}=\frac{2(D(\pi b)-D(\pi a))}{\pi(b-a)}
$$

を用い、 $`L(\lambda-\lambda')`$ と $`H(\lambda-\lambda')`$ の積分をそれぞれ $`\lambda'=\overline\lambda_{ab}`$ での値の $(b-a)$ 倍で近似する。テイラー展開の一次項は平均ゼロ。 $`\lambda'`$ の区間内の分散は値域の幅の二乗の $1/4$ 以下だから、二階微分の評価より各積分の誤差は

$$
 (b-a)\big(\lambda(\pi a)-\lambda(\pi b)\big)^2/32
$$

以下である。プログラムはこの総和と §3 の内側の誤差を加えて区間にする。原点を含む引数では分母を使わず $`|L'|\le1,\ |H'|\le1/4`$ を使う。

**外側の積分**　各区間の両端の $`q,h,c,\lambda,\cot(\theta/2)`$ を計算し、単調性により区間全体での値を囲む。 $D$ は $`\lambda`$ の符号が変わらなければ両端の値で囲める。符号が確定しないときは導関数の式から

$$
 D(\pi t)\in D(\pi a)+[0,1]\frac{\pi(b-a)}2
 [\lambda(\pi b),\lambda(\pi a)] .
$$

七つの関数の各区間での絶対値の上界を二乗し、区間幅を掛けて合計したものに §3 の外側の誤差を足し、平方根を取る。

**再現方法**　Python の python-flint を使い、Arb の精度を 96 ビットに設定する。実数、複素数の初等関数と二重対数関数には Arb および Acb の区間演算を使う。limit.py を最適化なしで実行する。得られたノルム上界を小数第 6 位で切り上げると表の順に $`1.320702,\ 0.531477,\ 0.365680,\ 1.170070,\ 0.217681,\ 0.480606,\ 2.470481`$ であり、いずれも上表の値を下回る。
