# 07　第二補正までの明示的な剰余上界

[English](07_remainder_bounds.en.md) · **日本語**

[先行証明](../../ja/generalN/beta_positivity/proof.md) §§3–6 の定数を用いて、同じ範囲 $0<b\le0.23,\ n\ge2^{34}$ で

$$
 \boxed{\displaystyle
 |C_n-K-A_1 h^{1-4b}-A_2 h^{1-3b}|\le25000 h^{1-2b}.}
$$

以下は小さな定数を狙わない評価である。第三補正を引いた後の一様 $o(h^{1-2b})$ は [02](02_asymptotic_expansion.md) による。さらに速い冪と数値定数を同時に与えることは未解決である。

## 1　一次形式の精密化

先行証明 (4)–(7) より $\|z_h\|_2\le4,\ |z_h|\le28$（$x\ge1/2$）、
$\|u_h\|_\infty\le34,\ \|r_h\|_2\le40h^a$。
同 §6 の端点評価 $|z(1)-z_h(1)|\le340h^a$ も使う。

$T$ の格子化誤差は $x\le1/2$ で $50h^t$ 以下。実際 $D=1-X\ge0.49$ なので先行証明 §4 の括弧の差 $12h^t$ と距離因子の差 $2h$ から十分である。
$x>1/2$ では行絶対積分の差 $25h^t$ を使う。従って
$|\int(T-T_h)z_h|\le(50\cdot4+25\cdot28)h^t$。
さらに端点定数に掛かる重みの差は $25\cdot28h^t$ 以下。
$\int TP\le Ah^a/t$、$\|T\|_2\le2$ なので

$$
 |\mathcal T(z)-\mathcal T_h(z_h)|\le2500 h^a .
$$

$\ell,\ell_h$ は 02 §3 の記号とする。符号付き $t$ 乗の Hölder 定数は 2 以下であり、$|\ell|\le2,\ |\ell-\ell_h|\le(2/t+1/t)h^t\le4h^t$。
$|\ell(x)/m(x)-\ell(0)/A|\le6x^a$ は $|\ell(x)-\ell(0)|\le2x^t/t$ と $m/A\in[1,1+x^a]$ による。
$x^a\delta_{3b}\le(3/2)x^{a-b}\delta_{2b}\le(3/2)\delta_s$。
また $\int x^{-b}\mathcal RP\le Ah^a/t$ は $P\le(x^{-s}-(x+h)^{-s})/A$ と逆向き単調性から従う。

02 §3 の分解で $D_{3b}/(tA)$ を除いた各誤差の上界は次の通り。表の定数に $h^a$ を掛ける。

|由来|上界の定数|
|---|---:|
|$\ell-\ell_h$|$4\cdot2\cdot12=96$|
|$r_h$|$3\cdot2\cdot2\cdot40=480$|
|$2\ell\delta_b u_h$|$4\cdot34/t$|
|$\ell/m$ の端点への置換|$2\cdot6\cdot(3/2)\cdot2=36$|
|反射した $P$|$4/t$|
|$\ell\delta_b\mathcal Rz_h$|$2(28/t+2\cdot4)$|

最後の行は $x\le1/2$ では反射した解の上界、残りは $\delta_b\le2h$ を使った。合計は $1500$ より小さい。

## 2　合計

先行証明 (10) の二次形式の定数は $3000$、入口のずれは $400+1600$、$B$ の差は 3。従って

$$
 |H_h-H-w_0D_{2s}/A^2+D_{3b}/(tA)|\le 9100 h^a .
$$

$|H|\le400$ は $\|z\|_2\le4$、端点の行から $|z(1)|\le20$、同 (6) から従う。
$0\le D_{2s}\le12.5$、$0\le D_{3b}\le1/0.31$、$w_0\le2$ より
$|H+w_0 D_{2s}/A^2-D_{3b}/(tA)|\le500$。
$2/A_h^2\le2$、$|2/A_h^2-2/A^2|\le4|A-A_h|\le8h^a$。
最後に [01](01_exact_representation.md) より各 $D_j$ を $Z_j h^{1-j}$ に替える誤差は $h$ 以下なので
$2\cdot9100+8\cdot500+2(2+1/0.77)<25000$ が使える。

## 3　適用範囲

二補正を含む近似値の絶対値がこの上界を超えれば符号が決まる。
ただし臨界点の正値性には先行証明 §7 の一セル下界の方が便利である。
そこでは $n\ge2^{34}$ で $c_N>0.085 n^{5b}$、残る $2\le n\le2^{34}$ は [整数検査](../beta_positivity/small/README.md) と [区間検査](../beta_positivity/blocks/README.md) によって全ての $b\in[0,0.23]$ で $C_n>1/32$ と確認しており、空白区間はない。前者の大きい鎖の結論は $0\le b\le\beta_*$ のみである。
