# 列和による行列 $P$ の階数 1 近似

[English](../../../generalN/theta_proof/alt.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/theta_proof/](../../../generalN/theta_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

幅 $`m\ge6652`$、 $L=m-1$ とする。[列和の評価](../delta_proof/report.md) と
[偶成分の補題](../residual_proof/Z_bounds.md) の記号を使う。
この節では $`F=\operatorname{diag}((m-j)/L)`$、 $`|T|_*=\|T\|_F/\sqrt m`$、
$`d(T)=\sqrt3\,|TF+FT^{\mathsf T}|_*/2`$ である。
[列和の分離](../claude_residual_proof/report.md) に現れる

$$
 P_{ij}=\operatorname{sgn}(j-i)\delta_j,\qquad \Theta=S-K+P
$$

について、行ごとに符号が変わる行列 $P$ を、固有基底で指定できる一つの列で近似する。
これで $`\Theta`$ を解析するときに $K$ と $P$ の打ち消しを残せる。

## 1　近似列と結論

$C$ の固有ベクトルを $`v_i`$、 $`p_i=v_i^{\mathsf T}e_1>0`$、
反転符号を $`\sigma_i`$ とする。偶モードは $`\sigma_i=+1`$、奇モードは $`\sigma_i=-1`$。
両符号の全ての $`\lambda_i`$ で、[偶成分の補題 (3)](../residual_proof/Z_bounds.md)
の奇符号の関数 $`P_-,L_-,q_-`$ を使う。 $`R=R_m=\sum_{j=1}^m j^{-2}`$ とし

$$
 g_b=2P_-,\qquad g_d=-2q_-L_-/R=-2q_-^2P_-/R,\qquad
 g_v=g_d+g_b/2 .
$$

$s=b,d,v$ の添字を省いて $`g_i=g_s(\lambda_i)`$ と書く。
同補題の $`D_{m+1}=z r_{m+1}/\alpha_{m+1}^2`$ により
$`P_+=D_{m+1}P_-`$ も成り立つ。列和 $`\delta`$ の式と、ここで使う近似列 $`\widetilde\eta`$ の定義は

$$
 v_i^{\mathsf T}\delta=\mathbf1_{\sigma_i=-1}p_i g_i,\qquad
 v_i^{\mathsf T}\widetilde\eta=-\mathbf1_{\sigma_i=+1}p_i g_i .
$$

さらに $`H=2F-I`$、 $`\eta=-H\delta`$ と置く。地点基底で
$`\eta_j=(2j-m-1)\delta_j/L`$ である。以下の表の値はすべて厳密な上界である。

| $s$ | $`\|\delta\|_2`$ | $`\|\eta-\widetilde\eta\|_2`$ | $`\|\widetilde\eta\|_2`$ | $`\lvert P-\mathbf1\widetilde\eta^{\mathsf T}\rvert_*`$ | $`d(P-\mathbf1\widetilde\eta^{\mathsf T})`$ |
|---|---:|---:|---:|---:|---:|
| $b$ | .265 | .0067 | .272 | .0075 | .0092 |
| $d$ | .083 | .0056 | .089 | .0057 | .0070 |
| $v$ | .090 | .0089 | .099 | .0090 | .0111 |

最後の二列は $`\widetilde\eta`$ を $`\eta`$ に替えても成り立つ。

## 2　位置の分散を差商で表す

以下 $`H_{ij}`$ は固有基底の成分とする。 $`H_{ij}`$ は非負、同符号間でゼロ、
$Hp=p$ であり、異符号間では [偶成分の補題 §2](../residual_proof/Z_bounds.md) の $`x_i`$ を使って
$`H_{ij}=2x_i x_j/(L(\lambda_i-\lambda_j)^2)`$ となる。
次の非負量では奇から偶への向きだけを数える。

$$
 \mathcal E=\sum_{i\ \mathrm{奇},\,j\ \mathrm{偶}}H_{ij}p_i p_j(g_i-g_j)^2 .
$$

$Hp=p$ を二乗の展開に使うと

$$
 \begin{aligned}
 \mathcal E&=\|\delta\|_2^2+\|\widetilde\eta\|_2^2
       -2\langle\eta,\widetilde\eta\rangle\\
 &=4\sum_{j=1}^m f_j(1-f_j)\delta_j^2+\|\eta-\widetilde\eta\|_2^2 ,
 \qquad f_j=(m-j)/L.
 \end{aligned}
$$

第 2 行の和は地点基底に戻している。これで列和が端に集中する度合いと、近似列の誤差を同時に評価できる。
$P$ の第 $j$ 列の和は $`L\eta_j`$、二乗ノルムは $`L\delta_j^2`$ だから

$$
 \boxed{\quad |P-\mathbf1\widetilde\eta^{\mathsf T}|_*^2
 =\frac Lm\mathcal E+\frac1m\|\widetilde\eta\|_2^2 .\quad}
$$

$`\widetilde\eta`$ を $`\eta`$ に替えた場合は $`\mathcal E`$ から $`\|\eta-\widetilde\eta\|_2^2`$ を引く。
いずれの誤差行列 $T$ も反転不変なので
$`d(T)\le\sqrt3\,|TF|_*\le\sqrt{3/2}\,|T|_*`$ が使える。

## 3　差商の一様上界

$b,d$ では $g$ の符号は一定である。 $`a_i=|g_i|`$ と置く。
[偶成分の補題 §2.1](../residual_proof/Z_bounds.md) より $`P_-,L_-`$ は $`\log z`$ に関する対数勾配が $`[0,1]`$ に入り、
$`q_-`$ の対数勾配は $`[-1,0]`$ に入る（ $`z=e^{-\lambda}`$、[対角評価 §2](../residual_proof/diagonal.md) の $`0\le W'\le W`$ と最小化による）。
従って $b,d$ とも $`|\log a_i-\log a_j|\le|\lambda_i-\lambda_j|`$ である。
$`u=|\log a_i-\log a_j|/2`$ に
$`u^{-2}-(\sinh u)^{-2}\le1/3`$ を適用すると

$$
 \frac{(g_i-g_j)^2}{(\lambda_i-\lambda_j)^2}
 \le a_i a_j+\frac{(a_i-a_j)^2}{12}.
$$

双曲線関数の不等式は $`u^2\ge3`$ なら明らかで、 $`u^2<3`$ では
$`\sinh^2 u\le u^2/(1-u^2/3)`$ を級数の係数比較で得る。 $u=0$ の場合は差がゼロである。

$`\mu_i=x_i p_i`$ と書くと $`\sum_{\rm 偶}\mu_i=1`$、
$`\sum_{\rm 奇}\mu_i=H_L`$（調和数）である。これは全 1 列および調和数差の列を $`e_1`$ と内積した式である。
$`\sum_{\rm 奇}\mu_i a_i`$ は $b$ なら $`2\sum_{\rm 奇}p_i^2=1`$、
$d$ なら $`2\sum_{\rm 奇}(v_i^{\mathsf T}t)^2/R=1-2H_m/((m+1)R)\le1`$ となる。
$`M\ge\max a_i,\ A\ge\sum_{\rm 偶}\mu_i a_i`$ なら、差商評価を足して

$$
 \mathcal E \le \frac2L\left(\frac56 A+\frac M{12}(1+H_L A)\right).
$$

以下で $(M,A)$ は $b$ に $`(.71,.062)`$、 $d$ に $(.197,.086)$ が使えることを示す。
$`H_L\le\log m+.58`$ は $`H_{500}-\log500<.58`$ と単調性による。右辺の上界は $m=6652$ で最大になる。
$v$ では $`\sqrt{\mathcal E_v}\le\sqrt{\mathcal E_d}+\sqrt{\mathcal E_b}/2`$ を使う。

## 4　 $M,A$ の検査

$`\Phi(\lambda)=\lambda/(1-e^{-\lambda})`$ とし、 $`\Phi(0)=1`$ とする。
[列和の評価 (1),(3)](../delta_proof/report.md) と [偶成分の補題 (5)](../residual_proof/Z_bounds.md) より

$$
 r_{m+1}\le 1/q_-\le 1.147/\Phi+.0024,\qquad q_-\le\Phi.
$$

最初の不等式はシュール補行列から、最後は奇符号の反転による比較と $`\log\Phi`$ の凹性から出る。
これらは固有モードの符号によらず、関数の引数にその固有値を使えば成立する。
全ての $`\lambda_i\le 2\log m`$ で $`2H_m-\lambda_i\ge1.15`$ だから

$$
 \frac1{D_{m+1}}\le h(\lambda_i),\quad
 u(x)=\max(1.15,\,2\log6652+1.15-x),\quad
 h(x)=\min(.9,\,1/u(x)+3.29/u(x)^3).
$$

ここで $.9$ は列和の評価 (1) の積分を $`\int_0^1(1+1.645s^2)e^{-1.15s}\,ds`$ で抑えたもの。
従って $`g_b^2=z r_{m+1}/D_{m+1}`$ と $`g_d^2=g_b^2 q_-^4/R^2`$ に

$$
 g_b^2\le e^{-\lambda}h(\lambda)(1.147/\Phi+.0024),\qquad
 g_d^2\le e^{-\lambda}h(\lambda)\Phi^3/1.642^2
$$

が使える。 $`[-\log4,20]`$ を幅 $1/256$ のセルで覆い、各因子の単調性で上から囲む。
残りは $`e^{-\lambda}(1+\lambda)^3`$ で抑えればよい。これで両方の $M$ を得る。

次に偶モードの $`\mu_i a_i`$ は $b,d$ の順に

$$
 \frac{2p_i^2}{D_{m+1}},\qquad
 \frac{2p_i^2 q_-^2}{R D_{m+1}}.
$$

$`h(\lambda_i)`$ のうち $h(1)$ までの寄与は $b$ で $h(1)$ 以下、
$d$ で $1.002h(1)$ 以下である。後者は $`q_-\le q_+`$ および
$`2\sum_{\rm 偶}(v_i^{\mathsf T}t)^2/R=1+2H_m/((m+1)R)<1.002`$ による。
残る寄与は $`mp_i^2q_+\le2`$ を使うと $`4\sum_{\rm 偶}J_s(\lambda_i)/m`$ 以下であり、
$`x\le1`$ のとき $`J_s(x)=0`$、 $`x>1`$ のとき

$$
 J_b(x)=(h(x)-h(1))(1.147/\Phi(1)+.0024),\qquad
 J_d(x)=(h(x)-h(1))\Phi(x)/1.642 .
$$

両関数は非減少である。固有値を降順に並べ、偶モード（奇数番目）に長さ $2/m$ の区間
$`[(i-1)/m,(i+1)/m]`$ を割り当てる。
$`\lambda_i\le2\log(m/i)`$ かつ $`z_i\ge4((i-1)/m)^2`$ だから、 $`\lambda_i>x`$ の区間の総長は

$$
 T(x)=\min(2e^{-x/2},\,e^{-x/2}/2+2/6652)
$$

以下である。従って $`x_j=j/100`$ とすると残る寄与の上界は

$$
 2\sum_{j=100}^{1999}T(x_j)(J_s(x_{j+1})-J_s(x_j))
 +\mathbf1_{s=d}\frac{8\cdot.9}{1.642}\,e^{-10} .
$$

最後の項では $`x\ge20`$ で $`h(x)=.9`$、 $`0\le\Phi'(x)\le1`$ を用いて $`2T(x)J'_d(x)`$ を積分した。
[alt.py](../../../generalN/theta_proof/alt.py) は Arb で各端点を囲み、各差を区間演算で求めてから上端を使う。

## 5　再現方法

このディレクトリで下記を実行する。[計算記録](../../../generalN/theta_proof/alt.txt)。
第 1 節の上界には列和の評価の係数 $.828,.253,.281$ と
$`\|\widetilde\eta\|_2\le\|\delta\|_2+\sqrt{\mathcal E}`$ を使った。

~~~text
python -X utf8 -B alt.py
~~~
