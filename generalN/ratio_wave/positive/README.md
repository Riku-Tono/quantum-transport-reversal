# 全サイズの正値性を二つの指数で証明する

[English](README.en.md) · **日本語**

整数 $n=N-1\ge2$、$a_j=f(j)/f(n),\ k_j=a_j^2,\ \rho=n^{-1}\sum_{j=1}^n k_j$ とする。隣接比が $(j/(j+1))^b$ 以上、$1$ 以下なら
$$
 \boxed{\displaystyle H_n=\frac{\rho^2 f(n)c_N[f]}{2n}>\tau=\frac1{1000}
 \qquad (0\le b\le61/271).}
$$
ここでは $b=9/40=0.225$ と $b=61/271$ をそれぞれ直接検査した。許容集合の包含によりこれ以下の指数にも従う。
[前巻の有限サイズ証明](../../ratio_break/finite/README.md) は $0\le b\le0.230,\ 2\le n\le2^{24}$ に適用できる。ここから先は $n\ge2^{24}$ とする。

## 1　切断に使う係数と分散に使う係数

[前巻の大サイズ証明](../../ratio_break/large/README.md) の (1)–(8) を使う。変更した不等式を以下に書く。
$h=1/n,\ h_0=2^{-24},\ s=2b,\ \alpha=1-s,\ r=1-2s$ と置く。
$a$ は $x=j/n$ にある値 $a_j$ の両対数線形補間であり $x<h$ では一定とする。
$k=a^2,\ k_h(x)=k_{\lceil nx\rceil},\ Z(x)=x^s k(x)$ とする。
二つの位置は $\delta=1/1024,\ Y=17/32$。領域を
$$
 \ell_1\le Z(\delta)\le u_1,\qquad
 \ell_2\le Z(Y)\le u_2
$$
で分割する。$Z$ は非減少なので $\ell_1\le\ell_2,\ u_1\le u_2$ となるように端を調整できる。

$L_h$ を重み $k_{|p-q|}/n$ のラプラシアン、$F$ を $L_h F=k-\rho$ の平均ゼロ解とする。$\nu_i=F_i-F_{i+1}\ge0$。$Q$ は[行の分解](../../general_coupling/ratio/README.md)の二次形式である。
行の上界を $Q(F,F)\le c_*\langle F,L_hF\rangle$ として、前巻 (2) は
$$
 H_n\ge \lambda B-e_0-\frac{c_*\operatorname{Var}(k)}{\rho}
 +\sum_{i<n}\nu_i(2J_i+\lambda J_i^r+\lambda T_i-c_* A_i),\qquad
 \operatorname{Var}(k)=\int_0^1(k_h-\rho)^2.
 \tag{1}
$$
$\lambda=\rho/(\rho+h(k_1-1))$、$e_0=1/950$。指数に依存する誤差と補間条件は [主検査](verify.py) の prepare で再度確認する。

まず参照用の行定数を $c$ とする。$b=9/40$ では[前巻の表](../../ratio_break/large/rows.txt)をそのまま利用する。$61/271$ では同じ26個の区切りで $c$ を $1/1000$ ずつ増やした[別の表](rows_plus.txt)を[再検査](rows_plus.py)した。どちらも[重み付き行補題](../../ratio_next/row/README.md)の距離を $17/32$ として用いる。$0\le c_*\le c\le0.600$ を取る。

切断の $A_i$ には[移動平均による上界](shift.md)を併用する。前巻の評価は端から $l$ までの質量を使う。今回は距離が行により $l-p$ になることを残し、両端での累積質量の差を積分する。$A_i$ の上界は非負なので、これに $c$ を掛ければ $c_* A_i$ の上界になる。$A_i$ 自身の符号は要らない。最初の粗セルに対する定数項からの控除は
$$
 E=\frac{c u_1u_2(K+6/25)r\,\delta^{\alpha+r}}
         {\alpha(\alpha+r)(1-\delta)},\qquad K=\frac{s^2}{\alpha r}.
$$
これ以外の正の項の評価、距離による切断核の補間、非負の双対重みによる消去は前巻 §§2–3 のまま使う。すなわち $M_h$ を二切断をまたぐ重みの和、$R$ を切断下界の折れ線として $\sum_y v_y\overline M(x,y)\le R(x)$ を全粗節点で検査する。$\overline M$ が節点間でも補間により上界になることと
$\sum_i\nu_i M_h(ih,y)=\int_0^y(k_h-\rho)$
から、$V(x)=\sum_y v_y(\mathbf1_{x\le y}-y)$ を下に丸めたものを改めて $V$ とすれば
$$
 H_n\ge B_0-e_0+\int_0^1 V k_h-\frac{c_*\operatorname{Var}(k)}{\rho}.
 \tag{2}
$$
$B_0$ は前巻の $\lambda B$ の下界から上記 $E$ を引いたもの。ここで初めて、分散項に小さい行係数を使う効果が出る。

## 2　長距離の増分を分散の分母で支払う

粗セルでの $k_h$ の下界を $w(x)$ とする。前巻 §4 の $\max(1,0.9999(f'_j)^2)$ を小数第5位まで下向きに丸める。$A$ は $\int w$ をさらに下に丸めた値で $1\le A\le\rho$。
[三角形の補題](triangle.md)の表で $\ell\le\ell_1,\ u\ge u_2$ となる行があれば、$C$ が最小のものを取り、
$$
 \bar c=\frac{\lceil 1000(C+10^{-6})\rceil}{1000},\qquad
 \gamma=8/25,\qquad
 d_h=\int_Y^1 (k_h-w)\ge0
$$
とする。$x\ge Y$ では $w(x)\le\max(1,Z(Y)x^{-s})$。これは粗セルの右端で作る下界の各倍率が $Z(Y)$ 以下だからである。単調性から
$\int_Y^1(k-k_h)\le h k(Y)<2h_0$
となるので、補題の $\Delta$ は $d_h+2h_0$ 以下である。従って
$$
 c_*=\min(c,\bar c+\gamma d_h)
$$
を使える。丸めの $10^{-6}$ は $2\gamma h_0$ より大きい。
実際に使うのは $\bar c<c,\ \gamma A\le\bar c$ の場合だけとする。表の行がない場合も含め、それ以外は $c_*=\bar c=c,\ d_h=0$ として前巻と同じ計算をする。

$H_n\le\tau$ と仮定し、$D$ を $B_0-e_0-\tau+\int V k_h$ の下界とする。(2) から $c\,\operatorname{Var}(k)/\rho\ge\max(0,D)$。さらに $\rho-A\ge d_h$ なので
$$
 \begin{aligned}
 \frac{c_*\operatorname{Var}(k)}\rho
 &\le \frac{\bar c}A\operatorname{Var}(k)
  -\frac{\bar c}A(\rho-A-d_h)\frac{\operatorname{Var}(k)}{\rho}\\
 &\le \frac{\bar c}A\int_0^1(k_h-A)^2-g(\rho-A-d_h),\qquad
 0\le g\le\frac{\bar c\max(0,D)}{cA}.
 \end{aligned}
 \tag{3}
$$
最初の不等式は $c_*\le\bar c(1+d_h/A)$ から直ちに従う。これで同じ増分の効果を二度数えずに済む。


$J$ を改良が有効なら $[Y,1]$、無効なら空集合として
$$
 \begin{aligned}
 \Phi_x(v)&=\frac{\bar c}{A}(v-A)^2-V(x)v-g\mathbf1_{x\notin J}(v-A),\\
 H_n&\ge B_0-e_0-\int_0^1\Phi_x(k_h(x))\,dx+g\int_J(w-A).
 \end{aligned}
 \tag{4}
$$
最後の項は符号を付けたまま加える。$g$ は許容上端を $10^{-5}$ 単位で切り下げる。前巻の凸関数の積分評価がそのまま適用できる。$[1/1024,1/8]$ では非減少な $Z$ を使う前巻 (8) も適用し、二つの上界の小さい方を使う。$J$ はこの区間にも $x<2^{-20}$ の原点評価にも干渉しない。

## 3　全ての領域での検査

|指数|証明書の領域数|空の領域数|三角形の補題を使った数|前巻 (8) による改善数|条件付き下界の最小値の下側の近似|
|---|---:|---:|---:|---:|---:|
|[9/40](witness225.csv)|1,238|6|1,007|1,222|0.0010387295|
|[61/271](witness_plus.csv)|2,612|6|2,192|2,596|0.0010002095|

どちらも全ての非空領域で (4) が $\tau$ を超える。従って $H_n\le\tau$ の仮定は成立しない。**保証する無条件の下界は $1/1000$**。CSV の lower_1e6 は条件付きの値を $10^6$ 倍して切り捨てた記録である。2番目の証明書では記録が 1000 になる領域もあり、判定そのものには切り捨てる前の有理数を使っている。

前巻 §5 と同じ固定小数点演算を用いる。今回の二次項の分子は $600(550S)^2$ 以下、$S=10^5$。補正の積は $5\cdot550 S^2$ 以下。これらは $2^{63}$ 未満で、帯ごとの加算の前にも格納範囲を検査する。分数冪の床は候補の両側を整数冪で比較して確定する。連立方程式の精度は判定に使わない。

[検算](crosscheck.py) は500,500個の順序付き単位区画の被覆、1,194,864個の距離帯積分、14,336個の切替小区間、非空・空を含む全領域の切断比を検査する。切断比の式は二つの係数の一次式に展開し、双対重みの積和は Python 整数で、(4) は共通分母で照合する。振幅、スカラー上下界と正の畳み込みは主検査と共有する。三角形の表は別途全行を検査し、一部を畳み込みを使わない直接和でも検算した。

[9/40 の記録](results.txt) ・ [61/271 の記録](results_plus.txt) ・ [補助定数](shift.txt)

~~~sh
python -B generalN/ratio_break/large/rows.py
python -B generalN/ratio_wave/positive/rows_plus.py
python -B generalN/ratio_wave/positive/triangle.py
python -B generalN/ratio_wave/positive/check_triangle.py
python -B generalN/ratio_wave/positive/verify.py
python -B generalN/ratio_wave/positive/crosscheck.py
python -B generalN/ratio_wave/positive/triangle.py --plus
python -B generalN/ratio_wave/positive/check_triangle.py --plus
python -B generalN/ratio_wave/positive/verify.py --plus
python -B generalN/ratio_wave/positive/crosscheck.py --plus
~~~

表を再生成する場合は triangle.py に、双対証明書を再生成する場合は verify.py に --generate を追加する。再生成後は通常の検査を行う。
