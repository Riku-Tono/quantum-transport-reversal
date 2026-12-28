# 一次項の重み付きノルムと記号への誤差

[English](../../../generalN/theta_proof/weighted_v.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/theta_proof/](../../../generalN/theta_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

$`m\ge6652,\ L=m-1,\ R_m=\sum_{j\le m}1/j^2,\ R=\pi^2/6,\ \alpha_m=1/(2R_m),\ \alpha=1/(2R)`$ とする。
$`F_{ii}=(m-i)/L`$、 $`|M|_*=\|M\|_F/\sqrt m`$。
[切り取り](../residual_proof/taper.md) の $`U_b=A,\ U_d=B/R_m`$ に対し
$`V_s=[X,U_s]-\alpha_m C`$ と書く。 $v=d+b/2$ と $b+d$ には線形結合を適用する。
$`Y_s`$ は [同時極限 §1](../residual_proof/joint.md) の記号で、 $`T_m(Y_s)`$ をそのテプリッツ行列とする。

**補題。** 全 $`m\ge6652`$ で次の表の値が厳密な上界になる。
$`\mathcal O`$ は $C$ の固有基底での非対角部分である。地点対角を消すための隣接補正は別に扱う。

| $s$ | $`\lvert\mathcal O V_s\rvert_*`$ | $`\lvert F(V_s-T_m(Y_s))F\rvert_*`$ | $`\lvert F V_s F\rvert_*`$ | $`\lvert V_s\rvert_*`$ |
|---|---:|---:|---:|---:|
| $b$ | .057 | .118 | .642 | 1.338 |
| $d$ | .035 | .074 | .172 | .323 |
| $v$ | .045 | .099 | .314 | .620 |
| $b+d$ | .067 | .145 | .766 | 1.593 |

[検算コード](../../../generalN/theta_proof/weighted_v.py) は python-flint の Arb を 112 ビット精度で使う。
同じフォルダーで **python -X utf8 -B weighted_v.py** を実行する。[計算記録](../../../generalN/theta_proof/weighted_v.txt)

## 1　非対角部分

[交換子の式 (7)](../residual_proof/symbols.md) と [偶成分の補題](../residual_proof/Z_bounds.md) の記号を用いる。
$`t=\log m,\ z=e^{-\lambda},\ \Phi(\lambda)=\lambda/(1-e^{-\lambda})`$ と書き、 $0$ では連続値を取る。
同符号対について $`\Delta=\lambda_i-\lambda_j>0`$ とする。

$`\Delta>5`$ の両順序を合わせた二乗和を $m$ で割った値は [漏れの補題 §4](../delta_proof/leak.md) の $`E_++E_-`$ 以下である。
**far** はその有限和で下限を $`6652`$、 $`R_m`$ の下界を $1.6447$ に替える。
さらに角度の積分変数が $.002$ 以上の部分で、[列和の補題 (1)](../delta_proof/report.md) により
$`d_-`$ を $`u^{-1}+3.29u^{-3},\ u=2t+1.15+\log z`$ に置き換える。 $`H_m\ge t+.575`$ による。
この部分で $`u>6`$ であり、新しい上界も $t$ について減少する。

$`\Delta\le5`$ では同符号の $`H_i=h_i/x_i`$ を用いる。 $b$ で $`h_i=p_i`$、 $d$ で $`h_i=q_i p_i/\sqrt{R_m}`$。
$`y_i=\lambda_i+\log4`$ として

$$
 0\le\log(H_j/H_i)\le
 \begin{cases}
 \Delta &(b),\\
 \Delta-\log\Phi(y_i)+\log\Phi(y_j)&(d).
 \end{cases}
$$

実際、 $b$ の対数勾配は絶対値で $1$ 以下。 $d$ では同じ符号の $`q_i`$ を掛けるため
[対角成分の補題 §4](../residual_proof/diagonal.md) の $`q_\sigma(\lambda)/\Phi(\lambda+\log4)`$ の単調性が使える。
$H$ 自体の単調性は偶成分の補題 §2.1 による。

**near** は $y$ を $`[0,7)`$ では幅 $`.05`$、 $`[7,15)`$ では幅 $.5$ の左閉右開区間に切り、 $`[15,\infty)`$ を加える。
区間対のうち $`\Delta\le5`$ が可能なものについて $`\Delta`$ の上界を $`g\le5`$、 $`y_j`$ の上端を $a$ とする。
$b$ では $`\nu=1`$、 $d$ では $`\nu=1-(\log\Phi(a+g)-\log\Phi(a))/g`$ とする。 $`a=\infty`$ なら $`\nu=1`$。
$`\log\Phi`$ は凹だから $`\log(H_j/H_i)\le\nu\Delta`$。従って

$$
 |(V_s)_{ij}|\le 4h_i h_j(\cosh(\nu g)-1)/g^2
$$

となる。最後に $`\Delta`$ を $g$ に替えるとき、 $`\cosh`$ のべき級数の係数が非負であることを使った。

区間内の各符号の $`\sum h_i^2`$ は、対応する $`\theta/\pi`$ の区間幅を $w$ とすると、
$(w/2+3/(2m))$ に $(2-z/2)$ と $`1.147/\Phi(\lambda)+.0024`$ または
$`(\Phi(\lambda)+.277)/1.6447`$ の各上界を掛けて抑えられる。
これは $`(i-1)/m\le\theta_i/\pi\le i/(m+1)`$ と偶成分の補題 (4),(5) による。
最後の区間は $`x=i/m\le h=2e^{-15/2}`$ であり、 $`\lambda_i\le2\log(1/x)`$ なので、各符号で $2h$ と
$`2h(15-\log4+2+.32)/1.6447`$ が使える。後者は減少関数 $`2(2\log(1/x)+.32)/1.6447`$ の $(0,h)$ での積分である。

各対の係数の二乗に二つの質量上界を掛け、同一区間なら $2$ 倍、別なら $4$ 倍して両符号両順序を数える。
$m$ で割り、遠い対と足すと表の第 1 列になる。
$v$ と $b+d$ では両行列の非対角成分の符号が逆なので二乗和を用いた。

## 2　記号とその導関数

$`x=2-2\cos\theta,\ \lambda=-\log x`$ とし、独立な同分布の変数を $`\lambda'`$ とする。
$`Q=q(\lambda)=\exp\mathbb E\log\Phi(\lambda-\lambda')`$、 $`\beta=q'/q`$、 $`c=1-e^{-\lambda}/2`$ と書く。
[記号の式 (1)](../residual_proof/symbols.md) によって

$$
 Y_b=(c+(1+c)\beta)/Q-\alpha\lambda,\qquad
 Y_d=(Qc-(1+c)q')/R-\alpha\lambda.
$$

$`Y_s`$ は必要に応じて $`\lambda`$ の関数としても記す。全 $`\lambda\ge-\log4`$ で

$$
 0\le q'<1.1,\qquad |q''|<.18,\qquad |Y_s'|\le A_s+B_s e^{-\lambda},
$$


$$
 (A_s)=(.55,.50,.38,.50),\qquad (B_s)=(2.5,.25,1.35,2.70)
$$

である。以降の四つ組は $b,d,v,b+d$ の順である。

**q_bounds** では $`[-45/32,24]`$ を幅 $1/32$ に切る。
左端で $`q,\beta,\beta'`$ を [積分の補題](../residual_proof/limit.md) の内側分割パラメータ $32$ で囲む。
$`H=(\log\Phi)'`$ として $`\beta'=\mathbb E H'(\lambda-\lambda')`$、 $`H'(y)=e^y/(e^y-1)^2-1/y^2`$ を使う。
$`-1/12\le H'\le0`$ は偶成分の補題 §3 による。 $H''$ と $H'''$ はそれぞれ $`[0,1]`$ 上の指数重みでの三次中心モーメントと、四次中心モーメントの負値に分散の二乗の $3$ 倍を加えたもの。
絶対値は $`1/12,\ 1/12+3/144`$ 以下なので、同じ二次の積分誤差評価を用いられる。
左端の省略区間は長さ $`2^{-40}`$ に対して $`\log\Phi`$ の積分誤差はその $90$ 倍、他はそのままの長さで足りる。
各セル内は $`0\le\beta\le1,\ -1/12\le\beta'\le0,\ |\beta''|\le1/12`$ で広げ、上の式を微分して検査する。

$`\lambda\ge24`$ では $`\Phi(\lambda)/1.147\le Q\le\Phi(\lambda)\le1.00001\lambda`$ と
$`\Pr(\lambda'>u)\le.34e^{-u/2}`$（ $`u\ge1`$）を使う。 $`H(y)\le1/y`$（ $`y>0`$）と

$$
 \frac1{\lambda-\lambda'}=\frac1\lambda+\frac{\lambda'}{\lambda^2}
       +\frac{(\lambda')^2}{\lambda^2(\lambda-\lambda')}
$$

を $`\lambda'\le.45\lambda`$ で使うと
$`q'\le1.00001(1+3.29/(.55\lambda^2)+.34\lambda e^{-.225\lambda})<1.05`$。
下からは $`Q H(\lambda+\log4)>.82`$。同様に $`\lambda'\le.35\lambda`$ で $`|H'(y)|\le1/y^2`$、
残りで $1/12$ を用いれば $`Q|\beta'|<.111`$、また $`Q\beta^2<.06`$。
従って $`-.111<q''<.06`$。
$`Y_b'+\alpha`$ の絶対値は $`6(1.147/\lambda)^2<.014`$ 以下、
$`Y_d'=(Q(1-\beta)e^{-\lambda}/2+cq'-(1+c)q'')/R-\alpha`$ は $-.16$ と $.48$ の間である。
これで四つ組の全域の上界が得られる。

## 3　有限の差商の評価

[対角成分の補題 §2](../residual_proof/diagonal.md) の拡大区間 $`0,\ldots,m+1`$ における逆行列の両端を $`r=U_{00},\ -s=U_{0,m+1}\le0`$ とする。
$`q_\sigma=1/(r-\sigma s)`$。平均対数下界と [奇反転の議論](../delta_proof/report.md) により

$$
 q_-\le Q\le1/r\le q_+,\qquad 0\le 1/Q-r\le s,\qquad
 |q_\sigma-Q|\le\frac{2sQ^2}{1-2sQ}\quad(2sQ<1).
 \tag{1}
$$

特に各符号で誤差の符号が固定される。
この議論は $`z>4`$ でも同じである。実際、 $`W_j=\int_0^\infty e^{-jy}/(z+2\cosh y-2)\,dy`$ は $`z>0`$ で成り立ち、
$`1/w=\int_0^1 x^a z^{1-a}\,da`$ のフーリエ係数の符号も変わらない。
$`\gamma=\sqrt z\, W_0`$ として同補題 (3) より

$$
 s\le\frac1{m\gamma(\gamma-1/(m\sqrt z))}
$$

を分母が正のとき使う。固有値の範囲では $`s\le1.34/m`$。

### 中心差分の誤差

$`q_\sigma`$ と $Q$ の両方に対し $`|f^{(5)}|\le f'`$ および $`f'(\lambda+h)\le e^{|h|}f'(\lambda)`$ が成り立つ。
これを示すため $`w=\int_0^\infty ((x+b)(z+b))^{-1}\,db`$ を正の有限和で近似する。
端点の係数を $`(1,\sigma)/\sqrt2`$ に固定した最小値 $`q_\sigma`$ と、
先頭のみ固定した最小値 $1/r$ のいずれも、近似後は $`\sum a_j/(z+b_j)`$（ $`a_j\ge0,\ b_j>0`$）の形である。

実際、近似した行列は $`L_0^{\mathsf T}(D+zI)^{-1}L_0`$ と書ける。 $D$ は正の対角行列である。
固定成分だけを並べた列を $v$ とし、自由成分の空間の $`L_0`$ による像の直交補空間への射影を $P$ とする。
すると $`P u=P L_0v`$ を満たす $u$ について $`u^{\mathsf T}(D+zI)^{-1}u`$ を最小化すればよい。
シュール補行列の公式から、最小値は $`P L_0 v`$ に対する $P(D+zI)P$ の像空間での逆行列の二次形式。
$PDP$ の固有分解で所要の形になる。

各項の $`\lambda`$ 微分は非負、その対数微分の絶対値は $1$ 以下である。
$`u=z/(z+b_j)`$ として五階微分は一階微分に
$`1-30u(1-u)+120u^2(1-u)^2\in[-1,1]`$ を掛けたものとなる。
有限和から積分へ、さらに $1/r$ の次数を無限大へ移すときも両評価は保たれる。
後者の実軸上の極限は [記号の補題 §3](../residual_proof/symbols.md) による。
微分を含む極限は、 $`|\operatorname{Im}\lambda|<\pi/2`$ の各コンパクト集合で上の正係数の和の絶対値が
実部における値の定数倍以下であることから従う。実軸では単調性と点ごとの収束で局所有界なので、
正規族の定理と解析接続の一意性により局所一様収束し、全ての導関数も収束する。

### 差商に対する点ごとの上界

$`\lambda=\lambda_i`$ を固定し、[記号の補題 §3](../residual_proof/symbols.md) の非負の重み $`\omega_{ik}`$ による平均を $`\mathbb E_i`$ とする。
$`\Delta=\lambda_i-\lambda_k,\ \sigma=-\sigma_i`$ とし

$$
 B_i=\mathbb E_i\frac{q_\sigma(\lambda_i)-q_\sigma(\lambda_k)}{\Delta},\qquad
 M_2=\mathbb E_i\Delta^2
$$

と書く。 $Q$ の差商を平均したものは §2 から $`Q'(\lambda_i)`$ と $`.09\sqrt{M_2}`$ 以内で一致する。

$`|\Delta|\le1/2`$ のとき、二点間の任意の点で $`q_\sigma-Q`$ の微分を評価する。
$`\lambda_i\in[l,h]`$ とし、微分を取る点からさらに左右に $1/2$ 広げた区間で $`s\le C_0/m`$ となるよう次を取る。

$$
 C_0=\begin{cases}
 2&l<0,\\
 1.1&0\le l<6,\\
 .65&l\ge6,\ h<15,\\
 2.35&l\ge6,\ h\ge15 .
 \end{cases}
$$

第 1 行では $`z\le4e`$ で、 $`\gamma\ge\operatorname{arcosh}(\sqrt e)/\sqrt{e-1}`$。
これは $`W_0`$ の積分から得られる。 $`z\ge4`$ なら $`v=\operatorname{arcosh}(\sqrt z/2)`$ により
$`\gamma=v/\sinh v`$、 $`z\le4`$ なら $`\gamma\ge1`$ である。
第 2 行では $`z\le e,\ m\sqrt z\ge6652e^{-3.5}`$。第 3、4 行では $`\gamma\ge1.5`$ かつ
$`m\sqrt z`$ はそれぞれ $`6652e^{-8},1.097e^{-1/4}`$ 以上。最後は両固有値の間で $`m\sqrt z\ge1.097`$ による。

刻み $a=1/4$ の中心差分

$$
 \frac{8(f(u+a)-f(u-a))-(f(u+2a)-f(u-2a))}{12a}
$$

で一階微分を近似する。誤差は $`a^4\sup|f^{(5)}|/30`$ 以下である。五つの節点での補間の剰余を中心点で微分すればよい。
$`0\le q_\sigma'\le2.5`$（対角成分の補題 (4)）、 $`Q'\le1.1`$ と上の五階微分の評価から
中心 $u$ での一階微分の上界がそれぞれ $2.5,1.1$ となる。節点の範囲では
一階微分の比較によりそれぞれの $`e^{1/2}`$ 倍で抑えられる。
従って $`f=q_\sigma-Q`$ で誤差は $`3.6e^{1/2}/(30\cdot4^4)<.0011`$ である。
(1) の符号を使うと、二つの差はそれぞれ片側の誤差上界だけで済む。従って $`y=\Phi(h+1)`$ として、
二つの関数の差商の差は

$$
 e_1=.0011+3\,\frac{2C_0y^2}{m-2C_0 y}
$$

以下である。

$`|\Delta|>1/2`$ では (1) を両端で直接用いる。
$`\Phi'\le1`$ より両端で $`Q\le\Phi(h)+|\Delta|`$ かつ $`Q\le2t+1`$、さらに $`|\Delta|\le2t+2`$。
差商の差は

$$
 e_2=\frac{2.68(2\Phi(h)^2+2\Phi(h)+2t+2)}{m-2.68(2t+1)}
$$

以下である。以上から

$$
 |B_i-Q'(\lambda_i)|\le\eta
 =\min\left(2.5,\ .09\sqrt{M_2}+e_1+(e_2-e_1)_+\min(1,4M_2)\right).
 \tag{2}
$$

### 二次モーメント

[モーメントの補題 B](../claude_residual_proof/report.md) の $`P_i=p_i/x_i`$ を用いると
$`M_2=2H_{m-1}/(LP_i)`$（偶）または $`2/(LP_i)`$（奇）。
偶成分の補題 (3) より $`4P_i^2=z r_{m+1}D_{m+1}`$（偶）または $`z r_{m+1}/D_{m+1}`$（奇）。
$`q_0=\Phi(h)+.277,\ z_0=e^{-h},\ U=\max(1.15,2t+1.15-h)`$ とすると

$$
 M_2\le\frac4{m-1}\sqrt{\frac{q_0}{z_0}}
   \max\left((t+1)\sqrt{1/U+3.29/U^3},\ \sqrt{d_+t}\right).
$$

ここで $`d_+=3.5`$（ $`z_0\ge.01`$）または $`7`$（それ以外）である。
§1 と同じ $`D_{m+1}`$ とその逆数の評価を使った。
(2) では $`e_1,e_2,M_2`$ に関し非減少な式を使っており、
各上界で $`t=\max(\log6652,l/2),\ m=e^t`$ を代入できる。

## 4　固有基底での対角誤差

$`c_i`$ と $`\varepsilon=-\sigma_i U_{0,m+1}/r`$ は対角成分の補題の記号とする。
その (1) に $`b_i=(1-1/m)B_i/\bar q_i,\ 1/\bar q_i=r(1+\varepsilon)`$ を代入すると、
$`\alpha_m C`$ を引く前の対角は

$$
 \begin{aligned}
 a_i&=r(1-\varepsilon^2)c_i+
 r^2(1-\varepsilon)(1-\varepsilon^2)(1+c_i)(1-1/m)B_i,\\
 d_i&=\big(c_i/r-(1+c_i)(1+\varepsilon)(1-1/m)B_i\big)/R_m .
 \end{aligned}
$$

$`D_s`$ を $`V_s-Y_s(C)`$ の固有基底での対角列と書く。
$`J=2-e^{-h}/2,\ r_0=1.147/\Phi(l),\ e=1.34 q_0/m,\ R_0=1.6447,\ E=\max(|l|,|h|)/(2R_0^2 m)`$ とする。
(1) と偶成分の補題 (4),(5) により
$`|r-1/Q|\le1.34/m,\ |1/r-Q|\le q_0 e,\ |\varepsilon|\le e<.01,\ r\le1/Q\le r_0,\ |c_i-c|\le J/m`$。
従って

$$
\begin{aligned}
 |D_{b,i}|&\le 1.34/m+r_0(e^2+J/m)
  +Jr_0^2\big((1+e)\eta+1.1(1.02e+2/m)\big)
  +2J\cdot1.1r_0\cdot1.34/m+E,\\
 |D_{d,i}|&\le\big(q_0(e+J/m)+J((1+e)\eta+1.1(e+2/m))\big)/R_0
  +(q_0+1.1J)/(R_0^2 m)+E .
\end{aligned}
$$

実際、 $`|(1-\varepsilon)(1-\varepsilon^2)-1|\le1.02e`$ で、
$`(1+c_i)(1-1/m)`$ と $1+c$ の差の絶対値は $2J/m$ 以下である。

**diagonal** は幅 $1/32$ の $`\lambda`$ の各区間でこれを評価する。
$`x\in[(i-1)/m,i/m]`$ に第 $i$ 項を載せると、 $`\theta_i/\pi`$ は $x$ から $1/6652$ 以内で
$`\lambda_i\le-2\log x`$。積分の補題の分割パラメータ $256$ で $x$ を切り、
各区間で可能な全ての $`\lambda`$ セルの最大上界を用いた。
セル番号の推定後は Arb で包含を検査している。 $v,b+d$ は各セル内で上界を合成する。

$`x<2^{-17}`$ の部分は $`\lambda_i>15`$ なので $`|D_{b,i}|<1,\ |D_{d,i}|<4`$ で足りる。
実際、 $`r,1/Q<.077`$、 $`|1/r-Q|\le1.34(2t+1.277)^2/m<.08`$、
$`(2t+1.277)/m<.003`$、 $`0\le B_i\le2.5,\ 0\le Q'\le1.1`$ を対角の式に入れる。
$d$ の二つの $`B_i,Q'`$ を含む項は同符号なので大きい方の絶対値で抑える。
残りでは $`\lambda_i\le34\log2<24`$ である。結果は

$$
 \|D_s\|_2/\sqrt m < (.019,\ .059,\ .062,\ .066)_s .
$$

## 5　テプリッツ行列への移行

§2 の微分上界より

$$
 |Y_s(\lambda)-Y_s(\lambda_i)|
 \le A_s|\lambda-\lambda_i|+B_s|x-z_i| .
$$

[列和の証明 §7](../delta_proof/report.md) のパーセバルの議論を使う。
固有ベクトルのフーリエ多項式を $`\widehat v_i`$ とすると
$`\sum_i\|(\lambda-\lambda_i)\widehat v_i\|_2^2\le2H_m+2`$ である。
もう一方の $`(z_i-x)\widehat v_i`$ は偶成分の補題 §2.1 の差分多項式で、
両端の係数の絶対値は $`p_i`$、内側の係数は
$`q_i p_i(U_{j0}+\sigma_i U_{j,m+1})`$ である。
$U$ は非対角が非正で行和が非負だから、内側の係数の絶対値和は
$`2q_i p_i(r-s)\le2p_i`$。従って二乗ノルムは $`6p_i^2`$ 以下であり、総和は $6$ 以下。
以上により

$$
 |Y_s(C)-T_m(Y_s)|_*\le A_s\sqrt{(2t+4)/m}+B_s\sqrt{6/m}.
$$

§1 と §4 の上界を二乗和の平方根にして上式に加えた値を $`G_s`$ とする。
$`V_s-T_m(Y_s)`$ は反転不変なので、左右に $F$ を掛けた誤差は $`G_s/\sqrt2`$ 以下である。
テプリッツ部分には同じ列和の証明 §7 より

$$
 |FT_m(Y_s)F|_*\le
 \sqrt{\frac{(2L+1)(3L^2+3L-1)}{30L^3}}\,\|Y_s\|_2 .
$$

[既報の積分上界](../residual_proof/joint.md) $(1.171,.218,.481,1.389)$ と合わせて冒頭の表を得る。
