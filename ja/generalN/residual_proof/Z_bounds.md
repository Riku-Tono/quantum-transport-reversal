# 偶の流れに現れる二つの行列の評価

[English](../../../generalN/residual_proof/Z_bounds.md) · **日本語** · [研究概要](../../README.md)

## 1　結果と記号

既報『toeplitz_proof/report.md』第 I 部の $`C,X,G=[X,C],A,B,t,t',R=t^{\mathsf T}t`$ を使う。 $B$ は規格化前の解である。 $`\mathbf1`$ は全成分が $1$ の列とする。

$$
 Z_A=-\{G,A\},\qquad
 Z_B=\mathbf1(t+t')^{\mathsf T}+(t+t')\mathbf1^{\mathsf T}-\{G,B\}.
$$

**補題**　 $`n\ge500`$ なら次が成り立つ。

$$
 \boxed{\quad\|Z_A-2I\|_F^2/n<2.56,\qquad
 \|Z_B/R-2I-1.778C\|_F^2/n<1.45.\quad} \tag{1}
$$

後者の $1.778$ を $`2n u_0/\|C\|_F^2`$ に替えても成り立つ。ここで $`u_0=t^{\mathsf T}Ct/R`$。以下、有限小数は有理数とする。端数のある有限和は同じフォルダーの Z_bounds.py で検証した。

## 2　固有基底での式

固有値を大きい順に $`\lambda_i`$ とし、実正規直交基底 $`v_i`$ は $`p_i=v_i^{\mathsf T}e_1>0`$ と選ぶ。 $`\sigma_i`$ を反転符号、 $`\ell_i=v_i^{\mathsf T}t`$、 $`q_i=\ell_i/p_i`$、 $`\eta_j=H_{n-j}-H_{j-1}`$ とする。偶モードでは $`x_i=v_i^{\mathsf T}\mathbf1`$、奇モードでは $`x_i=v_i^{\mathsf T}\eta`$ とする。既報第 I 部 §2–3 より $`q_i>0`$、 $`x_i>0`$ である。後者の非零性は $`W_*p=(n-1)p/2`$ と既報の式 (13) からも分かる。固有基底の成分には次の式がある。 $`\delta=\lambda_i-\lambda_j`$ と書くと、異符号間で

$$
 G_{ij}=\frac{x_i x_j}{\delta},\quad
 (W_*)_{ij}=\frac{x_i x_j}{\delta^2},\quad
 A_{ij}=\frac{2p_i p_j}{\delta},\quad
 B_{ij}=\frac{2\ell_i\ell_j}{\delta},\qquad W_*=(n+1)I/2-X .
$$

同符号間でこれらはゼロである。 $`P_i=p_i/x_i,\ L_i=\ell_i/x_i`$ と置く。

$$
\begin{array}{lll}
 (Z_A)_{ii}=2(n-1)p_i^2,&
 (Z_A)_{ij}=2 x_i x_j (P_i^2-P_j^2)/\delta,\\
 (Z_B)_{ii}=2(n+1)\ell_i^2,&
 (Z_B)_{ij}=-2 x_i x_j (L_i^2-L_j^2)/\delta.
\end{array} \tag{2}
$$

右列は $`i\ne j`$ の同符号間で、異符号間はゼロ。実際、 $h$ を $`e_1,t`$ のいずれかとし、その固有基底成分も $`h_i`$ と書くと、負の反交換子の対角は $`4h_i(W_*h)_i`$。非対角は分母の部分分数分解で

$$
 2(x_i h_j+x_j h_i)\big((Gh)_j/x_j-(Gh)_i/x_i\big)/\delta
$$

となる。 $`Ge_1=\mathbf1-e_1,\ Gt=C\mathbf1-\eta+t-H_n\mathbf1,\ Xt=\mathbf1`$ を使い、 $`Z_B`$ には定義の第 1、2 項を加えると (2) を得る。

### 2.1　 $P,L$ の表示

$`z=e^{-\lambda}\in(0,4),\ m=n+1`$ とする。既報と同様に $`d(\theta)=2-2\cos\theta`$、 $`w=(\log d-\log z)/(d-z)`$ のテプリッツ行列を $W$ とし、逆行列を $U$ と書く。添字区間は $`0,\dots,m`$ とし、 $`0,\dots,m-1`$ に短縮した場合は下付き記号「前」で表す。

$$
 r=U_{00},\quad \alpha=\mathbf1^{\mathsf T}U e_0,\quad
 \rho=\alpha/r,\quad q_\sigma=1/(r+\sigma U_{0m}).
$$

既報 §2.2 より非対角成分は非正、行和は非負であり、 $`1=(WU)_{00}\ge W_0\alpha`$。 $`\alpha`$ の正値性は §4 の下界からも従う。以下で関数は対応する固有値で評価する。

$$
 P_+=\frac{z}{2\rho_{\rm 前}},\qquad
 P_-=\frac{\alpha_{\rm 前}}2,\qquad
 L_+=\frac{z}{2\alpha},\qquad
 L_-=\frac\rho2 . \tag{3}
$$

実際、 $`v_i`$ を外でゼロ延長した列 $v$ に差分 $`a_j=v_{j-1}+(z-2)v_j+v_{j+1}`$ を施すと $`Wa=\ell_i(e_0+\sigma_i e_m)`$、 $`a_0=p_i`$ である。偶なら全成分の和から $`z x_i=2\alpha\ell_i`$。奇なら拡大区間の符号行列 $`\widetilde G`$ と
$`\xi_j=\sum_{k=1}^{m-j}W_k-\sum_{k=1}^{j}W_k`$ について
$`[W,\widetilde G]=\mathbf1\xi^{\mathsf T}+\xi\mathbf1^{\mathsf T}`$ だから

$$
 W\widetilde G a=(\xi^{\mathsf T}a+2\ell_i)\mathbf1-\ell_i(e_0+e_m).
$$

左辺に $U$ を掛けて第 $0$ 成分を取ると $`(\xi^{\mathsf T}a+2\ell_i)\alpha=2 r\ell_i`$。 $`W_{j-1}+(z-2)W_j+W_{j+1}=1/j`$ を用いれば $`\xi^{\mathsf T}a=x_i-2\ell_i`$。これで $`L_\pm`$ が出る。さらにシュール補行列で $`r_{\rm 前}=r-U_{0m}^2/r,\ \alpha_{\rm 前}=\alpha(1-U_{0m}/r)`$ となるので $`P_\sigma=L_\sigma/q_\sigma`$ から (3) が出る。

同じ反転符号内では $P,L$ の $z$ に関する対数勾配が $0$ 以上 $1$ 以下である。ここでの証明は次の補足に記す。

**対数勾配の補足**　両側無限の畳み込みを $`T`$、区間への制限を $`\Pi`$ とし、 $f=1/w$ とする。

$$
 h(y)=\frac1{\log y}-\frac1{y-1}
 =\int_0^\infty\frac{dt}{(t+y)(\pi^2+\log^2 t)} .
$$

これは主値対数で $`h(\zeta)/(\zeta-y)`$ を負の実軸で切った大小二円環の境界で積分すればよい。 $`\zeta=1`$ は除去可能で、大小の円の寄与はともにゼロに収束し、両岸の差が右辺を与える。 $`h(d/z)=\partial_{\log z}\log f`$ であり、そのフーリエ係数は非負の幾何列の混合、総和は $h(0)=1$ である。

$`H=T(w)\Pi^{\mathsf T} U`$ と置く。 $`\Pi H=I`$、 $H$ は成分ごとに非負、 $`H\mathbf1\le\mathbf1`$。実際に $f$ を $`f+\varepsilon`$ に替えたときの $H$ は既報 §2.2 で使った外部への調和拡張であり、 $`\varepsilon\downarrow0`$ とすればよい。 $`M=\Pi T(h(d/z))H`$ とし、上点を $`\log z`$ による微分とすると

$$
 \dot U=U M=M^{\mathsf T}U.
$$

これは $`\dot w=-h(d/z)w`$ と逆行列の微分による。フーリエ畳み込みには係数の絶対総和が $1$ であることを使う。 $M$ は非負であり、 $`M\mathbf1`$ は区間の端点で最小となる。実際、外側の対称な二点 $-k,m+k$ での欠損 $`1-(H\mathbf1)_{-k}`$ の寄与は、幾何列ごとに $`b^{j+k}+b^{m-j+k}`$（ $`0<b<1`$）に比例し、端で最大である。従って

$$
 \dot\alpha=e_0^{\mathsf T}U M\mathbf1\le\alpha(M\mathbf1)_0\le\alpha,
 \qquad
 \dot\alpha=e_0^{\mathsf T}M^{\mathsf T}U\mathbf1\ge M_{00}\alpha,
 \qquad 0\le\dot r\le M_{00}r.
$$

最後の非負性は $`\dot W\le0`$ による。よって $`0\le\dot\rho/\rho\le\dot\alpha/\alpha\le1`$。区間を一つ短縮しても同じであるから、(3) から主張が従う。

## 3　対角の係数

$`z_i=e^{-\lambda_i}=4\sin^2(\theta_i/2)`$ とする。既報『codex_proof/small_gradient.md』§1 のディリクレ、ノイマンの比較を各反転符号の空間に制限すると

$$
 (i-1)/n\le\theta_i/\pi\le i/(n+1),\qquad \sigma_i=(-1)^{i-1}.
$$

実際、両端条件とも固有関数の反転符号が偶から始まり交互になる。区間は互いに重ならない。また中央の行和から $`\lambda_1\le2\log(n/2)+1.2`$、従って $`n\sqrt{z_i}\ge1.097`$ である。
任意の $i$ で $`\lambda_i\le 2\log(n/i)`$。 $`i\ge2`$ では $`\sin(\theta_i/2)\ge(i-1)/n`$ による。

$`c_i=v_i^{\mathsf T} S v_i`$、 $S$ は単位下シフトとする。既報第 I 部 §4.3 より $`nq_i p_i^2=1+c_i`$。実は

$$
 2-2c_i-z_i=2p_i^2 q'_{\sigma_i}(\lambda_i),\qquad
 \frac{n}{n+1}(2-z_i/2)\le n q_i p_i^2\le 2-z_i/2 . \tag{4}
$$

ここでプライムは $`\lambda`$ 微分である。§2.1 の $a$ は両端を $`p_i,\sigma_i p_i`$ に固定した $W$ の二次形式の最小化列なので
$`a^{\mathsf T} W'a=2p_i^2 q'_{\sigma_i}`$。他方、 $a$ の記号は $`(z-d)v`$、 $w'=(1-zw)/(d-z)$ である。 $`\langle(d-z)w|v|^2\rangle=0`$ から左辺は $`2-2c_i-z_i`$。 $`0\le W'\le W`$ により $`0\le q'_\sigma\le q_\sigma`$ である。

$`\phi(y)=y/(1-e^{-y})`$、 $`\Phi(z)=\phi(-\log z)=\log z/(z-1)`$ と書く。次の上下界を使う。

$$
 1/q_i\le r_*(z_i)=1.147/\Phi(z_i)+0.0024,
 \qquad q_i\le Q_*(z_i)=\Phi(z_i)+0.277 . \tag{5}
$$

これは $1/r$ と $`1/r_{\rm 前}`$ にも使える。実際 $`d w=\phi(\lambda+\log d)`$、 $`\langle\log d\rangle=0,\ \langle(\log d)^2\rangle=\pi^2/3`$ である。実軸で $`\phi''\le1/6,\ (\log\phi)''\ge-1/12`$。前者は $`u=|y|/2`$ として $`3(u\cosh u-\sinh u)\le\sinh^3 u`$ を微分で示せばよい。後者は $`1/u^2-1/\sinh^2 u\le1/3`$ と同値であり、 $`u^2<3`$ では $`\sinh^2 u\le u^2/(1-u^2/3)`$ の級数係数の比較から出る。

既報 §2.2 の平均対数下界より
$`1/r\ge\exp\langle\log\phi(\lambda+\log d)\rangle\ge e^{-\pi^2/72}\Phi(z)`$。
$`W_m\le1/(mz)`$ と

$$
 W_0=\frac{\arccos(\sqrt z/2)}{\sqrt z\sqrt{1-z/4}}\ge1/\sqrt z
$$

を使う。 $`\sqrt z\le0.1`$ では $`W_0\ge1.5/\sqrt z`$。既報の端点の不等式から

$$
 |U_{0m}|\le\frac{W_m}{W_0(W_0-W_m)}\le1.2/m
$$

を得る。逆向きは試行多項式 $`(1-\xi)(1-\sigma\xi^{m-1})`$ を使う。 $dw$ の第 $`k\ge1`$ 係数は $`zW_k-1/k\in[-1/k,0]`$ なので
$`q_\sigma\le\langle\phi(\lambda+\log d)\rangle+1/(m-1)\le\Phi(z)+\pi^2/36+1/n`$。
$`1/r,1/r_{\rm 前}`$ の試行には $`1-\xi`$ だけで足りる。これで (5) が出る。

## 4　離れた固有値対に使う評価

$W$ の先頭 $b$ 行列での $`\mathbf1^{\mathsf T}W_b^{-1}\mathbf1`$ を $`c(b)`$、 $c(0)=0$ と書く。

$$
 c(b)-c(b-1)=\alpha_b^2/r_b,\qquad
 D_b=\frac{z r_b}{\alpha_b^2}.
$$

添字 $b$ は行列の次数である。増分の式は一端のシュール補行列から出る。増分は非増加である。実際、逆行列の両端の成分を $r,s$ とすると一段短縮で $`\alpha`$ は $1-s/r$ 倍、 $r$ は $`1-s^2/r^2`$ 倍となり、 $`-r<s\le0`$ が使える。有限の $c(b)$ は $`b\to\infty`$ で非有界なので各増分は正である。これは次の行和評価からも分かる。

$`t=\log n`$ と置く。 $b=n+1,n+2$ について

$$
 D_b\le d_+ t,\quad 1/D_b\le d_-,
 \quad (d_+,d_-)=
 \begin{cases}
   (4,1/5)& z\ge1/4,\\
   (7,1/\sqrt z)& z<1/4.
 \end{cases} \tag{6}
$$

まず、 $`W_b^{-1}\mathbf1`$ が非負であることから、 $`zW_b`$ の最小行和を $`M_b`$ とすれば $`1/D_b\le c(b)/(b z)\le1/M_b`$。 $`M_b\ge zW_0\ge\sqrt z`$。 $`z\ge1/4`$ のときはさらに $`M_b\ge t-1.2`$ が成り立つ。実際 $`W_j`$ は非増加なので最小行和は端で得る。 $`W_j`$ の積分表示で $`z/(z+2\cosh y-2)\ge1-(2\cosh y-2)/z`$ を使うと $`j\ge3`$ で

$$
 zW_j\ge1/j-2/(z j(j^2-1)),\qquad
 M_b\ge \sqrt z+H_n-3/2-1/(6z).
$$

これと $`H_n\ge t+0.575`$ を使う。

任意の $`l\ge500`$ について $`\mathbf1`$ を用いる変分下界から

$$
 c(l)\ge\frac{l^2}{\mathbf1^{\mathsf T}W_l\mathbf1}
 \ge\frac{l z}{2H_l}\ge\frac{l z}{2\log l+1.16}.
$$

これは $`zW_0\le2,\ zW_j\le1/j`$ を平均行和に用いたもの。増分の単調性から任意の整数 $`k\ge2`$ に対し

$$
 1/D_b\ge\frac{c(k b)-c(b)}{(k-1)bz}
 \ge\frac{k/(2\log(kb)+1.16)-1/M_b}{k-1}.
$$

$`z\ge1/4`$ では $`k=14,\ 2\log(k b)+1.16\le2t+6.45,\ M_b\ge t-1.2`$ を用いる。 $`t\ge6.21`$ なので右辺は $1/(4t)$ 以上。 $`z<1/4`$ では $`k=n^2,\ 2\log(kb)+1.16\le6t+1.2,\ M_b^{-1}\le n`$ を用いれば $1/(7t)$ 以上となる。

(3) に戻ると

$$
 4P_i^2\le z_i r_*(z_i)
   \begin{cases} d_+t&\sigma_i=+1,\\ d_-&\sigma_i=-1,\end{cases}
 \qquad
 4L_i^2\le z_i Q_*(z_i)
   \begin{cases} d_+t&\sigma_i=+1,\\ d_-&\sigma_i=-1.\end{cases} \tag{7}
$$

## 5　ノルムの評価

### 対角

(4),(5) と $`1.642<R<1.645`$ を使う。 $`z=z_i,\ w_0=2-z/2,\ v_0=500 w_0/501`$ として対角の二乗の上界はそれぞれ

$$
\begin{aligned}
 a_0(z)&=4\max\{(0.998v_0/Q_*-1)^2,(w_0r_*-1)^2\},\\
 b_0(z)&=4\max\{(v_0/(1.645r_*)-1+0.889\log z)^2,\,
 (1.002w_0Q_*/1.642-1+0.889\log z)^2\}.
\end{aligned} \tag{8}
$$

### 近い非対角

同符号、 $`0<|\delta|\le3`$ の対を考える。(2),(3) の対数勾配から各成分の絶対値は

$$
 4h_i h_j \sinh(\delta)/\delta,\qquad h_i=p_i\ \text{または}\ \ell_i/\sqrt R
$$

以下。 $`c=(10.02/3)^2`$ とすると $`(\sinh\delta/\delta)^2\le1+(c-1)\delta^2/9`$ が級数の正値性から従う。各符号の $`\sum p_i^2`$ は $1/2$ で、 $`\sum p_i^2\lambda_i^2=\|Ce_1\|^2<1.645`$。従って同符号の順序付きの対で $`\sum p_i^2p_j^2\delta^2<1.645`$。また各符号の $`\sum\ell_i^2/R`$ は $`(1\pm 2H_n/((n+1)R))/2`$。ゆえに二乗和を $n$ で割った値は順に

$$
 8(1+3.3(c-1)/9)/500,\qquad 8(1.02)c/500 \tag{9}
$$

以下である。

### 離れた非対角

$`\lambda_i>\lambda_j+3`$ の対を取り、後で両順序を数える。(2),(3) から $`Z_A`$ の絶対値は $`2x_i p_j P_j/\delta`$、 $`Z_B/R`$ の絶対値は $`2x_i\ell_j L_j/(R\delta)`$ 以下である。奇では $`\sum x_i^2=\|\eta\|^2=2nR-2H_n<3.3n`$ から $`\sum_i x_i^2/\delta^2\le3.3n/9`$。偶では $`\sum x_i^2=n`$ で、重み $`x_i^2/n`$ についての $`\lambda_i`$ の平均と分散は

$$
 \mu=2H_n-2\ge2t-0.85,\qquad
 \operatorname{Var}=4-2R-2H_n/n<0.72 .
$$

これらの恒等式は $`\sum_{i=1}^n H_{i-1}^2=nH_n^2-(2n+1)H_n+2n`$ および $`\sum_{i=1}^n H_{i-1}H_{n-i}=n(H_n^2-R)-2n(H_n-1)`$ を展開して得る。後者は $rs$ の逆数を $r+s$ ごとにまとめればよい。

$`D=2t-0.85+\log z_j`$ とし

$$
 M=\begin{cases}
 \displaystyle\min\{1/9,\,[1+0.72(1/9+2/(3D))]/D^2\}&D>0,\\
 1/9&D\le0 .
 \end{cases}
$$

偶モードの和は $`\sum_{i:\delta>3}x_i^2/\delta^2\le nM`$ となる。実際 $`d=\mu-\lambda_j\ge D>0`$ なら

$$
 1/\delta^2=1/d^2-2(\delta-d)/d^3+
 (\delta-d)^2(1/\delta^2+2/(\delta d))/d^2.
$$

括弧内を $1/9+2/(3d)$ で置き換えた二次式は全実軸上で非負である。従って全偶モードで平均してよい。

以上と (7) により離れた非対角の二乗和を $n$ で割った値はそれぞれ

$$
\begin{aligned}
 &\frac2n\sum_{\sigma_j=+1} a_+(z_j)+\frac2n\sum_{\sigma_j=-1}a_-(z_j),\\
 &\frac2n\sum_{\sigma_j=+1} b_+(z_j)+\frac2n\sum_{\sigma_j=-1}b_-(z_j),\\
 a_\pm(z)&=z w_0 r_*^2 K_\pm,\qquad
 b_\pm(z)=z w_0(Q_*/1.642)^2 K_\pm,\qquad
 K_+=d_+tM,\quad K_-=3.3d_-/9.
\end{aligned} \tag{10}
$$

の上界を使える。

## 6　全ての地点数を同時に扱う有限和

対角の平均では $`s\in[(j-1)/n,j/n]`$ に第 $j$ 項を載せると、 $s$ と $`\theta_j/\pi`$ の差は $0.002$ 以下となる。離れた非対角では偶モードを $`[(j-1)/n,(j+1)/n]`$、奇モードを $`[(j-2)/n,j/n]`$ に載せれば差は $0.004$ 以下。偶の被覆の右端は高々 $`1.002`$、奇の右端は高々 $1$ である。

**左端の小区間**　対角の $`s\le0.012`$ では $`\theta_j/\pi\le0.014`$ なので $`\lambda_j\ge6.2`$。 $`0\le(n-1)p_j^2\le 2`$ より $`a_0`$ の代わりに $4$ が使える。 $`q_j\ge\lambda_j/(1.147+1.2\lambda_j/n)`$ と $`\lambda_j\le 2\log n`$ より $`q_j\ge0.849\lambda_j`$ である。ここでは (5) で $0.0024$ とした項を $1.2/n$ に戻した。 $`q_j\le\lambda_j+0.30`$ も成り立つ。従って

$$
 -1\le (n+1)\ell_j^2/R-1-0.889\lambda_j
 \le 0.333\lambda_j-0.5\le0.666\log(1/s)-0.5.
$$

右端は $1$ を超えるので、その二乗の $4$ 倍をこの小区間で積分した。 $`\log(1/0.012)<4.424`$ を使う。

離れた非対角の $`s\le0.014`$ では $`\theta_j/\pi\le0.018`$、 $`\lambda_j\ge5.74`$。 $`tM\le1.1\lambda_j/9`$ が使える。実際、 $`t\le1.1\lambda_j`$ なら自明、それ以上では $`D=2t-0.85-\lambda_j>4`$、 $`t[1+0.72(1/9+2/(3D))]/D^2`$ は $t$ について減少し $`t=1.1\lambda_j`$ で所要値以下である。 $`r_*<1,\ Q_*\le\lambda_j+0.32`$ から、 $`a_+,a_-`$ の各上界の和は $0.2$ 以下、 $`b_+,b_-`$ の各上界の和は $2$ 以下となる。具体的には

$$
 \frac2{9}\left[7.7\lambda e^{-\lambda}+3.3e^{-\lambda/2}\right]
$$

と、この式に $`((\lambda+0.32)/1.642)^2`$ を掛けた式の $`\lambda=5.74`$ での値で足りる。両式の各項がこの範囲で非増加である。二つの符号で異なる $`\lambda_j`$ でもこの評価は変わらない。

**残りの有限和**　 $`\theta_j/\pi\ge0.01`$ なので $`D>4`$、 $tM$ は $t$ の非増加関数であり $t=6.21$ で上から評価する。 $s$ と $`\theta/\pi`$ の両方を $1/2000$ 刻みの区間に分ける。各 $s$ 区間から、対角では左右 $4$ 区間、非対角では左右 $8$ 区間まで広げた範囲に入る $`\theta/\pi`$ 区間上の上界の最大値を足す。区間端の一致は積分上無視できる。Z_bounds.py は (8),(10) の積と商を各区間で上から囲み、符号が変わる式の二乗は両端の大きい方を取っている。係数の単調性には $`\Phi(z)`$ が減少することを使った。

角度は $`\pi`$ の幅 $`10^{-15}`$ の有理数区間と余弦の有限級数、対数は Python 標準の Decimal.ln の正しい最近接丸めを使い誤差を $`10^{-36}`$ 加えた。入力は有限小数で正確に表現できることを確認している。その他の演算は有理数で行い、分母を短くするところでは上下を指定して丸めた。証明で用いた小数定数は例えば $`\pi`$ にはマチンの公式と逆正接の交代級数、指数にはテイラー級数、対数にはその逆の比較で検証できる。

| 対象 | 対角 | 離れた非対角 | 近い非対角 | 合計の上界 |
|---|---:|---:|---:|---:|
| $A$ | 1.726734 | 0.751002 | 0.075580 | 2.553316 |
| $B/R$ | 0.969651 | 0.293067 | 0.182060 | 1.444778 |

(2) より $`\langle Z_B/R,C\rangle=2(n+1)u_0`$。直線 $c C$ への最良近似の係数を使った値と $`c=2nu_0/\|C\|_F^2`$ の値の差は、正規化された二乗ノルムで $`4u_0^2/(n\|C\|_F^2)`$ 以下である。 $`u_0<3`$（既報 finite.md §2 の和）、 $`\|C\|_F^2\ge2(n-1)`$ により $0.0001$ 未満。以上で (1) を得る。

## 7　偶の対角補正

$U=A$ には $`H=E_1,\ \varepsilon=-1`$、 $U=B/R$ には $`H=tt^{\mathsf T}/R,\ \varepsilon=1`$ を対応させる。 $H'$ は反転、 $`\mu_i=H_{ii}`$ とする。 $x=X-(n+1)I/2$ として

$$
 V=\{x,U\}/(n+\varepsilon),\qquad
 M=H+H'+[C,V]-2I/n,\quad z_i=M_{ii}/2,\quad y_k=\sum_{i\le k}z_i.
$$

この節での $`z_i`$ は対角の補正値である。 $`Y_{i,i+1}=y_i=-Y_{i+1,i}`$ とし、その他の成分をゼロにする。 $`y_0=y_n=0`$ である。
$M$ は $A$ では $`Z_A/(n-1)-2I/n`$、 $B/R$ では $`Z_B/(R(n+1))-2I/n`$。特に $`\operatorname{diag}(M+[C,Y])=0`$。 $`g_k=(k+\varepsilon/2)\sum_{i>k}\mu_i`$ と置くと

$$
 (n+\varepsilon)y_k=
 \varepsilon(1/2-k/n)-g_k+g_{n-k}
 +\sum_{i\le k<j}\frac{i+j-2k-1}{j-i}\,U_{ji}. \tag{11}
$$

実際、 $`f_k=\sum_{i\le k}(\mu_i-\mu_{n+1-i})=2\sum_{i\le k<j} U_{ji}/(j-i)`$ は $`[C,U]=H-H'`$ の対角を足したもの。 $`\sum_{i\le k}(-\{G,U\}_{ii})/2`$ から $`\sum_{l<k}f_l+f_k/2`$ を引くと、両端とも $k$ 以下の辺の寄与が消えて (11) の最後の和になる。残りの項を整理すると (11) を得る。

$A$ で $`g_k=0`$、 $B/R$ で $`0\le g_k\le1/R`$ である。後者は中点則 $`\sum_{i>k}i^{-2}\le1/(k+1/2)`$ による。最後の和で $j-i=r$ を固定すると、各対角線と長さ $r$ の列 $`((r-1-2l)/r)_{l=0}^{r-1}`$ の畳み込みになる。 $r=1$ ではゼロ、それ以外でもこの列の絶対値和は $r/2$ 以下。よって $`U_{\ge2}`$ を近接対角線を除いた行列として

$$
 \|y\|_2\le\frac{\sqrt n}{n+\varepsilon}
 \left(\frac12+\frac{1+\varepsilon}{2R}
             +\frac{\|[X,U_{\ge2}]\|_F}{\sqrt8}\right).
 \tag{12}
$$

畳み込みの三角不等式を使った後、 $r$ についてコーシー・シュワルツを用いた。

**補正行列のノルム**　次の評価を使える。

$$
 \boxed{\quad \|\operatorname{off}[C,Y]\|_F
 \le \frac{\pi}{\sqrt2}\|z\|_2,\qquad
 \|[X,Y]\|_F=\sqrt2\|y\|_2 .\quad} \tag{13}
$$

列 $y$ を整数全体にゼロ延長し、 $`z_i=y_i-y_{i-1}`$ とする。上三角の第 $r$ 対角は

$$
 [C,Y]_{i,i+r}=\frac{y_{i+r-1}-y_i}{r-1}+\frac{y_{i-1}-y_{i+r}}{r+1}
$$

であり $r=1$ の第 1 項はゼロとする。両方向に延長した列の二乗和で上から抑え、フーリエ変換を取る。周波数の絶対値を $`2t,\ 0\le t\le\pi/2`$ とし $`f_0=0,\ f_j=\sin(jt)/j`$ とすれば、 $z$ から全対角への乗数の二乗和は

$$
 \frac{2}{\sin^2 t}\sum_{r\ge1}(f_{r-1}-f_{r+1})^2
 =\frac{2}{\sin^2 t}
 \left[t(\pi-t)-\frac{\pi-2t}{2}\sin(2t)\right].
$$

この等式は $`\sum f_j^2=t(\pi-t)/2`$ と $`\sum_{j\ge1} f_j f_{j+2}=-\sin^2 t/2+(\pi-2t)\sin(2t)/4`$ による。後者は $1/(j(j+2))=(1/j-1/(j+2))/2$ と $`\sum_{j\ge1}\sin(2jt)/j=(\pi-2t)/2`$ で得る。 $`u=\pi/2-t`$ とすると右辺が $`\pi^2/2`$ 以下であることは $`u^2\csc^2 u+2u\cot u\ge\pi^2/4`$ と同値。この左辺の導関数は $`2\cot u(1-u^2\csc^2 u)\le0`$ である。端点は極限で扱い、パーセバルの等式で (13) が従う。
