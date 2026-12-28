# 両端を合わせて残った帯を覆う

[English](../../../generalN/theta_proof/finish.md) · **日本語** · [研究概要](../../README.md)

$`N=n+1,\ n\ge14034,\ an>6.75,\ 0<a<.000481`$ とする。
$`m=\lfloor3.2/a\rfloor,\ L=m-1`$ とすれば

$$
 m\ge6652,\quad 3.199<3.2m/(m+1)<am\le3.2,\quad
 n>(135/64)m,\qquad r_*=\frac m{n-1}<.475 .
$$

ここで $`r_*`$ は長さの比である。両端の幅 $m$ の正方形は重ならない。
$`R_j=\sum_{i\le j}i^{-2},\ \alpha_j=1/(2R_j),\ \alpha_\infty=1/(2\zeta(2))`$ とする。
$`k=.305`$、 $`\xi=\alpha_n/\alpha_m\le1,\ \theta=\alpha_n/\alpha_\infty<1.0001=:\theta_*`$ を使う。
最後は $`R_n\ge\zeta(2)-1/(2m)`$ による。

## 1　片側の規格化と補正

[二数列への帰着 §3](../residual_proof/reduction.md) と同じ候補を使う。
$`\mathcal T_s=F W_s F`$ は [対角補正](correction.md) の切り取りで、
$h$ は同付録の合成列。 $`A_s,B_s`$ を [端の補正 §1](../residual_proof/edge.md) の半無限行列とし、
添字 $0$ は左上 $m$ 点を表す。計算では

$$
 \widehat A_s=m\alpha_m A_{s,0},\qquad
 \widehat B_s=\alpha_m B_{s,0},\qquad Q=T_m(Q_0)=\alpha_\infty Q^{(0)}_0
$$

を使う。 $`Q_0=2S-1-\alpha_\infty\lambda^2`$ は [同時極限の記号](../residual_proof/joint.md) である。
$`|T|_*=\|T\|_F/\sqrt m,\ \langle A,B\rangle_*=\langle A,B\rangle_F/m`$ とする。

$E$ は [切り取りの恒等式](../residual_proof/taper.md) による。
$`\alpha_m A_s=\operatorname{off}(E+[C,\mathcal T_s]+[C,Y(h)])`$ が半無限区間で成立する。
実際、 $E$ の非対角に $`\alpha_m[C,Y(w^s)]`$ を加えれば $`\alpha_m D^s`$ となる。
$`H_s`$ の隣接補正が残りの $Y$ の項を与え、候補の構成から $`A_s`$ は対角ゼロである。
一次項は $`\widehat B_s=F V_s F+[X,Y(h)]_0`$ である。
従って [内側の評価](theta.md) の $`M_s,T_s,\mathcal L`$ を用いると

$$
 \widehat A_s=\operatorname{off}\left(
 \frac mL\left\{\mathcal L(M_s)+2D_1-\frac{D_2-D_2'}L\right\}
 +m[C,Y(h)]_0\right).
 \tag{1}
$$

$`D_1,D_2`$ はこの式では差商行列、プライムは $m$ 点反転である。

### 差商の有限幅誤差

$`u_i=(i-1)\ell_i,\ c=-\alpha_m,+\alpha_m`$ を $b,d$ に対応させる。
$`\tau_s=1,1,1.5`$ とし、 $v$ には線形結合を使う。 $b,d$ の両方で

$$
 |u_i-c|\le 2\alpha_m/i,\qquad
 |u_{i+1}-u_i|\le2\alpha_m/(i(i+1)).
$$

実際 $`h_i^{(2)}=\sum_{j\ge i}j^{-2}`$ は $1/i$ と $`1/i+1/i^2`$ の間。
$`(i-1)h_i^{(2)}`$ の前進差 $`h_{i+1}^{(2)}-(i-1)/i^2`$ は $0$ と $`1/i^2`$ の間で、
$d$ では符号を変え $2/(i(i+1))$ を加える。
従って $`|(D_1)_{ij}|\le2\tau_s\alpha_m/(ij)`$。対角の微分も
$`0\le h_i^{(2)}-2(i-1)\sum_{j\ge i}j^{-3}\le2/i^2`$ から成立する。
この不等式は [対角補正 §2](correction.md) の積分比較による。
$`D_2`$ の成分は $`u_j+(i-1)(D_1)_{ij}`$ だから
$`|(D_2)_{ij}-c|\le4\tau_s\alpha_m/j`$。定数は反転差で消える。よって (1) の差商の寄与は $`|\cdot|_*`$ で

$$
 d_s^*=\frac m{L\sqrt m}
 \left(4k\tau_s\zeta(2)+\frac{8k\tau_s\sqrt{m\zeta(2)}}L\right)
$$

以下となる。

### 片側の四つの上界

以下の三つ組は $b,d,v$ の順である。
$`\mu_2=(2L+1)/(6L),\ \mu_3=m/(4L)`$ は $`f_i=(m-i)/L`$ の二乗、三乗の平均である。
[内側の表](theta.md) の第 2、3 数値列を $`d_s^0,e_s^0`$ とする。
[対角補正](correction.md) の定数項、長方形、一次項の上界をそれぞれ
$`C_A=(.158,.0882,.116), C_R=(.0055,.0031,.0040), C_B=(.0078,.002,.0036)`$ とする。
[一次項](weighted_v.md) の重み付き上界を $`V^0=(.642,.172,.314)`$、
[前報 §6](../delta_proof/report.md) の長方形の上界を $`T^0=(.278,.145,.146)`$ とする。
また [端の補正](../residual_proof/edge.md) の $`c_s=(5.5,2.75,2.167)`$ を用いる。
$s$ を省略して各上界を次のように計算する。

$$
\begin{aligned}
 |\widehat A|_* &\le u=\frac{2m}{\sqrt3 L}d^0+d^*+C_A,\\
 |\widehat B|_* &\le y=V^0+C_B,\\
 \sqrt m\,\alpha_m\|A-A_0\|_F &\le w=\sqrt{2(T^0+C_R)^2+k^2 c^2/m},\\
 |\widehat A-\mathcal L(T_s)|_* &\le e_A=\frac mL e^0+
 \frac{2\sqrt{\mu_2}}L\|D_s\|_2+d^*+C_A .
\end{aligned}\tag{2}
$$

第 3 行は矩形と転置を数え、両添字が $m$ より大きいときは $`|D^s_{ij}|\le c_s/(ij)`$ を使った。
最後の行の $`D_s`$ は極限記号で、平均ゼロなので $`\mathcal L(T_s)`$ は対角ゼロである。
以後の表示では上に丸めた数値を示し、[finish.py](../../../generalN/theta_proof/finish.py) では (2) を直接使う。

| $s$ | $u$ | $y$ | $w$ | $`e_A`$ |
|---|---:|---:|---:|---:|
| $b$ | 2.044 | .6498 | .402 | .922 |
| $d$ | .938 | .174 | .210 | .441 |
| $v$ | .887 | .3176 | .213 | .538 |

## 2　必要な内積だけを囲む

$`Q_0`$ の第 $`j\ge1`$ 係数は $`q_j=4\alpha_\infty(h_{j+1}^{(2)}-H_{j-1}/j)`$ である。
$`h=\log m+.58`$ とし、 $`j\le m`$ では $`|q_j|\le 4kh/j`$、
$`j>m`$ では $`4k(\log j+.58)/j`$ を使う。後者の二乗を積分で上から抑えると

$$
 2\sum_{j\ge1}\min(j/m,1)^2 q_j^2
 \le z_*^2=\frac{2(4k)^2}m(2h^2+2h+2),\qquad z_*<.297 .
$$

$`D_s,Y_s`$ は極限の記号とする。[積分の上界](../residual_proof/joint.md) を使って三つの評価を得る。

**（1）** $`\langle Q,\mathcal L(T_s)\rangle_*=\langle Q,T_s\rangle_*`$。
反転で $F$ が $I-F$ になるためである。有限のテプリッツ内積は各距離に $`(1-j/m)_+`$ が掛かるので
$s=b,d$ について

$$
 \langle Q,\widehat A_s\rangle_*\ge
 q_{A,s}=(-.444,.707)_s-z_*\|D_s\|_2-2.26 e_{A,s}.
$$

右辺ではノルムに上界を使う。結果は順に $-2.919,-.447$ より大きい。

**（2）** $`\langle Q,F T_m(Y)F\rangle_*`$ では距離 $j$ の重みは
$`\nu_j=m^{-1}\sum_i f_i(f_i-j/L)_+`$。
$`0\le\mu_2-\nu_j\le (m/(2L))\min(j/m,1)`$ は $`f_i`$ の平均が $1/2$ なので従う。
$`Y_b+Y_d=2(Y_v-Y_d/2)`$ であるから、 $`\langle Q_0,Y_b+Y_d\rangle>.988`$。
[一次項の表](weighted_v.md) と合わせ

$$
 \langle Q,\widehat B_b+\widehat B_d\rangle_*
 \ge q_B=.988/3-\frac{m z_*}{2L}(1.171+.218)-2.26(.145+.0078+.002)>-.227 .
$$

**（3）** $`\langle\mathcal L(T_d),FT_m(Y_d)F\rangle_*`$ の各距離に掛かる係数は $`[0,2\mu_3]`$ に入る。
実際 $`f_i f_j(f_i+f_j)\le f_i^3+f_j^3`$。この係数から $`\mu_3`$ を引いた残りの絶対値は $`\mu_3`$ 以下。
$`\langle D_d,Y_d\rangle<-.071`$ より

$$
 \langle\widehat A_d,\widehat B_d\rangle_*\le
 a_B=\mu_3(.532\cdot.218-.071)+e_{A,d}y_d+
 2\sqrt{\mu_2}\cdot.532(.074+.002)<.135 .
$$

この三つの評価には、有限幅で各内積が極限と同じ符号を持つという仮定が要らない。

## 3　全長の残差を規格化する

[端の補正 §1](../residual_proof/edge.md) の $`R_s=R_{s,0}+a R_{s,1}`$ を使う。
$`\sqrt m\|R_{s,0}\|_F\le X_s,\ \|R_{s,1}\|_F/\sqrt m\le Y_s^*`$ とする。
偶の $f,e$ にはそれぞれ $d,b$ の行列を使う。奇の $v,d$ はそのままである。
以下 $`\chi=1`$ は偶、 $`\chi=0`$ は奇を表す。
$`\omega_s=(1,0,.5), b_s=(1,.5,.5)`$、添字を省略して

$$
\begin{gathered}
 p=.475,\quad \ell=k\omega\cdot1.14/\sqrt m,\quad
 j=\begin{cases}.81\cdot2/(2m-1)&\chi=1,\\ k(b+\omega)/m&\chi=0,\end{cases}\\
 g=\frac{\sqrt m(2\sqrt2\, k(\log(2m)+.58)+5.46)}{2m-1},\qquad
 W=2.26\,\theta_*\sqrt{p(1+1/(2m-1))},\\
 x^2=2(u^2+2w^2+2uk c/\sqrt m),\\
 X=\sqrt{x^2+\chi(W^2-4p\theta_*q_A+4w W)}+\ell+\chi g,\qquad
 Y^*=\sqrt2\, y+J^*,\\
 E=\ell+\sqrt2\,k c/\sqrt m+\chi g,\qquad J^*=\frac{2\sqrt2\, k b}{\sqrt{mL}}+j .
\end{gathered}\tag{3}
$$

$`q_A`$ の項は偶だけで評価する。二つの正方形上で主たる定数項は $`\xi\widehat A/m`$ の符号付き反転和である。
一方の正方形に他方の端から来る部分は $`D^s`$ だけで、そのノルムは $c/m$ 以下。
両正方形の外では両端の尾を三角不等式で足す。この計算は [端の補正 §2](../residual_proof/edge.md) の $x$ と同じで、
$`\xi\le1`$ を用いた。より詳しくは、各片側の全二乗ノルムを足した後で、両端の内積を二つの正方形と外側に分ける。

偶の追加行列は $`\theta T_n(Q_0)/(n-1)`$ であり、 $`\sqrt m`$ 倍のノルムは $W$ 以下。
正方形内の交差項は $`-4r_*\xi\theta\langle Q,\widehat A\rangle_*`$。
両 $`q_A`$ が負なので $`-4p\theta_* q_A`$ が上界となる。外側は $4wW$ 以下である。
$`\ell,j,g`$ は同付録 §1 の誤差を $`n\ge2m`$ で抑えた。 $E$ は定数項を正方形内だけで近似する際の誤差、
$`J^*`$ は一次項を二つの正方形に切り詰める際の全領域の誤差である。 $`J^*`$ の最初の項は隣接列の尾から出る。

## 4　混合項を先にまとめる

$`C_*=(\langle R_f,R_v\rangle_F-\langle R_e,R_d\rangle_F/2)/a`$ と置く。
定数どうし、一次どうしの内積は反転の偶奇でゼロである。
まず一次項を二つの正方形内に限り、定数項もその正方形内での主たる式に替える。
このとき残る内積は

$$
 \xi^2\left(-2\langle\widehat A_d,\widehat B_v\rangle_*
 -2\langle\widehat A_v,\widehat B_d\rangle_*
 +\langle\widehat A_b,\widehat B_d\rangle_*
 +\langle\widehat A_d,\widehat B_b\rangle_*\right)
 +r_*\xi\theta\langle Q,2\widehat B_v-\widehat B_d\rangle_* .
$$

$v=d+b/2$ を代入すると、最初の括弧では $b,d$ の混合積が厳密に消え、
$`-4\langle\widehat A_d,\widehat B_d\rangle_*`$ だけが残る。
最後の内積の相手は $`\widehat B_b+\widehat B_d`$ である。

誤差は、まず一次項の差に全体の $X$ を掛け、次に正方形内の定数項の差に $`Y^*`$ を掛ける。
従って $`L_{ij}=E_i Y_j^*+X_i J_j^*+E_jY_i^*+X_j J_i^*`$ とすれば

$$
 -C_*\le 4a_B+p\theta_*(-q_B)_++L_{fv}+L_{ed}/2<.718 .
$$

最後に $`Z_s^*=\sqrt{X_s^2+3.2^2(Y_s^*)^2}`$ とする。各源の定数と一次の項も反転で直交するから
$`\sqrt m\|R_s\|_F\le Z_s^*`$。これにより

$$
 \frac{\|R_f\|_F\|R_v\|_F+\|R_e\|_F\|R_d\|_F/2}{a}
 \le\frac{Z_f^*Z_v^*+Z_e^*Z_d^*/2}{3.199}<3.054 .
$$

[二方向を除いた分解](../residual_proof/joint.md) によれば
$`\Delta F/a=M(n)+(\langle\Pi R_f,\Pi R_v\rangle_F-\langle\Pi R_e,\Pi R_d\rangle_F/2)/a`$。
$`\Pi`$ は直交射影なので $`2\Pi-I`$ は等長であり、
$`\langle\Pi A,\Pi B\rangle=(\langle A,B\rangle+\langle A,(2\Pi-I)B\rangle)/2`$。
[主要係数の下界](../delta_proof/coverage.md) $`M(n)>2.219`$ を入れると

$$
 \boxed{\frac{F(-a)-F(a)}a>2.219-\frac{3.054+.718}{2}=.333>.33 .}
$$

(2),(3) の正の上界と誤差は $m=6652$ で最大である。
$`q_A,q_B`$ では損失だけをこの幅で抑え、内積の下界を使った。
[finish.py](../../../generalN/theta_proof/finish.py) は中間表示の丸めを挟まずに評価する。[計算記録](../../../generalN/theta_proof/finish.txt)
