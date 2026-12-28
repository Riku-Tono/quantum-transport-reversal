---
title: "厳密解の列和と有限サイズの残差"
subtitle: "β = 1 の量子輸送逆転問題　｜　部分鎖の幅 m、内部地点数 n = N − 1"
lang: ja
---

[English](../../../generalN/delta_proof/report.md) · **日本語** · [研究概要](../../README.md) · [HTML](report.html)

# 結論と残る範囲

$`a=d/J>0`$、 $`n=N-1`$、 $`\beta=1`$ とする。[前報の判定量](../residual_proof/report.md) を $`\Delta F=F(-a)-F(a)`$ と書く。今回の結果は二つに分かれる。

1. **端の誤差。** 厳密解の列和 $`\delta`$ が $`1/\sqrt{\log m}`$ で減ることを示し、その係数と全 $`m\ge1852`$ で有効な上界を得た。さらに、端の外側へ出る残差の第 3 項を全 $`m\ge5000`$ で評価した。
2. **判定量の符号。** 上の列和の評価とは独立に、対角補正の内積と位置の重みを使って小勾配側を $`an\le6.75`$ に延ばした。従来の幅 $1024$ の証明書を新しい勾配区間に適用すると、全勾配を覆える範囲は [前回の範囲](../claude_residual_proof/report.md) $`N\le3704`$ から次の範囲に広がる。

$$
\boxed{14\le N\le14034,\quad a>0\quad\Longrightarrow\quad
 \Delta F/a\ge0.01.}
$$

これは既報の解析補題と計算機援用証明を前提とする。全ての $`N\ge14`$ と全ての $`a>0`$ の組での証明は未完である。明示的な区間で覆えていない部分は

$$
n\ge14034,\qquad 6.75/n<a<b(n)
$$

に限られる。ここで $b(n)$ は下表である。同時極限による非明示的な除外範囲もある。

| 内部地点数 $n$ | $b(n)$ |
|---|---:|
| $`14034\le n<16384`$ | 0.000481 |
| $`16384\le n<20000`$ | 0.000475 |
| $`20000\le n<24000`$ | 0.000465 |
| $`24000\le n<32000`$ | 0.000460 |
| $`32000\le n<65536`$ | 0.000450 |
| $`65536\le n<131072`$ | 0.000435 |
| $`131072\le n`$ | 0.000425 |

**残る十分条件。** [二数列への帰着](../residual_proof/reduction.md) と同じ $`m=\lfloor3.2/a\rfloor`$ で、上の範囲では $`m\ge6652`$、 $`n>(135/64)m>2m`$、 $`3.199<am\le3.2`$。従って **$`Q_m\le2.18`$ を全 $`m\ge6652`$ で示せば足りる**。元の $`P_n`$ の上界は使わない。 $`P_n\le2.58`$ 自体の成否は未確定である。次の課題は、内側の $`\Theta`$ と一次項の重み付きノルムを対角補正込みで抑えることである。

この文書の本体は列和の評価である。別稿の [端の第 3 項](leak.md)、[小勾配の証明](small675.md)、[証明書の接続](coverage.md) も統合版に収録した。

# 列和の有効評価

[前報 §4](../claude_residual_proof/report.md) で観測された列和の減衰について、全ての整数 $`m\ge1852`$ に対して次を得る。対数は自然対数である。

$$
\boxed{
\|\delta_b\|_2<\frac{0.828}{\sqrt{\log m+1}},\qquad
\|\delta_d\|_2<\frac{0.253}{\sqrt{\log m+1/2}},\qquad
\|\delta_v\|_2<\frac{0.281}{\sqrt{\log m+1}} .
}
$$

| 列和 | 全 $`m\ge1852`$ | 全 $`m\ge5000`$ | $`\lim_{m\to\infty}\sqrt{\log m}\,\|\delta_s\|_2`$ |
|---|---:|---:|---:|
| $b$ | $`<0.284`$ | $`<0.269`$ | $(0.8160,0.8167)$ |
| $d$ | $`<0.090`$ | $`<0.085`$ | $(0.2442,0.2446)$ |
| $v$ | $`<0.097`$ | $`<0.092`$ | $(0.2724,0.2729)$ |

右端の区間は極限の係数を囲む。有限幅の実測値からの外挿は使っていない。たとえば $m=4096$ で観測された $0.767$ は $b$ の極限係数を過小評価する。

## 1　記号と主張の範囲

[端の切り取り](../residual_proof/taper.md) と同じく $`C_{ij}=1/|i-j|`$（対角ゼロ）、 $`t_i=1/i`$、 $`R_m=t^{\mathsf T}t`$、 $`R_\infty=\pi^2/6`$ とする。プライムは反転である。[交換子方程式](../toeplitz_proof/report.md) の反対称解を $`[C,A]=E_1-E_m,\ [C,B]=tt^{\mathsf T}-t't'^{\mathsf T}`$ として

$$
\delta_b=A^{\mathsf T}\mathbf 1,\qquad
\delta_d=(B^{\mathsf T}\mathbf 1-t+t')/R_m,\qquad
\delta_v=\tfrac12\delta_b+\delta_d .
$$

この列は切り取り前の厳密解から作る。 $m$ は幅で、端を二つ置くときの全長は $`n\ge2m`$ である。以下の評価だけでは [条件 II](../residual_proof/reduction.md) の $`Q_m\le2.18`$ は従わない。

## 2　有限区間の逆行列の行和

ここでは $b$ の添字と区別するため行列の次数を $k$ と書く。 $`0<z\le4`$ を固定し、 $`x=2-2\cos\theta`$、

$$
w=\frac{\log x-\log z}{x-z},\qquad
f=\frac1w=\int_0^1 x^s z^{1-s}\,ds .
$$

記号 $g$ のテプリッツ行列を $`T_k(g)`$、第 $j$ フーリエ係数を $`g_j`$ とする。 $`W_k=T_k(w)`$ とし、 $`W_k^{-1}`$ の左上成分を $`r_k`$、先頭行和を $`\alpha_k`$ とする。この節の $`\alpha_k`$ は切り取りの係数 $`1/(2R_m)`$ とは別の記号である。

$$
c(k)=\mathbf1^{\mathsf T}W_k^{-1}\mathbf1,\qquad
D_k=z r_k/\alpha_k^2,\qquad c(0)=0.
$$

[偶成分の補題 §4](../residual_proof/Z_bounds.md) より $`c(k)-c(k-1)=z/D_k`$ は正で非増加である。任意の $`k\ge2`$ について以下が新しい上界となる。

$$
\boxed{\quad
u=2H_{k-1}+\log z>0\quad\Longrightarrow\quad
\frac1{D_k}\le\frac1u+\frac{3.29}{u^3}.
\quad} \tag{1}
$$

### 増分どうしの比較

$`C_f(k)=\mathbf1^{\mathsf T}T_k(f)\mathbf1`$ と置く。差 $`C_f(k)-c(k)`$ が $k$ について非減少であることを示す。この単調性を使うと、平均行和の評価を経ずに増分を直接抑えられる。

まず $f$ を $`f+\epsilon`$ に置き換え、 $c(k)$ の $w$ も $`1/(f+\epsilon)`$ に置き換える。 $`\epsilon>0`$ である。両側無限の畳み込みの二次形式に対し、区間 $`1,\ldots,k`$ の成分を $1$ に固定し、外側の $`\ell^2`$ 列について最小化した値が、正則化後の $c(k)$ である。これはシュール補行列の公式である。

$`j\ge1`$ で $`f_j\le0`$、 $`f_{j+1}\ge f_j`$ である。実際、[第 I 部 §2.2](../toeplitz_proof/report.md) の積分表示から $`-f_j`$ は非負の幾何列の混合である。また $`\sum_{j\ne0}|f_j|=f_0`$ である。全エネルギーは $`\epsilon\|u\|_2^2`$ と $`(-f_{j-i})(u_i-u_j)^2`$ の全 $`i<j`$ についての和であり、各成分を $`[0,1]`$ に切り詰めても増えない。一意な最小化列は反転対称なので、外側の値を $`u_{1-i}=u_{k+i}=v_i`$、 $`i\ge1`$ と書ける。

ゼロ延長からのエネルギー減少は

$$
2\max_{\substack{v\in\ell^2\\0\le v_i\le1}}
\{2h_k^{\mathsf T}v-v^{\mathsf T}F_kv\},\qquad
(h_k)_i=-\sum_{l=0}^{k-1}f_{i+l},\quad
(F_k)_{ij}=f_{i-j}+\epsilon\mathbf1_{i=j}+f_{k+i+j-1}.
$$

差分 $`\Delta`$ を $k$ から $k+1$ への変化とすると $`\Delta F_k`$ は各成分が非負であり、望遠和から $`\sum_{j\ge1}(\Delta F_k)_{ij}=-f_{k+i}=(\Delta h_k)_i`$。従って各 $v$ について $`v^{\mathsf T}\Delta F_k v\le (\Delta h_k)^{\mathsf T}v`$。最大値も非減少である。 $`1/(f+\epsilon)\le w`$ と $w$ の可積分性により、固定した $k$ で $`\epsilon\downarrow0`$ とすれば所要の単調性を得る。ゆえに $`k\ge2`$ で

$$
\frac{z}{D_k}\le C_f(k)-C_f(k-1)= f_0+2\sum_{j=1}^{k-1}f_j .
$$

### フーリエ係数の有限和

$`g_j(s)`$ を $`x^s`$ の第 $j$ 係数とする。 $`0<s<1`$ で $`x^s\sin(\theta/2)\cos((j-1/2)\theta)`$ の導関数を $0$ から $`\pi`$ まで積分すると
$`(j+s)g_j=(j-1-s)g_{j-1}`$ を得る。帰納法で

$$
g_0+2\sum_{j=1}^{k-1}g_j
=g_0\prod_{j=1}^{k-1}\frac{j-s}{j+s}\le g_0 e^{-2sH_{k-1}} .
$$

また $`(1-\rho e^{i\theta})^s`$ にパーセバルの等式を使い、 $`\rho\uparrow1`$ とすれば

$$
g_0(s)=\sum_{j\ge0}\binom{s}{j}^2
\le 1+\zeta(2)s^2,
$$

と分かる。 $`j\ge1`$ で二項係数の絶対値は $`(s/j)\prod_{l=1}^{j-1}(1-s/l)\le s/j`$ である。上の増分を $z$ で割り $s$ で積分すると

$$
\frac1{D_k}\le
\int_0^1(1+1.645s^2)e^{-us}ds
\le\int_0^\infty(1+1.645s^2)e^{-us}ds ,
$$

これが (1) である。

## 3　奇モードでの打ち消し

$C$ の固有値を降順に $`\lambda_i`$、反転符号を $`\sigma_i=(-1)^{i-1}`$、実正規直交固有ベクトルを $`v_i`$ とする。 $`p_i=v_i^{\mathsf T}e_1>0`$、 $`q_i=v_i^{\mathsf T}t/p_i`$、 $`z_i=e^{-\lambda_i}`$。以降 $`r_k,D_k`$ などは $`z=z_i`$ で評価する。

奇モードは添字 $i$ が偶数のものである。[端の切り取り §3](../residual_proof/taper.md) と [偶成分の補題 (3),(4)](../residual_proof/Z_bounds.md) から、偶モードで両列の成分はゼロ、奇モードで

$$
v_i^{\mathsf T}\delta_b=p_i\alpha_{m+1},\qquad
v_i^{\mathsf T}\delta_d=-\frac{q_i^2}{R_m}p_i\alpha_{m+1},\qquad
\frac{m}{m+1}(2-z_i/2)\le m q_i p_i^2\le 2-z_i/2 .
$$

$`U=W_{m+2}^{-1}`$、 $h=m+1$ とし、添字を $`0,\ldots,h`$ とする。奇モードでは $`1/q_i=U_{00}-U_{0h}`$ であり、 $`r_{m+1}=U_{00}-U_{0h}^2/U_{00}\le1/q_i`$。従って任意の実数 $`b_0,d_0`$ に対し

$$
\begin{aligned}
\|b_0\delta_b+d_0\delta_d\|_2^2
&=\frac1m\sum_{i\ {\rm even}}
\frac{z_i (m q_i p_i^2)\, r_{m+1}q_i}{D_{m+1}}
\left(\frac{b_0}{q_i}-\frac{d_0 q_i}{R_m}\right)^2\\
&\le \frac1m\sum_{i\ {\rm even}}
\frac{z_i(2-z_i/2)}{D_{m+1}}
\left(\frac{b_0}{q_i}-\frac{d_0 q_i}{R_m}\right)^2 .
\end{aligned} \tag{2}
$$

特に $v$ には $`(b_0,d_0)=(1/2,1)`$ を代入する。二列を別々に評価して足すと、この差の二乗が失われる。

### 奇符号の端点係数

$`q(z)=\exp\langle\log w\rangle`$ と置く。これは [極限関数](../residual_proof/symbols.md) の $`q(-\log z)`$ で、平均は角度について取る。奇モードでは

$$
\boxed{\quad \frac1{q(z_i)}\le\frac1{q_i}
\le\frac1{q(z_i)}+\frac{1.34}{m}.\quad} \tag{3}
$$

右側は平均対数下界 $`1/U_{00}\ge q(z_i)`$ と [対角成分の補題 (3)](../residual_proof/diagonal.md) による。左側を示す。 $`q_i`$ は端点を $1,-1$ に固定した $`W_{m+2}`$ の最小エネルギーの半分である。一方、先頭を $1$ に固定した片側有限列のエネルギーの下限は $`q(z_i)`$ である（[極限の証明 §3](../residual_proof/symbols.md)）。

任意のそのような片側有限列 $a$ をゼロ延長し、 $`0\le j<h/2`$ の部分を残して $h/2$ に関して奇に反転する。整数の中央点があればゼロにする。 $W$ は $`\rho^{|i-j|}`$、 $`0<\rho<1`$ の非負の混合である。各核で反転後のエネルギーの半分は

$$
\sum_{i,j<h/2}a_i a_j\big(\rho^{|i-j|}-\rho^{h-i-j}\big)
$$

であり、これは元の全エネルギー以下である。実際、単位ベクトル $`e_y`$ のグラム核を $`\rho^{|y-y'|}`$ とし、中央の $`e_{h/2}`$ への成分を取り除くと、左右のベクトル群は直交する。元の二乗ノルムから中央方向と右半分を落としたのが上式である。このグラム表示は有限個の実数点を昇順に並べ、直前の単位ベクトルに $`\rho^{\text{点間距離}}`$ を掛けて新しい直交方向で長さを $1$ に補えば作れる。核を積分し $a$ の下限を取ると $`q_i\le q(z_i)`$ となる。

## 4　全幅を覆う区間演算

ここでは $`t=\log m`$、 $`t_0=\log1852`$ と書く。 $`y_i=\theta_i/\pi`$、 $`z_i=4\sin^2(\theta_i/2)`$ とすると、[偶成分の補題 §3](../residual_proof/Z_bounds.md) から
$`(i-1)/m\le y_i\le i/(m+1)`$。奇モードでは $`i\ge2`$ なので $`z_i\ge4/m^2`$。 $`H_m-\log m>0.575`$ は $`H_{500}-\log501>0.575`$ と積分比較から得る。従って $`\lambda=-\log z`$ として

$$
u=2H_m-\lambda\ge u_0=\max(2.53,\,2t_0+1.15-\lambda).
$$

$`(b_0,d_0)=(1,0),(0,1),(1/2,1)`$ にそれぞれ $`\sigma=1,1/2,1`$ を対応させる。(1) より

$$
\frac{t+\sigma}{D_{m+1}}\le
\left(\frac12+\frac{(\sigma-0.575+\lambda/2)_+}{u_0}\right)
\left(1+\frac{3.29}{u_0^2}\right)=J_\sigma(\lambda).
$$

従って (2) の各項で、 $`(t+\sigma)`$ を掛けた後に

$$
z(2-z/2)\,J_\sigma(\lambda)
\left(\frac{b_0}{q_i}-\frac{d_0q_i}{R_m}\right)^2 \tag{4}
$$

を上から囲めばよい。 $`q_i`$ には (3) を用い、 $`R_\infty-1/1852\le R_m\le R_\infty`$ とする。

[delta.py](../../../generalN/delta_proof/delta.py) は [極限積分の検査](../residual_proof/limit.md) の内部積分を再利用して $q(z)$ を囲む。内側の分割パラメータは $`96`$、外側の分割は $M=8192$ 等分とした。 $y$ の各区間で $q(z)$ は非増加なので両端の区間の包絡を使う。丸めは Arb の区間演算で管理する。

各偶数 $i$ の寄与を $`[(i-2)/m,i/m]`$ に載せると、(2) の重み $1/m$ は積分測度の半分に当たる。区間内の $x$ について $`x-1/m\le y_i\le x+2/m`$ であるから、 $x$ の各セルで左に $`\lceil M/1852\rceil`$、右に $`\lceil2M/1852\rceil`$ セルまでの上界の最大値を用いる。 $m$ が奇数の場合に未使用の右端も非負の上界で覆う。

小さい角度 $`0<y<1/1024`$ では $`z<1/20000`$、 $`\lambda>9.9`$ となる。 $`q_i\ge1/4`$、 $`q_i\le q(z)\le\phi(\lambda)\le1+\lambda`$ であり、最後の二不等式は $`\log\phi`$ の凹性と $`\langle\log x\rangle=0`$ による。三通りとも括弧の絶対値は $`1+\lambda`$ 以下である。 $`J_\sigma\le\lambda`$ なので (4) は $`2e^{-\lambda}(1+\lambda)^2\lambda<0.12`$。 $`J_\sigma`$ を省いた場合は $0.012$ 未満である。いずれも $`\lambda=9.9`$ で検査できる。

検査結果の上側を丸めると、 $`(t+\sigma)^{1/2}\|\delta_s\|_2`$ は順に $0.827734,0.252333,0.280638$ 未満となる。冒頭の丸めた係数から幅別の上界も検査する。[計算記録](../../../generalN/delta_proof/delta.txt)

## 5　減衰率と極限係数

固定した $`z>0`$ について

$$
\frac{2\log k}{D_k}\longrightarrow 1 .
$$

実際、(1) が上極限を与える。同じ式を次数について足し、[偶成分の補題 §4](../residual_proof/Z_bounds.md) の $`c(k)\ge kz/(2\log k+1.16)`$ と挟めば $`c(k)\sim kz/(2\log k)`$。和では $`k/(\log k)^2`$ 項目までを増分の初項で抑え、残りは $`\log j/\log k\to1`$ を一様に使える。増分の単調性から $`1/D_k\ge(c(2k)-c(k))/(kz)`$ となり下極限も得る。以上の比較は $`z\in[\eta,4]`$、任意の $`\eta>0`$ で一様である。

(2) の等号側で $`r_{m+1}q_i=1+U_{0h}/U_{00}`$ はこの範囲で一様に $1$ に収束する。(3) から $`q_i\to q(z_i)`$ の差も一様にゼロになる。角度点は偶数添字だけなので密度は半分であり、 $z$ が小さい側は §4 の上界で一様に落とせる。従って $`z=2-2\cos\theta`$ として

$$
\boxed{\quad
\lim_{m\to\infty}\log m\,\|b_0\delta_b+d_0\delta_d\|_2^2
=\frac{1}{4\pi}\int_0^\pi z(2-z/2)
\left(\frac{b_0}{q(z)}-\frac{d_0q(z)}{R_\infty}\right)^2d\theta .
\quad} \tag{5}
$$

§4 の各角度セルを広げずに積分し、平方根を取った区間が冒頭の最終列である。交差項は $`z(2-z/2)=2\sin^2\theta`$ なので積分が直ちに計算でき、

$$
\lim_{m\to\infty}\log m\,\langle\delta_b,\delta_d\rangle
=-\frac{1}{4R_\infty}.
$$

## 6　残差への適用

$`L=m-1,\ f_i=(m-i)/L,\ F=\operatorname{diag}(f_i)`$ とする。[前報 §4.2](../claude_residual_proof/report.md) の分離 $`S-K=\Theta-P`$、 $`P_{ij}=\operatorname{sgn}(j-i)\delta_j`$ に対し、 $`d(M)=\sqrt{3/m}\,\|MF+FM^{\mathsf T}\|_F/2`$ とする。 $`P F+F P^{\mathsf T}`$ の成分は符号を除き $`f_j\delta_j-f_i\delta_i`$ である。従って

$$
d(P)^2=\frac32\left(\|F\delta\|_2^2-\frac{(\sum_i f_i\delta_i)^2}{m}\right)
\le \frac34\|\delta\|_2^2,\qquad
|d(S-K)-d(\Theta)|\le d(P).
$$

不等式には反転で $`\delta`$ が奇、 $f$ が $1-f$ に移ることを用いた。これはノルム差の上界であり、 $`\Theta`$ との直交性は仮定していない。

[端の切り取り (2)](../residual_proof/taper.md) の $`i\le m<j`$ の長方形における第 2 項を $`T_{2,s}`$ とすれば、同付録の評価により

$$
\sqrt m\,\|T_{2,s}\|_F\le\sqrt{\frac{m}{2L}}\,\|\delta_s\|_2 .
$$

全 $`m\ge5000`$ で右辺は $b,d,v$ の順に $0.191,0.061,0.066$ 未満となる。

第 1 項も直接抑えられる。ここで $`\alpha=1/(2R_m)`$ とし、 $`\ell_{b,i}=-\alpha\sum_{k\ge i}k^{-2}`$、 $`\ell_{d,i}=2\alpha/i+\ell_{b,i}`$、 $`\ell_v=\ell_d+\ell_b/2`$。 $`c_b=c_d=1,\ c_v=1/2`$ とすると
$`|\ell_{s,i}-\ell_{s,i+1}|\le c_s\alpha/i^2`$ である。 $`r=m-i,\ q=j-m`$ と置く。分子を $`(1-f_i^2)(\ell_j-\ell_i)+f_i^2(\ell_j-\ell_{r+1})`$ と書き、 $`1/k^2\le1/(k-1/2)-1/(k+1/2)`$ を足すと

$$
|(T_{1,s})_{ij}|\le
\frac{c_s\alpha}{L(j-1/2)}
\left(1+f_i+\frac{f_i(q+L-r)}{q+r}\right)
=\frac{c_s\alpha}{L(j-1/2)}
\left(2+(2f_i-1)\frac{q}{q+r}\right).
$$

固定した $q$ で括弧を二乗し、 $`r=0,\ldots,L`$ について平均する。 $`2f_i-1=2r/L-1`$ は反転で符号が変わり $q/(q+r)$ は減少するため、 $r$ と $L-r$ を組にすると交差項の和は非正である。残る二乗分には $`q/(q+r)\le1`$ を用い、 $`(2r/L-1)^2`$ の平均は $(L+2)/(3L)$ である。中点則から $`\sum_{j>m}(j-1/2)^{-2}\le1/m`$ なので

$$
\|T_{1,s}\|_F\le\frac{c_s\alpha}{L}
 \sqrt{4+\frac{L+2}{3L}} .
$$

これは片側の長方形の評価で、対角補正を施す前の値である。

[第 3 項の評価](leak.md) と足し合わせる。全 $`m\ge5000`$ に対し、以下は $`\sqrt m`$ 倍したフロベニウスノルムの上界である。第 1 項には $`\alpha<0.305`$ を使った。

| 源 | 第 1 項 | 第 2 項（列和） | 第 3 項 | 長方形全体 |
|---|---:|---:|---:|---:|
| $b$ | .009 | .191 | .078 | .278 |
| $d$ | .009 | .061 | .075 | .145 |
| $v$ | .0045 | .066 | .075 | .146 |

この表には転置側、両添字が $m$ を超える部分、 $`1/\alpha`$ による再規格化、隣接対角補正を含めていない。[端の補正](../residual_proof/edge.md) の $`t_s`$ にはそれらを組み込む必要がある。

## 7　内側で位置の重みを残すための評価

ここまでで得た $`\delta`$ の上界を、内側の問題に接続する。以下は [極限の証明 §2, §5](../residual_proof/symbols.md) の近似を有限幅で使うための補題である。 $`\lambda(\theta)=-\log(2-2\cos\theta)`$、 $`C=T_m(\lambda)`$、 $`|M|_*=\|M\|_F/\sqrt m`$ とする。関数の $2$ ノルムには円周の確率測度を使う。

任意のリプシッツ関数 $`\psi:[-\log4,\infty)\to\mathbb R`$ に対して

$$
\left|\psi(C)-T_m(\psi\circ\lambda)\right|_*
\le \operatorname{Lip}(\psi)
\sqrt{2(R_\infty-R_m)+2H_m/m}
\le\operatorname{Lip}(\psi)\sqrt{\frac{2H_m+2}{m}} .
$$

実際、 $`v_i`$ を $C$ の正規直交固有ベクトル、 $`\widehat v_i`$ をその係数を並べたフーリエ多項式とする。左辺の行列を $`v_i`$ に作用させた列は $`(\psi(\lambda_i)-\psi(\lambda))\widehat v_i`$ の有限個のフーリエ係数である。二乗和を全係数まで広げると、リプシッツ定数の二乗を除いて $`\langle(\lambda_i-\lambda)^2|\widehat v_i|^2\rangle`$ 以下になる。 $`\langle\lambda|\widehat v_i|^2\rangle=\lambda_i`$ と $`\sum_i|\widehat v_i|^2=m`$ から、全列での和は $`m\langle\lambda^2\rangle-\|C\|_F^2`$ となる。

反転不変な行列 $M$ に対し

$$
e_\psi(M)=|M-\psi(C)|_*+
\operatorname{Lip}(\psi)\sqrt{(2H_m+2)/m},\qquad
\mu_j=\frac1m\sum_{i=1}^m f_i^j
$$

と書くと、次が成り立つ。

$$
\begin{aligned}
d(M)&\le\sqrt{3\mu_2}\,\|\psi\circ\lambda\|_2+
                  \sqrt{3/2}\,e_\psi(M),\\
|FMF|_*&\le\sqrt{\mu_4}\,\|\psi\circ\lambda\|_2+
                  e_\psi(M)/\sqrt2,\\
\mu_2&=\frac{2L+1}{6L},\qquad
\mu_4=\frac{(2L+1)(3L^2+3L-1)}{30L^3}.
\end{aligned}
$$

テプリッツ部分では各列の二乗和が記号の二乗積分以下である。第 2 式には $`f_i^2 f_j^2\le(f_i^4+f_j^4)/2`$ も使う。残りの行列 $`E=M-T_m(\psi\circ\lambda)`$ は反転不変であり、 $`|EF|_*^2\le |E|_*^2/2`$ は $`f_i^2+(1-f_i)^2\le1`$ から従う。これで両式を得る。

従って定数項には第 1 式を $`\Theta`$ に使い、§6 の $d(P)$ を加えられる。一次項には第 2 式を $`[X,W]`$ に使える。これで有限幅でも $1/3,1/5$ に近い重みを主要部に残せる。必要な精度で $`|M-\psi(C)|_*`$ と対角補正を抑える部分が残る。
