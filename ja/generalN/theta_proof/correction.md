# 隣接列による対角補正

[English](../../../generalN/theta_proof/correction.md) · **日本語** · [研究概要](../../README.md)

幅 $m$ の[候補](../residual_proof/reduction.md) §3 を用いる。この節での列 $h$ は **$`\alpha=1/(2R_m)`$ を掛けた後の合成列** である。 $`L=m-1`$、 $`f_i=(m-i)/L`$、 $`F=\operatorname{diag} f`$、 $`Z=\zeta(2)`$、 $`\lambda=\alpha(Z-R_m)`$ とする。 $`U_b=A,\ U_d=B/R_m`$、 $`J_{ij}=\alpha\operatorname{sgn}(i-j)/(i-j)^2`$（対角ゼロ）、 $`W_b=U_b-J,\ W_d=U_d-J`$ とし、 $v$ の行列や列は $d+b/2$ とする。 $`T=FW_s F`$、 $`w=w^s`$ は [端の列](../toeplitz_proof/finite.md) §3 による。 $s$ は文脈により省く。

$$
h_k=\alpha w_k+\tfrac12\sum_{i\le \min(k,m)} [C_m,T]_{ii},\qquad
h_0=0,\quad q_i=h_i-h_{i-1}.
$$

$`k\ge m`$ では $`h_k=\alpha w_k`$。 $Y(h)$ は上隣接列が $h$ の反対称行列、 $`D=[C,Y(h)]`$ は半無限の行列とし、 $`\operatorname{off}`$ は地点対角を除く操作とする。下付き $0$ は左上 $m$ 点への制限、 $`D^{\rm int}=[C_m,Y(h)_0]`$ とする。このとき $`D_0`$ には $`h_m`$ による項があり $`D^{\rm int}`$ と区別する。 $`\|\cdot\|`$ はユークリッドまたはフロベニウスノルム、 $`|M|_*=\|M\|/\sqrt m`$ である。

**補題**　全ての整数 $`m\ge6652`$ で次の厳密な上界が成り立つ。

| 対象 | $b$ | $d$ | $v$ |
|---|---:|---:|---:|
| $`\sqrt m\,\|q\|`$ | .071 | .0397 | .0521 |
| $`\sqrt m\,\|\operatorname{off} D\|`$ | .158 | .0882 | .116 |
| $`\sqrt m\,\|D_{i\le m<j}\|`$ | .0055 | .0031 | .0040 |
| $`\lvert [X,Y(h)]_0\rvert_*`$ | .0083 | .0041 | .005 |
| 同上、[一次項の評価](weighted_v.md) の全体ノルムを使用 | .0078 | .002 | .0036 |
| $`\sqrt m\,\|D^{\rm int}\|`$ | .224 | .125 | .162 |
| $`\sqrt m\,\|\operatorname{off}(D_0-D^{\rm int})\|`$ | .0043 | .0022 | .0022 |
| $`\sqrt m\,\|D_0-D^{\rm int}\|`$ | .0087 | .0044 | .0044 |

## 1　位置交換子から地点対角の振れを抑える

以下の表で $`\tau,\omega,\epsilon`$ は $v$ も含め線形に合成した係数である。 $`b_s,c_s`$ は $`|w_i|\le b_s/i,\ |\Delta w_i|\le c_s/i^2`$ に使う上界で、 $`\Delta w_i=w_i-w_{i-1}`$ とする。[端の列の評価](../toeplitz_proof/finite.md) §4.1 では $`c_s`$ を $`L_s`$ と書いている。

| $s$ | $`\tau`$ | $`\omega`$ | $`\epsilon`$ | $`b_s`$ | $`c_s`$ | $`A_s`$ | $`B_s`$ | $`o_s`$ | $`v_s`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $b$ | 1 | 1 | $-1$ | 1 | 1 | .83 | 1.916 | .057 | 1.442 |
| $d$ | 1 | 0 | 1 | .5 | .5 | .208 | .70 | .035 | .710 |
| $v$ | 1.5 | .5 | .5 | .5 | $1/3$ | .35 | .78 | .045 | .875 |

ここでは $`A_s,B_s`$ は数値上界を表す。 $`V=[X,W_s]=[X,U_s]-\tau\alpha C_m`$、 $`\mathcal O`$ は $`C_m`$ の固有基底で対角を除く操作とする。[一次項の評価](weighted_v.md) から $`|\mathcal O V|_*<o_s`$。また $`|V|_*<v_s`$ は [小勾配の式 (3)](../residual_proof/small.md) だけでも確認できる。実際、 $b$ では $`\langle C_m,[X,U_b]\rangle/m=1-1/m`$ より $`|V|_*^2<2.373-2\alpha(1-1/m)+3.29\alpha^2`$。 $d,v$ では $`\alpha`$ と $.30$ の差が $.005$ 以下であることを使えばよい。

[切り取りの式](../residual_proof/taper.md) の $`K=K_s`$ を用い、 $`k_i=K_{ii},\ \bar k=m^{-1}\sum k_i,\ d_i=k_i-\bar k`$ と書く。 $k$ は反転対称である。[偶成分の式 (2)](../residual_proof/Z_bounds.md) で $`2k_i`$ に対応する行列のトレースを取れば $`\bar k=\tau+\epsilon/m`$。また [小勾配側の対角補正](../delta_proof/small675.md) §2 より

$$
[V,C_m]_{i,i+1}=d_i-d_{i+1}.
$$

$`y_k=\sum_{i\le k}d_i`$ とすれば $`y_0=y_m=0`$。隣接成分の和を部分和変換すると

$$
-2\|d\|^2=\operatorname{tr}([V,C_m]Y(y))=
\langle\mathcal O V,[C_m,Y(y)]\rangle .
$$

最後の等号では交換子の $`C_m`$ 固有基底での対角がゼロになる。[偶成分の式 (13)](../residual_proof/Z_bounds.md) と地点対角 $`-2d_i`$ の直交和から $`\|[C_m,Y(y)]\|\le\sqrt{4+\pi^2/2}\|d\|`$。従って

$$
\|d\|\le\sqrt{1+\pi^2/8}\|\mathcal O V\|<1.495\sqrt m\,o_s,\qquad
\|Fd\|\le\|d\|/\sqrt2 . \tag{1}
$$

最後の不等式は反転で $`f_i`$ が $`1-f_i`$ に移ることによる。

## 2　合成列の差分

$`i'=m+1-i,\ u=i-1,\ r=m-i`$ とする。 $`H_i^{(2)}=\sum_{j\ge i}j^{-2},\ p_i=\sum_{j\ge i}j^{-3}`$ とし、 $`\ell_i=\alpha(2(\tau-\omega)/i-\tau H_i^{(2)})`$。切り取りの $E$ について

$$
E_{ii}/2=\alpha\Delta w_i+\omega\lambda\,\mathbf1_{i=1},\qquad
[C_m,W_s]=-E+E'.
$$

また $`G=[X,C_m]`$ とすれば $`(GW_s)_{ii}=2\tau\alpha Z-k_i+\ell_i+\ell_{i'}`$。 $`[C_m,T]_{ii}=f_i^2[C_m,W_s]_{ii}+2f_i(GW_s)_{ii}/L`$ を使い、 $`1-f_i^2=2u f_i/L+u^2/L^2`$ と書くと、 $`1\le i\le m`$ で

$$
\begin{aligned}
q_i&=f_i(a_i-d_i)/L+\beta_i/L^2,\\
a_i&=2\alpha u\,\Delta w_i+\ell_i-\omega L\lambda\,\mathbf1_{i=1},\\
\beta_i&=r(2\tau\lambda-\epsilon/m)
  +\alpha u^2\Delta w_i+\alpha r^2\Delta w_{i'}+r\ell_{i'} .
\end{aligned}\tag{2}
$$

次に $`\|a\|<A_s,\ |\beta_i|\le B_s`$ を示す。 $`i\ge2`$ では

$$
 -2/i^2\le 2(i-1)p_i-H_i^{(2)}\le0.
$$

これは $`1/(2i^2)\le p_i\le1/(2(i-1/2)^2)`$、 $`1/i\le H_i^{(2)}\le1/i+1/i^2`$ による。 $`a_i/\alpha`$ は $b$ でこの差、 $d$ では差に $`2/i^2`$ を足した値なので、 $v$ も含め $`|a_i|\le2\alpha/i^2`$。 $i=1$ の $`|a_1|/\alpha`$ は順に $`Z+1,\ 2-Z,\ 1.5Z-1.5`$ 以下である。ここで $`L\lambda/\alpha\le1`$ を使った。 $`\sum_{i\ge2}i^{-4}<.083`$ から $`A_s`$ が得られる。

$`\alpha/(m+1)\le\lambda\le\alpha/m,\ .303<\alpha<.305`$ だから $`m(2\tau\lambda-\epsilon/m)`$ は順に $`[0,1.61],[-.395,0],[0,.415]`$ に入る。 $`i\ge2`$ で $`(i-1)^2\Delta w_i`$ は $b$ で $`[0,1/2]`$、 $d$ で $`[-1/2,0]`$、 $v$ で絶対値 $1/3$ 以下。また $`(i-1)\ell_i/\alpha`$ は $b$ で $`[-1,0]`$、 $d$ で $`[0,1]`$、 $v$ で $`[-1/2,1/2]`$ に入る。最後の区間は $`1/i\le H_i^{(2)}\le1/(i-1)`$ を $`2/i-1.5H_i^{(2)}`$ に代入すれば従う。これで $`B_s`$ を得る。

$`i>m`$ では $`|q_i|\le\alpha c_s/i^2`$。従って

$$
J_s=1.495\sqrt m\,o_s,\qquad
P_s=\frac{mB_s}{L^2}+\frac{\alpha c_s}{\sqrt3\,m},\qquad
\sqrt m\|q\|\le\frac{\sqrt m}{L}\left(J_s/\sqrt2+A_s\right)+P_s. \tag{3}
$$

半無限区間で $`\|\operatorname{off}D\|\le(\pi/\sqrt2)\|q\|`$ となる。これは [偶成分の式 (13)](../residual_proof/Z_bounds.md) の証明で $h$ を左の外側にゼロ延長すればよい。 $`h\in\ell^2`$ なので有限列での証明を打ち切りの極限で使える。

$`D^{\rm int}`$ は $`h_m`$ 以降をゼロにした列で作る。従ってそのノルムの $`\sqrt m`$ 倍は $`\sqrt{4+\pi^2/2}(\sqrt m\|q\|+\alpha b_s/\sqrt m)`$ 以下。また $`c_i=1/(m+1-i)`$ として $`D_0-D^{\rm int}=-h_m(ce_m^{\mathsf T}+e_m c^{\mathsf T})`$。ノルムの $`\sqrt m`$ 倍は対角を含めれば $`\sqrt{2(Z+1)}\alpha b_s/\sqrt m`$ 以下、非対角だけなら $`\sqrt{2(Z-1)}\alpha b_s/\sqrt m`$ 以下である。

## 3　外側の長方形

差分 $`q_i`$ のうち $`q_i^*=f_i(a_i-d_i)/L`$ を $`1\le i\le m`$ に、外ではゼロに取る。残りは (3) の $`P_s`$ で抑えられる。 $`p=j-i\ge2`$ で

$$
D_{ij}=\frac{2}{p^2-1}\sum_{k=i+1}^{j-1}q_k-\frac{q_i+q_j}{p+1}.
$$

$p=1$ は第 2 項だけとなる。 $`i\le m<j`$ に限ると $`q_j^*=0`$ で、 $`i\le k\le m`$ なら $`f_k\le\min(1,(p-1)/L)`$。従って距離 $p$ の成分列に対する $`q^*`$ の寄与のノルムは

$$
\frac{3}{p+1}\min(1,(p-1)/L)\frac{A_s+J_s}{L}
$$

以下である。 $`\sum_{p\ge1}\min(1,(p-1)/L)^2/(p+1)^2\le 2/L`$ は $`p\le L`$ と $`p>L`$ に分けて得る。残りの差分には全非対角の上界を使い、長方形が転置側と重ならないことから係数を $`\sqrt2`$ で割る。これで

$$
\sqrt m\|D_{i\le m<j}\|\le\sqrt{18m/L^3}\,(A_s+J_s)+\frac{\pi}{2}P_s. \tag{4}
$$

## 4　合成列そのものと一次項

$`1\le k<m`$ で $`g_k=1-(k-1/2)/L`$ とする。 $`[C_m,W_s]=-E+E'`$ の地点対角を $k$ まで足すと

$$
\sum_{i\le k<j\le m}\frac{(W_s)_{ji}}{j-i}
=-\alpha w_k+\alpha(w_m-w_{m-k})-\omega\lambda .
$$

$`h_k`$ は左辺の和の各項に $`f_if_j`$ を掛け、 $`\alpha w_k`$ を加えたもの。 $`p=j-i,\ t=k+1/2-i`$ により

$$
f_i f_j=g_k^2+\frac{g_k(2t-p)}L-\frac{t(p-t)}{L^2}
$$

と展開する。定数項と $`\alpha w_k`$ の和の絶対値は $`\alpha(4b_s+\omega)/L`$ 以下である。実際、 $`1-g_k^2\le2k/L`$、 $`g_k^2\le (m-k)/L`$ が使える。

残り二項には $`(W_s)_{ji}/p=V_{ji}/p^2`$ を使う。 $p$ ごとに $`V_{i+p,i}`$ の列をゼロ延長し、 $`t=1/2,3/2,\ldots,p-1/2`$ の係数列と畳み込む。列の 2 ノルムには係数の絶対値和が掛かる。一次の係数については $`\sum_t|2t-p|\le p^2/2`$、また $V$ が反転不変で係数が反転反対称なので、 $`g_k`$ を掛ける前の出力は $`k\mapsto m-k`$ で反対称である。従って $`g_k`$ でノルムを $`1/\sqrt2`$ 倍以下にできる。二次の係数は $`\sum_t t(p-t)=p(2p^2+1)/12`$ である。 $p$ に関するコーシー・シュワルツと $`\sum_{p,i}|V_{i+p,i}|^2=\|V\|^2/2`$ を使うと

$$
\begin{aligned}
\lvert [X,Y(h)]_0\rvert_*&=\sqrt{2/m}\,\|(h_k)_{1\le k<m}\|\\
&\le \frac{\sqrt2\alpha(4b_s+\omega)}L+
 \frac{|V|_*}{\sqrt L}
 \left(\frac1{\sqrt8}+
 \sqrt{\frac1{L^3}\sum_{p=1}^L
       \left(\frac p6+\frac1{12p}\right)^2}\right).
\end{aligned}
$$

括弧の内側の和を $`L^3`$ で割った値は $`(1+1/L)(2+1/L)/216+1/(36L^2)+Z/(144L^3)`$ 以下なので括弧は $.45$ 未満となる。最後の検査では $`1/\sqrt L\le\sqrt m/L`$ も使った。 $`|V|_*`$ に第 1 節の $`v_s`$ を使うと冒頭の表の第 4 行を得る。[一次項の評価](weighted_v.md) の上界 $(1.338,.323,.620)$ を使えば第 5 行となる。

各上界は $`\alpha`$ を $.305$ に置き換えた後、 $m$ の増加で増えない。[correction.py](../../../generalN/theta_proof/correction.py) は整数・有理数で $m=6652$ での上界を検査し、正の平方根は $`10^{-18}`$ 単位で上に丸める。[検査結果](../../../generalN/theta_proof/correction.txt)
