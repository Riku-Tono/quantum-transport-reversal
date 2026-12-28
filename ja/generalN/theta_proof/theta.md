# 内側の定数項と $`\Theta`$ の一様上界

[English](../../../generalN/theta_proof/theta.md) · **日本語** · [研究概要](../../README.md)

[切り取りの恒等式 (1)](../residual_proof/taper.md) の $S,K$ を $`S_m,K_s`$ と書く。
$`S_m`$ の係数は $`\alpha_m=1/(2R_m)`$ で、以下 $`S_{m,v}=3S_m/2`$、 $`S_{m,b}=S_{m,d}=S_m`$。
$`M_s=S_{m,s}-K_s,\ \Theta_s=M_s+P_s`$ とする。 $`P_s`$ は [列和の近似](alt.md) の行列である。
$`L=m-1,\ F_{ii}=(m-i)/L,\ |T|_*=\|T\|_F/\sqrt m`$ とし、

$$
 d(T)=\tfrac{\sqrt3}{2}|TF+FT^{\mathsf T}|_*,\qquad
 D_s=S_s-k_s,\qquad T_s=T_m(D_s)
$$

と置く。 $`S_s,k_s`$ は [極限記号](../residual_proof/symbols.md) の関数で $`R_\infty=\zeta(2)`$ を使う。
全 $`m\ge6652`$ に対し次の各欄は上界である。最後の列では $`\mathcal L(T)=TF+FT^{\mathsf T}`$。

| 源 | $`d(\Theta_s)`$ | $`d(M_s)`$ | $`\lvert\mathcal L(M_s-T_s)\rvert_*`$ |
|---|---:|---:|---:|
| $b$ | 1.522 | 1.611 | .738 |
| $d$ | .697 | .714 | .327 |
| $v$ | .631 | .635 | .384 |

$`\Theta`$ での打ち消しと、 $M$ が実際に現れる残差での評価は別々に行う。後者に $`d(\Theta)+d(P)`$ を使うと列和の分だけ損をする。
[theta.py](../../../generalN/theta_proof/theta.py) は全幅に共通の上界を検査する。[計算記録](../../../generalN/theta_proof/theta.txt)

## 1　非対角を一方向の和にする

この節では特記のない限り $`C_m`$ の固有基底を使う。 $`t=\log m`$、 $`\lambda_i`$ は降順の固有値、
$`z_i=e^{-\lambda_i},\ p_i=v_i^{\mathsf T}e_1>0,\ \sigma_i=(-1)^{i-1}`$ とする。
$`x_i,P_i,L_i,q_i`$ は [偶成分の補題 §2](../residual_proof/Z_bounds.md) に従う。
$`O_s`$ は $`K_s`$ の固有基底での非対角部分である。
$b,d$ の順に $`h_i=p_i,q_i p_i/\sqrt{R_m}`$、 $`H_i=h_i/x_i`$、 $`\epsilon_s=-1,+1`$ とする。
同符号で $`\Delta=\lambda_i-\lambda_j>0`$ のとき、[記号の式 (7)](../residual_proof/symbols.md) から

$$
 O_{s,ij}=\epsilon_s\,2 x_i h_j (H_j-H_i)/\Delta,\qquad
 O_{s,ji}=\epsilon_s\,2 x_j h_i (H_j-H_i)/\Delta .
$$

異符号ではゼロである。 $`1\le H_j/H_i\le e^\Delta`$ に注意する。以下 $G=2.75$ とし、
両順序のうち $`\Delta>G`$ の前向き成分に限り
$`J_{s,ij}=\epsilon_s 2 x_i h_j H_j/\Delta`$ を残し、他をゼロとする。

* $`0<\Delta\le G`$ で前向きと逆向きの絶対値はそれぞれ $`2h_i h_j(e^G-1)/G,\ 2h_i h_j`$ 以下。
  両符号の $`\sum h_i^2`$ は $1/2$ または $`1/2\pm H_m/((m+1)R_m)`$ である。ここで添字 $m$ の $`H_m`$ は調和数。
  従って同符号の全順序対で $`\sum h_i^2 h_j^2<.501`$ となり、近い部分の $`|\cdot|_*^2`$ は
  $`N_s^2=2((e^G-1)^2/G^2+1)\cdot.501/m`$ 以下である。
  $v=d+b/2$ には成分の符号が逆なのでこの $1.25$ 倍を用いる。
* $`\Delta>G`$ で $J$ との差は前後とも $`2h_i h_j/G`$ 以下であり、
  差の $`|\cdot|_*`$ は $`B_s=(2\tau_s/G)\sqrt{.501/m}`$ 以下。ここで $`\tau_b=\tau_d=1,\ \tau_v=1.5`$。
* 奇ブロックでは $`J_{s,ij}=-x_i(v_j^{\mathsf T}\delta_s)/\Delta`$ であり、
  $`\sum_{\rm 奇}x_i^2<3.3m`$ から $`|J_{s,-}|_*\le\sqrt{3.3}\|\delta_s\|/G=:I_s`$。
  $`\delta_s`$ には [列和の近似](alt.md) の表を使う。

## 2　偶ブロックと階数 1 の項

$j$ が偶モードのとき $`z=z_j,\ D=D_{m+1}(z)`$ とする。この $D$ はこの節だけの増分の逆数である。
[列和の近似](alt.md) の $`g_s`$ で $`q_-`$ だけを $`q_+`$ に替えたものを $`g_s^+`$ と置く。
$`P_+=D P_-`$ より

$$
 J_{s,ij}=-x_i p_j g_s^+ D\,\mathbf1_{\Delta>G}/\Delta,\qquad
 (g_b^+,g_d^+,g_v^+)=2P_-(1,-q_+^2/R_m,1/2-q_+^2/R_m).
$$

指示関数がゼロなら商もゼロとする。 $`J_{s,+}`$ と、そこから
$`U^+_{s,ij}=-x_i p_j g_s^+`$ を引いたものを同時に評価する。 $`U^+`$ は偶ブロック以外でゼロとする。
[一次項 §3](weighted_v.md) の $`r=U_{00},s_0=-U_{0,m+1}`$ を使うと
$`r_{m+1}=r-s_0^2/r=(1+s_0/r)/q_+`$。
$`0\le s_0/r\le1.34(2t+1.277)/m<.005`$ から $`1+s_0/r<1.005`$。
また $`q_+/q_-=1+2s_0 q_+\le 1+2.68(2t+1.277)/m`$ だから
$`(q_+/q_-)^2-1<.017`$。
従って $`U_s=\mathbf1\widetilde\eta_s^{\mathsf T}`$ と書けば
$`|U_s-U_s^+|_*\le .017\cdot.089`$ であり、 $b$ では差はゼロである。この節の $`U_s`$ は元の反対称解とは別である。

$`4P_-^2=z r_{m+1}/D`$、 $`m p_j^2 q_+\le2-z/2`$ により

$$
 m p_j^2(g_s^+)^2 D\le1.005\, z(2-z/2)\,A_s(z)^2,\quad
 A_s=\left|1/q_+,\ q_+/R_m,\ 1/(2q_+)-q_+/R_m\right|_s .
 \tag{1}
$$

右辺の縦線は該当成分の絶対値である。以下 $`\mathbb E`$ は偶の $i$ に重み $`x_i^2/m`$ を置く確率平均とする。
$`\lambda_i`$ の平均は $`\mu=2H_m-2`$、分散は $.72$ 未満。
(1) に掛けて $j$ について $1/m$ 倍の和を取る二つの因子は

$$
 I=D\,\mathbb E[\mathbf1_{\Delta>G}/\Delta^2],\qquad
 I'=D^{-1}\mathbb E[(D\mathbf1_{\Delta>G}/\Delta-1)^2].
$$

### 増分の上下界

[漏れの補題 §4](../delta_proof/leak.md) と [列和の評価 (1)](../delta_proof/report.md) から

$$
 D\le a_*t,\qquad
 a_*=\begin{cases}3.08&z\ge.25,\\3.5&.01\le z<.25,\\7&z<.01,\end{cases}
 \qquad D^{-1}\le u^{-1}+3.29u^{-3},\quad u=2H_m+\log z.
$$

最初の行だけ改良を説明する。 $`b=m+1,\ l=\lceil b/8\rceil`$ とし、
[偶成分の補題 §4](../residual_proof/Z_bounds.md) の $c(b)$ の最初の $l$ 項は最小行和、残りは非増加な増分の上界を使う。
$`v=2t+1.15-8\log2`$ とおく。 $`H_{l-1}\ge\log l+.575`$ は $`l\ge832`$ で前報と同じ積分比較による。

$$
 \frac{t c(b)}{bz}\le
 \left(\frac18+\frac1m\right)\frac{t}{t-\log8-1.2}
 +\frac{7t}8(1/v+3.29/v^3)=c_0,\quad
 \frac Dt\le\frac{7}{8t/(2\log(8b)+1.16)-c_0}.
$$

これは $c(8b)$ の変分下界と増分の単調性による。右辺は $m$ の非増加関数で $6652$ で $3.073$ 未満となる。

### 平均による相殺

$`d=\mu+\log z,\ d_0=2t-.85+\log z`$ とする。 $`d\ge d_0>2G`$ のとき $u=d+2$ から $`D\ge d`$。
$`R_*=D/d\ge1`$ とすれば

$$
\begin{aligned}
 I&\le \frac{a_*t}{d_0^2}
       \left[1+.72\left(\frac1{G^2}+\frac2{Gd_0}\right)\right],\\
 I'&\le\frac1D\left[(R_*-1)^2+
   .72\left(\frac{R_*^2}{G^2}+\frac{2(R_*-1)R_*}{dG}\right)\right].
\end{aligned} \tag{2}
$$

第一式は [偶成分の補題 §5](../residual_proof/Z_bounds.md) の二次式を使ったもの。
第二式では $`\Delta>G`$ に対し $`D/\Delta-1=(R_*-1)-R_*(\Delta-d)/\Delta`$ とし、交差項の
$`(\Delta-d)/\Delta`$ を $`(\Delta-d)/d-(\Delta-d)^2/(d\Delta)`$ と展開する。
二次の係数の分母の $`\Delta`$ を $G$ に下げる。この二次式は $`\Delta\le G`$ でも $1$ 以上である。
一次項が非負で、二次項だけで $`R_*^2(d-G)^2/G^2\ge1`$ となるからである。
これで切り捨てた対と対角も数えた。平均すると一次項は消える。

固定した $d$ で第二式は $`D\ge d`$ に関して増加する。まず $`D=a_*t`$ とし、
次に分子の $`R_*`$ を $`\max(a_*/2,a_*t_0/(2t_0-.85+\log z))`$ に上げる。 $`t_0=\log6652`$ である。
残る $d$ は $`2t_0-.85+\log z`$、分母の $t$ は $`t_0`$ に下げる。第一式も $`t=t_0`$ で最大である。

### 全幅を覆う有限和

$K=2000$ として、各偶モードの $j$ に区間 $`[(j-1)/m,(j+1)/m]`$ を割り当てる。
角度 $`\theta_j/\pi`$ との差は $2/m$ 以下。各セル $`[k/K,(k+1)/K]`$ で角度の範囲は
$`[(k-1)/K,\min(1,(k+2)/K)]`$ に含まれる。 $`k=5,\ldots,K`$ を計算すると右端の超過分も覆える。
$`z=4\sin^2(\theta/2)`$ の両端で (1),(2) を囲み、幅 $1/(2K)$ を掛ける。
この範囲で $`d_0>2G`$、 $`\lambda_j<10.2`$ である。
$`\Phi(\lambda)=\lambda/(1-e^{-\lambda})`$ として
$`\Phi/1.147\le q_+\le1.005\Phi`$ は $`q_-\le q\le \Phi`$, $`1/q_+\ge1/q-2.68/m`$ による。
$v$ の $`A_s`$ は両端の大きい絶対値を使う。

初めの $5/K$ では $`\lambda_j>9`$。
$`D^{-1}\le.9`$ は [列和の近似 §4](alt.md) による。
$`I\le7\cdot1.1\lambda_j/G^2`$ は $`t\le1.1\lambda_j`$ では自明、それより上では (2) の第一式を
$`t=1.1\lambda_j`$ で使えばよい。 $`I'\le2(I+.9)`$。
$`A_s`$ には $`1,(\lambda_j+.32)/1.6447,1/2+(\lambda_j+.32)/1.6447`$ を使う。
$`z=e^{-\lambda_j}`$ を含む積はこの範囲で減少するから、すべて $`\lambda_j=9`$ で抑えた。

## 3　非対角の合算

上の $I,I'$ による二乗和の平方根を $`J_+,J'_+`$ とする。
$`|O_s|_*\le o_s=\sqrt{J_+^2+I_s^2+N_s^2}+B_s`$。
$b,d$ では $`U_s^+`$ と近い部分が同符号なので、引いたときの二乗の交差項は非正である。
従って $`|O_s-U_s|_*\le o'_s`$ に次を用いる。

$$
 o'_s=
 \begin{cases}
 \sqrt{(J'_+)^2+I_s^2+N_s^2}+B_s+\mathbf1_{s=d}\,.017\cdot.089 & (b,d),\\
 \sqrt{(J'_+)^2+I_s^2}+N_s+B_s+.017\cdot.089 &(v).
 \end{cases}
$$

| $s$ | $`J_+`$ | $`J'_+`$ | $`o_s`$ | $`o'_s`$ |
|---|---:|---:|---:|---:|
| $b$ | .377 | .174 | .427 | .262 |
| $d$ | .139 | .075 | .170 | .122 |
| $v$ | .143 | .074 | .182 | .181 |

## 4　対角とテプリッツ部分の差

$`k_b=(2-z/2)/q,\ k_d=(2-z/2)q/R_\infty,\ k_v=k_d+k_b/2`$ とする。
$`K_s`$ の固有基底での対角は $b,d$ で $`(m-1)p_i^2,(m+1)q_i^2p_i^2/R_m`$。
[偶成分の補題 (4)](../residual_proof/Z_bounds.md) と [一次項 (1)](weighted_v.md) により
$`|1/q_i-1/q|\le\epsilon=2.68/m`$、 $`|q_i-q|\le1.009\,\epsilon q^2`$。
$`q\le1+\max(\lambda,0)`$、 $`\lambda_i\le2\log(m/i)`$ だから $q$ の二乗、四乗の平均はそれぞれ
$`\int_0^1(1-2\log x)^j dx=13,633`$ 以下。対角と $`k_s(C_m)`$ の差の $`|\cdot|_*`$ は順に

$$
 \gamma_b=2\epsilon+4\cdot2.49/m,\qquad
 \gamma_d=\frac{2\cdot1.009}{1.6447}
 \left(\sqrt{633}\epsilon+\frac{2\sqrt{13}}m+\frac{\sqrt{13}}{1.6447m}\right)
$$

以下で、 $`\gamma_v=\gamma_d+\gamma_b/2`$。

次に $`k_s`$ の微分から定数を引く。順序は $b,d,v$ として

$$
 |k_s'-c_s|\le a_s+b_s z,\qquad
 c=(-.70,.84,.86),\quad a=(.70,.84,.86),\quad b=(1.26,0,.63).
$$

実際 $`k_b'=(z/2-(2-z/2)q'/q)/q,\ k_d'=(zq/2+(2-z/2)q')/R_\infty`$。
$`0\le q'\le\min(q,1.1)`$ は [一次項 §2](weighted_v.md) による。
**smooth** は $`[-356/256,20]`$ 上で幅 $1/256$ ごとに $`\Phi/1.147\le q\le\Phi`$ を使う。
$`k_b'`$ は $(z-2)/q$ と $z/(2q)$ の間である。
$`k_v'`$ の下界は $`q^2\ge R_\infty/2`$ なら $`0`$、それ以外では
$`zq/(2R_\infty)+(z-2)/(2q)`$ を用いる。 $`\lambda>20`$ では $`q\ge20/1.147`$、
$`zq\le21e^{-20}`$ から同じ上界が従う。

$`c_s\lambda`$ は圧縮で誤差を生じない。[一次項 §5](weighted_v.md) より

$$
 |T_m(k_s)-k_s(C_m)|_*\le k^{\rm err}_s
 =a_s\sqrt{(2t+3.16)/m}+b_s\sqrt{6/m}.
$$

$S$ の記号を $`1+\lambda/R_\infty+\sum_{j\ge1}a_j^* \cos(j\theta)`$ と展開する。
$`a_j^*=(2h_j-j^{-2}-2/j)/R_\infty`$、 $`h_j=\sum_{k\ge j}k^{-2}`$。
$`0\le a_j^*\le1/(3R_\infty j^3)`$ である。下界は台形則、上界は
$`1/j+1/(2j^2)+1/(6j^3)`$ の隣接差が $`1/j^2`$ 以上となることから出る。
$j=4$ までの切断を $`S_4`$ とする。 $`\cos(j\theta)`$ は $`\cos\theta=1-z/2`$ の関数として
リプシッツ定数 $`j^2`$ を持つ。従って

$$
 |T_m(S)-S_4(C_m)|_*\le
 h_*=\frac1{3R_\infty\sqrt{10\cdot4^5}}+
 \frac{1.23}{\sqrt m}\sum_{j=1}^4 j^2 a_j^* .
$$

第一項は残りのフーリエ係数の二乗和、第二項は $`\sqrt6/2<1.23`$ を使った。

ここまでを整理する。 $`G_s=\tau_s S_4(C_m)-k_s(C_m)`$ と置くと

$$
 |M_s-T_s+O_s|_*\le e_s=\gamma_s+k^{\rm err}_s+3\tau_s/(1.6447m),
 \qquad |T_s-G_s|_*\le r_s=k^{\rm err}_s+\tau_s h_* .
$$

最初の最後の項は $`S_m=(R_\infty/R_m)T_m(S)`$、 $`\|S\|_2<3`$ による。
後者は上の係数の絶対和と $`\|\lambda\|_2=\sqrt{2R_\infty}`$ からも従う。
$`\sum_{j\le4}a_j^*<.22`$ および $`\Phi/1.147\le q\le \Phi`$ から

$$
 \|G_s\|_{\rm op}\le M_s^*=
 \begin{cases}1.22t+1.22&(b,d),\\ .62t+2&(v).\end{cases}
$$

実際 $`\lambda\ge0`$ で $`0\le k_b\le2.294`$、
$`1.5\lambda/(1.147R_\infty)\le k_d\le2(1+\lambda)/R_\infty`$ を用いる。
$`\lambda<0`$ なら $`1/q\le2.49,\ q\le1`$ で十分である。

## 5　重み付きの交差項

$W=F-I/2$ は固有基底では非負成分で異符号間だけに支えを持つ。
$`\|W\|_{\rm op}=1/2`$、同符号の $`F^2`$ は $`I/4+W^2`$。
$`[C,W^2]`$ のノルムは地点基底で二乗和を取ると
$`\sqrt{m(m-2)(m+1)/(6L^3)}\le J=\sqrt{m(m+1)/(6L^2)}`$。
$`B=O_s`$ または $`O_s-U_s`$ とし、それぞれ $`\chi=0,1`$、 $`o=o_s,o'_s`$ と書く。すると

$$
 \frac{|\langle G_s F,BF\rangle_F|}m
 \le M_s^*\left(
 \frac{2\tau_s(e^G-1)}{4Gm}+
 \frac{J o_s}{G\sqrt m}+\frac{\chi g_*}{2m}\right)=:C_s^* .
$$

近い対では成分上界と $`h^{\mathsf T}W^2h\le1/4`$ を使った。遠い対では
$`W^2_{ij}=[C,W^2]_{ij}/\Delta`$ にコーシー・シュワルツを使う。
階数 1 の項は $`|g_i|\le g_*=(.71,.197,.552)_s`$ と
$`x_+^{\mathsf T}(I/4+W^2)p_+=1/2`$ による。ここで $`x_+,p_+`$ は偶ブロックへの制限。
この等式は $Wp=p/2$ と $`x_+^{\mathsf T}p_+=1`$ から従う。

$`\mu_2=(2L+1)/(6L)`$ とする。反転不変な $E$ に対して $`|EF|_*\le |E|_*/\sqrt2`$ である。
したがって $`d(T_s-B)^2\le3|(T_s-B)F|_*^2`$ を展開し、
$`|T_s F|_*\le\sqrt{\mu_2}\|D_s\|_2`$ を使うと、

$$
 d(T_s-B)^2
 \le 3\mu_2\|D_s\|_2^2+\tfrac32 o^2+6C_s^*+3r_s o .
$$

平方根を取り $`\sqrt{3/2}\,e_s`$、さらに $`\chi=1`$ の場合のみ [列和の近似](alt.md) の重み付き誤差を加える。
最後の列は $`\sqrt2(e_s+o_s)`$ 以下である。全ての係数を $m=6652$ で上から抑えられる。
特に $`M_s^*/\sqrt m`$ もこの範囲で非増加である。
[既報の積分](../residual_proof/joint.md) による $`\|D_s\|_2<(1.321,.532,.366)_s`$ と合わせて冒頭の表を得る。
