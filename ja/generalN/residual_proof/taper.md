# 端の補正を任意の幅で切り取るときの恒等式

[English](../../../generalN/residual_proof/taper.md) · **日本語** · [研究概要](../../README.md)

端から離れるにつれ係数を下げる流れを構成し、鎖の長さに依存しない評価を得る。この付録ではオーダーを証明し、次の [極限の証明](symbols.md) で主要係数を同定する。

## 1　設定

鎖全体の大きさ $n$ とは別に、切り出した部分鎖の大きさを $`m\ge2`$ とし、 $L=m-1$ と書く。このメモの $A,B,C,G,X,t$ はすべて部分鎖で定義する。 $`R_m=t^{\mathsf T}t`$ とし、 $U=A$ または $`U=B/R_m`$。 $H$ は対応して $`E_1`$ または $`tt^{\mathsf T}/R_m`$ とする。 $H'$ は $m$ 点反転であり、 $`[C,U]=H-H'`$ である。 $`i,j>m`$ を用いるとき $H$ は同じ式と分母で自然延長し、必要なら後で $`R_m/R_n`$ を掛ける。

$`\alpha>0`$ は任意で、 $`J_{ij}=\alpha\operatorname{sgn}(i-j)/(i-j)^2`$（対角ゼロ）、 $`h_i=\sum_{r\ge i}r^{-2}`$ と定める。実数引数では $`h(x)=\sum_{a\ge0}(x+a)^{-2}`$ とする。次の列と行列を用いる。

$$
\begin{gathered}
\ell_i=\begin{cases}
-\alpha h_i & U=A,\\
1/(iR_m)-\alpha h_i& U=B/R_m,
\end{cases}
\quad
E_{ij}=\frac{\ell_j-\ell_i}{j-i}\quad(i\ne j),\qquad
E_{ii}=\ell'(i)-{\bf1}_{U=A}{\bf1}_{i=1},\\
 W=U-J,\qquad f_i=\frac{m-i}{L},\qquad F=\operatorname{diag}(f_i),\qquad T=FWF.
\end{gathered}
$$

$`\ell'(i)`$ は実数引数での微分を表し、反転した列は以下 $`\ell_{m+1-i}`$ と明記する。
既報 toeplitz_proof/finite.md §3 の畳み込みから $`[C,W]=-E+E'`$。大きな鎖では $T$ を左上 $m$ 点以外でゼロとし、 $`C_n`$ を全体の行列として $`\mathcal R=E+[C_n,T]`$ を左端の残差とする。右端の残差は別途足し合わせる。

## 2　内側の式

$S$ をテプリッツ対称行列で、第 $r$ 対角を $`s_0=2\alpha\zeta(2)`$、 $`s_r=\alpha(2h_r-r^{-2})`$（ $`r\ge1`$）とする。 $U=A$ なら $`K=-GA`$、 $`U=B/R_m`$ なら $`K=(\mathbf1(t+t')^{\mathsf T}-GB)/R_m`$ と置く。既報 Z_bounds.md の記号では $`K+K^{\mathsf T}=Z_A`$ または $`Z_B/R_m`$。成分の和を延長すると

$$
 GJ=-S+\alpha\mathbf1(h+h')^{\mathsf T},
 \qquad GW=S-K+\mathbf1(\ell+\ell_{\rm rev})^{\mathsf T}.
$$

$`D_s`$ を関数 $`(x-1)^s\ell(x)`$ の差商行列とし、対角は微分で定義する。左上 $m$ 点について

$$
 \boxed{\quad
 L\mathcal R=(S-K)F+F(S-K)^{\mathsf T}+2D_1-\frac{D_2-D_2'}L .
 \quad} \tag{1}
$$

実際、 $`[C,F]=G/L`$ より
$`\mathcal R=E-FEF+FE'F+(GWF+FWG)/L`$。
$`s_i=i-1`$ と置けば
$`(s_i+s_j)E_{ij}+\ell_i+\ell_j=2(D_1)_{ij}`$ および
$`s_i s_j E_{ij}+s_i\ell_i+s_j\ell_j=(D_2)_{ij}`$。
端の例外 $`E_{11}`$ は係数がゼロなので消える。反転した式も使うと (1) が得られる。

差商の評価は小さい。 $`\ell_i=c/i+O(i^{-2})`$、 $`\ell'(i)=-c/i^2+O(i^{-3})`$ が積分比較から得られ、 $`D_1`$ の各成分は $`O((ij)^{-1})`$ となる。 $`D_2`$ の各成分は $O(1)$ である。よって (1) の最後の二項は合わせてフロベニウスノルムで $`O(1)`$。また $S-K$ が反転不変であることから $`\|(S-K)F\|_F\le\|S-K\|_F/\sqrt2`$ である。 $K$ は固有基底で $`K+K^{\mathsf T}`$ の各成分に $`P_j/(P_i+P_j)`$ または $`L_j/(L_i+L_j)`$ を掛けたもの（Z_bounds.md §2 の $`P_i,L_i`$）なので、 $`\|K\|_F=O(\sqrt m)`$ も従う。従って内側の残差のノルムは $`O(m^{-1/2})`$。

## 3　外側の式

$`\delta=W^{\mathsf T}\mathbf1-\ell+\ell_{\rm rev}`$ と置く。 $`J^{\mathsf T}\mathbf1=\alpha(h-h')`$ なので

$$
 \delta=\begin{cases}A^{\mathsf T}\mathbf1& U=A,\\
 (B^{\mathsf T}\mathbf1-t+t')/R_m& U=B/R_m .
 \end{cases}
$$

$C$ の固有基底で偶モードの成分はゼロ。奇モードの成分は Z_bounds.md §2 の記号で順に

$$
 2p_i^2/x_i,\qquad -2l_i^2/(R_m x_i) .
$$

これは $`G e_1=\mathbf1-e_1`$、 $`Gt=(C-H_m I)\mathbf1-\eta+t`$ を固有基底で展開すると得られる。Z_bounds.md (7) の奇モードの評価によって $`\|\delta\|_2`$ は一様に有界となる。実際 $`P_i^2,L_i^2`$ は $`z_i\ge1/4`$ では有界、 $`z_i<1/4`$ では $`O(\sqrt{z_i}(1+|\log z_i|))`$ であり、 $`\sum p_i^2=1,\ \sum l_i^2=R_m`$ である。

$`i\le m<j`$ で $`r=m-i,\ q=j-m`$ と書くと

$$
\begin{aligned}
 \mathcal R_{ij}
 &=\frac{\ell_j-(1-f_i^2)\ell_i-f_i^2\ell_{m+1-i}}{q+r}
 +\frac{f_i^2\delta_i}{q+r}\\
 &\quad -\frac{f_i q}{L(q+r)}
       \sum_{k=1}^{m}\frac{(k-i) W_{ki}}{j-k}.
\end{aligned} \tag{2}
$$

これは $`[C_n,T]_{ij}=f_i\sum_k f_k W_{ki}/(j-k)`$ において
$`f_k/(j-k)-f_i/(j-i)=-q(k-i)/(L(j-i)(j-k))`$ を使えばよい。

(2) の第一項はノルムで $`O(\sqrt{\log m}/m)`$。分子は $`|\ell_j|\lesssim1/m`$、 $`(1-f_i^2)|\ell_i|\lesssim1/m`$、 $`f_i^2|\ell_{m+1-i}|\lesssim1/m`$ であり、 $`\sum_{r=0}^{L}\sum_{q\ge1}(q+r)^{-2}=O(\log m)`$。第二項のノルムは $`\|\delta\|_2/\sqrt{2L}`$ 以下。実際、 $`r>0`$ で $`\sum_{q\ge1}(q+r)^{-2}\le1/r`$、 $r=0$ では分子がゼロであり、反転で平均すると $`f_i^3+(1-f_i)^3\le1`$ が使える。

(2) の最後の項のフロベニウスノルムは

$$
 \boxed{\ \frac{\sqrt{1/4+5/(8L)}}{L}\,\|[X,W]\|_F\ } \tag{3}
$$

以下。実際、 $k$ についてコーシー・シュワルツを使うと $`[X,W]`$ の第 $i$ 列の二乗ノルムに掛かる係数は $`L^{-2}`$ 倍の

$$
 f_i^2 \sum_{q\ge1} \frac{q^2}{(q+r)^2}\sum_{u=0}^L\frac1{(q+u)^2}
 \le f_i^2\sum_{q\ge1}\left[\frac1{(q+r)^2}+
   \frac{q}{(q+r)^2}\frac{L}{q+L}\right].
$$

$r=0$ では元の係数はゼロ。 $`r>0`$ のとき括弧の第一項は前記の和で $`f_i/L`$ を与える。第二項は $q$ の単峰関数なので積分と最大値の和で囲える。最大値は $1/(4r)$ 以下、積分に $q=ry$ を代入すると $`f_i^2`$ を掛けた後で

$$
 f_i^2\int_0^\infty \frac{y}{(1+y)^2(1+f_i y)}\,dy
 \le f_i\int_0^\infty \frac{y}{(1+y)^3}\,dy=f_i/2.
$$

合わせて $`f_i(1/2+5/(4L))`$ となる。反転対称性によって $`f_i`$ を平均値 $1/2$ に替えられるため (3) が従う。

最後に $`i,j>m`$ なら $`\mathcal R_{ij}=E_{ij}=O((ij)^{-1})`$ で、ノルムは $`O(m^{-1})`$。以上、片側の残差は鎖の全長に依存せず $`\|\mathcal R\|_F=O(m^{-1/2})`$ である。ここでは $`\alpha`$ を有界範囲に取った。

## 4　サイズに依存するオーダーを保つ対角補正

$U=A$ なら $`\alpha=1/(2R_n)`$、 $`U=B/R_m`$ なら $`\alpha=1/(2R_m)`$ として後者の流れ全体に $`R_m/R_n`$ を掛ける。このとき $J$ の最終的な係数はどちらも $`1/(2R_n)`$ である。片側の対角和は

$$
 \sum_{i=1}^\infty E_{ii} = 2\alpha\zeta(2)-\sum_{i\ge1} H_{ii}=O(1/n)
$$

となる。 $`\operatorname{tr}[C_n,T]=0`$ であり、 $`k\ge m`$ では $`|E_{ii}|\lesssim i^{-2}`$ を使うと
$`|\sum_{i\le k}\mathcal R_{ii}|\lesssim1/k`$。
$`k<m`$ ではコーシー・シュワルツから $`|\sum_{i\le k}\mathcal R_{ii}|\lesssim1`$。
よって両端を反転差で組み合わせた奇の残差では対角の総和がゼロで、累積和の 2 ノルムは $`O(\sqrt m)`$ となる。第 I 部 §5 の対角補正を加えるとき $`[C_n,Y]`$ のノルムは $`O(1/\sqrt m)`$、 $`[X,Y]`$ のノルムは $`O(\sqrt m)`$ である。

偶の流れは既報 finite.md §2 の $J$ に対する位置重みと、左端 $`-T`$、右端はこれを反転したものを取ればよい。既報 §3 の式 (5) では左端の $E$ に対する対角補正が既に入っているので、 $-T$ の補正による変更だけを追加する。その累積和は $`k\ge m`$ でゼロ、 $`k<m`$ で $`O(1)`$。左端の補正列の合計は上の $`\mathcal R`$ に対する累積和となる。残りの既報の項のノルムは $`O(n^{-1/2})`$ である。

結局、既報 finite.md §2 の $`C,\operatorname{off}(K^2)`$ 方向を除いた残差のノルムは、いずれの源でも $`O(m^{-1/2}+a\sqrt m)`$ となる。 $`1/n\le a\le1/2`$ で $`m=\lfloor 1/a\rfloor`$ を取れば $`O(\sqrt a)`$ であり、混合残差は $`O(a)`$。次の [極限の証明](symbols.md) で極限の係数を求める。有限の $m$ での誤差を一様な数値定数で抑える課題は残る。
