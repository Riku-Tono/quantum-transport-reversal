# 大きな鎖での交換子と端の補正の極限

[English](../../../generalN/residual_proof/symbols.md) · **日本語** · [研究概要](../../README.md)

この補題の目的は、勾配の判定に使う行列を、正規化したフロベニウスノルムにおいてテプリッツ行列で近似することである。diagonal.md、Z_bounds.md、taper.md の記号を用いる。有限サイズから極限までの誤差率は主張しない。

## 1　極限の関数

以下 $m$ は行列の大きさであり、既報の $n$ を置き換える。既報で両端に 1 点ずつ足した区間は $`0,\ldots,m+1`$ となる。 $`\langle\,\cdot\,\rangle`$ は円周上の平均、 $`\|g\|_2=\langle |g|^2\rangle^{1/2}`$ とする。

$$
c=\cos\theta,\quad z=2-2c,\quad \lambda=-\log z,\qquad
R_\infty=\zeta(2),\qquad \alpha=\frac1{2R_\infty}.
$$

独立な変数 $s$ に対して $`x=2-2\cos s`$ とし、平均の添字で区別する。

$$
\begin{aligned}
 \phi(y)&=y/(1-e^{-y}),\qquad h(y)=(\log\phi)'(y),\\
 q(\lambda)&=\exp\langle\log\phi(\lambda+\log x)\rangle_s,\qquad
 \beta(\lambda)=\langle h(\lambda+\log x)\rangle_s=q'(\lambda)/q(\lambda).
\end{aligned}
$$

$`0\le h\le1`$ なので微分と平均を交換できる。角度に依存する右辺の $`q,\beta`$ は $`\lambda=-\log z`$ における値を取る。

$$
\begin{array}{c|cc}
 & U=A & U=B/R_m \\\hline
 k_U & (1+c)/q & (1+c)q/R_\infty\\
 v_U & (c+(1+c)\beta)/q & (c-(1+c)\beta)q/R_\infty
\end{array}                                                    \tag{1}
$$

$`R_m=\sum_{i\le m} i^{-2}`$ である。さらに $`h_j^{(2)}=\sum_{\ell\ge j}\ell^{-2}`$ として

$$
 S(\theta)=1+2\alpha\sum_{j\ge1}(2h_j^{(2)}-j^{-2})\cos(j\theta),
 \qquad D_U=S-k_U,\qquad V_U=v_U-\alpha\lambda .             \tag{2}
$$

級数は $`L^2`$ で解釈する。以下、 $`T_m(g)`$ は記号 $g$ のテプリッツ行列である。「 $`M_m\sim g`$」は

$$
 \|M_m-T_m(g)\|_F/\sqrt m\longrightarrow0
$$

を意味する。 $`K_U`$ は taper.md §2 の行列、すなわち $`K_A=-GA`$ および
$`K_{B/R_m}=(\mathbf1(t+t')^{\mathsf T}-GB)/R_m`$ である。ハミルトニアンとは区別する。

**補題 1.** 二つの $U$ について

$$
 K_U\sim k_U,\qquad [X,U]\sim v_U.                           \tag{3}
$$

特に $`\langle k_U\rangle=1,\ \langle v_U\rangle=0`$ である。

**補題 2.** $`n\ge 2m`$ とする。taper.md §4 と同じ係数で、左端からの補正を $`T=FWF`$、片側の残差を $`\mathcal R=E+[C_n,T]`$ とする。 $`U=B/R_m`$ では最終的に $`R_m/R_n`$ を掛けても結論は同じである。 $`F_{ii}=(m-i)/(m-1)`$ とする。
左上 $m$ 点のブロックを $`[\,\cdot\,]_m`$ で表し、それ以外をゼロとする。 $`m\to\infty`$ で

$$
\begin{aligned}
 \sqrt m\left\|\mathcal R-
    \frac{[2F T_m(D_U)]_m}{m}\right\|_F&\longrightarrow0,\\
 \frac1{\sqrt m}\left\|[X_n,T]-[F^2 T_m(V_U)]_m\right\|_F&\longrightarrow0 .
\end{aligned}                                                \tag{4}
$$

この二つの近似は左端と右端の反転差または反転和を取った後も適用できる。対角補正も極限を変えない。偶の流れには既報の位置重みからの追加項を別に数える。

## 2　スペクトル関数のテプリッツ近似

実対称行列 $`C_m=T_m(\lambda)`$ に対し、連続関数 $g$ が $`[-\log4,\infty)`$ 上で多項式程度の増加なら

$$
 g(C_m)\sim g(\lambda).                                      \tag{5}
$$

まず $`\lambda`$ を高い側で切り取った有界な連続記号に替えたとき、連続な $g$ を多項式で一様近似できる。記号も三角多項式で一様近似でき、有限帯幅のテプリッツ行列どうしの積と積のテプリッツ行列との差は両端の有限個の行だけに生ずる。作用素ノルムが記号の一様ノルム以下であることと合わせ、有界な場合が従う。

$g$ がリプシッツ関数なら切り取りを外せる。実対称行列 $A,B$ について $`\|g(A)-g(B)\|_F\le\operatorname{Lip}(g)\|A-B\|_F`$ が、左右にそれぞれ $A,B$ の固有基底を取って分かる。 $`\|T_m(f)\|_F/\sqrt m\le\|f\|_2`$ も使う。
最後に凸関数 $`(1+y_+)^p`$ へのイェンセンの不等式から $`m^{-1}\sum_i (1+(\lambda_i)_+)^p\le\langle(1+\lambda_+)^p\rangle<\infty`$ がすべての固定した $p$ に対して成立する。従って $g$ を大きな区間でリプシッツ関数に一様近似し、さらに外では一定に延長することで (5) が得られる。 $`\lambda_i`$ は $`C_m`$ の固有値である。特に固有値の経験分布は $`\lambda(\theta)`$ の分布に弱収束する。この分布に原子はない。

以下、正規化ノルムの計算には

$$
 \lim_{m\to\infty}m^{-1}\|T_m(g)\|_F^2=\|g\|_2^2
$$

を用いる。これは第 $j$ フーリエ係数の二乗の重みが $`(1-|j|/m)_+`$ であることによる。

## 3　端点に対応する関数と差商の極限

diagonal.md の拡大区間の逆行列の端点を $`r_m`$、その両符号の関数を $`q_{m,\sigma}(\lambda)`$ と書き直す。この節での $`\lambda`$ は実変数である。
$`w=(\log x+\lambda)/(x-e^{-\lambda})`$ に対し

$$
 \frac1{r_m}\ \longrightarrow\ \exp\langle\log w\rangle_s=q(\lambda).
$$

下界は既報第 I 部 §2.2 の平均対数の不等式。上界を示す。 $`w_H=\min(w,H)`$ は正の連続関数で、 $`\log w_H`$ を実偶三角多項式 $`b=b_0+2\sum_{j=1}^d b_j\cos(js)`$ で一様近似する。
$`\xi=e^{is}`$ として $`U(\xi)=\exp(-\sum_{j=1}^d b_j\xi^j)`$ は定数項 $1$ であり、定数項 $1$ の多項式で単位円上で一様近似できる。 $`|U|^2=\exp(b_0-b)`$ なので、 $`1/r_m`$ の変分式と $w$ の可積分性から

$$
 \limsup_m 1/r_m\le \exp\langle\log w_H\rangle_s\,
                    \langle w/w_H\rangle_s .
$$

$`H\to\infty`$ とすればよい。 $`\langle\log x\rangle_s=0`$ を用いた。diagonal.md (3) により、各固定 $`\lambda`$ では両符号とも $`q_{m,\sigma}\to q`$。この収束と一階導関数の収束は任意のコンパクト区間で一様である。実際 $`q_{m,\sigma}`$ は試行多項式 $`1-\xi`$ とその端からの反転を使えば一様有界であり、 $`0\le q'_{m,\sigma}\le q_{m,\sigma}`$。二階導関数にも $`|q''_{m,\sigma}|\le3q_{m,\sigma}`$ が成り立つ。これを見るため、両端係数を $`(1,\sigma)/\sqrt2`$ に固定して $`\langle U,WU\rangle`$ を最小にするベクトルを $U$ と書く。両端に関するシュール補行列から最小値は $`q_{m,\sigma}`$ である。 $U'$ は両端係数ゼロなので、最小性の直交条件を微分すると

$$
 \|U'\|_W^2=-\langle U',W'U\rangle,\qquad
 q''_{m,\sigma}=\langle U,W''U\rangle-2\|U'\|_W^2 .
$$

$`0\le W'\le W,\ -W\le W''\le W`$ は積分表示から従う。これで導関数も同程度に連続であり、部分列の一様収束と微分積分の基本定理から極限は $q'$ に一致する。

固有基底での記号を diagonal.md §2 に合わせ、 $`w_{ik}`$ は $(m+1)I/2-X$ の成分とする。 $`p_i>0`$ として

$$
 \omega_{ik}=\frac{2w_{ik}p_k}{(m-1)p_i}
$$

は非負で各行和が 1。さらに

$$
 \sum_i p_i^2\sum_k\omega_{ik}(\lambda_i-\lambda_k)^2
 =\frac{4H_{m-1}}{m-1}.                                      \tag{6}
$$

実際、既報第 I 部 (13) の右辺を $p$ で挟めば $`\mathbf1^{\mathsf T}e_1=1,\ \eta^{\mathsf T}e_1=H_{m-1}`$ から出る。

diagonal.md (1) の $`b_i`$ は

$$
 b_i=\frac{1-1/m}{\bar q_i}
     \sum_k \omega_{ik}
       \frac{q_{m,-\sigma_i}(\lambda_i)-q_{m,-\sigma_i}(\lambda_k)}
            {\lambda_i-\lambda_k}.
$$

零の重みは和から省く。任意のコンパクト区間 $`I\subset(-\log4,\infty)`$ について $`m p_i^2=(1+c_i)/q_i`$ は $`\lambda_i\in I`$ なら一様に正の下限を持つ。これは diagonal.md (2) と上のコンパクト収束による。従って (6) により、距離が任意の固定 $`\delta>0`$ より大きい項の重みはこれらの行について $`m^{-1}\sum_i`$ を取るとゼロに収束する。差商自体は一様に有界で、diagonal.md (4) を用いられる。近い項には導関数のコンパクト収束を用いてから $`\delta\downarrow0`$ とする。これで

$$
 m^{-1}\sum_{\lambda_i\in I}|b_i-\beta(\lambda_i)|^2\longrightarrow0 .
$$

$`|\varepsilon_i|\to0`$、 $`c_i=1-e^{-\lambda_i}/2+O(1/m)`$ は同じ区間で一様である。diagonal.md (1) と Z_bounds.md (2) から、 $`[X,U]`$ と $`K_U`$ の固有基底での対角成分は、平均二乗でそれぞれ $`v_U(\lambda_i)`$ と $`k_U(\lambda_i)`$ に近づく。ここで $`\cos\theta=1-e^{-\lambda_i}/2`$。
区間外を戻してよい理由を明記する。全域で $`q_i,\bar q_i\ge1/4`$、試行上界 $`q_i,\bar q_i\le(\lambda_i)_++3`$ と (3) の端点評価から $`|\varepsilon_i|=O(\log m/m)`$ である。diagonal.md (8) により $`b_i`$ は有界で、各対角成分は $`O(1+(\lambda_i)_+)`$。上端には §2 の高次モーメントを使い、下端近くは経験分布の弱収束と極限分布の無原子性を使えばよい。

## 4　固有基底の非対角成分

Z_bounds.md の記号で $U=A$ のとき $`H_i=p_i/x_i`$、 $`U=B/R_m`$ のとき $`H_i=l_i/(\sqrt{R_m}x_i)`$ とする。 $`x_i`$ は偶なら全 1 ベクトル、奇なら調和数差ベクトルの固有基底成分である。 $`h_i=x_i H_i`$ と置く。 $`Z_U=K_U+K_U^{\mathsf T}`$ とする。異なる符号では $`Z_U,K_U,[X,U]`$ は全てゼロ。同符号で $`i\ne j,\ \Delta=\lambda_i-\lambda_j`$ とすると

$$
 (K_U)_{ij}=\frac{H_j}{H_i+H_j}(Z_U)_{ij},\qquad
 |(Z_U)_{ij}|=\frac{2x_ix_j|H_i^2-H_j^2|}{|\Delta|},\qquad
 |[X,U]_{ij}|=\frac{2x_ix_j(H_i-H_j)^2}{\Delta^2}.             \tag{7}
$$

前二式は Z_bounds.md §2 の部分分数分解による。最後の式も確認する。固有基底で $`U_{ik}=2h_i h_k/(\lambda_i-\lambda_k)`$（反転符号が異なる場合）であり、

$$
 \sum_k\frac{w_{ik}h_k}{\lambda_j-\lambda_k}
 =-\frac{(wh)_i}{\Delta}
  +\frac{x_i(Gh)_j/x_j-(Gh)_i}{\Delta^2}.
$$

これは $`1/[y^2(y-\Delta)]=-1/(\Delta y^2)+(1/(y-\Delta)-1/y)/\Delta^2`$ による。これを $`[X,U]_{ij}`$ の二つの和に用いる。 $h=p$ のとき $`wp=(m-1)p/2,\ Gp=u-p`$ より負号で (7) が得られる。 $`h=l/\sqrt{R_m}`$ のとき $`wl=(m+1)l/2-u,\ Gl=(C-H_m I)u-\eta+l`$ を用いれば、 $u$ 由来の $`\Delta^{-1}`$ の項が打ち消し合い、正号で (7) が得られる。ここで $`u,\eta`$ はそれぞれ全 1 と調和数差ベクトルの固有基底成分である。

同符号内の $`H_i`$ の対数勾配の上界 1 は Z_bounds.md §2.1 による。従って $`|[X,U]_{ij}|\le |(Z_U)_{ij}|/2`$。
$`B_*=(\log m)/4`$ とし、 $`|\Delta|\le B_*`$ の成分には $`|(Z_U)_{ij}|\le4h_i h_j \sinh(|\Delta|)/|\Delta|`$ を使う。二乗和は $`\sum h_i^2=1`$ より $`O(e^{2B_*})=o(m)`$。
$`|\Delta|>B_*`$ の成分には (7) の第二式から大きい方の $`H_j`$ を用いて $`|(Z_U)_{ij}|\le 2x_i h_j H_j/B_*`$ とできる。Z_bounds.md (7) により $`\max H_j^2=O(\log m)`$。実際 $`z(1+|\log z|)`$ と $`\sqrt z(1+|\log z|)`$ は $`0<z\le4`$ で有界である。 $`\sum x_i^2=O(m)`$ と合わせ、この部分の両順序での二乗和も $`O(m/\log m)=o(m)`$。

§3 の対角成分の結果と (5) を合わせれば (3) が従う。 $`K_U`$ のトレースは $m-1$ または $`m+1`$、 $`[X,U]`$ のトレースはゼロなので平均の主張も出る。

## 5　端の切り取り

$F$ と $`T_m(g)`$ は正規化したフロベニウスノルムの意味で漸近的に可換である。有限帯幅なら各成分の違いが $O(1/m)$ で、一般の $`g\in L^2`$ には三角多項式の稠密性を使う。さらに連続関数 $u$ に対して

$$
 \lim_m\frac1m\|u(F)T_m(g)\|_F^2=
 \int_0^1|u(s)|^2\,ds\,\|g\|_2^2 .                           \tag{8}
$$

各対角線ごとにリーマン和を取ればよい。

taper.md の係数を $`\alpha_m`$ と書くと $`\alpha_m\to\alpha`$ である。従って同メモのテプリッツ行列は (2) の $S$ に、 $`[X,W]`$ は $`V_U`$ に漸近する。taper.md (1) と (3) の行列近似、漸近的な可換性から、(4) の内側のブロックでの結論を得る。勾配の項には $`[X,T]=F[X,W]F`$ を用いた。

外側の漏れが $`o(1/\sqrt m)`$ であることを示す。taper.md (2) の最初の項と両添字が $m$ を超える部分は既にこの大きさである。第二項には同メモの $`\delta`$ のノルムが $o(1)$ であることを使う。実際、Z_bounds.md §4 で $`1/D_b\le1/M_b`$、 $`M_b`$ は $`zW_b`$ の最小行和で、任意の $`z\ge\epsilon>0`$ では $`M_b\to\infty`$ が一様に成り立つ。これは $`zW_j\ge1/j-2/[zj(j^2-1)]`$（ $`j\ge3`$）を足せばよい。従って奇モードについて $`4H_i^2`$ の上界に現れる $`d_-`$ をこの $`1/M_b`$ に替えれば、 $`z\ge\epsilon`$ の範囲で一様に $`H_i\to0`$。 $`z<\epsilon`$ では従来の $`d_-=1/\sqrt z`$ と $`\sqrt z(1+|\log z|)\to0`$ を使う。よって奇モードで $`\max H_i=o(1)`$。 $`\delta`$ の固有基底成分の絶対値は奇モードで $`2h_i H_i`$、偶ではゼロなので結論を得る。

最後に taper.md (2) の第三項を $`[X,W]`$ に作用する線形写像とみなす。taper.md (3) よりその作用素ノルムは反転不変な行列に対し $`O(1/m)`$。従って $`[X,W]\sim V_U`$ を用い、 $`V_U`$ を偶実三角多項式で近似して、有限帯幅行列で確かめれば十分である。帯幅が固定なら、 $`|k-i|`$ が有界な範囲だけで和を取り、 $`q/(j-k)\le1`$ を使えば第三項の各成分は $`O(1/(L(q+r)))`$。二乗和は $`O(\log m/m^2)=o(1/m)`$ である。これで (4) が証明された。

## 6　対角補正と両端の合算

$`D_U`$ は平均ゼロなので (4) から $`\|\operatorname{diag}\mathcal R\|_2=o(m^{-1/2})`$。
taper.md §4 の対角の累積和は $`k<m`$ ではコーシー・シュワルツにより一様に $`o(1)`$、 $`k\ge m`$ では既に $`O(1/k)`$。よって累積和の 2 ノルムは $`o(\sqrt m)`$。対角補正 $Y$ による項は $`[C_n,Y]`$ が $`o(1/\sqrt m)`$、 $`[X_n,Y]`$ が $`o(\sqrt m)`$ であり、(4) の極限に寄与しない。右端からの累積和は総和 $O(1/n)$ による定数列分を含むが、2 ノルムへの寄与は $`O(1/\sqrt n)`$ だけである。

片側の $`a^0`$ 項と $`a^1`$ 項について、対応するノルムを $`\sqrt m`$ 倍または $`\sqrt m`$ で割った極限は、それぞれ (8) によって $`2\|D_U\|_2/\sqrt3,\ \|V_U\|_2/\sqrt5`$。
左右を合わせて $`2m\le n`$ なら主な二ブロックの支えは交わらない。従って左右合算後の極限は

$$
 \boxed{\quad \sqrt{8/3}\,\|D_U\|_2,\qquad
                  \sqrt{2/5}\,\|V_U\|_2. \quad}              \tag{9}
$$

$U$ の線形結合を取る場合は、ノルムの内側で $`D_U,V_U`$ に同じ線形結合を施す。

偶の流れでは (9) の第 1 項に加えて既報 finite.md (5) の追加項がある。そこでの $`Q^{(0)}`$ の非対角係数を使うと

$$
 Q^{(0)}\sim \big(2S-2-\alpha(\lambda^2-2R_\infty)\big)/\alpha .
$$

実際、 $`\lambda^2`$ の第 $`j>0`$ 係数は $`4H_{j-1}/j+2/j^2`$ であり、(2) と照合できる。既報の $U,U'$ と $`\mathcal Dc`$ の項は $`O((1+\log n)/n)`$、勾配の項のうち $c$ の寄与は $`O(1/\sqrt n)`$ なので、この節の規格化ではゼロに収束する。従って $`m/n\to r`$ のとき偶の $`a^0`$ 項に対する追加ノルムの上界は
$`\sqrt r\,\|2S-2-\alpha(\lambda^2-2R_\infty)\|_2`$ である。偶の流れの両端では $`a^0`$ 項は $`-\mathcal R`$ とその反転の和であるため、追加項との内積を使うなら (4),(8) から符号も含めて算出できる。
