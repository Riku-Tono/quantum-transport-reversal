# 原点の比較で、切断を越えた先の減少も使う

[English](prefix.en.md) · **日本語**

[全体の判定](README.md) · [前巻の感度式](../../ratio_swell/stationary/prefix.md) · [前巻の延長定理](../../ratio_swell/stationary/window.md)

$t=2^{-10}$、$\beta=b_*$ とする。右の末尾を一定に戻し、$F(1)=1$ とする。ここでは局所指数 $0\le\alpha\le b\le\beta$、$b=.229$ または $b=\beta$ を扱う。$F(t)>4$ と仮定する。$(0,r)$ の指数だけを $\beta$ に置換した形を $F_r$、$M=F(r)$ とする。$0<r\le t$ なら $M>4$ である。

## 1　純べき部分の感度

記号は前巻の [純べき部分の変分](../../ratio_swell/stationary/prefix.md) に従う。$P=F_r^2,\ A=1+k=\int P,\ p_2=rM^2/(1-2\beta),\ e=4.4r^{.77}+3.4r$ と置く。$k\le.852,\ p_2\le r^{.54}/.54\le.052,\ e<.032$ である。前巻 (4) の二次項の下界を強める。

$x<r<y<1-r$ とする。[単調な右辺に対する解の差](../../ratio_swell/stationary/terminal.md) より
$$
 z(x)-z(y)\ \ge\ \frac{P(x)-M^2}{A+p_2}+\frac{M^2-P(y)}{2.55},
 \qquad v(x)-v(y)\ge\frac{P(x)}{A+p_2}.
$$
最初の不等式は $x$ から $r$ までの下界に $r$ から $y$ までの下界を加えたもの。後半は行和が $2^{.46}/.54<2.55$ 以下であることを使った。$v$ は $L v=P\mathbf1_{x<r}-p_2$ の平均ゼロ解である。この領域では $W\ge0$ かつ
$$
 \int_r^{1-r}W(x,y)\,dy\ge I-e,\qquad
 \int_r^{1-r}W(x,y)P(y)\,dy\le \frac{1}{.77}\int_0^1 F_r(d)^3\,dd <4.19 .
$$
後の式は $d=y-x$ として $P(y)\le P(d)$ および $W\le F_r(d)/.77$ による。よって前巻 (4) の右辺へさらに
$$
 \frac{p_2}{2.55(A+p_2)}\{M^2(I-e)-4.19\}
$$
を加えられる。$I\ge I_0=.5+.525k$ は [振幅分布による評価](../../ratio_swell/stationary/origin.md) による。$(I-e)/(A+p_2)\ge.468/1.052$、$1/(A+p_2)\le1$ なので、感度の負号を反転して $r$ で割ったとき、この追加分は
$$
 \frac{4\cdot.468}{.541\cdot2.55\cdot1.052} M^4-
 \frac{4\cdot4.19}{.54\cdot2.55}M^2\ \ge\ 1.27 M^4-12.2 M^2
$$
以上である。

元の主要項は $\Gamma=1/.0816-1/.54$ として $4\Gamma(I_0-e)M^4/(1+k+p_2)^2$ で抑える。$I$ の係数の符号は $\Gamma>(1+.852+.052)^2/(.54\cdot4^2)$ から従う。この主要項の係数は $k$ について非増加だから、$K=.852,\ A_+=1+K,\ J=.5+.525K$ を使える。$(1+x)^{-2}\ge1-2x$ により
$$
 \frac{4\Gamma(J-e)}{(A_++p_2)^2}
 \ge \frac{4\Gamma J}{A_+^2}-31\sqrt r .
$$
実際、差を $\sqrt r$ で割った上界
$4\Gamma(4.4t^{.27}+3.4\sqrt t+2J t^{.04}/(.54 A_+))/A_+^2$
は27未満である。前巻で固定していた短距離の誤差を、ここでは積分変数の関数として残す。

[前巻の延長定理](../../ratio_swell/stationary/window.md) (1) の $j$ も各 $r$ で $139\sqrt r$ とする。同式の直接項には $.16+3.65K<3.4$ を使う。以上から
$$
\begin{aligned}
 c_4&=4\Gamma J/A_+^2+1.27,\quad c_3=-3.9/.31,\quad c_1=-3.4/.77,\\
 c_2&=-[4J+4.72(.052+K(1-1/(A_++ .052)))]/.54-12.2,\\
 \frac{-S_{F_r}(r)}r&\ge G(r,M)=\sum_{j=1}^4 c_j M^j-170\sqrt r M^4 >2M^4 .
\end{aligned}
$$

## 2　指数差を積分する

$\Delta=\beta-b$ として
$$
 V(r,M)=\Delta\left[\sum_{j=1}^4\frac{c_j M^j}{1-jb}
 -\frac{170\sqrt r M^4}{1.5-4b}\right].
$$
$c_4$ だけが正で、正の項には $MV_M$ の乗数の最大値が掛かる。従って $0\le MV_M\le4\Delta c_4 M^4/(1-4b)<G(r,M)$。前巻の [積分比較](../../ratio_swell/global/gap.md) と同様に
$$
 \frac{d}{dr}(r V(r,F(r)))=
 \Delta G(r,F(r))+(b-\alpha(r))F(r)V_M(r,F(r))
 \le(\beta-\alpha(r))G(r,F(r))
$$
を積分し、[左端を戻す操作の微分](../../ratio_peak/stationary/README.md) から
$$
 H[F]-H[F_t]\ge t V(t,F(t))
$$
となる。原点での境界項は $r F(r)^4\le r^{1-4b}\to0$ により消える。

[本文](README.md) の記号で $D=\max(L,P)$ とし、ここだけ $P$ は右の指数積分を意味する。$\tanh D\le m_+$、$v=(u/t)^\beta \exp(-\operatorname{arctanh}m_+)>4$ なら $F(t)=e^{P-L}(u/t)^\beta\ge e^P v$。$V(t,M)/M^4$ は非減少なので
$$
 e^{-3P} tV(t,F(t))\ge e^P tV(t,v).
$$
これが本文の計算で使う左端の利得である。
