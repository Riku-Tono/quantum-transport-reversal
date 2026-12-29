# 臨界上限でも全サイズで同じ次数の正の下界が成り立つ

[English](rate.en.md) · **日本語**

$B=b_\infty=b_{\rm sup}$、 $r=1-4B$、 $n=N-1\ge2$ とする。[振幅比による二分](../upper/cutoff.md) と [振幅比180までの正値性](../cap/README.md) から、全ての $f\in\mathcal F_B$ に対し

$$
 \boxed{H_n=\frac{A_h^2 f(n)c_{n+1}[f]}{2n}>4\cdot10^{-5}\,n^{-r},\quad
 A_h=\frac1n\sum_{j=1}^n(f(j)/f(n))^2.}
$$

特に $c_{n+1}[f]>8\cdot10^{-5}(1-2B)^2 n^{4B}/f(n)$。下界の次数は [有限最小値の漸近公式](../upper/critical.md) と同じである。以下 $h=1/n,\ \tau=f(1)/f(n),\ s=2B,\ a=1-s,\ q=1-B,\ \delta=2^{-38}$ と置く。

## 1　短距離での感度を一様に抑える

$F(1)=1$ で $F\in\mathcal A_B$ の任意の連続形を考える。 $P=F^2$ とし、 $D_F(x)$ は [変分密度](README.md) (2) とする。 $0<x\le\delta$ で

$$
 \begin{aligned}
 |D_F(x)|&\le8F^4+9F^3+1010F^2+1102F,\\
 F(x)\ge50&\quad\Longrightarrow\quad D_F(x)\le-0.18 F^4 .
 \end{aligned}
 \tag{1}
$$

右辺の $F$ は $x$ での値である。

**解の上界。** [随伴方程式](../../ratio_wave/variation/README.md) と [一般形の評価](../../ratio_wave/global.md) から

$$
 1\le A<1.852,\qquad 1/2\le I\le2,\qquad
 \|z\|_2\le\|P\|_2\le1/\sqrt{0.08}<3.54,\qquad
 \|\lambda\|_2\le48 .
$$

最後は $|W|\le F(d)/q$ から絶対行和が $2^B/q^2<2$、 $U_W$ の作用素ノルムが4以下で、 $\|T\|_2,\|e\|_2\le2$ より $2+3\cdot2+2\cdot4\cdot4+2\cdot4=48$ となるためである。

$x$ と $1-x$ での距離核の行 $L^2$ ノルムは $\sqrt{(1+\delta^{0.08})/0.08}<4$。行の次数を $m$ とすると $A\le m(x)=m(1-x)\le A+2x^{0.54}<1.86$。従って

$$
 z(x)\ge(P(x)-18)/m(x),\qquad
 |z(x)|\le P(x)+16,\quad |z(1-x)|\le18,\quad |z(1)|\le17 .
$$

[転送の証明](../upper/transfer.md) §3 で $\mu=\int W(x,y)dy\ge I-20 x^q>0.499$。また $|\mu|\le2$、 $|\int W(x,y)z(y)dy|\le1.3\cdot2\cdot4=10.4$。近傍で $|T(x)|,|e(1-x)|\le2,\ |e(x)|\le1.3F(x)$。随伴の行の式より

$$
 |m\lambda|\le4P+3F+300 .
$$

$F\ge50$ のときは $-(I/A)P(1-x)$ を捨てて

$$
 m\lambda\le217+2.6F-0.998(P-18)/1.86\le-0.39P.
$$

**主項以外の寄与。** [随伴変分式](../../ratio_wave/variation/README.md) (2) の端点の密度は絶対値で $4P(18+1+17)\le160P$。 $z$ は非増加であり $z(y)-z(1)\ge0$。実際、[格子の単調性](../../general_coupling/ratio/README.md) と [格子解の収束](../upper/transfer.md) §2 から非増加な代表を持ち、主方程式で決めた代表は内点および $1$ で連続である。 $\Delta_x z(y)=z(y)-z(y+x)$ とすると

$$
 \|\Delta_x z\|_{L^2(0,1-x)}^2\le\int_0^x (z(y)-z(1))^2dy,\qquad
 \|\Delta_x z\|_2\le 3.54 x^{0.04}+33\sqrt x<1.3 .
$$

最初の式は非負の二つの値の差の二乗を二乗の差で抑えて積分すればよい。従って $\Delta_x z\Delta_x\lambda$ の項は $2P\cdot1.3\cdot96\le250P$ 以下である。

[直接変分の三方向の表示](../../ratio_surf/middle/approx.md) で $J(d,t)$ を用いる。 $w=d+t,\ Y=2z-Rz$、 $R$ は反射である。 $R_0$ の絶対値は $4\|z\|_2^2\le64$。主解の各行の式で、全域において $|z(y)|\le P(y)+20$ が使える。従って $J$ のうち $2t+d$ を含む部分は

$$
 2F(d)F(t)(101+P(1-d))
$$

以下の絶対値を持つ。実際、 $(2t+d)F(t+d)\le2$。 $d=x$ または $w=x$ で積分すると各々 $2F(x)\cdot1.3\cdot103$ 以下。 $w=x$ の場合は $F(x)$ を外に出し、残りの $2x\int_0^x F(t)F(x-t)dt\le2x A$ に $103$ を掛ければよい。 $t=x$ では $2F(x)(1.3\cdot101+6)$ 以下。三つを足して $850 F(x)$ 以下である。

残る $d(Y(t)-Y(w))$ の部分には $|Y(x)|\le2P(x)+54$、 $\|Y\|_2\le12$、 $\int F|Y|\le17$ を使う。 $d=x$ での寄与は $96x F(x)$ 以下である。実際 $\|F(t)F(t+x)\|_{L^2(dt)}\le4$。 $t=x$、 $w=x$ ではそれぞれ $F(x)(2.6P(x)+90)$ と $x^q F(x)(2.6P(x)+90)$ 以下である。ここでは順に $dF(d)\le1,\ dF(d)\le x^q$ を使った。よって $J$ 全体からの寄与は $3F^3+1100F$ 以下の絶対値となる。直接変分の先頭項は $F(x)F(1-x)\le2F$ である。

以上を主項 $2P\lambda$ と合わせると第一の上界を得る。第二の評価は $F\ge50$ で

$$
 \frac{D_F}{F^4}\le-\frac{2\cdot0.39}{1.86}
          +\frac{410}{50^2}+\frac3{50}+\frac{1102}{50^3}<-0.18
$$

による。

## 2　短距離の二つの場合

$F(\delta)\le50$ の場合、原点から $\delta$ までの振幅を $F(\delta)$ にそろえた形を $F_0$ とする。[振幅比の定理](../../ratio_wave/cap/README.md) と標本化の極限から $H[F_0]\ge1/1000$。指数を線形補間して (1) の第一式を使うと

$$
 |H[F]-H[F_0]|
 \le\delta\left(\frac{2\cdot50^4}{0.08}
        +\frac{3\cdot50^3}{0.31}+\frac{505\cdot50^2}{0.54}
        +\frac{1102\cdot50}{0.77}\right)<0.0006 .
 \tag{2}
$$

実際、途中の振幅を $V$ と書けば、対数振幅の増分と $V^k$ の積を補間変数で積分すると $(F^k-F_0^k)/k$ になる。 $F(x)\le50(\delta/x)^B$ を使った。原点の非有界方向は [漸近定理](../upper/critical.md) §3 と同様に、まず原点から離して局所指数を変えた後で極限を取ればよい。

$F(\delta)>50$ の場合は逆に $x<\delta$ で $P_{\ast}(x)=F(\delta)(\delta/x)^B$、他では $P_{\ast}=F$ と置く。ここで $P_{\ast}$ は振幅である。 $H[P_{\ast}]\ge0$ であり、補間中の振幅も $x\le\delta$ なら $50$ より大きい。従って (1) の第二式から

$$
 H[F]\ge0.045\int_0^\delta(P_{\ast}^4-F^4).
 \tag{3}
$$

## 3　離散側の余裕を足す

$\tau\le180$ なら全サイズで $H_n>10^{-3}$ が使える。 $\tau>180$ では [格子の左をべき乗で延長する定理](../upper/cutoff.md) に従い、 $F(jh)=f(j)/f(n)$ を両対数線形補間し、 $0<x<h$ は $F(x)=\tau(h/x)^B$ とする。そこでの (3) から

$$
 H_n>H[F]+7962h\tau^2,\qquad
 H_n>H[F]+0.245h\tau^4
$$

となる。実際 $0.145\cdot9-30000/180^2-24/180>0.245$。

$h\ge\delta$ なら最初の評価から $H_n>7962\delta\cdot180^2>0.0009$。また $F(\delta)\le50$ なら (2) から $H_n>0.0004$。以下 $h<\delta,\ F(\delta)>50$ とする。(3) の右辺を最初のセルに限って積分すると

$$
 H_n>\frac{0.045}r h(P_{\ast}(h)^4-\tau^4)+0.245h\tau^4
       \ge0.245hP_{\ast}(h)^4
       >0.245\cdot50^4\delta^{0.92}h^r>4\cdot10^{-5}h^r .
$$

ここで $B>0.226,\ r<0.1,\ P_{\ast}(h)\ge\tau$ を使った。これで結論を得る。


[有理数による定数の検算](rate.py) ・ [検算記録](rate.txt)

~~~sh
python -B generalN/ratio_crest/sensitivity/rate.py
~~~
