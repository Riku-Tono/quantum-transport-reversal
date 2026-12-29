# 右端の一定区間は少なくとも 0.002

[English](tail.en.md) · **日本語**

$0\le b\le0.230$、 $F\in\mathcal A_b$ とする。 $F(1)=1$ である。 $H=H[F]$ とし [主方程式・随伴方程式](../../ratio_wave/variation/README.md) の記号を使う。以下では全ての形で

$$
 \boxed{\begin{aligned}
 \frac{2I}A-B&\ge\frac{867}{3850},\\
 S_F(x)&>3H+\frac2{385}\qquad(499/500\le x<1)
 \end{aligned}} \tag{1}
$$

を示す。従って $H\ge0$ の全ての一階停留点は $0.998$ から右で定数であり、連続性からその左の一部でも定数になる。 $H\ge-2/1155$ でもよい。

**負の形も含む判定範囲の縮小。** $c=499/500,\ \tau=\int_c^1\alpha(r)dr/r=\log F(c)$ とし、 $(c,1)$ の指数を一斉に $(1-\theta)$ 倍した形を $F_\theta$ とする。 $F^0=F_1$ はこの部分だけを一定にした形である。指数変分と (1) より

$$
 \frac{d}{d\theta}H[F_\theta]\le-\tau(3H[F_\theta]+2/385),\qquad
 \boxed{H[F^0]+\frac2{1155}\le e^{-3\tau}\left(H[F]+\frac2{1155}\right)} .
$$

したがって $H[F]\le0$ なら $H[F^0]\le0$ で、 $\tau>0$ なら $H[F^0]<0$ となる。元の値が大きく負でも、この操作は符号判定に使える。[原点からの修正](README.md) (2) も併用すれば、指数 $b_{\ast}$ で一折れ点に勝つ形または同率の別の形があるかどうかは、 $(0,2^{-22})$ で指数を $b_{\ast}$、 $(0.998,1)$ で $0$ に固定して判定すれば十分である。これで一折れ点そのものに変わる同率の別の形はない。どちらかの区間で変更があれば、最終値は厳密に負になるからである。

## 1　三重積と出口の比較

$C=\int_0^1 F$ と置く。 $B\ge C-1/2$ は $(F(v)-1)(F(1-v)-1)\ge0$ を積分すればよい。さらに

$$
 I\ge B+(C-1)/2 . \tag{2}
$$

実際 [三角形での入替え](../../ratio_wave/global.md) §2 より

$$
 I=\frac32\int_0^1 w^2\int_0^1 F(w)F(wv)F(w(1-v))\,dv\,dw.
$$

三因子を順に $1,F(v),F(1-v)$ に下げるとき、積の減少は各因子の減少の和以上になる。従って $I-B$ は

$$
 \frac32\int_0^1 w^2\left(F(w)-1+\frac2w\int_0^w F(y)dy-2C\right)dw
 =\frac{C-1}2
$$

以上となる。

$s=0.46,\ a=1-s=0.54,\ q=1-s/2=0.77$。 $P=F^2$ とすると $u=P/A$ と $v=a x^{-s}$ は積分 $1$ の非増加な密度であり、 $u/v$ は非減少である。従って $(u-v)/(\sqrt u+\sqrt v)$ の積分は非負である。実際、差が負から正に変わる点での分母の逆数を引いても積分は変わらず、各点で非負になる。よって $C\ge\sqrt{a A}/q$ となり

$$
 2I/A-B\ge (2/A-1)(C-1/2)+(C-1)/A
 \ge \frac{\sqrt a}{q}\left(\frac3{\sqrt A}-\sqrt A\right)+\frac12-\frac2A .
$$

右辺の微分に $A^2$ を掛けると非増加だから、 $1\le A\le1/a$ での最小は端点にある。小さい方は $A=1/a$ での $867/3850$ である。

## 2　右端近くの主解と随伴解

$0<h=1-x\le1/500$ とする。[前巻の区間平均評価](../../ratio_crest/sensitivity/lower.md) §2 および [今回の反射積の評価](../slope/README.md) §§3–4 を $s=0.46$ で使う。これらのうち $z$、 $P$、 $T,e$、 $Q(z,w)$ の評価は $b$ の上界だけを使い、 $Q(z,w)$ の $w$ は任意の平均ゼロ関数でよい。すると

$$
 \begin{aligned}
 \|z\|_L\le2.332,\qquad \|P\|_2/A\le a/\sqrt{1-2s}<1.91,\qquad
 \|T-(I/A)RP+2e-Re\|_2&<2.025+3\cdot0.738,\\
 |Q(z,w)|&<1.900\|w\|_L \quad (w\ne0).
 \end{aligned}
$$

随伴方程式を $\lambda$ で積分して $\|\lambda\|_2\le\|\lambda\|_L\le8.04$。 $Z=z-z(1)$ は非負非増加、 $1-A\le z(1)\le0$ より $\|Z\|_2^2=\|z\|_2^2+z(1)^2<2.5^2$、特に $Z(y)\le2.5/\sqrt y$。次の上界も使う。

$$
 P(x)\le1.01,\qquad F(1-2h)\le1.01,\qquad
 \int_0^h F\le h^q/q<\min(0.011,0.243\sqrt h),\qquad
 \int_0^h P<0.065,\qquad \sqrt h<0.045.
$$

$K_x(y)=P(|x-y|),\ m=\int K_x$ とすれば $A\le m\le A+0.065\le1.92$。感度密度で $\lambda$ を含む二項をまとめるため、 $0<y<h$ の $g(y)=z(y)-z(y+x)$ を他ではゼロに延長する。 $\|g\|_2\le\|z\|_2+(A-1)\sqrt h<2.38$ である。

$$
 \begin{aligned}
 \lambda(x)-\int_0^{h}\Delta_x z\,\Delta_x\lambda
 &=\frac{T(x)+2e(x)-e(h)-2L_Wz(x)-(I/A)P(h)}m+\langle k,\lambda\rangle,\\
 k(y)&=K_x(y)/m-1-g(y)+g(y-x).
 \end{aligned}
$$

$\int\lambda=0$ を用いた。 $g\ge0$ と $g(\cdot-x)$ の台で $\|K_x/m\|_2\le1.91$ であることから

$$
 \|k\|_2^2\le 2a^2/(1-2s)-1+2\cdot2.38^2+2\cdot1.91\cdot2.38<5.18^2.
$$

$W(x,y)$ は $x+y<1$ で正、 $x+y>1$ で負なので、 $L_W z(x)$ の負の寄与は $y<h$ と $y>x$ のみである。 $|W|\le1.3F(|x-y|)$、 $Z(x)<2.51$ より

$$
 -L_Wz(x)\le1.3(1.01\sqrt h\,\|Z\|_2+0.011\cdot2.51)<0.19.
$$

$T(x)\le1.3 F(h)$、また $e(x)\le-0.49,\ e(h)\ge0.49 F(h)$。最後の二式では $e/F$ の望ましい側の絶対値は $x^2/2$ 以上、反対側は [正側と負側の積分](../slope/README.md) §3 から $h$ 以下である。

従って $I/A\ge0.27$ を使うと、密度の先頭項と随伴解の右辺の一部は

$$
 \begin{aligned}
 &F(x)F(h)+\frac{2P(x)}m(T(x)+2e(x)-e(h)-(I/A)P(h))\\
 &\quad\le\frac{P(x)}m\left((m+1.62)F(h)-0.54 F(h)^2-1.96\right)
 \le\frac{1.01}m\left(\frac{(m+1.62)^2}{2.16}-1.96\right)<2.1 .
 \end{aligned}
$$

最後の上界は $1\le m\le1.92$ で増加する。

## 3　三方向の積分と端点の負の項の相殺

[直接変分の式](README.md) §4 と同じ $\mathcal J(d,t),\ w=d+t,\ Y=2Z-RZ$ を用いる。 $|R_0|\le\|Z\|_2^2<6.25$、 $Y(t)-Y(w)\le2Z(t)+Z(1-w)$ である。以下では外側の $F(x)$ を含めて評価する。

* $d=x$ では $t<h$ で、 $Z(1-d)\le2.5/\sqrt h$ が掛かる。 $2t+d\le1.01$、 $F(w)\le1.01$ を用いると、積分の上界は
$1.01^3(0.243\cdot2.5+6.25\cdot0.011+0.255\cdot7.5)<2.7$。最後は $\|F\|_{L^2(0,h)}<0.255$ による。
* $t=x$ では $d<h$ で、 $Z(1-d), Z(t)\le2.51$。同様に $1.01^2[2(2.51+6.25)0.011+h(2\cdot2.51\cdot0.011+0.255\cdot2.5)]<0.2$。
* $w=x$ では固定された $Z(1-w)=Z(h)$ が掛かる項を分ける。その係数は

$$
 F(x)\int_0^x d F(d)F(x-d)\,dd
 =\frac{x^2}2F(x)\int_0^1 F(xv)F(x(1-v))dv\le x^{2-3b} B\le B .
$$

従って [密度公式](../../ratio_crest/sensitivity/README.md) の $-2P(x)(I/A)Z(h)$ と足したものは非正である。

最後の方向の残りを抑える。 $t=x-d$ で $Z(1-d)\le Z(t)$、 $(2t+d)+2d\le3$、さらに

$$
 \int_0^x P(d)P(x-d)\,dd\le
 2(x/2)^{-s}\int_0^{x/2} d^{-s}\,dd\le 2/a<1.93^2 .
$$

$-R_0(d,t)\le\int_t^{t+h} Z(y)^2dy$ の項は積分を入れ替えると、各 $y$ での $t$ の範囲の長さが $h$ 以下になる。従ってこの方向の残りは

$$
 1.01\cdot1.93\left(3\cdot2.5+2\sqrt h\cdot6.25\right)<16 .
$$

以上を合計し、[前巻の行評価](../../ratio_crest/caprow/README.md) による $I/A\le0.605$ を用いると

$$
 D_F(x)\le2\cdot1.01(5.18\cdot8.04+2\cdot0.19+0.605)+2.1+2.7+0.2+16<110 .
$$

[端点の恒等式](../../ratio_wave/global.md) $S_F(1-)=3H+2I/A-B$ と (2) より

$$
 S_F(x)>3H+867/3850-110/500=3H+2/385 .
$$

これで (1) が従う。[定数の検算](tail.py) は Python 標準ライブラリによる有理数演算のみで、[結果](tail.txt) を再計算する。

~~~sh
python -B generalN/ratio_peak/stationary/tail.py
~~~
