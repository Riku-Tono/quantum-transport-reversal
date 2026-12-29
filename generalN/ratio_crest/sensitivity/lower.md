# 一般結合での指数微分と下限の引き上げ

[English](lower.en.md) · **日本語**

$b_0=47/207,\ b_1=0.2271$ とする。 $F(1)=1$ に規格化し、 $F=F_b=\exp(b\ell)$ と書く。 $0<x<y\le1$ で
$0\le\ell(x)-\ell(y)\le\log(y/x)$、 $\ell(1)=0$ を満たす任意の $\ell$ を固定する。以下で

$$
 \frac{d}{db}H[F_b]\ge-268.754,\qquad b_0\le b\le b_1
$$

を示す。各指数で全許容形を覆っているため、[連続最小値の余裕](../positive/README.md) §6 を用いると

$$
 m_\infty(b)\ge\frac{19}{9000}-268.754(b-b_0).
$$

従って [一般結合の臨界指数](../upper/critical.md) と [全サイズの定理](../upper/cutoff.md) について

$$
 \boxed{b_{\rm sup}=b_\infty>\frac{47}{207}+\frac{19}{9000\cdot269}
 =\frac{4214479}{18561000}>0.2270609880933139.}
$$

## 1　微分のうち符号が決まる項

[変分式](../../ratio_wave/variation/README.md) §2 の $P=F^2,\ A=\int P,\ G,T,I,E,e,W,R$ を使う。 $d=|x-y|,\ \Delta v=v(x)-v(y)$ とおき、対称核 $K(x,y)$ のラプラシアンを $L_K v(x)=\int K(x,y)\Delta v\,dy$ とする。 $L=L_{P(d)},\ Q(f,g)=\langle f,L_Wg\rangle$ とする。平均ゼロで $Lz=P-A$ を解くと

$$
 H=\tfrac12\int F(x)F(1-x)\,dx+\int T(z-z(1))+\langle e,2z-Rz\rangle-Q(z,z).
$$

以下 $s_0=2b_0,\ s=2b_1,\ a=1-s,\ r=1-2s,\ q=1-b_1,\ t=s/a,\ c=17/4$ を固定する。 $X=-\log x$ とすると $\ell\le X$、 $x^{-s}(1+X)$ は二乗可積分。 $P$ は $L^2$、 $L$ は作用素ノルムで微分できる。実際、距離核の $L^1$ ノルムの4倍がラプラシアンの作用素ノルムを抑える。平均ゼロ上で $L\ge 1$ であり、逆の微分と端点の行から $z,z(1)$ を微分できる。他の積分でも微分による各因子の対数は少し大きい指数 $b_1<\tilde b<1/4$ の冪で抑えられる。

$$
 U=(2\ell-c)P,\quad \mathcal{K}=L_{U(d)},\quad
 Lu=U-\int U,\quad Lw=\mathcal{K}z,\quad \int u=\int w=0 .
$$

$\dot P=cP+U$ より $\dot z=u-w$ である。 $\ell$ について $U$ の導関数は $2P(1+b(2\ell-c))>0$ なので $P,U$ はともに $x$ について非増加。従って $z,u$ も非増加となる。実際、右端標本の段階関数では [隣接差の逆の非負性](../../general_coupling/ratio/README.md) が使え、右辺の $L^2$ 収束と [格子作用素の収束](../upper/transfer.md) §2 で極限へ移る。端点の値は方程式による連続代表を使う。これは $P(d)$ の行が $x$ について $L^2$ 連続であることから従う。

$z$ 固定での最初の三項の微分は非負である。実際 $\dot F,\dot T,\dot E\ge0$ かつ $2z-Rz$ は非増加、 $\langle e,j\rangle=\int_{x<y} E\Delta j$ である。 $u$ による一次形式の変化も同様に非負。さらに [行の末尾和](../caprow/README.md) §1 より

$$
 Q(z,u)\le0.605\langle z,Lu\rangle .
$$

指数 $0.23$ の条件はここで満たされ、各格子行で $\Delta z\,\Delta u$ は距離に関して非負かつ非減少なので同じ定数が使える。負の第二項を捨てて得た上界を格子の $Q$ に使い、[核と解の収束](../upper/transfer.md) §§2–3 で極限を取る。以上から、 $\dot Q$ を核だけの微分として

$$
 -\dot H\le 2\cdot0.605\langle z,Lu\rangle+
 |\dot Q(z,z)|+2|Q(z,w)|+
 (\|T\|_2+3\|e\|_2)\|w\|_2-Iw(1).
 \tag{1}
$$

## 2　区間平均を引いて混合エネルギーを抑える

$Jf(x)=f(x)-x^{-1}\int_0^x f$ とする。 $x$ に二つの区間平均を掛けたものを微分して積分すると
$\langle Jf,Jg\rangle=\langle f,g\rangle-\int f\int g$ を得る。原点での境界項は Cauchy–Schwarz により消える。核 $P(\max(x,y))$ のラプラシアンを $L_0$、行和を $m_0=xP(x)+\int_x^1 P$ とすると

$$
 J L_0 f=m_0 Jf .
$$

実際、区間 $(0,x)$ 内部の対は区間平均を取ると相殺し、外部の点 $y>x$ の重みは区間内で一定である。

$L_0 v=P-A,\ \int v=0$ とする。 $Jv=JP/m_0\le0$ である。また
$L_0 v=m_0 v-P(x)\int_0^x v-\int_x^1 Pv$ より $v$ は局所絶対連続で、 $m_0 v'=P'(1-xJv)\le0$。 $h=P,U$ に応じて $y=z,u$ とすれば $v,y$ は非増加で、二つの核の大小から

$$
 \langle z,Ly\rangle=\langle v,L_0y\rangle
 \le\langle v,Ly\rangle
 =\int\frac{JP\,Jh}{m_0}.
 \tag{2}
$$

比制約から $0\le-JP\le tP,\ A-m_0\le t xP$。
$m_0\ge P(x)[x+x^s(1-x^a)/a]\ge x^sP(x)$ なので $A/m_0\le1+t x^a$。
また $D=2/(s_0(1-s_0))-c>0$ とすると
$0\le-JU\le tP(2X+D)$。実際、 $0<y<x$ で $\ell(y)-\ell(x)$ を $\log(x/y)$ に置き換えると $U(y)$ は増加する。 $\sigma=2b$ としてこの上界を平均すると

$$
 -JU\le P(x)\frac{\sigma}{1-\sigma}
 \left(2\ell(x)+\frac2{\sigma(1-\sigma)}-c\right)
 \le tP(x)(2X+D).
$$

密度 $P/A$ の $a x^{-s}$ に対する比は非減少なので、非増加な関数の平均は後者の方が大きい。これは両密度の差の符号が高々一度変わることから分かる。 $x^{-s}(1+t x^a)$ は $t(a-s)<s$ より非増加である。(2) の右辺の $P^2/A$ を $(P/A)x^{-s}$ で抑えてこの比較を使うと

$$
 \begin{aligned}
 \|z\|_2^2\le\|z\|_L^2:=\langle z,Lz\rangle
 &\le Z^2=t^2 a\left(\frac1r+\frac t{r+a}\right),\\
 \langle z,Lu\rangle&\le M=t^2 a\left[
 \frac2{r^2}+\frac D r+t\left(\frac2{(r+a)^2}+\frac D{r+a}\right)\right].
 \end{aligned}
$$

同じ比較を $P/A$ 自身と $a x^{-s}$ に順に適用すれば
$\int(P/A)^2\le a^2/r$ なので $\|P-A\|_2/A\le k=s/\sqrt r$。

## 3　核の微分と端点

$-c\le U(d)\le\rho(d)=d^{-s}(-2\log d-c)_+$。 $\rho$ は非増加かつ凸で、 $d_0=\exp(-c/2)$ 以上ではゼロ。このため $\rho(|x-y|)$ の積分作用素は半正定値である。実際、 $\rho$ は分布微分 $\rho''$ に関して $(p-d)_+$ を積分したものになる。 $(p-|x-y|)_+$ は長さ $p$ の区間の指示関数を $x,y$ だけずらした内積である。積分の交換には $\rho\in L^1$ と $2|f(x)f(y)|\le f(x)^2+f(y)^2$ を使える。

$$
 J_0=\int_0^1\rho(d)\,dd=\frac2{a^2}e^{-ac/2},\qquad 2J_0<c.
$$

従って $-c\,\mathrm{Id}\le\mathcal{K}\le L_{\rho(d)}\le2J_0\,\mathrm{Id}$。最後は行和の上界である。これで
$\|w\|_2\le\|w\|_L\le cZ=:W_0$ が従う。

端点の方程式から $z(1)\ge-1-kZ$ である。単調性と平均ゼロから $z(1-d)\le Z\sqrt{d/(1-d)}$。実際、左の区間の平均を取って、指示関数からその平均を引き Cauchy–Schwarz を使えばよい。 $(\mathcal{K}z)(1)$ の負の寄与は $U>0$ の範囲だけなので

$$
 -w(1)=-\frac{(\mathcal{K}z)(1)+\langle RP,w\rangle}{A}
 \le kW_0+W_1,\qquad
 W_1=J_0\left(1+kZ+Z\sqrt{\frac{d_0}{1-d_0}}\right).
$$

## 4　積分の上界

$G(d,p)\le[p(p+d)]^q/q$ は冪の原始関数による。 $V=1/q-q/(q+1)$ とする。
$T(1-d)\le d^{-b_1}(1-d)^q/q$ と $(1-d)^q\le1-qd,\ (1-d)^{2q}\le1-d$ から

$$
 I\le I_0=V/q,\qquad
 \|T\|_2\le T_0=\frac1q\sqrt{1/a-1/(a+1)},\qquad
 \|e\|_2\le E_0=V/\sqrt a.
$$

最後は $e(x)/F(x)=\int(y-x)F(d)F(y)\,dy$ の正側を $\int y^{q-b_1}\,dy=1/(a+1)<V$、負側の絶対値を $\int(1-y)^q y^{-b_1}dy\le V$ で抑えた。

任意の非負非増加な関数 $\kappa$ について

$$
 \int_{x<y}\kappa(d)(\Delta z)^2\,dx\,dy
 \le 2Z^2\int_0^1\kappa(d)(1-d)\,dd .
$$

実際、 $x=(1-d)v,\ y=d+(1-d)v$ とすると固定した $0<v<1$ で $(\Delta z)^2$ は $d$ について非減少である。密度 $2(1-d)$ に対する逆向きの積分平均の比較と $\int_{x<y}(\Delta z)^2=\|z\|_2^2$ を使った。

$|W|\le F(d)(1-d)^q/q$ なので Cauchy–Schwarz と上式から

$$
 |Q(z,w)|\le
 \left(\int_{x<y}\frac{W^2}{P(d)}(\Delta z)^2\right)^{1/2}
 \|w\|_L\le Q_z W_0,\qquad Q_z=\frac{Z}{q\sqrt{1+q}} .
$$

$W$ の二つの $G$ の差は単一区間の積分である。核の微分の絶対値は区間を $[0,1-d]$ に広げ、各対数と各因子を純べきの場合で抑える。原始関数の指数微分により

$$
 |\dot W|\le \frac{d^{-b_1}(1-d)^q}{q}
 \big[-\log d-\log(1-d)+1/q\big].
$$

右辺は非増加である。特に $(1-d)^q[-\log(1-d)+1/q]$ は非増加である。上の積分平均の比較に続いて $-\log(1-d)\le d/(1-d)$ と $(1-d)^q\le 1-qd$ を使うと

$$
 \begin{aligned}
 |\dot Q(z,z)|&\le Q_d=\frac{2Z^2}{q}\int_0^1
 d^{q-1}(1-qd)\left[(1-d)(-\log d+1/q)+d\right]\,dd .
 \end{aligned}
$$

以上を (1) に代入すると

$$
 -\dot H\le 2\cdot0.605M+Q_d+
 (T_0+3E_0+I_0 k+2Q_z)W_0+I_0W_1<268.754 .
$$

[検算](lower.py) では有理数演算を使い、平方根は整数平方根で上へ丸め、 $\exp(-x)$ は $\exp(x)$ の29次までの和の逆数で抑えた。 $Q_d$ は $\int_0^1 d^{p-1}(-\log d)\,dd=1/p^2$ による。[計算記録](lower.txt) の小数は表示用である。

~~~sh
python -B generalN/ratio_crest/sensitivity/lower.py
~~~

## 5　同じ余裕を全有限サイズへ移す

$b_0\le b\le 4214479/18561000$ とする。 $\tau=f(1)/f(n)\le180$ なら [振幅比の定理](../cap/README.md) で $H_n>1/1000$。 $\tau\ge180$ なら [べき乗延長](../upper/cutoff.md) で $H_n>H[F]\ge m_\infty(b)$。従ってこの範囲の全ての $n\ge2$ と許容結合に対して

$$
 H_n>\min\left(\frac1{1000},\,\frac{19}{9000}-268.754(b-b_0)\right).
$$

特に $b\le b_0+1/(900\cdot269)=0.22705727062119\ldots$ まで $H_n>1/1000$ が保たれ、 $b=4214479/18561000$ でも $H_n>1.93\cdot10^{-6}$ である。
