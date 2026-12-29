# 一折れ点の臨界指数を全位置、全指数で決定する

[English](README.en.md) · **日本語**

位置を $v$、指数を $b$ とし、

$$
 F(x)=(v/\min(x,v))^b,\quad h(b,v)=H[F],\quad h(b,0)=1/2
$$

と置く。[全位置の比較](../global/README.md) は一つの指数 $b_*$ での結果である。ここでは次の一様な傾きを証明する。

$$
 \boxed{\partial_b h(b,v)<-8v\qquad
 0.228\le b\le0.230,\quad 0<v\le1.} \tag{1}
$$

従って $0.228\le b\le b_*$ で
$$
 h(b,v)\ge0.04(v-u_*)^2+8v(b_*-b).
$$
さらに $b\le0.228$ では [前巻の全形の正値性](../../ratio_peak/positive/README.md) が使える。すなわち **初めが純べきで後が定数の族で、どの位置も $b_*$ より先にゼロにならない**。$b_*$ でゼロになるのは $u_*$ だけで、そこでは (1) により負に横切る。各 $v$ の零点はこの指数区間で高々一つである。この節の証明では二つ以上の切替を含む一般形までの単調性を主張しない。

[有理数検査](check.py) ・ [出力](results.txt)

## 1　指数微分の分解

[変分の式](../../ratio_wave/variation/README.md) と [前巻の微分評価](../../ratio_peak/slope/README.md) を使う。$s=2b,\ a=1-s,\ r=1-2s,\ q=1-b,\ p=1-3b,\ K=s/a$ とし、$\ell=\max(0,\log(v/x))$ とする。$P=F^2,\ A=\int P=1+vK$。$L_j$ を核 $j(|x-y|)$ のラプラシアン、$L=L_P$ とする。平均ゼロで $Lz=P-A$、$R$ は反射、$Q(f,g)=\int_{x<y}W(x,y)\Delta f\Delta g$、$\Delta f=f(x)-f(y)$ である。$T$ は累積前の入口関数、$I=\int T$ として
$$
 H=B+\langle T,z-z(1)\rangle+\langle 2e-Re,z\rangle-Q(z,z),\quad
 B=\tfrac12\int F(x)F(1-x)\,dx.
$$

今回は定数を位置と指数に合わせる。
$$
 c=\frac{2v}{a^2 A},\qquad U=2P\ell-c(P-1),\qquad \int U=c.
$$
$bc<1$ なので $U$ は非負、非増加、凸であり $x\ge v$ でゼロ。実際 $\ell$ の非減少凸関数である。$L u=U-c,\ Lw=(L_U-c\,{\rm Id})z=:\mathcal K z$ の平均ゼロ解を取る。$\dot P=cP+U-c$ から $\dot z=u-w$。$z,u$ は非増加である。微分の正当化は [既存の $L^2$ 微分](../../ratio_crest/sensitivity/lower.md) と同じで、$b<1/4$ の開区間内で対数因子を吸収できる。ドットを重みだけの微分にも用いると
$$
 \begin{aligned}
 \dot h={}&D_{\rm dir}-\dot Q(z,z)+D_u-2Q(z,u)\\
 &-\langle T-(I/A)RP+2e-Re,w\rangle+2Q(z,w)+(I/A)(\mathcal K z)(1),\\
 D_{\rm dir}={}&\dot B+\langle \dot T,z-z(1)\rangle+\langle 2\dot e-R\dot e,z\rangle,\\
 D_u={}&\langle T,u-u(1)\rangle+\langle 2e-Re,u\rangle .
 \end{aligned} \tag{2}
$$
端点の式 $Aw(1)=(\mathcal K z)(1)+\langle RP,w\rangle$ を使った。

## 2　反射で二次項の符号をそろえる

$z_s=z+Rz$ は左半分で非増加である。実際、反射後の区間 $0<x<1/2$ の核は
$$
 k(x,y)=P(|x-y|)+P(1-x-y)
$$
となる。固定した $y$ に対し、$x<y$ で非減少、$x>y$ で非増加。後者は $x-y\le1-x-y$ と凸性による。右辺 $P+RP-2A$ は左半分で非増加である。

ここで単調性と差の評価を確認する。元の区間でも半区間でも行和 $m(x)$ は $\int_0^xP+\int_0^{1-x}P$ であり $2.6$ 以下である。ラプラシアンを $L'$ とすれば、$I_{\rm op}-L'/6$ は非増加関数を非増加に保つ。左端からの区間指示関数で、跳びの同じ側では核の上記単調性を使い、跳びをまたぐときは二つの行和の和が 6 以下であることを使う。次に階段近似で極限を取る。平均ゼロで $1\le L'\le5.2$ だから幾何級数で逆も非増加性を保つ。さらに非増加な解 $f$ と $x<y$ について
$$
 (L'f)(x)-(L'f)(y)\le\max_{x\le t\le y}m(t)\,(f(x)-f(y)).
$$
実際、指示関数の跳びが外なら左辺は非正。跳びが $t\in[x,y]$ なら左右から $t$ に寄せたときの和 $m(t)$ 以下である。非負の重ね合わせで結論を得る。原点から離れた内点では核の行の $L^2$ 連続性により連続代表を使える。

$0<x<y,\ x+y\le1$ で、反射対 $(1-y,1-x)$ の差を $\Delta^r$ と書く。$\Delta z\ge\Delta^r z\ge0$。$W$ はこの三角形で非負で反射により符号を変え、$\dot W$ も同様である。これは $G_d(1-y)-G_d(x)$ を共通範囲を消してから微分すれば分かる。従って $\dot Q(z,z)\ge0$。また $\Delta u\ge\Delta^r u$ も成立する。$U$ が凸なので $u+Ru$ に同じ半区間の証明を適用できる。よって
$$
 \Delta z\Delta u-\Delta^r z\Delta^r u
 \ge (\Delta z-\Delta^r z)\Delta u\ge0 .
$$

$\tau=10^{-3},\ d=\tau v,\ M=A+v\tau^a/a-d$ とする。$0<x<d\le y\le1-d$ に限ると、$m(t)\le M$ が $0<t\le d$ で成立する。$|P'(1-t)|\le0.5,\ |P'(t)|\ge0.456/d$ より
$$
 \Delta z-\Delta^r z\ge0.998(P(x)-P(d))/M,\qquad
 \Delta u\ge(U(x)-U(d))/M.
$$

## 3　短い側で失われない重み

$h_0=1-x$ とする。$W$ の正の第一項は距離を $h_0$ で割った原点の行の $h_0^2$ 倍以上である。実際三つの振幅が全て増える向きである。原点の行は距離 $t$ で $t^{-b}/q$ 以下。$y$ を $[d,1-d]$ に制限すると失う量は、両側で長さ $d/h_0$ 以下の区間に対応し、高々 $2d^q/q^2$。第二項は $l=y-x$ として
$$
 \int_d^{1-d} F(l)G_l(x)dy
 \le\frac{d^q}q\left(\frac{2d}a+\frac1{1+a}\right)
$$
である。$G$ の中で $F(t+l)\le F(l)$ を使った。従って
$$
 \int_d^{1-d}W(x,y)dy\ge I-4.4d^q-3.4d .
$$
ここで $I\le1.122$ を用いた。さらに
$$
 I=\tfrac32\int_0^1 y F(y)\int_0^y F(t)F(y-t)\,dt\,dy
 \ge\tfrac12+0.543v^3+0.44v(1-v^2).
$$
積分の対称性による表示である。$y\le v$ の寄与は $v^3\,{\rm B}(q,q)/(2q)$。係数は $b=0.228$ で $(1-t)^{-b}$ の最初の5項を $[0,1/2]$ に使って $1.043$ を超える。$y>v$ は積を和から1を引いた量で抑え、内側は $y+2vb/q$ 以上である。

これらから $I-4.4d^q-3.4d$ の正の下界を $I_-$ とすると、$x=d\exp(-y)$ と置いて
$$
 \frac{2Q(z,u)}v\ge
 \frac{2\cdot0.998 I_-\tau^r}{M^2}
 \left[(2\log(1/\tau)-c)(1/r-2/a+1)+2/r^2-2/a^2\right].\tag{3}
$$
積分する二つの差は共通の倍率 $\tau^{-s}$ を除くと $e^{sy}-1$ と $(2\log(1/\tau)-c)(e^{sy}-1)+2ye^{sy}$ である。


## 4　解のノルムを区間平均で抑える

$L_0$ を核 $P(\max(x,y))$ のラプラシアンとし、$Jf=f-x^{-1}\int_0^x f$ とする。[区間平均の恒等式](../../ratio_crest/sensitivity/lower.md) から、平均ゼロ上で $J$ は等長、
$$
 JL_0 f=m_0 Jf,\qquad m_0=xP(x)+\int_x^1P .
$$
$L_0^{-1}$ は非増加性を保つ。これは §2 の指示関数の議論がそのまま使える。$f=L_0^{-1}z$ も非増加なので、二つの核を対ごとに比較して
$$
 \|z\|_2^2=\langle f,L_0z\rangle\le\langle f,Lz\rangle
 =\langle z,L_0^{-1}(P-A)\rangle .
$$
従って $\|z\|_2^2\le\int (JP/m_0)^2$。$x=vy<v$ で $JP=-Ky^{-s},\ m_0=A-Kv y^a$。$1/m_0\le(1+Kv y^a)/A$ の二乗で $y^{2a}\le y^a$ を使う。$x>v$ では $JP=-Kv/x,\ m_0=1$ なので
$$
 \|z\|_2^2\le Z^2:=
 \frac{K^2v}{A^2}\left(\frac1r+\frac{2Kv+(Kv)^2}{r+a}\right)+K^2v(1-v).
$$

$U$ は凸でゼロまで減少するので、[三角核への分解](../../ratio_crest/sensitivity/lower.md) より $0\le L_U\le2c\,{\rm Id}$。従って $\|w\|_2\le\|w\|_L\le cZ$。また $(\mathcal K z)(1)\le-c z(1)\le c(A-1)$。前巻の [一次形式と反射、混合項](../../ratio_peak/slope/README.md) §§3–4 の各評価を $b_1=0.23$ で使う。一次形式のノルム上界は $4.25$ 未満となり、混合項では $\|z\|_2$ に上の $Z$ を用いる。(2) 第二行の上界は
$$
 D_w=\left(4.25+\frac{2Z}{q\sqrt{1+2q}}\right)c Z+0.605\,c(A-1).\tag{4}
$$

## 5　正の方向へ働く線形項

$Ly=g-\int g$ に対し $g$ が非増加で $g(1)=0$ とする。$Y=y-y(1)$ とすると端点の式から $Y\ge0,\ \int Y\le\int g$。さらに任意の左端区間 $(0,x)$ の積分でも $\int_0^x Y\le\int_0^x g$ が成り立つ。実際、方程式の区間積分で $P\ge1$ を使えば $\int_0^x y\le\int_0^x(g-\int g)$ である。従って非負非増加の重みを掛けても上界が成立する。$z$ には $g=P-1$、$u$ には $g=U$ を使う。

$J_1=\int xP(x)dx=1/2+v^2 b/(2-2b)$。$e(x)=F(x)\int(y-x)F(|x-y|)F(y)dy$ の正側は $F(x)J_1$ 以下。負側の絶対値は純べきで上から評価して $x^{2-3b}{\rm B}(q,1+q)<0.87$。後者には [前巻](../../ratio_peak/slope/README.md) §3 の $V$ を使う。$T$ は非減少なので積の平均の不等式により
$$
 D_u\le 2c+2J_1\int FU
 =2c+2J_1 v\{2/p^2-c(1/p-1/q)\}.\tag{5}
$$
$1.122+0.87<2$ を使い、$e$ の積分がゼロであることから $u$ は端点を引いてよい。

直接微分について $\dot B\le\int F\ell\int F\le v/q^3$ である。$\dot T$ は、三つの振幅と三つの対数をそれぞれ純べきのものに上げて評価する。その上界は
$$
 \dot T_{\rm pow}(x)=\frac{x^q(1-x)^{-b}}q \left(\frac1q-\log x-\log(1-x)\right)
$$
である。実際 $G_d$ の純べきでの原始関数は $[t(t+d)]^q/q$。上界を $x$ で微分すると、括弧から出る $-1/x$ は前の因子の対数微分の $q/x$ と括弧の $1/q$ の積で相殺できるので、上界は非減少。よって $\int\dot T(z-z(1))\le\dot I_{\rm pow}(A-1)$。
純べきで $\mathcal B={\rm B}(q,q)$、$\mathcal B'$ は $b$ による微分とすると、半分に分けた積分から
$$
 \mathcal B\le2^{2b}/q<1.8,\qquad
 \mathcal B'\le (2^{2b}/q)(2\log 2+1/q)<5 .
$$
従って純べきの $\dot I$ に上げれば $\dot I\le\mathcal B'/(2q)+\mathcal B/(2q^2)<5$。また $\dot e(x)$ の負側の絶対値は、純べきでの積分から
$$
 x^{2-3b}\{\mathcal B'/2+(3\mathcal B/2)\log(1/x)\}<3.6
$$
となる。$\dot e(x)$ の正側は、距離を $d$ として $F(x+d)\le F(d),\ \ell(x+d)\le\ell(d)$ を使えば
$$
 F(x)\{\ell(x)J_1+2v^2/(2-s)^2\}
$$
以下。したがって
$$
 D_{\rm dir}/v\le q^{-3}+5K+2J_1(p^{-2}-q^{-2})
  +4v^2(1/p-1/q)/(2-s)^2+3.6K.\tag{6}
$$

## 6　端点丸めと有限サイズ

[check.py](check.py) は有理数演算で、指数の幅 $10^{-4}$、位置の幅 $1/200$ の直積を全て検査する。各変数の上下端を非負の因子、差、分母の順に反映する。(3) では $\tau^r>0.544,\ \log(1000)>6.9,\ \tau^q<0.005,\ \tau^a<0.024$ を共通に用いる。$1/r-2/a+1$ と $2/r^2-2/a^2$ は積分表示から $b$ の増加関数。$c/v$ は $2/(a^2 A)$ として $v=0$ でも連続である。$2Q(z,u)/v$ の下界から (4)–(6) の寄与を引いた最小の保証値は **8.150162**。これで (1) が従う。

有限格子で $n=N-1\ge2$、$f(j)=\min(j,vn)^{-b}$ とする。これは規格化すると元の $F(j/n)$ である。$b\le0.228$ は既存の全形の結果による。$0.228\le b\le b_*$ で $\tau_n=f(1)/f(n)\le180$ は [振幅比の定理](../../ratio_crest/cap/README.md) による。残りでは $v>1/n$ で、$x<1/n$ において $F(x)=\tau_n(nx)^{-b}$。従って [有限側の厳密不等式](../../ratio_crest/upper/cutoff.md) §§1–3 にこの $F$ 自体を入れて $H_n>H[F]\ge0$ を得る。格子間の折れ点も含む。$v=0$ は一定列とする。同じ計算から、$0.145\cdot9-30000/180^2-24/180>0.245$ を使えば $\tau_n\ge180$ で
$$
 H_n>H[F]+0.245\,v^{4b}n^{-(1-4b)}
$$
となる。$v\le1/2$ なら $0.04(v-u_*)^2>0.001$、$v\ge1/2$ なら $v^{4b}\ge1/2$ である。他の場合の既存の下界と合わせて、$0\le b\le b_*$ でこの族の全サイズに対し
$$
 H_n>\min(0.001,\,0.12\, n^{-(1-4b)}),\qquad
 c_N[f]>0.002(1-2b)^2 n^{4b}/f(n)
$$
を得る。

上限 $b$ が $b_*$ を超えれば、指数 $\beta\in(b_*,\min(b,0.23))$、位置 $v=u_*$ を選べば (1) により $H<0$。標本列の収束から十分大きな有限サイズで負となる。[明示的な有限反例](../upper/README.md) もある。従って、指数 $0\le\beta\le b$ の一折れ点全体で測った全サイズ正値性の臨界指数は、ちょうど $b_*$ である。

再現には Python 標準ライブラリだけを用いる。

~~~sh
python -B generalN/ratio_tide/branch/check.py
~~~
