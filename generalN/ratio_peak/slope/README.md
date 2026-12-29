# 指数を 0.228 より右へ動かしたときの変化率

[English](README.en.md) · **日本語**

$F_b=\exp(b\ell)$ と書く。 $\ell(1)=0$、 $0\le\ell(x)-\ell(y)\le\log(y/x)$ が $0<x<y\le1$ で成り立つ任意の $\ell$ を固定する。[前巻の指数微分](../../ratio_crest/sensitivity/lower.md) の補題を使い、核、端点および反射項の評価を改良する。

$$
 \boxed{\frac{d}{db}H[F_b]>-241.127
       \qquad(0.228\le b\le0.2281).}
$$

従って $m_\infty(0.228)\ge h>0$ が得られれば

$$
 m_\infty(b)\ge h-241.127(b-0.228),\qquad
 b_{\rm sup}=b_\infty>0.228+\min\{0.0001,h/242\}.
$$

最後は右辺の指数で最小値が正であること、[零点の存在と連続性](../../ratio_wave/global.md) および [有限側との一致](../../ratio_crest/upper/cutoff.md) による。

[今回の正値証明](../positive/README.md) で $h=1/1000$ が使える。さらに以下の検算は $L<241.127$ という一様な厳密不等式を与えるので、

$$
 \boxed{b_{\rm sup}>0.228+\frac1{241127}
 =\frac{13744489}{60281750}>0.228004147192143559.}
$$

この有理数の指数でも連続最小値は $1/1000-L/241127>0$。同じ下界が有限サイズでも使えるのは、振幅比 $180$ 以下なら $H_n>1/1000$、それを超えれば $H_n>H[F]$ という上記の有限側の定理による。

## 1　微分と区間平均

定義は [前巻 §§1–2](../../ratio_crest/sensitivity/lower.md) に合わせる。

$$
 b_0=0.228,\quad b_1=0.2281,\quad s_0=2b_0,\quad s=2b_1,\quad
 a=1-s,\quad r=1-2s,\quad q=1-b_1,\quad t=s/a,\quad c=3.69.
$$

$P=F_b^2,\ A=\int P,\ U=(2\ell-c)P$ とし、距離核 $P,U$ のラプラシアンを $L,\mathcal K$ とする。 $d=|x-y|$、 $R$ は反射である。平均ゼロで

$$
 Lz=P-A,\qquad Lu=U-\int U,\qquad Lw=\mathcal K z
$$

とすると $\dot z=u-w$ である。 $b_1 c<1,\ t(a-s)<s$ なので、前巻 §§1–2 の微分・単調性と区間平均による評価が同じ証明で成り立つ。 $D=2/(s_0(1-s_0))-c$ として

$$
 \begin{aligned}
 \|z\|_2^2\le\|z\|_L^2&\le Z^2=t^2 a(1/r+t/(r+a)),\qquad
 \|P-A\|_2/A\le k=s/\sqrt r,\\
 \langle z,Lu\rangle&\le M=t^2a\left[
  2/r^2+D/r+t(2/(r+a)^2+D/(r+a))\right].
 \end{aligned}
$$

$Q(f,g)=\langle f,L_Wg\rangle$ とし、 $\dot Q$ は核だけを微分する。前巻 §1 の最後の三角不等式だけ保留して $T$ と $w(1)$ をまとめると

$$
 \begin{aligned}
 -\dot H \le{}&1.21 M+|\dot Q(z,z)|+2|Q(z,w)|\\
 &+\langle T-(I/A)RP+2e-Re,w\rangle-(I/A)(\mathcal K z)(1).
 \end{aligned}\tag{1}
$$

実際 $Aw(1)=(\mathcal K z)(1)+\langle RP,w\rangle$ である。 $1.21=2\cdot0.605$ は $Q(z,u)$ への [行の末尾和](../../ratio_crest/caprow/README.md) の適用による。

## 2　定数核を残してから上界を作る

$X=-\log d$ とする。 $U(d)$ は $\ell(d)$ の増加関数なので、定数 $c$ を加えると

$$
 0\le U(d)+c\le \rho(d)
 =c+(2X-c)d^{-s_0}+2(s-s_0)X^2d^{-s}.
$$

実際、 $\ell$ を $X$ に上げた後、 $2X-c\le0$ なら $d^{-s_0}$、正なら $d^{-s}$ を使う。二つの冪の差は $(s-s_0)X d^{-s}$ 以下である。

$\rho$ は非負、非増加かつ凸で $\rho(1)=0$。 $X$ の関数としては $2-s_0c>0$ より非減少かつ凸だからである。 $d>1$ でゼロに延長できる。[前巻 §3](../../ratio_crest/sensitivity/lower.md) の三角核への分解から、 $\rho(|x-y|)$ の積分作用素は半正定値である。行和の半分を抑える量は

$$
 R_0=\int_0^1\rho(d)\,dd
 =\frac{2}{(1-s_0)^2}-\frac{c}{1-s_0}+c+
 \frac{4(s-s_0)}{a^3}<c .
$$

従って平均ゼロ空間で

$$
 0\le\mathcal K+c\,\mathrm{Id}\le L_\rho\le2R_0\,\mathrm{Id},
 \qquad \|w\|_2\le\|w\|_L\le W_0=c Z .
$$

ここで定数核 $c$ が与える $c\,\mathrm{Id}$ を引くため、前巻の $2\int d^{-s}(2X-c)_+<c$ という条件は用いない。

$Lz(1)=1-A$ と $z$ の単調性より $z(1)\ge1-A$。また $z-z(1)$ の積分は $-z(1)$ なので

$$
 z(1-d)-z(1)\le\frac{A-1}{1-d}\le \frac t{1-d}.
$$

$(\mathcal K z)(1)$ の負の寄与は $U(d)>0$ の部分だけで、従って $d<d_0=\exp(-c/2)$ の範囲に限られる。 $I/A\le0.605$ は [行の末尾和](../../ratio_crest/caprow/README.md) の第一行で始点を最小にして連続極限を取ればよい。実際、第一行の和は分母が $A$、分子が $\int F(d)G(d,1-d)\,dd=I$ に収束し、三角形の右端和は $2d^{-b_1}t'^{-b_1}$ で支配される。ここで $t'$ は $G$ の積分変数である。従って

$$
 -(I/A)(\mathcal K z)(1)\le W_1=\frac{0.605\,Jt}{1-d_0},\qquad
 J=\int_0^1 d^{-s}(2X-c)_+\,dd=\frac2{a^2}e^{-ac/2}.
$$

## 3　一次形式と反射

$V=1/q-q/(1+q)$ とし、前巻 §4 の $I\le I_0=V/q,\ \|T\|_2\le T_0=\sqrt{1/a-1/(a+1)}/q$ を使う。 $T$ と $RP$ はどちらも非減少である。前者は [短距離の証明](../stationary/README.md) §3 を参照。従って $\langle T, RP\rangle\ge IA$ であり

$$
 \|T-(I/A)RP\|_2^2\le T_0^2+(k^2-1)I_0^2
$$

を得る。ここで $k>1$ である。

$e(x)/F(x)$ の正側は $\int_0^{1-x}d^q(x+d)^{-b_1}dd\le(1-x)^{1+a}/(1+a)$、負側の絶対値は $\int_0^x (x-y)^q y^{-b_1}dy\le Vx^{1+a}$ である。二乗は両上界の二乗和以下であるから、 $2(1+a)>3$ として

$$
 \begin{aligned}
 \|e\|_2^2 &\le E_0^2=
 \frac{6}{a(1+a)^3(2+a)(3+a)}
 +\frac{V^2}{3+2a-s},\\
 \|T-(I/A)RP+2e-Re\|_2 &\le F_0=
 \sqrt{T_0^2+(k^2-1)I_0^2}+3E_0 .
 \end{aligned}
$$

## 4　二次形式の混合項

$x<y$ のとき、 $W/F(d)$ は $G(d,1-y)-G(d,x)$ である。二つの積分の共通部分を消してから純べきに上げ、その原始関数と指数 $q$ の劣加法性を用いると

$$
 \frac{|W(x,y)|}{F(d)}
 \le\frac{|((1-x)(1-y))^q-(xy)^q|}q
 \le\frac{|1-x-y|^q}q .
$$

$K(x,y)=|1-x-y|^{2q}$ とすると各行の積分は $1/(1+2q)$ 以下である。さらに非増加で平均ゼロの $z$ では $Z_c(x)=\int_0^x z\ge0$、両端でゼロなので

$$
 \int K(x,y)z(x)z(y)dx\,dy
 =2q(2q-1)\int |1-x-y|^{2q-2}Z_c(x)Z_c(y)dx\,dy\ge0.
$$

二回の部分積分は $2q>1$ により混合微分が可積分であることから従う。従って

$$
 |Q(z,w)|\le
 \frac1q\left(\int_{x<y}K(x,y)(\Delta z)^2dx\,dy\right)^{1/2}\|w\|_L
 \le Q_z W_0,\qquad Q_z=\frac Z{q\sqrt{1+2q}} .
$$

最後に [前巻 §4](../../ratio_crest/sensitivity/lower.md) の非増加重みの評価を使うと

$$
 |\dot Q(z,z)|\le Q_d=
 \frac{2Z^2}q\int_0^1 d^{q-1}(1-qd)
 \left[(1-d)(-\log d+1/q)+d\right]\,dd .
$$

(1) の上界は

$$
 1.21 M+Q_d+(F_0+2Q_z)W_0+W_1<241.127 .
$$

[検算](check.py) では有理数演算により平方根を上に丸め、負指数の指数関数を正指数の29次部分和の逆数で上から抑えた。[検算記録](results.txt) の小数は表示用である。

~~~sh
python -B generalN/ratio_peak/slope/check.py
~~~
