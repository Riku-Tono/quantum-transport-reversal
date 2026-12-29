# 中距離で振幅が減る効果を行の末尾和に反映する

[English](triangle.en.md) · **日本語**

$b=113/500=0.226$ または $b=31/137$ とし、 $s=2b,\ t=1-b,\ n\ge2^{24},\ h=1/n$ とする。 $a_d=f(d)/f(n)$ を $x=d/n$ で両対数線形補間し、 $0<x<h$ では一定として $a(x)$ を作る。
$k=a^2,\ k_d=a_d^2,\ Z(x)=x^s k(x)$ と置く。 $a$ は非増加、 $Z$ は非減少、 $a(1)=1$ である。

$\delta=1/1024,\ Y=17/32,\ X=5/32,\ \gamma=8/25$ とし、
$\ell\le Z(\delta),\ Z(Y)\le u$ を仮定する。 $u,\ell$ はそれぞれの指数の検査表の上端と下端である。

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\qquad
 L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\qquad
 \phi(x)=\tfrac12(x-X)_+\mathbf1_{x<Y},\qquad
 \Psi=\int_X^Y\phi(U-k).
 \end{aligned}
$$

どちらの積分も非負である。 $\Delta$ には実際の $Z(Y)$ を、 $\Psi$ には検査表の $u$ を用いる。 $U$ と比べて中距離で振幅が下がると、三つの振幅の積で表した行の正項も減少する。[前巻](../../ratio_wave/positive/triangle.md) の上界にこの効果を残す。

**末尾和の補題。** [113/500 の表](coefficients.csv) または [31/137 の表](coefficients_plus.csv) の各行 $(1000u,1000\ell,10^6 C)$ に対し $c_\triangle=C+\gamma\Delta-\Psi$ と置く。 **各行 $1\le p<n$ について、全ての始点 $1\le D\le n-p$** で

$$
 \boxed{\displaystyle
 \sum_{d=D}^{n-p} W_{p,p+d}\ \le\ c_\triangle\sum_{d=D}^{n-p}k_d .}
$$

例えば $b=0.226,\ \ell=0.800,\ u=0.880$ の行は $C=0.568380$。非負の非減少列を各項に掛けた不等式も、末尾の指示関数の非負線形結合により従う。非増加ベクトル $v$ に対し $(v_p-v_{p+d})^2$ を掛けて全行を足すと
$Q(v,v)\le c_\triangle\langle v,L_h v\rangle$
を得る。 $L_h$ は格子ラプラシアンである。

## 1　有限和から三角形の積分への移行

検査表の全行で $0.54\le C\le0.76$ かつ

$$
 \Psi\le(u-\ell)X^{-s}\frac{(Y-X)^2}4<0.04,\qquad
 \Delta\le(1-Y)(Y^{-s}-1).
$$

従って $1/2<c_\triangle<1$。以下の端の処理と離散化誤差にはこの範囲だけが必要である。

[行の定義と (2)](../../general_coupling/ratio/README.md) により $m=n-p+1$ として

$$
 \begin{aligned}
 W_{p,p+d}&=a_d[G_d(m-1-d)-G_d(p-1)],\\
 G_d(M)&=h^2\sum_{j=1}^M(2j+d)a_j a_{j+d},\\
 W_{p,p+d}/k_d&\le(m/n)^{2t}(1-d/m)^t/(t a_d).
 \end{aligned}
$$

$m<n/2$ または $d/m\ge3/4$ なら上の比は $1/2$ 未満となる。 $m\ge n/2$ で $(d-1)/m<\delta$ のときにも

$$
 a_d^2\ge k(\delta+2^{-23})\ge 0.6(\delta+2^{-23})^{-s}>4/t^2 .
$$

従って先頭のこうした項を個別に処理すれば、 $z=(D-1)/m\in[\delta,3/4]$ だけが残る。ここから $m\ge2^{23}$ とする。

$$
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\qquad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

$W$ の第2項を捨てる。 $Z$ の単調性により $a_d\le(m/n)^{-b}a(d/m)$、他の二因子にも同様に適用できる。和を $m$ で割り、右上が $(d/m,j/m)$ の幅 $1/m$ の正方形に各項を対応させる。これらは積分三角形に含まれ、共通倍率は $(m/n)^{2-3b}\le1$。振幅は右上で最小、距離因子と $x+2y$ の差は $3/m$ 以下である。積を $x^{-s}y^{-b}$ で抑えると

$$
 \frac1m\sum_{d=D}^{m-1}W_{p,p+d}
 \le\mathcal N(z)+\frac{3}{m(1-s)t}<\mathcal N(z)+8/m .
$$

他方 $k_d\ge k(d/m)$ で、左端和の先頭を引けば

$$
 \frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-k(z)/m>\mathcal D(z)-24/m .
$$

$32/2^{23}<4\cdot10^{-6}$ なので次の連続不等式で十分となる。

$$
 \mathcal N(z)-(C+\gamma\Delta-\Psi)\mathcal D(z)<-4\cdot10^{-6}.
 \tag{1}
$$

## 2　三因子の積を抑え、補正を割り当てる

$F=\sqrt{U},\ L_-=\max(1,\ell x^{-s}),\ L_+=\max(1,u x^{-s})$ とする。 $k\le U$、 $x\ge\delta$ なら $k\ge L_-$ であり $k/U\ge\ell$。三引数 $x,y,w=x+y$ で、 $q_v=k(v)/U(v)$ を $v<z$ なら $1$ に置き換える。相加相乗平均と $q^{3/2}$ の $[\ell,1]$ 上の割線から

$$
 \frac{a(x)a(y)a(w)}{F(x)F(y)F(w)}
 \le\left(\frac{q_x+q_y+q_w}{3}\right)^{3/2}
 \le1-\lambda\sum_{v=x,y,w}(1-q_v),\qquad
 \lambda=\frac{\sqrt\ell+1/(1+\sqrt\ell)}{3}.
$$

三つの差を同じ引数で積分し直すと

$$
 \mathcal N(z)\le\int_z^1\{G(x)-p_z(x)(U(x)-k(x))\}\,dx ,
$$



$$
 \begin{aligned}
 D_1(x)&=\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy,\\
 D_2(x)&=\int_z^{1-x}(2x+y)F(y)F(x+y)\,dy,\\
 D_3(x)&=\int_z^x(2x-y)F(y)F(x-y)\,dy,\\
 G(x)&=F(x)D_1(x),\qquad p_z(x)=\lambda(D_1+D_2+D_3)/F(x).
 \end{aligned}
$$

空区間の積分はゼロとする。 $D_2$ は $y$ の因子、 $D_3$ は $w$ の因子から来る。

$0\le M\le\mathcal D(z)\le M^+$ とし、 $g=\gamma M,\ p=p_z-M^+\phi$ とする。(1) の左辺は

$$
 \begin{aligned}
 &\int_0^z M^+\phi(U-L_-)_+\,dx\\
 &\quad +\int_z^1\left[G-CU+(C-p)_+(U-L_-)
 -\mathbf1_{x\ge Y}\min((p-C)_+,g)(U-L_+)_+\right]dx
 \end{aligned}
 \tag{2}
$$

以下となる。実際、 $+\Psi\mathcal D(z)$ には上界 $M^+$、 $-\gamma\Delta\mathcal D(z)$ には下界 $M$ を使う。 $x<z$ では $\Delta$ の分は捨てられるが $\Psi$ の分は残す。 $x\ge z$ では、 $\Psi$ の分を $p$ の定義に含めたので、 $p\le C$ なら $k\ge L_-$ を使う。 $p>C$ なら $x\ge Y$ で
$(p-C)(U-k)+g(k-L)\ge\min(p-C,g)(U-L_+)_+$
を使う。 $p$ が負になる場合もこの比較は有効である。

## 3　全ての積分始点を整数演算で検査する

[検査](triangle.py) でこの節だけ $N=4096$ を積分分割数とする。 $i$ 番目のセルを $[i/N,(i+1)/N]$ とする。端点 $j/N$ での $F$ の上下界を $f_j^+,f_j^-$、セル上の平均の上下界を $a_j^+,a_j^-$ と書く。平均には

$$
 F(x)=x^{-b}\min(1,\sqrt u\max(1,(x/Y)^b))
$$

の非減少な倍率の両端と、 $x^{-b}$ の積分値を使う。 $F$ は $1$ より右で $1$ に延長する。 $G$ のセル平均の上界は

$$
 I_i=\frac{a_i^+}{N^2}\sum_{j=0}^{N-1-i}(i+2j+3)a_j^+f_{i+j+2}^+.
$$

$(x+2y)F(x+y)$ は両変数で非減少だからである。実際、各滑らかな区間で $-wF'(w)/F(w)\le b<1/2$。三角形に部分的にしか含まれない最後の正方形も丸ごと足す。残る $F(x)$ は非増加なので **セルの右側の任意の部分区間上の平均** にも同じ上界を使える。

$z\in[L_0/N,H_0/N]$ に対し、以下は $D_1,D_2,D_3$ の各セル上の点ごとの下界である。

$$
 \begin{aligned}
 N^{-2}\sum_{j=0}^{N-2-i}(i+2j)a_j^-f_{i+j+2}^-,\quad
 N^{-2}\sum_{j=H_0}^{N-2-i}(2i+j)a_j^-f_{i+j+2}^-,\\
 N^{-2}\sum_{j=H_0}^{i-1}(2i-j-1)a_j^-f_{i-j+1}^- .
 \end{aligned}
$$

完全に含まれるセルだけを用い、第3式では $x-y\le(i-j+1)/N$ を使った。合計を $f_i^+$ で割り、 $\lambda$ の下界を掛けて $p_z$ の下界とする。 $M$ には $i\ge H_0$ での $L_-$ の右端和、 $M^+$ には $i\ge L_0$ での $U$ の左端和を使う。

$U_i^+,U_i^-$ を $U$ の左端上界と右端下界、 $B_i=(U_i^+-L_{-,i}^-)_+,\ A_i=(U_i^--L_{+,i}^+)_+$ とする。 $L_{\pm,i}^{\pm}$ の上下界も同じ方法で取る。 $\phi_i$ は $i<NY$ で $\tfrac12((i+1)/N-X)_+$、それ以外はゼロとする。 $v_i$ を $M^+\phi_i$ の上界とし、 $p_z$ の下界から $v_i$ を引いたものを $p_i$ とする。(2) で $x\ge z$ の被積分関数は $p,g$ に関して非増加である。従って (2) のセル平均の上界を順に

$$
 \begin{aligned}
 R_i&=v_i B_i && (x<z),\\
 T_i&=I_i-C U_i^-+(C-p_i)_+ B_i-
       \mathbf1_{i\ge NY}\min((p_i-C)_+,g)A_i && (x\ge z)
 \end{aligned}
$$

と取れる。 $i<NX$ の $R_i$ は常にゼロで、原点での $U$ の上界は使わない。
$j=L_0,\ldots,H_0$ で

$$
 N^{-1}\left(\sum_{i<j}R_i+\sum_{i\ge j}T_i\right)<-4\cdot10^{-6}
$$

を確かめる。 $z$ がセルの内部にあればそのセルの左側に $R_i$、右側に $T_i$ を使い、両端の線形補間で足りる。 $I_i$ 以外の評価は点ごとに成立し、 $I_i$ は右側部分の平均にも使えるためである。34区間が $[\delta,3/4]$ を覆う。

**丸めと格納範囲。** 有理冪の床を整数冪比較で確定し、原始関数には $10^{12}$、振幅と倍率には $10^8$、平均と端点には $D=50000$、(2) の因子には $S=10^6$ を使う。 $I_i$ は Python 整数で $S^2$ 倍へ切り上げる。 $p_z$ では三和の合計を $N^2$ で先に切り下げてから倍率を掛ける。 $M^+,\phi_i,v_i$ は $S$ 倍に切り上げる。 $F$ の端点と平均の配列はそれぞれ二乗和が $2ND^2$ 未満であることを検査する。従ってシフトした積和も Cauchy–Schwarz で同じ範囲にあり、三和の合計と途中の積和は $20N^2D^2<2^{63}$ で抑えられる。 $I_i<200,\ -1\le p_i<20,\ 0\le v_i\le1$ で、セルで使う振幅二乗は $44$ 未満。末尾と先頭を合わせた和も $1200NS^2<2^{63}$ の範囲に入る。

[別計算](check_triangle.py) は端点の冪を多倍長整数で照合し、全49個の上端で選んだセルについて、畳み込みを使わず三つの積分下界と $I_i$ の和を再計算する。(2) の最後の和は最初に全区間で $R_i$ を足し、右から $R_i$ を $T_i$ に置き換えていく。各検査表の全286行、全始点で照合する。[113/500 の検算記録](check_triangle.txt) ・ [31/137 の検算記録](check_triangle_plus.txt) を参照。

~~~sh
python -B generalN/ratio_surf/positive/triangle.py
python -B generalN/ratio_surf/positive/check_triangle.py
python -B generalN/ratio_surf/positive/triangle.py --plus
python -B generalN/ratio_surf/positive/check_triangle.py --plus
~~~

表の再生成時だけ triangle.py に --generate を追加する。
