# 任意の配置への明示的な局所比較半径

[English](radius.en.md) · **日本語**

[全域符号定理](README.md) の (1) に、具体的な十分条件を与える。以下は半径の大きさを最適化する議論ではない。原点の特異積分に全域で使える粗い上界を用いたため、半径は非常に小さい。

$b=\beta(u_{\ast}),\ \alpha_{\ast}=b\mathbf1_{r<u_{\ast}}$ とする。 $0\le\alpha\le b$ を任意の可測関数、 $G(x)=\exp(\int_x^1\alpha\,dr/r)$、 $d=\int_0^1|\alpha-\alpha_{\ast}|\,dr$ とする。さらに $d_w=\int_0^1|\alpha-\alpha_{\ast}|\,dr/r$ とする（無限大も許す）。このとき

$$
 \boxed{d\le10^{-510}\ \text{または}\ d_w\le10^{-19}\quad\Longrightarrow\quad H[G]\ge\tfrac12d^2 .}
 \tag{1}
$$

原点から $r_0>0$ まで指数を固定する中間域の変更では、 $d\le10^{-19}r_0$ なら後者の条件が成立する。

## 1　近くにある全ての形で感度を抑える

この節では $d\le10^{-509}$ または $d_w\le10^{-19}$ を許す。 $F(x)=\min(x,u_{\ast})^{-b},\ C=F(1)$ とし、 $F$ と $\widetilde G=CG$ を比較する。末端の値を両者で $C$ に揃えた。 $\Delta$ でこの二形の差を表す。 $\xi=10^{-490}$ とすると $x\ge\xi$ で

$$
 |\log(\widetilde G(x)/F(x))|\le \min(d/x,d_w)\le10^{-19}.
$$

$P$ は振幅の二乗。二形とも $C\le F,\widetilde G\le Cx^{-b}$ である。 $x<\xi$ における $P$ の差の $L^2$ ノルムは

$$
 1.21\,\xi^{0.04}/\sqrt{0.08}<1.1\cdot10^{-19}
$$

で、 $x\ge\xi$ では絶対値が $2.1\cdot10^{-19}F^2$ 以下である。よって $\varepsilon=10^{-18}$ に対し

$$
 \|\Delta P\|_2<\varepsilon,\quad
 \|\Delta F\|_2<\varepsilon,\quad
 |\Delta A|<\varepsilon.
$$

ここで $\Delta F=\widetilde G-F$。基準の $\|P\|_2<3.6$ は $\int F^4=C^4(1-u_{\ast}+u_{\ast}/(1-4b))$ から従う。両形で $1.8<A<1.91$。

**行と解の差。** [前巻の方程式](../../ratio_wave/variation/README.md) §2 を用いる。混同を避けるため $G(d,p)$ の積分をこの章では $K(d,p)$ と呼ぶ。 $K\le C^2/(1-b)<2$ である。長さが $1$ 以下の区間上で、 $F$ の二因子の積の差の絶対積分は $2\sqrt A\,\varepsilon$ 以下となる。ここで $\sqrt A$ には二形の最大値を取る。従って $(2t+d)\le2$ を使って $|\Delta K|<6\varepsilon$。 $F(d)$ や $P(d)$ の距離核に対する差の行の $L^2$ ノルムは $\sqrt2\varepsilon$ 以下である。これにより

$$
 \begin{aligned}
 &\|\Delta L\|\le4\varepsilon,\quad
 \|\Delta T\|_2,|\Delta I|\le11\varepsilon,\quad
 \|\Delta e\|_2\le8\varepsilon,\quad
 \|\Delta U_W\|\le32\varepsilon.
 \end{aligned}
$$

$e$ では $\int (y-x)F(|y-x|)F(y)\,dy$ 自体の絶対値は $2$ 以下、その差は $(2+\sqrt{2}\sqrt A)\varepsilon$ 以下。 $W$ では二つの $K$ の差が一つの積分区間なので、差の行の絶対積分は $2\sqrt2\varepsilon+6\cdot2\varepsilon<16\varepsilon$ 以下。 $L,U_W$ のノルムには行上界の2倍を使った。元の核に対する $\|L\|,\|U_W\|\le8$、 $\|T\|_2,\|e\|_2\le2.3$ は両形で同じである。

[誤差定数](constants.md) §1 から基準では $\|z\|_2<2.01,\ \|\lambda\|_2<3.01,\ |z_1|<1.5$。平均ゼロ上の逆の作用素ノルムは $1$ 以下なので

$$
 \begin{aligned}
 \|\Delta z\|_2&\le (1+4\cdot2.1)\varepsilon<10\varepsilon,\\
 |\Delta z_1|&\le (3+2.1+4\cdot10)\varepsilon/1.8<26\varepsilon,\\
 \|\Delta\lambda\|_2&\le(4\cdot3.1+11+3\cdot8+2\cdot32\cdot2.1
                    +16\cdot10+30)\varepsilon<400\varepsilon .
 \end{aligned}
$$

第2式では $P(1)$ が共通。第3式の末尾は $|\Delta(I/A)|\le(11+0.6)\varepsilon/1.8$ による $\|\Delta((I/A)RP)\|_2$ の上界である。両形で $\|z\|_2<2.1,\ \|\lambda\|_2<3.1,\ |z_1|<2$ を得る。

**感度の差。** $h=\mathbf1_{x<r}$ を [前巻の随伴式](../../ratio_wave/variation/README.md) (2) に入れる。 $h$ は両形で同じであり、 $h(1)=0$。 $T,e,U_W$ の直接変分のノルムおよび形を変えたときのその差には上の絶対値上界の3倍が使える。三因子の微分で現れる倍率が $h$ の三つの値の和だからである。 $B$ の直接変分の差は $4\varepsilon$ 以下である。具体的に $C^3|\Delta S(r)|$ の各項の上界を $\varepsilon$ 単位で示す。

|項|上界|
|---|---:|
|$B,T,e$ の直接変分|$4+3\cdot11\cdot4.1+3\cdot2.3\cdot36+3\cdot8\cdot3\cdot2.1+3\cdot2.3\cdot3\cdot10$|
|$W$ の直接変分|$3\cdot32\cdot2.1^2+3\cdot8\cdot4.2\cdot10$|
|$2Ph\lambda$ の積分|$2(3.1+4\cdot400)$|
|差の積の積分|$2(4\cdot2.1\cdot3.1+8\cdot10\cdot3.1+8\cdot2.1\cdot400)$|
|$I/A$ の項|$2(7\cdot4\cdot5.1+0.6\cdot5.1+0.6\cdot4\cdot36)$|

差の積では核 $P(d)h(d)$ のラプラシアンを用いた。総和は $10^5$ 未満で、全ての $0<r<1$ において

$$
 \boxed{ C^3 |S_{\widetilde G}(r)-S_F(r)|<10^{-13}. }
 \tag{2}
$$

## 2　両端と中央に同時に効く下界

$\omega=10^{-11},\ I_{\ast}=(u_{\ast}-\omega,u_{\ast}+\omega)$ とする。この節でも $d\le10^{-509}$ または $d_w\le10^{-19}$ を仮定する。

**中央。** [密度の連続性の評価](constants.md) §3 は $\widetilde G$ でも全く同じ定数で使える。実際、そこでは二つの正引数の比が $e^{\pm t}$ に入れば対応する振幅比が $e^{\pm bt}$ に入ること、 $C\le\widetilde G(x)\le C x^{-b}$ と前節で検査した行と解のノルムのみを用いた。行の次数についても $A\le m(x)\le4$、 $0\le m(x)-A\le 3 x^{1-s}$ が成り立つ。これは $P$ の単調性と $\int_0^xP\le 1.21 x^{1-s}/(1-s)$ による。特に

$$
 |z(x)-P(x)/A|
 \le(6\cdot2.1+2)/1.8+3\cdot1.21/1.8^2<10,\qquad
 |z(x)|\le16x^{-0.46}.
$$

よって $\widetilde G$ の感度密度 $D_{\widetilde G}=C^3 S_{\widetilde G}'$ に対し、 $r\in\overline I_{\ast},\ r\le y\le r+\omega$ で

$$
 |D_{\widetilde G}(r)-D_{\widetilde G}(y)|\le10^8\cdot5\omega=0.005.
$$

基準では同様に $D_F(y)>1.12C^3-0.01$。区間 $[r,r+\omega]$ の平均を (2) で比べれば

$$
 D_{\widetilde G}(r)\ge1.12C^3-0.01-0.005-2\cdot10^{-13}/\omega>C^3 .
$$

**原点近傍。** $x\le10^{-24}$ の全域で $\widetilde G(x)\ge\widetilde G(10^{-24})\ge F(10^{-24})\exp(-10^{-19})>10^5$。ここだけは $\widetilde G$ が $x\downarrow0$ で有界でも使える評価を要する。 $P=\widetilde G^2,\ w(x)=\int W(x,y)dy$ とする。 $|w(x)-I|\le25 x^{1-b}$ である。実際、 $y>x$ で $t=y-x$ と置き、 $K(t,1-t-x)-K(t,x)$ と $K(t,1-t)$ の差を評価する。 $|K(t,a)-K(t,a')|\le4|a-a'|^{1-b}$ と $\int\widetilde G<1.4$ からこの部分は $8\cdot1.4x^{1-b}$ 以下。末尾の長さ $x$ の区間と $y<x$ の積分はそれぞれ $2\int_0^x\widetilde G<3x^{1-b}$ 以下である。従って

$$
 |U_W z-I P/A|\le4\cdot10+25x^{1-b}P(x)/A+4\cdot2.1<100 .
$$

[原点の評価](README.md) §3 と同じく、 $m-A\le3 x^{1-s}$、 $|e(x)|\le2\widetilde G(x)$ より

$$
 \lambda(x)\le-0.6P(x)+1000\widetilde G(x).
$$

(4) に当たる三角形の寄与には $\widetilde G(x)(650+5P(x))$ が使える。これは $|z(x)|\le10+P(x)/A,\ |z(1-x)|\le12$ による。ゆえに

$$
 D_{\widetilde G}(x)\le-1.2 P(x)^2+6000P(x)\widetilde G(x)<-1 .
$$

ここで $I$ はどちらの形でも $2I/A^2>0.6$ である。従って $C^3S_{\widetilde G}(r)\le-r$ が $0<r\le10^{-24}$ で成り立つ。

**残りの区間。** $10^{-24}\le r<1,\ |r-u_{\ast}|\ge\omega$ では [全域符号定理](README.md) §4 の証明から $|C^3 S_F(r)|\ge\min(0.01-3\cdot10^{-5},0.5\omega)$。従って (2) が符号を保つ。以上から

$$
 \boxed{\begin{aligned}
 S'_{\widetilde G}(r)&\ge1 &&(r\in\overline I_{\ast}),\\
 \operatorname{sgn}(r-u_{\ast}) S_{\widetilde G}(r)&\ge10^{-12}r
       &&(0<r<1,\ r\notin I_{\ast}).
 \end{aligned}}
 \tag{3}
$$

## 3　中央の指数をまとめて比較する

$d\le10^{-510}$ または $d_w\le10^{-19}$ とし、 $c$ は $I_{\ast}$ 上の $\int\alpha\,dr/r$ が $\alpha_c=b\mathbf1_{r<c}$ と同じになる点とする。すると $c\in\overline I_{\ast}$、 $b|c-u_{\ast}|\le2d$ である。後者は $\int_{I_{\ast}}|\alpha_c-\alpha_{\ast}|\,dr/r=|\int_{I_{\ast}}(\alpha-\alpha_{\ast})\,dr/r|$ と $r>1/2$ による。 $\alpha_c$ から $\alpha$ への線形補間中も $\alpha_{\ast}$ との $L^1(dr)$ 距離は $2d$ 以下である。また $dr/r$ による距離は同じ等式から $d_w$ 以下である。従っていずれの仮定でも (3) が使える。

正規化した一折れ点 $F_c$ は [前巻の局所比較](../../ratio_surf/local/README.md) §1 の曲率評価から $H[F_c]\ge0.13(c-u_{\ast})^2$ を満たす。補間中の中央では積分する感度から $S(c)$ を引いても寄与が変わらない。 $c$ の左で $\alpha-\alpha_c\le0$、右で非負なので (3) と合わせて

$$
 H[G]\ge0.13(c-u_{\ast})^2+
     \int_{I_{\ast}}|r-c|\,|\alpha-\alpha_c|\,dr/r+
     10^{-12}\int_{I_{\ast}^c}|\alpha-\alpha_{\ast}|\,dr .
$$

原点の変更は $r$ が正の下端以上の範囲に制限してから極限を取る。前巻と同様に最初の二項は $\tfrac34(\int_{I_{\ast}}|\alpha-\alpha_{\ast}|\,dr)^2$ 以上である。 $d\le10^{-12}$ だから [全域符号定理](README.md) §1 の最後の評価で (1) が従う。


[補助検算](check.py) は $\xi$ 近傍のノルム、感度の差の係数和、中央と両端の数値の余裕を球演算または分数で確認する。[検算記録](check.txt)
