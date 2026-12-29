# 振幅比が大きい格子列の正値性と臨界指数の一致

[English](cutoff.en.md) · **日本語**

[前々巻の最小値](../../ratio_wave/global.md) の記号で $B=b_\infty$ とする。この章では **$0.226\le b\le B$ において、振幅比 $f(1)/f(n)\ge180$ なら全サイズで正** となることを示す。中間域の局所指数や切替回数は制限しない。最後に振幅比が小さい場合の証明を合わせる。

## 1　格子の左にべき乗を付ける

$n=N-1$、 $h=1/n$ とする。隣接比制約

$$
 (j/(j+1))^b\le f(j+1)/f(j)\le1
$$

を満たす正の振幅列を任意に取り、 $F(jh)=f(j)/f(n)$ とする。隣接する格子点の間は両対数で線形補間する。 $\tau=F(h)=f(1)/f(n)$ と置く。最初の格子より左には

$$
 F(x)=\tau(h/x)^b,\qquad 0<x<h
$$

を指定する。こうしても格子上の値は全く変わらない。 $F(1)=1$、 $1\le F(x)/F(y)\le(y/x)^b$（$0<x\le y\le1$）なので $F\in\mathcal A_b$。 $b\le B$ なら $H[F]\ge0$ が使える。ここでは $b_{\rm sup}=B$ を前提にしない。

[転送定理](transfer.md) で $F_h$ は右端標本、 $H_h$ は規格化格子係数である。元の列が $f(1)=1$ でなくても、正の定数倍に対する $c_N$ の次数は $-1$ なので

$$
 H_h=\frac{A_h^2 f(n)c_{n+1}[f]}{2n},\qquad
 A_h=\frac1n\sum_{j=1}^n(f(j)/f(n))^2 .
$$

$F$ は非増加で、最初のセルの積分が厳密に計算できる。 $b\le B<0.23$ より $A=\int F^2\le1/(1-2b)<1.852,\ \int F^4\le1/(1-4b)\le12.5$。 $I\ge1/2$ は三つの振幅が全て1以上であることから従う。従って

$$
 \frac I{A^2}>0.145,\qquad
 \int_0^1(F^4-F_h^4)
 \ge h\tau^4\left(\frac1{1-4b}-1\right)>9h\tau^4 .
 \tag{1}
$$

ここで $b\ge0.226$ を使った。 $s=2b,\ a=1-s,\ q=1-b$ とする。以下では $g=F^2$、 $g_h=F_h^2$ である。

## 2　格子の最初の振幅による剰余の抑制

$h\le1/4,\ \tau=F(h),\ \eta=h\tau^2$ とする。規格化 $F(1)=1$ での [転送定理](transfer.md) (1) を次の形に変える。

$$
 \boxed{\left|H_h-H-\frac I{A^2}\int(F^4-F_h^4)\right|
            \le h\tau^2(30000+24\tau).}
 \tag{2}
$$

以下は転送定理と同じ記号であり、 $\Delta$ は格子から連続を引く。特に $g=P,\ g_h=F_h^2$ である。

### 2.1　解と端点

$\int_0^h F^k\le h\tau^k/(1-kb)$ を使う。転送定理 §2 の距離のずれの議論で

$$
 \|\Delta g\|_1\le2\eta,\qquad
 \|\Delta k\|_{\rm rows,1}\le8\eta,\qquad
 \|\Delta L\|\le16\eta .
$$

さらに $x<h$ で $|\Delta g|\le\tau^2(h/x)^s$、 $x\ge h$ で $|\Delta g|\le s\tau^2 h/x$。従って

$$
 \|x^a\Delta g\|_2^2\le\tau^4
 \left(\frac{h^{1+2a}}{1+2a-2s}+\frac{s^2h^2}{1-2s}\right)<9\eta^2.
$$

$m-A\le2x^a$ と $v=\Delta z-\Delta g/A$ の方程式より

$$
 \|v\|_2\le(2+6+14+2+64)\eta=88\eta,\qquad
 \|\Delta z\|_1\le90\eta .
$$

同節の端点で $\int k(1,y)|\Delta g(y)|dy\le2\|\Delta g\|_1+2h A\le8\eta$、従って

$$
 |\Delta z(1)|\le(2+7\cdot88+8+5(4+32)+8\cdot64)\eta<1350\eta.
$$

### 2.2　距離の核と対角

$a(x,y)=F(|x-y|)$ の記号はこの段落では指数 $a$ と区別する。 $\|\Delta a\|_{\rm rows,1}\le6h\tau$、かつ

$$
 \int|\Delta a(x,v)|a(v,y)dv\le13\eta,\qquad
 \int|\Delta a(x,v)|a_h(v,y)dv\le6\eta .
$$

実際、最初の行和は $4\int_0^h F$ 以下であり、 $x=0$ に対しても $a_h(0,v)=F_h(v)$ と置けば成立する。 $a_h\le\tau$ なので後者は直ちに従う。前者では $|v-y|\ge h$ の積分が $6\eta$ 以下、残りは $|\Delta a|\le a+a_h$ とする。この長さ $2h$ 以下の区間上で $a(x,v),a(v,y)$ の二乗積分はそれぞれ $2\int_0^h F^2\le4\eta$ 以下。各中心の周りに幅 $2h$ の対称区間を取った積分が最大だからである。Cauchy–Schwarz により $aa$ の積分が $4\eta$ 以下、 $a_h a$ は $\tau\cdot 2\int_0^h F<3\eta$ 以下である。

転送定理 §3 の $M$ の差は $4h\cdot4+2(13+6)\eta\le60\eta$ 以下、また $|M|\le1/q\le1.3$。従って

$$
 \|\Delta W\|_{\rm rows,1},\|\Delta T\|_1
 \le1.3\cdot6h\tau+2\cdot60\eta\le130\eta .
$$

$x\le1/2$ では $|\Delta a(x,1)|\le5h,\ a_h(x,1)\le2$ なので $|\Delta T(x)|\le130\eta$ も成り立つ。 $\|W\|_{\rm rows,2}\le3,\ |\mu|\le2$、また $\|W_h\|_{\rm rows,2}\le6$。実際、連続側では $|W|\le F(d)/q$ なので各行の絶対積分は $2^b/q^2<2$ であり、二乗積分の平方根は $2/q<3$ である。格子の $G_d$ の各項では $(2j+d)h F((j+d)h)\le2$ で、それに $F(jh)$ を掛けて足した右端和は $2/q<2.6$ 以下である。

### 2.3　一次形式の差

$e=FJ,\ J(x)=\int(y-x)a(x,y)F(y)dy$ とし、ここだけ $J$ を積分の記号に使う。 $|J|,|J_h|\le1.3$。 $d=|x-y|,\ D=|X-Y|$ とすれば

$$
 |dF(d)-DF(D)|\le h(a(x,y)+a_h(x,y))
$$

であり、 $D=0$ の左辺第2項はゼロである。座標の順序は逆転しないので $\|\Delta J\|_\infty\le6h+1.3h\tau\le7.3h\tau$。最初の項で $a,a_h$ の行の $L^2$ ノルムと $\|F\|_2$ を、次の項で $\|\Delta F\|_1\le1.3h\tau$ を使った。

$Y=2z-Rz,\ Y_h=2z_h-Rz_h$ とすれば $|Y_h|\le3\tau^2+90$、 $\int F_h|Y_h|\le17$。従って

$$
 |\langle\Delta e,Y_h\rangle|
 \le1.3^2h\tau(3\tau^2+90)+17\cdot7.3h\tau
 \le6h\tau^3+300\eta .
$$

$\int F|\Delta g|\le\int_0^h F^3+\tau\|\Delta g\|_1\le5.3h\tau^3$。 $[0,1/2]$ と残りで分けると $\int RF|\Delta g|\le 2\|\Delta g\|_1+2h\int F\le7\eta$ である。これを $v$ と併用し

$$
 |\langle e,\Delta Y\rangle|\le 2\cdot3\cdot88\eta+
       1.3(2\cdot5.3h\tau^3+7\eta)\le14h\tau^3+540\eta.
$$

### 2.4　残りの項と誤差の合計

[転送定理](transfer.md) §§3–4 と同じ分解で足し合わせる。 $B_h$ 項はここだけ臨界指数 $B$ と区別して $B_{\rm out,h}$ と記す。 $B_{\rm out,h}=(1/2)\int F_h a_h(x,1)$ だから §2.2 の積の評価で差は $(13+6)\eta/2\le10\eta$。入口項では

$$
 \begin{aligned}
 \int|\Delta T|\cdot |z_h-z_h(1)|
   &\le130\eta(4+32)+130\eta(32+32),\\
 \int T|\Delta z|&\le 2\cdot88\eta+1.3\cdot8\eta .
 \end{aligned}
$$

一行目では $x\le1/2$ と残りに分け、二行目では $T\le1.3F(1-x)\le1.3g(1-x)$ と $\|T\|_2\le2$ を使った。また $I|\Delta z(1)|\le2\cdot1350\eta$。

二次形式は核の変更の誤差が $2\cdot130\cdot16\eta$。積分作用素 $K_W$ を含む非対角の解の差は $\|W\|_{\rm rows,2}(\|z\|_2+\|z_h\|_2)\|\Delta z\|_1\le3\cdot8\cdot90\eta$。対角は

$$
 z_h^2-z^2-\frac{g_h^2-g^2}{A^2}
  =2(z-g/A)\frac{\Delta g}A+v(z_h+z+\Delta g/A) .
$$

$\|z-g/A\|_\infty\le34$、 $\|z_h+z+\Delta g/A\|_2\le12$ を引き続き使い、 $\|\mu\|_\infty\le2$ を掛ける。さらに

$$
 \int|\mu-I|\cdot|g_h^2-g^2|
 \le40\|g\|_2\|x^a\Delta g\|_2\le480\eta .
$$

端点のずれは $d_h$ の方程式の右辺 $r_h$ が $\|r_h\|_1=2h(\tau^2-1)\le2\eta$。従って $\|d_h\|_1\le2\eta$、 $\|K_h d_h\|_2\le14\eta$。転送定理 §4 と同じ分割で

$$
 \int|z_h d_h|\le(4\cdot14+32\cdot2+5\cdot4)\eta\le200\eta .
$$

よって $|Q_h(z_h,d_h)|\le(6\cdot200+6\cdot4\cdot3)\eta$、 $|\mathcal E_h(d_h)|\le1.3\tau\cdot2\eta$。以上の各誤差を $\eta$ で割ると次のようになる。

|項|定数部分の上界|$\tau$ の係数の上界|
|---|---:|---:|
|$B_{\rm out}$|$10$|0|
|$T$|$130\cdot100+2\cdot88+1.3\cdot8+2\cdot1350$|0|
|$\mathcal E$|$300+540$|20|
|$Q$|$260\cdot16+3\cdot8\cdot90+2(68\cdot2+88\cdot12)+480$|0|
|$d_h$ の二項|$6\cdot200+6\cdot4\cdot3$|2.6|

合計は $27192.4+22.6\tau$ 以下。これで (2) を得た。[有理数検査](cutoff.py) ・ [記録](cutoff.txt)

## 3　大振幅比の定理

$\tau\ge180$ のとき $n^b\ge\tau$ なので $n\ge4$ が確実である。(1) と (2) を今回選んだべき乗延長に適用すると

$$
 H_h>H[F]+h\tau^2(0.145\cdot9\tau^2-30000-24\tau)
      \ge H[F]+7962h\tau^2 >0 .
 \tag{3}
$$

括弧の中は $\tau\ge180$ で増加し、 $\tau=180$ では $7962$ となる。従ってこの範囲では、許容する全ての格子列に対して同じ指数の連続形の方が厳しくなる。具体的な一折れ点を比較に使う必要はない。

$0\le b\le0.226$ は [前巻の正値定理](../../ratio_surf/positive/README.md) が扱っている。残る $0.226\le b\le B$ のうち、 $\tau\le180$ の列は [振幅比を制限した定理](../cap/README.md) によって全サイズで正である。これを (3) と合わせると $b=B$ ちょうどでも正値性が成立する。一方、[一般の上界](../../ratio_wave/global.md) は $b_{\rm sup}\le B$ なので

$$
 \boxed{b_{\rm sup}=b_\infty,\qquad c_N[f]>0\quad(f\in\mathcal F_{b_\infty},\ N\ge3).}
$$

すなわち全サイズ正値性の上限は達成される。一般結合における臨界指数を決めるためには連続形の最小化だけが残る。連続側の最小点が一折れ点かどうかはこの定理では仮定していない。
