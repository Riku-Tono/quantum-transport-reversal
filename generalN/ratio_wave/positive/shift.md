# 切断の損失を移動平均で抑える

[English](shift.en.md) · **日本語**

[前巻の記号](../../ratio_break/large/README.md) を使う。$n=N-1,\ h=1/n,\ h\le h_0=2^{-24}$、$m=1024,\ \delta=1/m,\ Y=17/32,\ d=1/2$ とする。$s=2b,\ \alpha=1-s,\ r=1-2s,\ K=s^2/(\alpha r)$。$\ell_1\le Z(\delta)\le u_1,\ \ell_2\le Z(Y)\le u$ を用いる。$u_1\le u$ である。
本節の $\Lambda,\beta$ はそれぞれ正規化した前半と後半の質量を抑える補助係数である。$c$ は主証明における行定数。[補助検査](shift.py) は不等式の定数と、切断の上界の整数配列を計算する。

## 1　端から測った質量の二つの上界

$\rho=\int_0^1 k_h$ として
$$
 C(q)=\int_0^q k_h(v)\,dv/\rho,\qquad D(p)=1-C(1-p).
$$
まず $0\le q\le d$ に対して
$$
 C(q)\le\Lambda q^\alpha,\qquad
 \frac{19}{20}\le\Lambda\le1 .
 \tag{1}
$$
常に $\Lambda=1$ を使える。これは [累積比の補題](../../ratio_threshold/alternative/README.md) §1.1 と $q^\alpha$ の凹性による。さらに $u\ge Y^s$ を確認できれば
$$
 \Lambda\ge\frac{u}{\alpha+s u^{1/s}}
$$
を満たす上記範囲の任意の値を使える。

実際、格子点 $0<q=jh\le Y$ で $z=Z(q)$ と置く。$R,T$ を $(ih)^{-s}$ の $1\le i\le j,\ j<i\le n$ の右端和（幅 $h$ を含む）とする。前半の規格化前の質量は $zR$ 以下で、後半は $zT+D_0$ 以上となる。ここで
$$
 D_0=\int_{u^{1/s}}^1(1-u v^{-s})\,dv
     =1-\frac u\alpha+\frac s\alpha u^{1/s}.
$$
これは $z\le u$、$k_i\ge\max(1,z(ih)^{-s})$（$i>j$）と、$[1-u v^{-s}]_+$ が非減少で $v\le Y$ でゼロとなるためである。
$R/(R+T)\le q^\alpha,\ R+T\le1/\alpha$ より
$$
 C(q)\le\frac{zR}{z(R+T)+D_0}
 \le q^\alpha\frac{u}{u+\alpha D_0}.
$$
$d+h_0\le Y$ なので、格子点間も線形補間と凹性から (1) を満たす。

次に $0<w\le d$ で
$$
 \int_0^w D(p)\,dp\le\frac{\beta w^2}{2},
 \quad \frac{13}{20}\le\beta\le1,\quad
 \beta\ge\min(1,10/(9A)).
 \tag{2}
$$
$A$ は $\rho$ の正の下界である。検査では、各粗セルの振幅下界 $f'_j$ を使って $A=0.9999\sum_{j=1}^m (f'_j)^2/m$ を取る。主証明の格子へのずれの評価によりこれは有効である。$k_h$ の非増加性から $D(p)\le p$。また $k_h(x)\le x^{-s}$ と
$$
 1-(1-p)^\alpha\le\alpha(p+p^2/3)\qquad(0\le p\le d)
$$
から $D(p)\le(p+p^2/3)/A$。最後の不等式は $[1-(1-p)^\alpha-\alpha p]/p^2$ が非減少なので $p=d$ の検査で十分である。非減少性は、$1-(1-p)^\alpha$ の二階導関数が非減少であることをテイラーの積分剰余に用いれば従う。積分すると $(1+2w/9)/A\le 10/(9A)$ を得て (2) が従う。

## 2　二つの切断の間で生じるずれ

$x,t$ を二つの格子点、$w=\min(x,t),\ l=\max(x,t)$ とする。$G(x,t)=w(1-l)$。切断和 $M_h$ で距離の添字をずらすと
$$
 G(x,t)-M_h(x,t)/\rho
 =h\sum_{j=1}^{w/h}\big[C(l-jh)+D(jh)-l\big]
 \le\int_0^w\big[C(l-p)+D(p)-l\big]\,dp .
 \tag{3}
$$
実際、第 $j$ 行で使う距離は $l/h+1-j$ から $n-j$ までである。角括弧は $p$ の非増加関数である。ほとんど至る所でその導関数は $(k_h(1-p)-k_h(l-p))/\rho\le0$ だからである。

$x\le d$ とする。$t\le d$ のとき (1)–(3) と
$(l-p)^\alpha\le l^\alpha-\alpha p l^{-s}-\alpha s p^2 l^{-s-1}/2$
から、(3) の上界として次を使える。
$$
 \widehat K_x(t)=
 w(\Lambda l^\alpha-l)
 -\frac{w^2}{2}(\Lambda\alpha l^{-s}-\beta)
 -\frac{\Lambda\alpha s}{6}w^3 l^{-1-s}.
 \tag{4}
$$
$t>d$ では従来の上界 $\widehat K_x(t)=x(t^\alpha-t)$ を使う。$0\le t\le x$ で (4) の $t$ 微分は $t$ について凹な二次式である。両端の値はそれぞれ
$$
 x^\alpha(\Lambda-x^s)\ge0,\qquad
 x^\alpha\{\Lambda(1-\alpha-\alpha s/2)-(1-\beta)x^s\}\ge0 .
$$
ここで $\Lambda d^{-s}\ge1$ を使った。従ってこの区間では微分は非負である。$x<t<d$ で微分は $x(\Lambda\alpha t^{-s}-1)\ge-x$ 以上である。この範囲での (4) の非負性は、$t$ を固定して (4) を $w$ の関数とみたとき、$0\le w\le t$ で同じ両端の評価が使えることから従う。$t>d$ では微分が $-sx$ 以上である。$t=d$ で下方に跳ぶ場合、その幅は (4) より $\beta x^2/2\le x/4$ 以下である。

前巻と同じく $t_j=jh,\ \eta_j=k_j-k_{j+1}$ とすると
$0\le\eta_j\le Z(t_j)\int_{t_j}^{t_{j+1}}s t^{-s-1}\,dt$。
$W(t)$ を $t\le Y$ で $u$、それより右で $1$ と置く。区間内では $Z(t_j)\le W(t)$ である。上の導関数の評価を格子から積分への移行に用いると、
$$
 A_i=\sum_{j<n}(G(x,t_j)-M_h(x,t_j)/\rho)\eta_j
 \le \int_0^1 W(t)\widehat K_x(t)s t^{-1-s}\,dt+x(h_0^\alpha+h_0),
 \qquad x=ih\le d .
 \tag{5}
$$
実際、$t_j<x$ では誤差は不要で、それ以外で傾きによる超過は $xh\int_x^1 s t^{-1-s}dt\le xh^\alpha$。跳びのある区間の追加損失は $s(d-h_0)^{-1-s}\cdot hx/4\le hx$ である。積分の下端をゼロまで広げた際には $\widehat K_x\ge0$ を使った。

## 3　積分と節点での上界

$0<x\le d$ とし、次の三関数を置く。
$$
 \begin{aligned}
 X(x)&=s\left(\frac{x^r}\alpha+\frac{d^r-x^r}{r}\right),\\
 Y_c(x)&=C_0x^r-C_1x-C_2x^2,\qquad
 Z_c(x)=D_0' x^\alpha-D_1'x,\\
 C_0&=\frac{\alpha}{2}\left(\frac{s}{2-s}+\frac12\right)
       +\frac{\alpha s^2}{6}\left(\frac1{3-s}+\frac1{1+2s}\right),\\
 C_1&=\frac{\alpha}{4}d^{-2s},\qquad
 C_2=\frac{\alpha s^2}{6(1+2s)}d^{-1-2s},\qquad
 D_0'=\frac1{2-s},\qquad D_1'=\frac{d^{-s}}2 .
 \end{aligned}
$$
従来の $Y$ のみを使う上界は
$$
 B(x)=uK(1-x^r)+(1-u)s\left(\frac{1-Y^r}{r}-\frac{1-Y^\alpha}{\alpha}\right).
$$
(5) の右辺を $x$ で割った量は
$$
 D_{\rm new}(x)=B(x)-u\left[(1-\Lambda)X(x)+\Lambda Y_c(x)-\beta Z_c(x)\right]
                   +h_0^\alpha+h_0 .
 \tag{6}
$$
これは (4) と旧式の差を $t\le x$ および $x<t\le d$ に分けて積分したものである。$X$ は $w l^\alpha$、$Y_c$ は $\alpha w^2 l^{-s}/2+\alpha s w^3 l^{-1-s}/6$、$Z_c$ は $w^2/2$ に $s t^{-1-s}/x$ を掛けて $0<t<d$ 上で積分したものに対応する。

$D_{\rm new}$ は $0<x\le d$ で非増加である。$x$ に依存する部分を $u$ で割ると
$$
 -\Lambda(K+C_0)x^r+\beta D_0'x^\alpha
 +(\Lambda C_1-\beta D_1')x+\Lambda C_2 x^2.
$$
係数には $C_1\le(13/20)D_1'$、
$\alpha D_0'd^s+2C_2d^{2-r}\le(19/20)r(K+C_0)$
が成立するので、微分に $x^{1-r}$ を掛ければ主張を得る。

そこで第 $j$ 粗節点 $j\delta\le d$ に置く損失の比には、従来の上界と (6) をいずれも左隣の端点 $(j-1)\delta$ で評価し、小さい方を使える。どちらも接する粗セル上で有効である。ただし $j\delta=d$ では右側のセルには (6) が使えない。その点から先は従来の上界とする。コードでは重み付きの双対不等式を解きやすくするため、改善幅に $1-(j\delta/d)^6$ を掛けて下向きに丸める。この倍率は $[0,1]$ に収まり、$j\delta=d$ でゼロである。隣接節点に異なる倍率を使っても、各比は両側のセル上で有効なので節点での損失量の線形補間は上界となる。

## 4　原点の補正と整数演算

前巻と同様に、最初の節点でも第2節点の比、すなわち $x=\delta$ で評価した比を使う。$(0,\delta]$ での補正には
$$
 D_{\rm new}(x)-D_{\rm new}(\delta)
 \le u(K+6/25)(\delta^r-x^r)
$$
を用いる。実際 $C_0\le6/25$ と $\alpha D_0'\delta^{-s}\ge D_1'$ により、$x^r$ の項以外の和はここで非減少である。従来の上界は [前巻 (4)](../../ratio_break/large/README.md) により右辺の $6/25$ を省いてもよい。よって両者の任意の凸結合でも同じ補正上界が使える。前巻 (5) の原点補正の代わりに主証明で引く量は
$$
 \boxed{\displaystyle E=\frac{c u_1 u\, (K+6/25)r\,\delta^{\alpha+r}}
                             {\alpha(\alpha+r)(1-\delta)}.}
$$

[検査コード](shift.py) は $X,Y_c$ を下向き、$Z_c$ を上向きに丸めて (6) を上から押さえる。$\Lambda,\beta$ は選んだ値自体が (1),(2) の条件を満たす。分数冪は浮動小数点で床を推測し、両側の整数の冪を比較して確定する。倍率は主証明の $P=10^9$ と本節の $T=10^6$ を使う。各配列は絶対値が $5P$ 以下であることを検査する。$\Lambda,\beta$ を掛けるときの積和は $10PT$ 以下、その除算後に $1000$ 倍の上端を掛けても $10000P$ 以下である。上界同士の差に $T$ 倍の倍率を掛ける段階でも $40PT<2^{63}$ である。

[定数検査の出力](shift.txt) を参照。各領域での上界と最終判定は主検査の中で処理する。

~~~sh
python -B generalN/ratio_wave/positive/shift.py
~~~
