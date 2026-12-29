# 有限格子の補正の主項は常に非負になる

[English](transfer.en.md) · **日本語**

[既存の有限転送](../../general_coupling/finite_negative.md) では、極限方程式の解の差を $L^2$ で評価した。原点の特異性により誤差の指数は $1/2-2b$ であった。今回はその差の中で最も大きい項を抜き出し、二次形式の対角に残す。一般の許容形で使える評価を先に示す。

## 1　主張

$0\le b\le0.23,\ s=2b,\ a=1-s,\ q=1-b,\ h=1/n,\ n\ge4$。 $0<x\le y\le1$ に対し

$$
 1\le F(x)/F(y)\le(y/x)^b,\quad
 1\le C=F(1)\le1.1,\quad A=\int_0^1 F^2<2,\quad \int_0^1 F^4<16
$$

とする。 $C=1$ では後の二条件は自動的に成立する。 $C>1$ は今回の具体的な一折れ点の定数倍を扱うために許す。 $F$ は $1$ より右で一定に延長する。 $X=h\lceil x/h\rceil,\ F_h(x)=F(X),\ g=F^2,\ g_h=F_h^2,\ A_h=\int g_h$ とする。 $f(j)=F(jh)/F(h)$ を標本列とし

$$
 H_h=\frac{A_h^2 c_{n+1}[f]}{2n F(h)}
$$

と置く。 $H=H[F]$、 $T,I$ などは [連続量の定義](../../ratio_surf/upper/derivation.md) §1 の記号である。このとき

$$
 \boxed{\left|H_h-H-\frac I{A^2}\int_0^1(F^4-F_h^4)\right|
          \le 150000\, h^{1/2-b}.}
 \tag{1}
$$

$H_h$ は振幅を $F(1)=1$ にして用いるとき [前々巻の最小値](../../ratio_wave/global.md) §1 の $H_n$ と同じになる。非増加性から (1) の主項は非負であり、積分は $\int_0^h F^4\le1.1^4 h^{1-4b}/(1-4b)$ 以下。 $b>1/6$ なら余りの指数の方が大きい。

## 2　解の差の分解

[有限転送の恒等式](../../general_coupling/finite_negative.md) §1 を使う。 $k(x,y)=g(|x-y|),\ k_h(x,y)=g(\max(h,|X-Y|))$ とし、その積分作用素を $K,K_h$、行積分を $m,m_h$、 $L=m-K,\ L_h=m_h-K_h$ と書く。 $Lz=g-A,\ L_h z_h=g_h-A_h$ は平均ゼロで解く。以下 $\Delta$ は格子量から連続量を引いた差、 $\epsilon=h^a,\ \theta=h^{1/2-b}$ とする。 $k,k_h\ge1$ より平均ゼロ上の逆の $L^2$ 作用素ノルムは $1$ 以下。両核の各行の $L^2$ ノルムは $7$ 以下である。連続は二つの片側の和、格子ではこれに対角の $h g(h)^2$ を足しても二乗積分は $3\cdot16$ 未満。従って

$$
 \|z\|_2,\|z_h\|_2\le4,\qquad |z|\le g+30,\qquad |z_h|\le g_h+30.
$$

後の二式は各方程式で行和を割って得る。 $m-A$ は $0$ 以上 $\int_0^x g\le3x^a$ 以下。

右端和の比較と、両側の距離を格子幅だけずらす比較から

$$
 \|\Delta g\|_1\le3\epsilon,\quad
 \|\Delta g\|_{4/3}\le3h^{3/4-s}\le 3\theta,\quad
 \sup_x\int|\Delta k(x,y)|\,dy\le12\epsilon,\quad
 \|\Delta L\|_{2\to2}\le24\epsilon .
$$

実際、初めの二式は $|g-g_h|^p\le g^p-g_h^p$ を用いた $\int_0^h g^p\le1.1^{2p} h^{1-ps}/(1-ps)$ による。三式目では、距離 $jh$ の片側セルの積分を $[(j-1)h,jh]$ と $[jh,(j+1)h]$ の積分の差で上から抑える。これは真の距離が長さ $h$ の区間を動き、左側部分は左の積分と $h g(jh)$ の差、右側部分は $h g(jh)$ と右の積分との差で抑えられるためである。和を取ると両側と対角で高々 $4\int_0^h g$ である。最後は対称性による。

比制約から $|\Delta g|\le g\min(1,sh/x)\le g(h/x)^a$、従って $\|x^a\Delta g\|_2\le4\epsilon$。ここで

$$
 v=\Delta z-\Delta g/A,\qquad
 Lv=(1-m/A)\Delta g+K\Delta g/A-\Delta A-(\Delta L)z_h .
$$

$K$ は $L^1$ から $L^2$ へのノルムが $7$ 以下である。 $v$ の平均の絶対値は $3\epsilon$ 以下。よって

$$
 \boxed{\|v\|_2\le(3+12+21+3+96)\epsilon=135\epsilon},\qquad
 \|\Delta z\|_1\le138\epsilon,\quad
 \|\Delta z\|_{4/3}\le138\theta .
 \tag{2}
$$

また $|z-g/A|\le34$ は $z=(g-A+Kz)/m$ と $|m-A|g/(Am)\le3\cdot1.21$ による。

端点の行では $m(1)=A$ であり

$$
 A\Delta z(1)=-\Delta A+\int k(1,y)\Delta z(y)dy+
 \int\Delta k(1,y)(z_h(y)-z_h(1))dy .
$$

$y\le1/2$ で $k(1,y)\le2,\ |\Delta k(1,y)|\le5h$、 $y\ge1/2$ で $|\Delta g(y)|\le 2h,\ |z_h(y)|\le32$ を使う。前者での格子距離は $1/4$ 以上であり $s\cdot1.21\cdot4^{1+s}<5$。従って

$$
 |\Delta z(1)|\le (3+7\cdot135+12+5(4+32)+12\cdot64)\epsilon
 <2000\epsilon .
$$

## 3　二次形式と一次形式

$Q$ は対称核 $W$ のラプラシアンによる双線形形式、 $\mathcal E(j)=\langle e,j\rangle$ である。格子版では $a(x,y)=F(|x-y|)$ を $a_h(x,y)=F(|X-Y|)$ に置き換え、 $X=Y$ では $a_h=0$ とする。 $k_h$ の対角の扱いとは異なる。[既存の評価](../../general_coupling/finite_negative.md) §2 のうち、振幅だけの差には

$$
 \sup_x\|a_h(x,\cdot)-a(x,\cdot)\|_2\le20\theta,\qquad
 \|F_h-F\|_2\le8\theta
$$

を使える。実際にはそれぞれ二乗積分が $4\int_0^h F^2,\ \int_0^h F^2$ 以下だからである。従って同節の行の積の比較より

$$
 \begin{aligned}
 \|W\|_{\rm rows,2},\ \|W_h\|_{\rm rows,2}&\le16,&
 \|\Delta W\|_{\rm rows,2},\ \|\Delta T\|_2&\le600\theta,\\
 \|E_h-E\|_{L^2([0,1]^2)}&\le100\theta,&
 |B_h-B|&\le100\theta .
 \end{aligned}
$$

具体的には $W=a M$ で $M=\int(2v-x-y)a(x,v)a(y,v)dv$、 $|M|,|M_h|\le8,\ |\Delta M|\le176\theta$。 $T(x)=-W(x,1)$ である。 $E=dF(d)F(x)F(y)$ には $|dF(d)-d'F(d')|\le1.1 |d-d'|^q$ を使う。 $B_h=(C/2)\int F_h(x)a_h(x,1)\,dx$。これらの評価は $C\le1.1$ の範囲で十分である。 $|T|\le8F(1-x),\ |e|\le1.1\sqrt2 F$ より $\|T\|_4\le16,\ \|e\|_4\le4$ も得る。

$K_W$ を核 $W$ の積分作用素、 $\mu=K_W1$ とする。 $\mu(0)=I,\ |\mu(x)-I|\le20x^q$ である。[距離積分による比較](../../ratio_next/upper/README.md) §4.3 は、 $G(d,p)=\int_0^p(2t+d)F(t)F(t+d)dt$ に対して $0\le G\le1.1^2/q<2$ と $|G(d,p)-G(d,p')|\le4|p-p'|^q$ だけで使える。実際、前者には純べきの原始関数 $[t(t+d)]^q/q$、後者には $(2t+d)F(t+d)\le2.2$ を使う。

まず $Q_h(z_h,z_h)$ の核だけを $W$ に直すと差は $1200\cdot16\theta$ 以下。 $\langle z,K_W z\rangle$ から $\langle z_h,K_W z_h\rangle$ への変化は (2) により $16\cdot8\cdot138\epsilon$ 以下である。対角の変化には恒等式

$$
 z_h^2-z^2-\frac{g_h^2-g^2}{A^2}
 = 2(z-g/A)\frac{\Delta g}A+v(z_h+z+\Delta g/A)
$$

を用いる。 $|\mu|\le16$ と $\|z_h+z+\Delta g/A\|_2\le12$ より、両辺に $\mu$ を掛けた積分の絶対値は $16(68\cdot3+135\cdot12)\epsilon$ 以下。また $\int|\mu-I||g_h^2-g^2|\le40\|g\|_2\|x^a\Delta g\|_2\le640\epsilon$。これが (1) の主項を与える。

## 4　端点のずれと誤差の合計

[格子恒等式](../../general_coupling/finite_negative.md) の

$$
 L_h d_h=r_h,\qquad r_h(p)=
 \begin{cases}
 g((n-p)h)-g((n+1-p)h)&(p<n),\\
 g(1)-g(h)&(p=n)
 \end{cases}
$$

を平均ゼロで解く。 $\|r_h\|_1=2h(g(h)-g(1))\le3\epsilon$。格子での和の絶対値から $\|r_h\|_2\le3 h^{1/2-s}\le3,\ \|r_h\|_{4/3}\le3h^{3/4-s}\le3\theta$ を得る。平均射影を $\Pi$ とすると $L_h+\Pi=1+L_{k_h-1}$。逆は非負対称で行和が1なので $1,4/3,2$ のどのノルムでも縮小する。よって $d_h$ にも同じ上界が使える。

$d_h=(r_h+K_h d_h)/m_h$ と分ければ $\|K_h d_h\|_2\le21\epsilon$。 $x<1/2$ のとき $X\le1/2+h$ なので $|r_h|\le5h$。その他で $|z_h|\le32$ だから

$$
 \int|z_h d_h|\le(4\cdot21+32\cdot3+5\cdot4)\epsilon=200\epsilon.
$$

これで端点のずれの二項も扱える。 $R$ は反射とし、恒等式を再掲すると

$$
 H_h=B_h+\int T_h(z_h-z_h(1))+\mathcal E_h(2z_h-Rz_h)
      -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h).
$$

$H$ は格子の添字と末尾二項を除いたもの。次の各数に $\theta$ を掛けたものが、主項を除いた誤差の上界である。一次形式で解を替える項には $4$ と $4/3$ の Hölder 不等式を使った。

|寄与|上界の係数|
|---|---:|
|$B$|$100$|
|$T$|$600\cdot36+16(138+2000)$|
|$\mathcal E$|$200\cdot12+4\cdot3\cdot138$|
|$Q$|$1200\cdot16+16\cdot8\cdot138+16(68\cdot3+135\cdot12)+640$|
|末尾二項|$16\cdot200+16\cdot4\cdot3+4\cdot3+200\cdot4$|

合計 $130856<150000$。これで (1) が従う。最後の $200\cdot4$ では $\|d_h\|_2\le3$ を $4$ に緩めた。

## 5　一折れ点での定数を分離する

$F(x)=\min(x,u)^{-b}$、 $u>1/2$、 $p=4b>0,\ r=1-p$ とし、(1) の条件を仮定する。

$$
 Z(p)=\sum_{j\ge1}\left(\int_{j-1}^j t^{-p}dt-j^{-p}\right).
$$

各項は正であり、第 $M$ 項の後の残りは $M^{-p}$ 以下である。実際、 $j\ge2$ では各項が $(j-1)^{-p}-j^{-p}$ 以下である。 $j\le\lfloor nu\rfloor$ の格子セルでは $F^4$ の右端和の差がこの各項の $h^r$ 倍に等しい。ほかは純べきの差以下なので、 $n\ge4$ で

$$
 0\le Z(p) h^r-\int(F^4-F_h^4)
 \le h^r\lfloor nu\rfloor^{-p}\le4h .
$$

従って

$$
 \boxed{H_h=H+\frac I{A^2}Z(4b)n^{-(1-4b)}+R_n,\qquad
 |R_n|\le151000\,n^{-(1/2-b)}.}
 \tag{3}
$$

[上界の検査](README.md) ではこの形を使用する。一般の結合でも、原点近くで $F(x)=c x^{-b}$ なら $Z$ に $c^4$ を掛けて同じ主項になる。右に残る部分の右端和と積分の差は、非増加性により固定された形について $O(h)$ である。
