# 非定数停留点で先頭は 1/100 を超え、初期係数の位置は終端の 1/8 を超える

[English](README.en.md) · **日本語**

[区間検査](check.cpp) ・ [出力](check.txt) ・ [前巻の範囲](../../ratio_reef/stationary/far.md)

$b=b_*$、$F(1)=1$ とする。第一切替を
$$
 a=\sup\{y:\alpha=b\ \text{a.e. on }(0,y)\},\quad
 u=\sup\{x:F(x)>1\},\quad
 v=\big(\lim_{x\downarrow0}x^bF(x)\big)^{1/b}
$$
と書く。$H$ の符号に依存せず、全ての非定数一階停留点は
$$
 \boxed{a>1/100,\qquad v/u>1/8,\qquad
 \log F(v)\le b\log(u/v)<0.478}
$$
を満たす。最後は $b<0.229635,\ \log 8<2.08$ である。$\exp(2.08)>8$ は第10次までで確認できる。以下では切替回数を制限しない。前巻から $a>1/1024,\ v/u>0.045$ を用いる。

この比の下界から [停留点でのモーメント](../../ratio_swell/stationary/moments.md) も
$$
 k>0.106u,\qquad V_1>1.19u,\qquad V_4>0.93u
$$
に強まる。実際、$x\le v$ で $P(x)\ge(v/x)^{45/98}$ なので、積分すれば $k/u>45/424$、$V_j/u>(2025/1696)j^{-8/45}$ が $j=1,4$ に対し成立する。$4^8(0.78)^{45}<1$ を使った。

## 1　随伴方程式の一次部の単調性

[変分の記号](../../ratio_swell/global/hessian.md) を使う。$P=F^2,\ A=\int P=1+k,\ C=I/A,\ \mathcal R$ は反射とする。$\beta=0.23,\ s=2\beta,\ p=1-\beta,\ r=1-s,\ h=1-2s$ と書く。以下で
$$
 f=T+2e-\mathcal Re-C\mathcal RP
$$
は任意の許容形で非増加である。

$d=1-x$、$H_1(d)=\int_0^1 yF(y)F(|y-d|)dy$ と置くと、$y<d$ で $y\leftrightarrow d-y$ として $T-\mathcal Re=F(d)H_1(d)$。さらに
$$
 H_1(d)\le \frac{d^{2p}}{2p^2}+\frac{x^p}p-\frac{x^{p+1}}{p+1}<1 .
$$
最初の項は $y<d$ での対称性、$F(y)\le y^{-\beta}$、逆向きの単調関数の積の平均の不等式による。$y=d+t$ では $yF(y)\le y^p\le 1-p(x-t)$ を用いた。最後の不等式は検査関数 static_checks が $x$ を256等分して確認する。

$yF(y)$ は原点で0となる絶対連続関数であるから、積分を $y-d$ に移して微分すれば
$$
 \partial_x H_1(1-x)=F(x)-\int_0^1(1-\alpha(y))F(y)F(|y-d|)dy\le F(x)-1 .
$$
同じく $e\ge-x^{2-3\beta}/(2p^2)$ と
$$
 e'(x)=-\alpha(x)e(x)/x-F(x)\int_0^1(1-\alpha(|y-x|))F(y)F(|y-x|)dy
 \le -0.575 F(x).
$$
各微分は内部のコンパクト区間での絶対連続性とほとんど至る所の式でよい。積分中の微分は $y^{-\beta}$ と $|y-d|^{-\beta}$ 型の可積分な積で処理できる。[分布の比較](../../ratio_swell/stationary/origin.md) より $I\ge 0.5+0.525k$、従って $2C\ge1$。$F(d)$ の微分に掛かる $H_1(d)-2CF(d)$ は非正である。$1-1/F(x)\le1-x^\beta\le d\le1/F(d)$ より
$$
 f'\le -1.15 F(x)+F(d)(F(x)-1)\le -0.15 F(x).
$$

## 2　初期区間上の平均と分散

以下 $1/1024<a\le 1/100$ と仮定し、$M=F(a),\ X=M^2,\ j=P\mathbf1_{x<a},\ p_i=\int_0^a F^i=aM^i/(1-ib)$ とする。$L$ は距離核 $P$ のラプラシアン、$L_0$ は核 $P(\max(x,y))$ のものとする。平均ゼロで
$$
 Lz=P-A,\quad Lw=j-p_2,\qquad L_0z_0=P-A,\quad L_0w_0=j-p_2 .
$$
$Z=z-z(1),\ W_0=w_0+p_2,\ Z_0=z_0+k$ と書く。[終端の証明](../../ratio_swell/stationary/terminal.md) §§1–2 により解は非増加で、任意の非増加な試験関数に対し $z,w$ から $z_0,w_0$ に替えると内積は減らない。さらに核を1に落とすこともできる。端点で $-z(1)\le k,\ -w(1)\le p_2,\ z_0(1)=-k,\ w_0(1)=-p_2$ である。従って
$$
 \int_0^a Z^2\le \int_0^a Z_0^2,\qquad
 \int_0^a F Z\le \int_0^a F Z_0,\qquad
 \int_0^a Z_0\le p_2-a,\quad \int_0^a W_0\le p_2 .
$$
第1式では $(Z+Z_0)\mathbf1_{x<a}$ を使う。

$\mathcal Jg=g-x^{-1}\int_0^x g,\ m_0=xP(x)+\int_x^1P$ とすると、$\mathcal J L_0g=m_0\mathcal Jg$。$(0,a)$ 上で $\int(\mathcal Jg)(\mathcal Ji)=\int gi-a^{-1}\int g\int i$ である。ここで $m_0$ は非増加で、$m_0(a)\ge E:=\max(1,A-aXs/r)$。初期区間では $\mathcal Jz_0=\mathcal Jw_0=\mathcal JP/m_0$ かつ $\mathcal JF\,\mathcal JP\ge0$。よって
$$
 \begin{aligned}
 D_3&=p_3/E+(1-1/E)p_1p_2/a,\\
 \int_0^a F Z &\le D_3-p_1,\quad \int_0^a F W_0\le D_3,\\
 \int_0^a Z^2&\le (p_2-a)^2/a+(p_4-p_2^2/a)/E^2=:D_4.
 \end{aligned}
$$
特に $\int_0^a(F-M)W_0\le D_3-Mp_2$ は、共分散が変わらず平均 $p_1/a-M\ge0$ であることから従う。

$V_1=\int(P-1)^2,\ q(l)=\int(P-l)_+$ と置く。[終端の証明](../../ratio_swell/stationary/terminal.md) (4) と $q(l)\le k l^{-r/s}$ より
$$
 \|z\|_2^2\le\|z_0\|_2^2\le
 \min\left\{V_1-k^2,\ \frac{V_1}{A^2}
 +k^2\left(\frac{1.5(A^2+A+1)}{A^2}-1\right)\right\}=:N.
$$
実際、$1/(A-q)^3\le[1+(A^3-1)q/k]/A^3$、$\int_1^\infty q=V_1/2,\ \int_1^\infty q^2\le k^2s/(2r-s)<0.75k^2$ を使う。$\|Z\|_2^2\le N+k^2=:N_+$。この比較と前述の比較は $F$ を上で切り $P$ の $L^2$ 収束で極限を取ってよい。

## 3　感度の上界

[初期区間の変分](../../ratio_swell/stationary/prefix.md) (2) を用いる。そこでの解 $v$ をここでは $w$ とした。$U$ を核 $W$ のラプラシアン、$L_j$ を距離核 $j$ のものとする。$L\lambda=f-2Uz$ であり、§1 から $L^{-1}f$ は非増加。従って $\langle L^{-1}f,L_j z\rangle\ge0$。残りに [混合項](../../ratio_swell/global/hessian.md) §3 の $0.82$ の評価を用いて
$$
 -2\langle\lambda,L_jz\rangle
 \le 4(0.82)\sqrt N\,\|L_j z\|_2
 \le 4(0.82)(1.415)\,p_2\sqrt{ND_4}.
$$
最後は [初期区間の変分](../../ratio_swell/stationary/prefix.md) (3) で $\|\Delta_dz\|_2^2\le D_4$ としたものである。

一方、$w$ の端点の式を使うと
$$
 \begin{aligned}
 2\langle T,w-w(1)\rangle+2\langle2e-\mathcal Re,w\rangle
 &=2\langle f,w\rangle+2Cp_2\\
 &\le2\langle f+C,W_0\rangle
 \le 4J D_3+2(B+1.02p_1)p_2 .
 \end{aligned}
$$
実際、$x\le a$ で $T(x)\le(1-a)^{-\beta}(1+a)p_1$、$e(x)\le JF(x),\ -e(1-x)\le B$。$x>a$ では $f(x)\le f(a)$ を使えば、全域で $f+C\le 2J[M+(F-M)_+]+B+1.02p_1$ となる。§2 の最後の平均の比較と $\int W_0=p_2$ を使った。

重みだけの微分には [同じ証明](../../ratio_swell/stationary/prefix.md) §3 から
$$
 \begin{aligned}
 \dot B&\le1.01p_1,\\
 \langle\dot T,Z\rangle&\le [1.3/(1-a)+1.3(1+3a^p)]kp_1,\\
 \langle2\dot e-\mathcal R\dot e,z\rangle&\le 2J(D_3-p_1)+kp_1+
 a^p p_1(2p_3+1.01kp_1)+1.5a p_1\sqrt{N_+(V_1+2k+1)},\\
 -\dot Q(z,z)&\le [1.3(2k/(1-a))^2a+(1+3a^p)N_+a^p/p]p_1 .
 \end{aligned}
$$
ここでは $F(1-a)\le1.01$、$1+a+2a^p\le 1+3a^p$ とした。$\dot e$ の $y<a$ の項では $Z(1-y)\le k/(1-y)$ と
$$
 \int_0^a\frac{F(y)}{1-y}dy
 \le p_1+\frac{1}{1-a}\int_0^a yF(y)\,dy
 \le p_1(1+a/(2(1-a)))\le1.01p_1
$$
を使う。短い距離に対する最後の項は $3\|P\|_2\|Z\|_2\int_0^a dF(d)\,dd$ の上界で、同じく $\int_0^a dF(d)\,dd\le ap_1/2$ を用いる。

## 4　二次項の下界

$D=A+a(X/r-1),\ D_1=A+a(0.536X-0.1)$。$m_L(t)\le A+\int_0^t(P-1)$ なので $t\le a$ で $D$、$t\le a/10$ で $D_1$ が行和の上界になる。$x<a<y<1-x$ なら [減少分の評価](../../ratio_swell/stationary/terminal.md) (2) により
$$
 (z(x)-z(y))(w(x)-w(y))\ge
 \frac{P(x)(P(x)-X)}{D^2}
 +(D_1^{-2}-D^{-2})(P(x)-10^{2b}X)_+^2 .
$$
実際、各差はそれぞれ $(P(x)-X)/D,\ P(x)/D$ に対し、共通に $(D_1^{-1}-D^{-1})(P(x)-10^{2b}X)_+$ を追加できる。$w$ の方は $j$ の跳びを数える。

この領域で $W\ge0$、また
$$
 \int_a^{1-x}W(x,y)dy\ge I-2Jp_1-4x-x^p .
$$
第1項 $F(d)G(d,1-x-d)$ の全行積分は $(1-x)^3I$ 以上。$d<a-x$ で除く分は $G\le2J$ により $2Jp_1$ 以下、$d>1-2x$ で除く分は $F(d),F(t+d)\le1.01$ と $2t+d\le1+x$ により $1.5x^{1+p}$ 以下。$3I<3.4$ なので前者の縮小分と右端の損失を $4x$ で覆える。第2項は全行でも $x^p(2a/r+1/(1+r))/p\le x^p$ である。

上の二つの重み $P(P-X),\ (P-10^{2b}X)_+^2$ の積分はそれぞれ $aX^2$ の $L=1/0.0816-1/r$ 倍、$7.8$ 倍以上。後者では $10^{-0.0816}(1/0.0816-2/r+1)>7.8$ を使う。それぞれの重みによる $x^\nu$ の平均を $a^\nu$ で割ると
$$
 \frac{1/(h+\nu)-1/(1-2\cdot0.2296+\nu)}
 {\min(L,1/0.0816-2/r+1)}
$$
以下である。後者の重みには $a/10$ に縮尺を変えてから $(P-X)^2\le P(P-X)$ を用いる。上式は $\nu=1,p$ に対して順に $0.1,0.15$ 未満である。負の側は [既存の評価](../../ratio_swell/stationary/prefix.md) (4) を行和の上界 $D$ で使う。合わせて
$$
 \begin{aligned}
 Q(z,w)\ge{}&aX^2(I-2Jp_1-0.4a-0.15a^p)
 \big[(L-7.8)/D^2+7.8/D_1^2\big]\\
 &-1.18p_2[p_2+k(1-1/D)] .
 \end{aligned}
$$

## 5　最初の検査

感度の式で $2C(L_jz)(1)\le0$、$B\le A/2,\ J\le0.5+\min(0.15u^2,k/2),\ I\ge0.5+0.525k$ を使う。$a\le a_+=\min(0.01,M^{-100/23}),\ u\le u_+=\min(1,a_+M^{109/25}/0.045)$。実際 $v=aM^{1/b},\ 1/b<109/25$ である。[前巻の包絡](../../ratio_reef/stationary/far.md) §1 と同様に、$x<a$ に $X(a/x)^s$、$a\le x\le u$ に $\min(X,(u/x)^s)$ を使い積分すれば
$$
 \begin{aligned}
 k&\le k_+=\min(s/r,(s/r)[u_+(1-M^{-54/23})+a_+X]),\\
 V_1&\le\min\{11.5k,\ u_+(1/h-2/r+1)
 -(u_+M^{-100/23}-a_+)[X^2(1/h-1)-2X(1/r-1)]\}.
 \end{aligned}
$$
これらは $a,u$ に対し非減少な包絡から得た。§§3–4 の上界を $aM^4$ で割ると、$M,k$ を固定して $a$ を $a_+$ に上げてよい。$D_3/a$ は $E$ の減少により増加し、$D_4/a$ も同様である。二次項の正の行下界は正であることを検査する。$p_i/a$ には $b=0.23$ を使い、$D_3-p_1$ の減算側だけ $0.2296$ とする。$D_4/a$ の分散部分 $M^4[(1-4b)^{-1}-(1-2b)^{-2}]$ も $b$ について非減少である。

[検査](check.cpp) の first は $1\le M\le5,\ 0\le k/k_+\le1$ を二分し、全3,620箱で $S(a)/(aM^4)<-0.01004$ を得た。$M<(1024)^{0.23}<5$ である。これでは停留条件によりさらに純べきが延びる。従って $a>1/100$ となる。

## 6　終端の感度に初期区間の情報を入れる

$t=v/u\le\theta=1/8$ と仮定する。$s_*=2b,\ K=s/r,\ K_*=s_* /(1-s_*),\ \kappa=k/u$ と置く。$u$ の各区画で右端を $U$ とする。$100\theta U<1$ は $v\ge a$ と矛盾する。残りでは
$$
 X_+=(100\theta U)^s,\qquad \tau_l=l^{-r/s},\qquad \tau_+=X_+^{-r/s}
$$
として、$P(1/100)=(100v)^{s_*}\le X_+$ である。従って $\sigma(l)=|\{P>l\}|$ は
$$
 \sigma(l)/u=t l^{-1/s_*}+\eta(l),\qquad
 \eta(l)\ge0,\quad l^{1/s}\eta(l)\ \text{非増加},\quad
 \eta(l)=0\quad(l>X_+).
$$
実際、$l^{1/s_*}\sigma(l)/u$ は非増加であり、$l>X_+$ では $t$ に等しい。差から $l^{1/s-1/s_*}$ を掛けても非増加である。

[終端の証明](../../ratio_swell/stationary/terminal.md) (8)–(11) を $m=\infty$ で使う。$f_0=\kappa/K$ と書く。ここで (11) で左側の下限に置き換える直前までを使うと
$$
 \frac{S(u)}u\ge P_0+u\kappa^2(c+R_0/L_g)-R_0(1-u)\kappa+
 \int_1^\infty \frac{\sigma(l)}u Y_l\,dl .
$$
この式中の $Y_l$ に対して次の二つを強める。

1. (9) の $t_l$ を $u l^{-1/s}\min(1,f_0/(1-\tau_l))$ に下げ、$l>X_+$ ではさらに $\theta u l^{-1/s}$ との小さい方にする。$l^{1/s}\sigma(l)$ の非増加性により $k\ge \sigma(l)l^{1/s}K(1-\tau_l)$ である。実際の位置 $\sigma(l)$ の左で $P(y)\le l(\sigma(l)/y)^s$ なので、行和の上界 $m_l=A+\min(k,t_l(l/r-1))$ にもこの変更が使える。$\rho_l$ は旧値のまま小さく取る。検査では $f_0/(1-\tau_l)$ に対し各セルの左端を使い、分母が0のときはこの候補を外す。
2. (10) の $d_l$ を
$$
 d_l=A-\min\{k\tau_l,\ uK[\tau_l-(1-\theta)\min(\tau_l,\tau_+)]\}
$$
に上げる。これは $\int_l^\infty \sigma$ について、従来の上界と $X_+$ の左右で $\sigma/u\le l^{-1/s},\ \theta l^{-1/s}$ をそれぞれ使う上界を合わせたもの。$l=1$ で $f_0\le1-(1-\theta)\tau_+$ も得る。

セル端点を $l_i=(1+i/128)^2,\ i=0,\ldots,640$ とし、$w_i=\int_{l_i}^{l_{i+1}}l^{-1/s}dl$。各セルで $Y_l$ の下界 $y_i$ を求める。$G'$ の積分は直前のセルまでの下界、$N_l$ は今のセルまでの上界である。次の数が重要である。
$$
 H_0=\min\left(0,\ \min_{l_i<X_+}\frac{\sum_{j=0}^{i}w_jy_j}{\sum_{j=0}^{i}w_j}\right).
$$
これで $\int\eta Y\ge (\kappa-tK_*)H_0$ が従う。実際、非負非増加な $l^{1/s}\eta(l)$ を左からの指示関数の重ね合わせに分解すればよい。各セル内では定数 $y_i$ を使い、途中まで取った平均は両端の平均の間にある。$X_+$ がセルの内部でも右端まで数えて下界になる。

純べきの寄与には $T_*\le\int_1^\infty l^{-1/s_*}Y_l\,dl$ として次を使う。$N_{\mathrm{int}}$ を $\int_1^{36}N_l\,dl$ の上界、$N_{36}$ を $l\ge36$ の $N_l$ の旧式による上界とする。
$$
 T_*=\sum_i w_i(y_i-0.014(y_i)_+)
 -K\tau_{36}N_{\mathrm{int}}
 -N_{36}(s/h-K)36^{-h/s}.
$$
$s_*\ge45/98$ より $1\le l\le36$ で $0.986<36^{-4/1035}\le l^{1/s-1/s_*}\le1$。最後の二項は $l>36$ で $Y_l\ge-N_{\mathrm{int}}-(l-36)N_{36}$ を使った積分である。合わせて
$$
 \int_1^\infty (\sigma/u)Y_l\,dl
 \ge\kappa H_0+\theta\min(0,T_*-(45/53)H_0).
$$
ここでは $K_*\ge45/53$ と $H_0\le0$ を用いた。

非有界形には [非有界な形の積分極限](../../ratio_swell/stationary/moments.md) と同じ扱いができる。具体的には $F$ を高さ $n$ で切り、(9) と (10) の積分を $m=\infty$ の上界で扱ってから、分布を分解する前に極限を取る。$\sigma(l)\le u l^{-1/s}$ かつ $|Y_l|=O(l)$ なので優収束が使える。$u=1$ のときは $F(\min(x/\xi,1))$ を $\xi\uparrow1$ とする。$a>1/100$ なので $\xi$ が1に十分近ければ初期区間は $1/100$ を含み、比 $v/u$ は同じである。

検査関数 terminal は $u$ を128等分し、$u,f_0$ をさらに二分する。全1,152箱で $S(u)/u>0.000270$ となり、非定数停留点の $S(u)\le0$ と矛盾する。$u=1$ ではこの不等式に左極限を使う。これで $v/u>1/8$ が従う。

## 7　$H\le0$ の形は停留条件なしで先頭の 1/100 を純べきにできる

$b=b_*$ で $H[F]\le0$ とする。まず [右端の補題](../../ratio_peak/stationary/tail.md) により $[0.998,1]$ を定数1とし、それより左の指数を保った形 $G$ に替える。$\tau=\log F(0.998)$ とすると
$$
 H[G]\le e^{-3\tau}H[F]-(1-e^{-3\tau})\,2/1155\le0 .
$$
$\delta=1/1024,\ R=1/100$ とする。[短距離の検査](../short/README.md) により $Z_b(\delta)=\delta^{2b}G(\delta)^2>0.56$ である。この $Z_b$ は解の差 $Z$ と区別する。検査に使う大きい方の指数 $203/884$ から $b$ への変更で、$Z_b(\delta)$ は減らない。

$G_y$ を $(0,y)$ の指数だけ $b$ に替えた形とする。$y\le\delta$ なら
$$
 G_y(y)=G(y)\ge G(\delta)>\sqrt{0.56}\,1024^{0.2296}>1/0.299.
$$
[既存の短距離評価](../../ratio_swell/stationary/window.md) §3 の表の最後の行は $0.2284\le b\le0.230$ で有効であり、振幅だけを仮定する。この行から $S_{G_y}(y)<-0.28\,yG(y)^4$ となる。

$\delta\le y\le R$ では、$Z_b(y)=y^{2b}G(y)^2$ の非減少性より
$$
 v_y=yG(y)^{1/b}=Z_b(y)^{1/(2b)}
 >0.56^{625/287}>0.282 .
$$
二つの小数の比較は $0.56^{625}\cdot1024^{287}\cdot0.299^{1250}>1$ と $0.56^{625}>0.282^{287}$ で確認できる。$u_y=\sup\{x:G_y(x)>1\}\le1$ だから $v_y/u_y>0.045$。§§1–5 で停留条件を使ったのは、初期区間の長さと比の既知の下界を得る箇所と、感度の符号が出た後だけである。実際の $G_y$ に対しては $a$ を $y$ と読み替え、$M=G(y)\le1024^{0.23}<5$ と上の比を直接使える。$y$ が最初の切替位置である必要はない。従って $S_{G_y}(y)<-0.01\,yG(y)^4$ が成立する。

[先頭を置き換える微分](../../ratio_peak/stationary/README.md) を積分して
$$
 \boxed{H[G_R]\le H[G]-0.01\int_0^R(b-\alpha_G(y))G(y)^4\,dy\le0.}
$$
元の $H[F]<0$ か、どちらかの端で正の測度の変更があれば $H[G_R]<0$ である。したがって全形の非負性は、左の $1/100$ が純べき、右の $1/500$ が定数の形だけに限って判定できる。置換後も $Z_b(R)>0.56$ を保つ。

同じ操作は $H[F]\le10^{-4}$ にも使え、$H[G_R]\le10^{-4}$ を保つ。右端の式から $H[G]\le10^{-4}$ となり、[短距離の検査](../short/README.md) の仮定を満たすためである。特に置換後には $Z_b(R)=Z_b(\delta)>0.561$ であり、この値が $0.66$ 以下なら $Z_b(1/4)-Z_b(R)<0.114$ も得る。

## 再検査

リポジトリ直下から MSVC で実行する。区間演算と丸めの条件は [既存の検査](../../ratio_swell/stationary/README.md) と同じ。平方根の上界は二乗して検査する。旧 main の末尾が省略されているため C4715 の警告が出るが、この関数は呼ばれない。

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/far/check.cpp /Fe:current-far.exe
.\current-far.exe
~~~

今回の除外条件だけでは、$a>1/100$、$v/u>1/8$ の範囲にある一折れ点以外の停留点は排除できない。
