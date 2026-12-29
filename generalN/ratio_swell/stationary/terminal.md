# 末尾を定数とする位置の感度を下から抑える

[English](terminal.en.md) · **日本語**

[原点側](origin.md) と同じ記号を使う。$0<u<1$、$[u,1]$ 上で $F=1$、$M\le M_c(u)$ のとき、切替回数と形によらず $S(u)>0.1u$ を示す。ここで $u$ が最後の切替位置そのものである必要はない。一定形は既知なので $k>0$ とする。

## 1　解の二つの比較

$L$ は距離核 $P(|x-y|)$ のラプラシアン、$L_0$ は $P(\max(x,y))$ によるものとする。以下 $g=P-1,\ a_u(x)=\mathbf1_{x<u}$ と置く。$L_h$ は距離核 $h(d)=\mathbf1_{d>u}$ のラプラシアンである。

[折れ点の微分](../../ratio_tide/global/README.md) と同じく $F\exp(\theta a_u)$ における微分をドットとし、$w=\dot z$ とする。$\dot P=2(P-h)$ なので
$$
 Lw=2(a_u-u+L_h z). \tag{1}
$$
$z,w$ と $L_0 v=P-A$ の解 $v$ は全て平均ゼロに取り、いずれも非増加となる。

この単調性と以下の不等式を確認しておく。$m_L(t)=\int_0^t P+\int_0^{1-t}P$ とすると、非増加な関数 $j$ について、測度の意味で
$$
 -d(Lj)\ \le\ m_L(-dj).
 \tag{2}
$$
実際、左からの指示関数 $j=\mathbf 1_{x<t}$ では、跳びの両側で $Lj$ は非減少、跳びの大きさは $m_L(t)$ である。非負の重ね合わせで (2) を得る。核 $P(\max(x,y))$ でも対応する行和で同じ証明が使える。従って $I_{\rm op}-L/6$ と $I_{\rm op}-L_0/6$ は非増加性を保つ。平均ゼロ空間で両ラプラシアンは1以上、行和は $2.6$ 以下なので幾何級数により逆も非増加性を保つ。[既存の単調性](../../ratio_tide/branch/README.md) と同じ議論である。一方 $L_h$ では距離について核が非減少なので $L_h$ 自体が非増加性を保つ。この性質も左からの指示関数で確かめられる。よって (1) の右辺は非増加となる。$z,w$ の差には特に
$$
 -dz\ge \frac{-dP}{m_L},\qquad -dw\ge \frac{-d(Lw)}{m_L}
$$
が使える。$w$ の端点値は (1) の行で与えられ、右辺は $u$ を除き連続、$w$ の跳びは測度に含める。

**平均による比較。** 非増加な試験関数 $j$ に対して
$$
 \langle j,z\rangle\le\langle j,v\rangle .
$$
実際、$L_0 i=j-\int j$ とおくと $i$ も非増加。核の比較から $\langle i,L_0z\rangle\le\langle i,Lz\rangle=\langle i,L_0v\rangle$。特に
$$
 \langle z,Lz\rangle\le\langle v,L_0v\rangle,\qquad
 \langle z,L_hz\rangle\le\langle v,L_hv\rangle,\qquad
 \int_0^u z\le(1-u)k. \tag{3}
$$
真ん中は $L_hz,L_hv$ を順に使う。最後は $v=1-A=-k$ が $x>u$ で成り立つことから従う。

## 2　振幅の分布とエネルギー

[区間平均の恒等式](../../ratio_crest/sensitivity/lower.md) の記号を $\mathcal Jj=j-x^{-1}\int_0^xj$ とする。平均ゼロ上で $\mathcal J$ は等長、$\mathcal J L_0 j=m_0\mathcal Jj$、$m_0=xP(x)+\int_x^1P$ である。上限 $m\ge M$ を取り、[振幅分布](origin.md) §1 の $\sigma,q$ によって
$$
 -x\mathcal JP=q(P(x)),\qquad m_0=A-q(P(x)).
$$
よって
$$
 \begin{aligned}
 \langle v,L_0v\rangle&=-k^2+\int_1^{m^2}
 \left[\frac{A^2}{(A-q(l))^2}-1\right]dl,\\
 \|v\|_2^2&=-k^2+\int_1^{m^2}\frac{2Aq(l)}{(A-q(l))^3}\,dl . \tag{4}
 \end{aligned}
$$
実際、$j=1,2$ に対し $\phi_j(y)=y^2/(A-y)^j$ とすると左辺は $\int_0^1\phi_j(q(P(x)))dx/x^2$。原点で $q(P(x))=O(x)$ なので部分積分して $-k^2+\int \phi_j'(q(P(x)))d(q(P(x)))/x$ となる。$-dq(l)=\sigma(l)dl$ であり、$-dP(x)$ に関してほとんど至る所で $\sigma(P(x))=x$ なので (4) を得る。正の長さの平坦区間は高々可算で、対応する水準は $dl$ で無視できる。

$x<y,\ y-x>u$ なら $v(y)=-k$ なので $\langle v,L_hv\rangle=\int_0^u(1-u-x)_+(v(x)+k)^2dx$ となる。$\epsilon=u/100$、
$$
 L_g=4.62+\frac{(2u-1)_+}{1-u+\epsilon}
$$
とすれば、$\int_0^u (v+k)=k$ と $\int_0^u dx/(\epsilon+\min(x,1-u))\le L_g$ に Cauchy–Schwarz を使い
$$
 \langle v,L_hv\rangle\le(1-u+\epsilon)(\|v\|_2^2+k^2)-k^2/L_g .
 \tag{5}
$$
$\log(101)<4.62$ は指数関数の第18次までで確認する。

## 3　二次項に使う行和

$z,w$ の非増加性と [行の末尾和](../../ratio_crest/sensitivity/lower.md) §1 により
$$
 2Q(z,w)\le1.21\langle z,Lw\rangle
 =2.42\left(\int_0^u z+\langle z,L_hz\rangle\right).
$$
$W$ のみの微分について $\dot Q(z,z)\le c\langle z,Lz\rangle$ を得たい。まず $c=3\cdot0.605=1.815$ は常に使える。$W$ の第2項を捨て、第1項の微分を元の3倍に上げればよい。

$$
 c_0(v)=\min\{1.815,\ v(1.82+0.75(v-0.4)_+)\},\qquad
 c=c_0\big(\max(1/4,(\lceil128u\rceil+1)/128)\big)
$$
も使える。以下で確認する。

まず、長さ1に規格化した行を扱う。$v_0=i/128,\ 32\le i\le128$ とする。$\widehat F(1)=1$、非増加の許容形で、対数振幅の変分が $\mathbf 1_{x<v}$、$v\le v_0$、かつ $\widehat F(x)=1$ が $x\ge v$ で成立するとする。$F_+(x)=\max(1,(v_0/x)^\beta)$ とし、$G_+$ はこの関数での [原始関数](../../ratio_tide/global/quadrature.md) §1 である。距離 $d$ の行重み $\widehat W^+(d)=\widehat F(d)\widehat G(d,1-d)$ に三つの指示関数をそれぞれに掛ければ
$$
 \dot{\widehat W}^+(d)\le\widehat F(d)\big[
 \mathbf1_{d<v_0}G_+(d,1-d)+G_+(d,\min(v_0,1-d))+G_+(d,(v_0-d)_+)
 \big].
$$
$d\in[x_0,x_1]$、幅 $1/2048$ のセルで、角括弧中の指示関数と積分上端には $x_0$、$G_+$ の第一引数には $x_1$ を入れた値を $g_+$ とする。実際 $(2t+d)F_+(t+d)$ は $d$ について非減少であり、$t+d>1$ まで $F_+=1$ で延ばしてよい。$m_+=F_+(x_0)$、ただし $x_0=0$ のセルでは最大値を全実数に広げてよい。$c_1=c_0(v_0)$ とすると
$$
 \dot{\widehat W}^+(d)-c_1\widehat F(d)^2\le \max_{1\le X\le m_+}(g_+X-c_1 X^2).
$$
[検査の row 関数](check.cpp) は $c_1<1.815$ の各 $v_0$ で、このセル上界の全ての末尾和が負であることを確認する。セル内でも積分は線形なので同じ結論になる。$c_1=1.815$ なら既知の行の評価を使う。すなわち $0.605$ の格子不等式で最初の行を取り、連続極限に移したものである。有界連続な形では任意の末尾積分がリーマン和の極限になる。

**実際の行へ戻す。** 左の点 $x$ を固定し、$a=1-x$ とする。$d$ を $a$ で割り $\widehat F(t)=F(at)/F(a)$ とすると、$W$ の第1項 $F(d)G(d,1-x-d)$ の微分は規格化した行の微分の $a^2F(a)^3$ 倍、$P(d)$ は $\widehat F(d/a)^2$ の $F(a)^2$ 倍となる。微分では基準の定数 $F(a)$ を固定する。$a\ge u$ のとき $F(a)=1,\ v=u/a$、$v_0=\max(1/4,\lceil128v\rceil/128)$ とすれば、末尾積分を比べる係数は $a^2 c_0(v_0)$ である。$a v_0\le\max(1/4,u+1/128)$ で、$c_0$ は非減少、$c_0(t)/t^2$ は非増加なので $a^2 c_0(v_0)\le c$。$a<u$ では三つの指示関数を全て1とする。係数は $1.815a^2 F(a)\le1.815u^2\le c$。従って実際の行の全末尾積分で比較できる。$(z(x)-z(x+d))^2$ は距離について非負非減少なので、これを掛けても同じ比較ができる。

## 4　正の項を測度で数える

$E(x,y)=(y-x)F(x)F(y)F(y-x)$、$0<x<y<1$ として
$$
 \Omega(t)=\int_{x<t<y}\big(2E(x,y)+E(1-y,1-x)\big)dxdy,\qquad
 \overline F_t=t^{-1}\int_0^tF
$$
と置く。$z$ による $E$ 項は $\int\Omega(-dz)$ である。
$$
 \begin{aligned}
 \Omega(t)&\ge t(1-t)(\overline F_t+1/2),\\
 \dot\Omega(t)&\ge t(1-t)\overline F_t+t u(u-t)(2\overline F_t+1/2)
             +t j(1-t/2-j/2),\qquad
 0<t\le u,\quad j=\min(u,1-t).
 \end{aligned} \tag{6}
$$
第1式で $2E$ の項は $F(x)$ だけ残す。$F(x)$ と $y-x$ がともに $x$ について非増加である。第2式ではさらに、$2E$ の $x<u$ による1回、$y<u$ なら $d<u$ でもある分を2回数える。反射項は $y<u$ なら $d<u$ である分と、$1-y<u$ の分を数える。最後の長さが $j$ である。

**線形関数による比較。** $\ell(x)=1-2x$、$\Lambda=\min(A,\max(1+0.23u,(2u)^s))$ とすると
$$
 (L\ell)'(x)=-2\big(xP(x)+(1-x)P(1-x)\big)\ge-2\Lambda .
$$
括弧内が $A$ 以下なのは区間平均から分かる。二つの引数が $u$ 未満なら $x^{1-s}$ の凹性を使う。一方だけ $u$ 未満なら、$x(P(x)-1)\le su r^{r/s}<0.23u$ を使う。よって
$$
 \int t(1-t)(-dw)=\langle\ell,w\rangle\ge
 \Lambda^{-1}\langle L\ell,w\rangle
 =\Lambda^{-1}\int t(1-t)(-d(Lw)).
$$
不等号は $w$ の非増加性による。$T(x)\ge x$ と (2)、(6) を合わせると
$$
 \begin{aligned}
 \langle T,w-w(1)\rangle+\int\Omega(-dw)
 \ge \int \Psi(t)(-d(Lw)),\\
 \Psi(t)=\frac{3t(1-t)}{2\Lambda}
 +\frac{t(1-t)(\overline F_t-1)}{m_L(t)}
 +\frac{\int_0^t T(x)dx}{m_L(t)} .
 \end{aligned} \tag{7}
$$
また $\dot T\ge0,\ Z\ge0$ なので $\langle\dot T,Z\rangle$ は捨ててよい。

**$u$ での寄与。** $m_L\le D_*=1+2k$ である。$T$ の積分中にある振幅のうち $F(t)$ だけ残せば
$$
 \int_0^u T(x)dx\ge\frac{u^2}2+\int_0^u(u-t)(1-u/2+3t/2)(F(t)-1)dt
 \ge\frac{u^2}2+(1-u/2)\frac{uC}2.
$$
最後は $u-t,\ F(t)-1$ がともに非増加であることを使った。$C\ge uX$、$X=(k/u)K_1(m)/K_2(m)$ とする。(1) の $2a_u$ による (7) への寄与を使うと
$$
 \frac{\dot B+2\Psi(u)}u\ge
 1+X+B_{\rm extra}
 +\frac{2X(1-u)+u+(1-u/2)uX}{D_*}+\frac{3(1-u)}{\Lambda}
 =:P_0. \tag{8}
$$
$u\le1/2$ なら $B_{\rm extra}=0$。$u>1/2$ なら $y=(1-u)/u$ として $B_{\rm extra}=(X+y-y^p/p)_+$ でよい。実際 $\dot B=\int_0^u F(x)F(1-x)dx$ で、反射した余剰の積分は $C-\int_0^{1-u}(F-1)$。最後の積分に $(u/x)^\beta$ の上界を用いた。

**残る寄与。** $t\le u$ における左からの指示関数 $a_t$ に対して
$$
 -d(L_h a_t)=(1-u-t)_+\delta_t
  +\mathbf1_{0<x<\min(t,1-u)}dx
  +\mathbf1_{u<x<u+\min(t,1-u)}dx .
$$
実際 $x<t$ では $L_h a_t=(1-u-x)_+$、$x>t$ では $-\min(t,(x-u)_+)$。この測度は非負なので、$L_h z$ の減少分を評価するときには (2) の $-dP(t)/m_L(t)$ による $a_t$ の重ね合わせだけを残してよい。$t>u$ では $-dP=0$ である。上式の中央の区間は捨て、最後の区間では $\Psi(x)\ge 1.5u(1-u-t)_+/\Lambda+u^2/(2D_*)$。この二つの寄与と $\int\dot\Omega(-dz)$ の下界を次にまとめる。


## 5　水準ごとの積分にまとめる

$-dP(t)$ から $l=P(t)$ に移すと $t=\sigma(l)$。各 $1<l<m^2$ で次の記号を使う。
$$
 \begin{aligned}
 z_l&=\sqrt l,\quad t_l=u l^{-1/s},\quad U_l=(1-u-t_l)_+,\quad
 j_l=\min(u,1-t_l),\\
 m_l&=A+\min(k,t_l(l/r-1)),\qquad
 \rho_l=\min(1,(1-u)/t_l).
 \end{aligned}
$$
$t\le t_l\le u$ であり、$m_L(t)\le A+\int_0^t(P-1)\le m_l$。最後は $P(x)\le(u/x)^s$ を $t_l$ まで積分したものである。以下の $G_l(Y)$ は $Y$ の一次式である。
$$
 \begin{aligned}
 G_l(Y)={}&\frac{(1-t_l)Y+(u-t_l)u(2Y+1/2)+j_l(1-t_l/2-j_l/2)}{m_l}\\
 &+\frac{2}{m_l}\left\{
 U_l(1-t_l)\left(\frac{1.5}{\Lambda}+\frac{Y-1}{m_l}\right)
 +\frac{1.5uU_l}{\Lambda}+\frac{u^2\rho_l}{2D_*}\right\}.
 \end{aligned} \tag{9}
$$
第1行は (6) の第2式を $t m_L(t)$ で割った下界である。最後の $j(1-t/2-j/2)$ は $t$ について非増加。第2行は (7) のうち $2L_hz$ による部分を、前節末尾の方法で評価して $t$ で割った下界である。$\Psi(t)$ では最後の項を捨てた。従って残る正の寄与は $\int \sigma(l)G_l(\overline F_{\sigma(l)})dl$ 以上である。$\sigma(l)=0$ の項はゼロとする。

平均を $\sqrt l$ に落とさず、恒等式
$$
 \sigma(l)\overline F_{\sigma(l)}
 =\sigma(l)\sqrt l+\int_l^{m^2}\frac{\sigma(v)}{2\sqrt v}dv
$$
を使う。これにより積分の順を入れ替えると、残る正の寄与の下界は
$$
 \int_1^{m^2}\sigma(l)
 \left(G_l(z_l)+\frac{1}{2z_l}\int_1^l G_v'(z_v)dv\right)dl
$$
となる。プライムは (9) の $Y$ による微分を表す。

**負の寄与。** $R_0=2.42$ とし、[分布の上界](origin.md) (1) から
$$
 d_l=A-\frac{k}{K_2(m)}\frac{s}{r}(l^{-r/s}-m^{-2r/s})
 \le A-q(l).
$$
式 (3)–(5) と第3節を合わせる。(4) の第1式の積分核は $q(l)(A+(A-q(l)))/(A-q(l))^2$ であるから
$$
 \begin{aligned}
 \dot Q(z,z)+2Q(z,w)
 &\le R_0(1-u)k-(c+R_0/L_g)k^2+\int_1^{m^2}q(l)N_l\,dl,\\
 N_l&=\frac{2R_0(1-u+\epsilon)A}{d_l^3}+\frac{c(A+d_l)}{d_l^2}.
 \end{aligned} \tag{10}
$$

**検査式。** 最後の積分も順を入れ替える。$\kappa=k/u,\ f=\kappa/K_2(m)$ として
$$
 \begin{aligned}
 Y_l&=G_l(z_l)+\frac1{2z_l}\int_1^l G_v'(z_v)dv-\int_1^l N_vdv,\\
 \boxed{\displaystyle \frac{S(u)}u
 \ge P_0+u\kappa^2(c+R_0/L_g)-R_0(1-u)\kappa
      + f\int_1^{m^2} l^{-1/s}\inf_{1\le v\le l}Y_v\,dl .}
 \end{aligned} \tag{11}
$$
実際、積分の順を入れ替えた段階の積分は $\int\sigma(l)Y_l\,dl/u$。$Y_l$ を左側での下限に替えれば非増加になるので、[原点の計算](origin.md) §1 の平均の比較が使える。このまとめ方により、正負の項を別々の分布で最悪化したときに失う余裕を保つことができる。

[有限検査](check.cpp) は $u$ の各区画 $[i/128,(i+1)/128]$ で、$M_c((i+1)/128)$ の区間上端を $1/4096$ 単位で上に丸めて $m$ とする。係数 $c$ と $\Lambda$ の上限には $u$ 区画全体を使う。$B_{\rm extra}$ に現れる $y-y^p/p$ は $0\le y\le1$ で非増加なので、区画の $u$ の下端で評価する。$l$ の分割点は $(1+(m-1)j/512)^2$、$0\le j\le512$。$G'$ は非負なので累積下界には一つ前までのセルを、$N$ の累積上界には今のセルを含める。$N$ には $d_l$ のセル左端を使う。各セルでの $Y$ の下界を左からの最小値で置き換え、$l^{-1/s}$ のセル積分を掛ける。$u$ と $f$ を必要に応じて二分した全閉区間で (11) の右辺が $0.1$ より大きい。これで主張を得た。
