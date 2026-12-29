# 正則変動列を固定した場合の極限と再反転

[English](regular.en.md) · **日本語**

## 定理

正の無限列 $f$ を一つ固定する。ある距離以降で非増加とし、ある $0\le\alpha<1/4$ について

$$
 \lim_{n\to\infty}\frac{f(\lfloor xn\rfloor)}{f(n)}=x^{-\alpha}
 \qquad (x>0)
$$

を仮定する。これを指数 $-\alpha$ の正則変動という。
$n=N-1$ とし、純べき乗の [連続係数](../../ja/generalN/beta_positivity/proof.md) を $K(\alpha)$ とすれば

$$
 \boxed{\displaystyle\lim_{n\to\infty}
             \frac{f(n)c_{n+1}[f]}{n}=K(\alpha).}
$$

従って $0\le\alpha<\beta_*$ なら十分大きな全ての $N$ で正、
$\beta_*<\alpha<1/4$ なら十分大きな全ての $N$ で負となる。
この符号の帰結には [純べき乗の零点の区間証明](../beta_positivity/root/README.md) と [極を除いた関数の符号](../research_zeta_asymptotics/04_critical_sign.md) を使う。
$\alpha=\beta_*$ の場合、極限値は 0 なので一般の列の符号はこれだけでは決まらない。
また、定理では有限個の初期値は正であれば任意であり、全サイズでの符号を指定することはできない。

## 1　特異点を含む一様な上界

$\alpha<b<1/4$ を一つ取る。$h=1/n$ とし、
$u_{n,j}=f(j)/f(n)$ とおく。定数 $c,C>0$ が存在して

$$
 c\le u_{n,j}\le C(jh)^{-b}\qquad (1\le j\le n).
 \tag{1}
$$

実際、十分大きい $j_0$ を選べば $j\ge j_0$ で $f$ は非増加かつ
$f(j)/f(2j)\le 2^b$ である。$j_0\le j\le n$ に対して $2^l j\ge n$ となる最小の非負整数 $l$ を取ると
$1\le u_{n,j}\le 2^{lb}\le 2^b(n/j)^b$。
$j<j_0\le n$ なら固定された比 $f(j)/f(j_0)$ を掛け、$n<j_0$ も有限個なので定数を緩めればよい。

さらに $j_n/n\to x>0$ なら $u_{n,j_n}\to x^{-\alpha}$。
実際、$0<\tau<x$ を固定して $\lfloor(x-\tau)n\rfloor,\lfloor(x+\tau)n\rfloor$ で $j_n$ を挟み、最終的な単調性と正則変動を使ってから $\tau\downarrow0$ とする。
なお元の隣接比条件を上限 $b_1<1/4$ で課し、正則変動も仮定した場合は、比を掛け合わせて $0\le\alpha\le b_1$ が直ちに従う。

## 2　方程式と端点値の収束

以下の積分は単位区間上とする。$x,y\in(0,1]$、
$p=\lceil nx\rceil,\ q=\lceil ny\rceil,\ X=ph,\ Y=qh$ として

$$
 F_h(x)=u_{n,p},\quad F(x)=x^{-\alpha},\quad g_h=F_h^2,\quad g=F^2,\quad
 A_h=\int g_h,\quad A=\int g,
$$

$$
 k_h(x,y)=u_{n,\max(1,|p-q|)}^2,\qquad
 a_h(x,y)=
 \begin{cases}u_{n,|p-q|}&p\ne q,\\0&p=q.\end{cases}
$$

$k_h$ と $a_h$ は異なるセルでは $k_h=a_h^2$ を満たす。
$F_h\to F$ は各点で成立し、$F_h\le Cx^{-b}$ なので $L^4$ でも収束する。
特に $g_h\to g$ は $L^2$ 収束で $A_h\to A$。
$d=|x-y|>0$ では
$\max(1,|p-q|)h\ge\max(h,d-h)\ge d/2$。
従って

$$
 k_h(x,y)\to k(x,y)=d^{-2\alpha},\qquad
 a_h(x,y)\to a(x,y)=d^{-\alpha},
$$

$$
 k_h(x,y)\le C^2(2/d)^{2b},\qquad a_h(x,y)\le C(2/d)^b.
$$

これらの上界の二乗は $4b<1$ により、単位正方形上でも、任意の固定 $x$ における行でも積分可能である。
行の二乗積分の上限も有限で、$x=1$ も含めて各行の $L^2$ 収束が従う。

$L_h v(x)=\int k_h(x,y)(v(x)-v(y))\,dy$ とし、$L$ も同様とする。
積分作用素部分は核の $L^2$ 収束により作用素ノルムで収束する。
乗算部分の係数 $m_h(x)=\int k_h(x,y)\,dy$ は一様有界で各点収束するので、固定した $v\in L^2$ に掛ければ優収束により $m_h v\to m v$ が $L^2$ で成立する。
従って $L_h v\to Lv$。平均ゼロ空間では $L_h\ge c^2 I$ で、$L\ge I$。
平均ゼロで $L_h z_h=g_h-A_h,\ Lz=g-A$ と解くと

$$
 \|z_h-z\|_2\le c^{-2}\big(
     \|(g_h-A_h)-(g-A)\|_2+\|(L-L_h)z\|_2\big)\to0.
$$

$z_h$ は方程式から各セルで定数である。端点では $g_h(1)=1$ であり、

$$
 z_h(1)=\frac{1-A_h+\int k_h(1,y)z_h(y)\,dy}{m_h(1)}
       \longrightarrow\frac{1-A+\int k(1,y)z(y)\,dy}{m(1)}=z(1).
$$

これは $L^2$ 収束から点評価を直接推論せず、端点の行の強収束と $m_h(1)\ge c^2$ を使ったものである。

$\mathcal R$ を区間の反射とする。
[入口のずれ](finite_negative.md) に対応して $b_h(p)=u_{n,n-p}^2$（$p<n$）、$b_h(n)=1$ とし、$L_h d_h=b_h-\mathcal Rg_h$ を平均ゼロで解く。
$b_h$ は $g_h$ の並べ替えであり、
$0<x<1$ で $b_h(x)\to(1-x)^{-2\alpha}$。
$p<n$ なら $(n-p)h\ge(1-x)/2$ なので、$b_h$ も定数倍の $(1-x)^{-2b}$ 以下。
よって $b_h-\mathcal Rg_h\to0$ は $L^2$ で成立し、$\|d_h\|_2\to0$ となる。

## 3　三角形重みと汎関数

[有限和の比較式](finite_negative.md) §1 に従い、
$V=h\lceil nv\rceil$ として

$$
 M_h(x,y)=\int(2V-X-Y)a_h(x,v)a_h(y,v)\,dv,\qquad
 W_h=a_h M_h .
$$

各行の $L^2$ 収束と $|V-v|\le h$ により $M_h$ は一様有界で、
各点で $M(x,y)=\int(2v-x-y)a(x,v)a(y,v)\,dv$ に収束する。
従って $W_h\to W=aM$ は対角を除き各点で成立し、定数倍の $d^{-b}$ が優関数となる。
§2 と同じ議論で $W_h$ を重みとするラプラシアンは一様有界かつ強収束する。
このため

$$
 Q_h(z_h,z_h)\to Q(z,z),\qquad Q_h(z_h,d_h)\to0,
$$

ここで $Q_h(v,w)=\int_{x<y}W_h(x,y)(v(x)-v(y))(w(x)-w(y))\,dx\,dy$。
端点の行についても $T_h=-W_h(\cdot,1)\to T=-W(\cdot,1)$ が $L^2$ で成立する。

$E_h(x,y)=|X-Y|a_h(x,y)F_h(x)F_h(y)$ は各点 $x\ne y$ で
$E=dF(d)F(x)F(y)$ に収束する。
$|X-Y|a_h(x,y)\le C$ なので $C^3(xy)^{-b}$ を優関数として $E_h\to E$ は正方形でも端点 $y=1$ の行でも $L^2$ 収束する。
従って $B_h=\int E_h(x,1)dx\to B=\int E(x,1)dx$ であり、
$\mathcal E_h(v)=\int_{x<y}E_h(x,y)(v(x)-v(y))dx\,dy$ も汎関数ノルムで収束する。

格子振幅を $u_{n,p}$ とした有限和の恒等式は、$c_N$ が結合の $-1$ 次同次であることから

$$
\begin{aligned}
 \frac{A_h^2 f(n)c_{n+1}[f]}{2n}
 &= B_h+\int T_h(z_h-z_h(1))+\mathcal E_h(2z_h-\mathcal Rz_h)\\
 &\quad-Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h).
\end{aligned}
$$

以上で右辺の極限は $B+\int T(z-z(1))+\mathcal E(2z-\mathcal Rz)-Q(z,z)$。
$F(x)=x^{-\alpha}$ なのでこれは純べき乗での $A^2 K(\alpha)/2$ に一致する。定理が従う。

## 4　有限反例への適用

[明示反例](finite_negative.md) の $m=2^{1024}$ とその列 $f$ を以後固定する。
$f(n)=f(m)>0$ が $n\ge m$ で成立し、$\alpha=0,\ K(0)=1$。
従って

$$
 c_3[f]>0,\qquad c_{m+1}[f]<0,\qquad
 c_{n+1}[f]\sim n/f(m)>0\quad(n\to\infty).
$$

最初の符号は $f(1)=1$ の三点式 $c_3=2f(2)(3-f(2)^2)/(1+f(2)^2)^2$ から従う。
一つの列で、正、負、再び正となるサイズが存在する。途中のゼロや他の反転の有無は主張しない。

さらに $\tilde f(r)=\max(r^{-1/5},f(m))$ とおく。
この列は $f(1)=\tilde f(1)=1$ を満たし、十分遠方では $f$ と完全に同じである。
$\log\tilde f$ は二つの凸関数の最大値なので対数凸であり、隣接比の上限指数を $1/5$ とできるため
[全サイズの正値性](ratio/README.md) が従う。
従って、同一の定数尾部を持ち、同じ $b=0.2297$ の隣接比条件を満たす正・非増加・対数凸な二列でも、全サイズ正値性の真偽は異なる。
