# 局所的な減衰率の上限 0.2297 で成立しない例

[English](README.en.md) · **日本語**

## 1　結合関数

$b=2297/10000$ とし、$0<x\le1$ に対して

$$
 P(x)=1+\frac{15b}{8-b}x^8-\frac{24b}{10-b}x^{10}
          +\frac{10b}{12-b}x^{12},\qquad
 F(x)=x^{-b}P(x)
$$

とする。$x>1$ には $F(1)$ で延長する。正整数 $n$ ごとに一つの無限列

$$
 f_n(r)=F(r/n)/F(1/n),\qquad r=1,2,\ldots
$$

を得る。各列は正、非増加、対数凸、凸、正則変動指数 0 であり、$f_n(1)=1$ を満たす。

実際、$g(t)=t^4(15-24t+10t^2)$ とおけば
$g(0)=0,\ g(1)=1,\ g'(t)=60t^3(1-t)^2\ge0$ である。
$P(x)-1=b x^b\int_0^x u^{-b-1}g(u^2)\,du$ から $P$ は非減少で、

$$
 1\le P(x)\le c=P(1)<1.1,\qquad
 -xF'(x)/F(x)=b\frac{1-g(x^2)}{P(x)}\in[0,b].
$$

この局所減衰指数は非増加で $x=1$ では 0。従って $(\log F)'$ は非減少で、定数延長を含めて対数凸である。
局所減衰指数の上下界を $\log x$ で積分すると、整数の全ての $r$ について

$$
 \left(\frac r{r+1}\right)^b\le f_n(r+1)/f_n(r)\le1
$$

となる。ここで $n$ は反例となる一つの鎖長を選ぶためのパラメータである。一つの列を固定したあと全ての鎖長で負になる、という主張は使わない。

## 2　連続量の定義

以下の積分区間は $[0,1]$ とする。
$A=\int F^2,\ M_4=\int F^4,\ k(x,y)=F(|x-y|)^2$、
$Lz=\int k(x,y)(z(x)-z(y))dy$ と置く。
$Lz=F^2-A$ を平均ゼロで解き、$z(1)$ は $x=1$ での方程式が定める値とする。
$k\ge1$ より平均ゼロの $L^2$ 空間で $L\ge I$。核の行積分が有界であり、解は一意に存在する。

$d=|x-y|,\ Rz(x)=z(1-x),\ \Delta z=z(x)-z(y)$ とし、$x<y$ で

$$
\begin{aligned}
 W(x,y)&=F(d)\int_x^{1-y}(2u+d)F(u)F(u+d)\,du,\\
 E(x,y)&=dF(d)F(x)F(y),\qquad T(x)=-W(x,1),\qquad B=\int E(x,1)\,dx,\\
 Q(v,v)&=\int_{x<y}W(x,y)(\Delta v)^2\,dx\,dy,\\
 H[v]&=B+\int T(x)(v(x)-v(1))\,dx\\
 &\quad+\int_{x<y} E(x,y)\Delta(2v-Rv)\,dx\,dy-Q(v,v).
\end{aligned}
$$

$W$ の積分は向き付きで、出口側で正になる。
$H=H[z],\ K=2H/A^2$ とする。この $K$ は $F$ に依存し、純粋なべき乗の $K(b)$ とは値が違う。
有限和との接続には本論の格子と連続量の比較を用いる。

## 3　残差による誤差保証

$D=Lv-(F^2-A)$、$\epsilon\ge\|D\|_2$ とする。
汎関数は定数に依存しないので $v$ を平均ゼロに移してよい。
$e=v-z$ とすると、

$$
 \|e\|_2\le\|e\|_L\le\epsilon,\qquad
 \|z\|_L\le\sqrt{M_4-A^2},\qquad
 |e(1)|\le\frac{|D(1)|+\sqrt{M_4}\epsilon}{A}=d_1 .
$$

ここで $\|e\|_L^2=\langle e,Le\rangle$。最後は端点の行に Cauchy–Schwarz を適用した。
$t=1-b,\ a=1-2b,\ C=c^3/t$ とおく。
$|W|\le C d^{-b}\le Ck$ は $F(x)\le cx^{-b}$ を用いて $[u(u+d)]^{1-b}/(1-b)$ の端点差を評価すれば従う。
また $|T|\le C(1-x)^{-b}$ で、$E$ の線形汎関数の係数の絶対値も $Cx^{-b}$ 以下。
従って

$$
 |H[v]-H|\le C\left(\frac{d_1}{t}+\frac{4\epsilon}{\sqrt a}
           +\epsilon(2\sqrt{M_4-A^2}+\epsilon)\right).
$$

最後の項は二次形式の差を $Q(e,2z+e)$ としてエネルギー内積で評価したもの。
試行関数の生成に使う近似解法に精度の仮定は要らない。


## 4　核の積分と検査手順

[certify_profile.py](certify_profile.py) は [既存の連続係数の検証](../../beta_positivity/root/README.md) §2 の基本演算だけを再利用する。
この例での $H$ の値は、純べき乗の零点の値にも符号にも依存しない。

$P(x)=\sum_m p_m x^m$ とする。$P$ の各次数は偶数なので、$w=u(u+d)$ とおくと
$P(u)P(u+d)$ は $w,d$ の多項式になる。
実際、$m>\ell,\ k_0=m-\ell$ の二項をまとめると

$$
 u^m(u+d)^\ell+u^\ell(u+d)^m
 = w^\ell\sum_{j=0}^{k_0/2}
     \frac{k_0}{k_0-j}\binom{k_0-j}{j}d^{k_0-2j}w^j .
$$

これは二根 $u+d,-u$ のべき和が $S_i=dS_{i-1}+wS_{i-2}$、
$S_0=2,\ S_1=d$ を満たすことから従う。$m=\ell$ の項は $w^m$ 一つだけ使う。
$dw=(2u+d)du$ だから、各単項式 $d^l w^j$ は $w^{-b}$ を掛けて積分すれば $d^l w^{j+t}/(j+t)$ に変わる。
これに $F(d)$ を掛けた結果を

$$
 W(x,y)=\sum_{m,q} h_{mq}\,d^{m-b}
   \left([(1-x)(1-y)]^q-(xy)^q\right)
$$

と書く。添字 $q$ は $t$ に非負整数を足したもの。$x<y$ で上端は $(1-y)(1-x)$、下端は $xy$ である。
従って $T(x)=\sum h_{mq}x^q(1-x)^{m-b}$。

$T_\lambda v(x)=\int|x-y|^{-\lambda}v(y)\,dy$ とおく。対称性と反射を用いると

$$
\begin{aligned}
 U_{mq}(v)&=\int x^q v(x)
   \left\{v(x)T_{b-m}[y^q](x)-T_{b-m}[y^qv(y)](x)\right\}\,dx,\\
 -Q(v,v)&=\sum h_{mq}\left(U_{mq}(v)-U_{mq}(Rv)\right).
\end{aligned}
$$

また $E$ の線形汎関数の係数は
$F(x)\sum_\ell p_\ell\{T_{b-\ell}[yF(y)](x)-xT_{b-\ell}[F(y)](x)\}$。
$L$ には $P^2$ の $\ell$ 次の係数を用い、$T_{2b-\ell}$ を使う。
$B,A,M_4,D(1)$ はべき関数またはベータ積分から評価する。

元の超幾何級数の公式では $\lambda\in(0,1)$ だったが、ここでは負の $\lambda$ も用いる。
$p,u>-1$ に対する $T_\lambda[y^p(1-y)^u](x)$ は、固定 $0<x<1$ では $\Re\lambda<1$ で正則。
二つの超幾何級数による表示も同じ半平面から $1+p-\lambda\in\mathbb Z$ の点を除けば正則である。
従って連結性と一致の定理により負の指数にも同じ公式が使える。共鳴点ではコードが停止する。
級数は 640 項で打ち切り、既存の関数が各回で比の上界と積分可能性を検査する。
打ち切り誤差は最初に除外する係数の絶対値の 4 倍を用いた。

試行関数 $v$ は $x^{-2b}/A$ を先頭項とし、残りは $x^p$ または $(1-x)^u$ の線形結合。
両端近くを含む選点の最小二乗で候補を選び、係数を固定した後、Arb による閉区間の計算で
$\int D^2$ と $H[v]$ を包含する。選点の近似値をそのまま符号判定に使うことはない。

## 5　結果と再現手順

Python 3.13 と python-flint 0.9.0 を使用した。[実行記録](results.txt) はリポジトリ直下で次のように再検査できる。

~~~sh
python -B generalN/general_coupling/extremal/certify_profile.py
~~~

$$
\begin{aligned}
 1.87830237&<A<1.87830238,\qquad 1<c<1.1,\\
 \epsilon&<6.45\cdot10^{-8},\qquad |D(1)|<1.24\cdot10^{-8},\\
 -0.000178140&< H[v] <-0.000178139,\qquad
 |H[v]-H|<1.45\cdot10^{-6},\\
 -0.000180&<H<-0.000176,\qquad
 -0.000102<K<-0.000100 .
\end{aligned}
$$

コードは本論に必要な $A<2,\ c<1.1,\ H<-10^{-5},\ K<0$ の成立を検査する。
したがって、格子収束を組み合わせれば、局所指数を $0.2297$ 以下に制限しても全サイズの正値性は保証できない。
固定した反例サイズの有限和は結合値について連続なので、$b$ をわずかに下げてもこの関数族に負の例が残る。

## 6　発見過程と数値実験

[explore.py](explore.py) は NumPy を用いた探索用の倍精度計算であり、[探索 CSV](exploration.csv) を生成する。

~~~sh
python -B generalN/general_coupling/extremal/explore.py
~~~

- clipped は $F(x)=\min(x,u)^{-b}\max(x/v,1)^{-b}$。$u=v=1$ が純べき乗である。
- polynomial は $g(t)=\sum_{j=R}^M\binom Mj t^j(1-t)^{M-j}$ を §1 の関係に入れたもの。$(M,R)=(6,4)$ が証明に使った例である。

両半区間を三乗変換して Gauss–Legendre 求積を使い、対角では二点差をゼロにした。
$Q$ の近似では、特異な主成分に対して
$\int W(0,y)dy\cdot(\int F^4-\sum_i w_iF(x_i)^4)/A^2$ の補正を加えた。
この近似には厳密な誤差保証はない。特に、$b=0.22965$、$(u,v)=(0.67,1)$ の $K\approx-0.00123$ は
さらに上限を詰めるための候補である。ここで負を保証したのは §1 の多項式による $b=0.2297$ の例である。
