# 連続係数 $K$ の最初の零点を挟む計算機援用証明

[English](README.en.md) · **日本語**

[連続係数の定義](../../../ja/generalN/claude_beta_star/report.md) §3.2–3.3 を用いる。ここでの結論は

$$
 K>0.54\quad(0\le\beta\le0.22),\qquad
 K'<-28\quad(0.22\le\beta\le0.23),
$$

$$
 \boxed{0.2298032773285294<\beta_*<0.2298032773285295}
$$

である。両端の $K$ は順に正、負であるため、$\beta_*$ は $[0,0.23]$ 上の唯一の零点である。十進有理数 $0.2298033$ では $-1.914\cdot10^{-6}<K<-1.913\cdot10^{-6}$。ここでは有限格子からの収束は仮定せず、連続方程式自体を評価する。

[certify.py](certify.py) をリポジトリのルートから次のように実行する。検証環境は Python 3.13.17 と python-flint 0.9.0。[実行記録](results.txt) の末尾は PASS になる。

~~~text
python -m pip install python-flint==0.9.0
python generalN/beta_positivity/root/certify.py
~~~

既にパッケージがあればインストールは不要である。コードはローカルの .codex_math_dependencies も参照する。指数と節点には有理数、数値の包含には Arb の実数球と多項式を用いた。試行関数の選択だけに使う近似線形解法の精度は証明に影響しない。

## 1　実数点での残差保証

$s=2\beta,\ r=1-s,\ q=1-\beta$ とし、
$T_t f(x)=\int_0^1|x-y|^{-t}f(y)\,dy$、
$L f=(T_s1)f-T_sf$、$R f(x)=f(1-x)$ と置く。
$g=1-rx^{-s}$ に対して $L\varphi=g$ を平均ゼロで解く。
平均ゼロの関数では $\langle f,Lf\rangle\ge\|f\|_2^2$ なので解は一意である。
$T_s$ は $L^2$ を連続関数に写す。実際、$|x-\cdot|^{-s}$ は平行移動について $L^2$ 連続である。したがって $\varphi(1)$ は方程式により定義できる。

試行関数 $f$ に対して $D=Lf-g,\ \epsilon\ge\|D\|_2,\ d=\sqrt{1-2s}$ とする。
以下では必要なとき $f$ から平均を引く。この操作で $D$ も $K[f]$ も変わらない。
$e=f-\varphi$ と書くと

$$
 \|e\|_2\le\|e\|_L\le\epsilon,\qquad
 \|\varphi\|_L\le\|g\|_2=s/d,\qquad
 |e(1)|\le r(|D(1)|+\epsilon/d)
$$

を得る。ここで $\|e\|_L^2=\langle e,Le\rangle$。最後の評価は $Le(1)=D(1)$ による。

$\mathrm B$ はベータ関数とし、$K[f]=2r(F_1+F_3+r\mathrm B(q+1,q))+F_2$ を次の形で計算した。

$$
\begin{aligned}
 F_1&=q^{-1}\int x^q(1-x)^{-\beta}(f(1)-f(x))\,dx,\\
 E(v)&=\int x^qv\{vT_\beta[x^q]-T_\beta[x^qv]\}\,dx,\\
 F_2&=2q^{-1}\{E(f)-E(Rf)\},\\
 F_3&=\int x^{-\beta}(2f-Rf)
           \{xT_\beta[x^{-\beta}]-T_\beta[x^q]\}\,dx .
\end{aligned}
$$

積分区間はすべて $[0,1]$。出口からの座標に反転した。$F_2$ では差の積 $\Delta f\,\Delta(Rf)$ が反転で不変、重みが反転で奇なので交差項が消える。$F_3$ は順序付きの二重積分の片側で変数を交換し、核の因子を $(x-y)|x-y|^{-\beta}$ とした。

$h=1/(q\sqrt r)$ と置く。各汎関数 $F_i$ の誤差上界は

$$
 d_1=r(|D(1)|+\epsilon/d)\mathrm B(q+1,q)/q+h\epsilon,\quad
 d_2=2\epsilon(2s/d+\epsilon)/q,\quad d_3=3h\epsilon.
$$

実際、$F_1$ の積分重みと $F_3$ の中括弧に $x^{-\beta}$ を掛けたものの $L^2$ ノルムはいずれも $h$ 以下。後者には $\int |x-y|^q y^{-\beta}dy\le 1/q$ を使う。$F_2$ の二重積分の重みの絶対値は $|x-y|^{-s}/q$ 以下なので、差の積に Cauchy–Schwarz を用いればよい。従って $|K-K[f]|\le2r(d_1+d_3)+d_2$。

## 2　積分の包含方法

試行関数は $x^p(1-x)^u$ の有限和で、先頭を $-r^2x^{-s}$ に固定した。fit 関数の残りの係数は選択後に二進有理数として固定する。$D(1)$ はベータ積分で直接評価した。$\int D^2$ と $F_i$ は両半区間で以下の収束級数を用いる。

$H(a,b;c;x)={}_2F_1(a,b;c;x)$、$a=1+p-t$ と書く。用いる全ての conv で $p,u>-1,\ 0<t<1,\ a>0,\ a\notin\mathbb Z$ である。左半区間では

$$
\begin{aligned}
 T_t[x^p(1-x)^u]
 &=\mathrm B(a,1+u)H(t,-a-u;1-a;x)\\
 &\quad +x^a\{\mathrm B(1+p,1-t)+\mathrm B(-a,1-t)\}
                   H(1+p,-u;1+a;x).
\end{aligned}
$$

右半区間では $p,u$ を交換して $1-x$ で展開する。ベータ関数は $\Gamma(A)\Gamma(B)/\Gamma(A+B)$ とし、分母の極では逆ガンマ関数を使う。

**公式の確認。** 積分を $y=x$ で分ける。$y<x$ は $y=xv$ として第2行の最初のベータ項になる。$y>x$ の部分は $y=1-(1-x)v$ より

$$
 (1-x)^{1+u-t}\mathrm B(1+u,1-t)H(-p,1+u;2+u-t;1-x).
$$

級数の係数漸化式から、これは
$x(1-x)Y''+[1-a-(1+t-a-u)x]Y'+t(a+u)Y=0$
を満たす。同じ式に代入すると、表示した $H(t,-a-u;1-a;x)$ と $x^aH(1+p,-u;1+a;x)$ が独立な二解となる。
$a>0$ では $x\downarrow0$ の極限から前者の係数が $\mathrm B(a,1+u)$ となる。後者の係数はまず $-1<p<t-1$ とし、$x^{-a}$ を掛け $y=xv$ で極限を取ると
$\int_1^\infty(v-1)^{-t}v^p\,dv=\mathrm B(-a,1-t)$ となる。$y\ge1/2$ の部分はこの極限で消える。固定した $x\in(0,1)$ で関数と導関数の二式から決まる係数は、$\Re p>-1$ から $a\in\mathbb Z$ の点を抜いた連結領域で正則なので、この同一式は $a>0$ にも延びる。

**打ち切り誤差。** $z=2x$ とし、$x^pH(U,V;W;x)$ の $z^{p+k}$ の係数 $b_k$ は

$$
 b_0=2^{-p},\qquad
 b_{k+1}=b_k\frac{(U+k)(V+k)}{2(W+k)(1+k)}.
$$

$k\ge N\ge10\max(|U|,|V|,|W|)$ では比の絶対値は $3/4$ 未満。従って $p+N\ge0$ のとき打ち切り後の一様誤差は $4|b_N|$ 以下。$x^p(1-x)^u$ には $H(-u,1;1;x)$ を使う。

Series は有限和 $\sum_a z^a P_a(z)$ と絶対誤差 $e z^\lambda$ を保持し、$\lambda$ は非正かつ全ての項の最低次数以下に取る。係数絶対値の総和を $M$ とすると、積では次数下限を足し、誤差係数を $e_1(M_2+e_2)+e_2 M_1$ とすればよい。積分時は $\lambda>-1$ を確認し、各 $z^v$ を $1/[2(1+v)]$ に、誤差を $e/[2(1+\lambda)]$ に変換する。

## 3　実区間全体を覆う補間の保証

各区間を $\beta=c+h t,\ |t|\le1$ とする。コードで $h\le0.015,\ c-4h\ge-0.045,\ c+4h\le0.245$ を検査する。複素円板 $|t|\le4$ では $|s|\le0.49,\ |r|\le1.09,\ |q|\ge0.755,\ |\Im\beta|\le0.06$ である。

この円板で平均ゼロの $L^2$ 上の $L$ は正則かつ $\Re\langle f,L f\rangle\ge\frac12\|f\|_2^2$ を満たす。実際 $\sigma=\Re s,\ \eta=\Im\beta$ とすると、実部を $L_\sigma$ と比較した作用素ノルム誤差は

$$
 2\sup_x\int_0^1 |x-y|^{-\sigma}
              \,2\eta^2\log^2|x-y|\,dy
 \le 16\eta^2/(1-\sigma)^3
$$

以下である。これは $1-\cos u\le u^2/2$ と行積分による評価である。$\sigma\ge0$ では誤差は $0.44$ 未満。$\sigma<0$ では $0.058$ 未満で、さらに $L_\sigma$ と $L_0$ のノルム差は $4|\sigma|/(1+|\sigma|)\le0.36$ 以下である。
各核は対数を掛けた導関数も局所一様に積分可能で、右辺は $L^2$ で正則。従って逆作用素、解、端点値、各積分も正則である。積の式では複素共役を取らない。

$\|g\|_2=|s|/\sqrt{1-2\sigma}<3.5$ から
$\|\varphi\|_2<7$、
$|\varphi(1)|\le |r|(|s|+7/\sqrt{1-2\sigma})<57$。
よって $|F_1|\le128,\ |F_3|\le42$。
$F_2$ では
$(xy)^{\Re q}+((1-x)(1-y))^{\Re q}\le1$
と $\sup_x\int |x-y|^{-\Re\beta}dy\le 2/0.755$ により
$|F_2|\le8\cdot7^2/0.755^2$。
$|\mathrm B(q+1,q)|\le1/0.755$ と合わせれば、円板上で $|K|<1200$ を得る。

節点は $m=10,\ t_i=(2i+1-m)/m,\ 0\le i<m$ とする。
$\omega(t)=\prod_i(t-t_i)$ とし、$K(c+ht)$ の節点補間多項式を $P(t)$ とする。
円 $|w|=4$ での Cauchy 積分
$\frac1{2\pi i}\oint K(c+hw)\omega(t)/[(w-t)\omega(w)]\,dw$
は留数により $K(c+ht)-P(t)$ に等しい。
$|w-t|\ge3,\ |\omega(w)|\ge3^m$ なので、実区間での誤差は $C|\omega(t)|$ 以下、その $t$ 微分の誤差は $C(|\omega'(t)|+|\omega(t)|/3)$ 以下となる。ここで $C=4\cdot1200/3^{m+1}$。

実装では節点での包含球の中心値で補間し、半径には Lagrange 基底の絶対値（微分時はその導関数の絶対値）を掛けて加算する。$[-1,1]$ を覆う256個の閉区間それぞれでこれらの式を球演算し、微分の場合は最後に $h$ で割る。これにより節点の間を含めた結論が得られる。

## 4　臨界点の定数

[全サイズの証明](../../../ja/generalN/beta_positivity/proof.md) で用いる定数について、上の零点区間を前提に [critical.py](critical.py) が次の範囲を検証する。[実行記録](critical_results.txt) はリポジトリ直下で次のように再現できる。

~~~text
python generalN/beta_positivity/root/critical.py
~~~

$$
\begin{aligned}
2.117515282630 &< C_* < 2.117515282631,\\
12.378245919727 &< \gamma < 12.378245919728,\\
-84.4063100 &< K'(\beta_*) < -84.4063096,\\
0.02508716808 &< C_*/(-K'(\beta_*)) < 0.02508716814 .
\end{aligned}
$$

**傾き。** 零点区間の左端を $b$、幅を $w=10^{-16}$、$\rho=0.015$、$\epsilon=10^{-8}$ とする。区間の任意の点を中心とする半径 $\rho$ の複素円板で、§3 と同じ条件により $|K|<1200$ が成り立つ。Cauchy の評価から、Taylor 展開の奇数次数 $3,5,\ldots$ の寄与と二階微分による中心の移動を合わせて

$$
 \left|K'(\beta_*)-
 \frac{K(b+\epsilon)-K(b-\epsilon)}{2\epsilon}\right|
 \le\frac{1200}{\rho}
 \frac{(\epsilon/\rho)^2}{1-(\epsilon/\rho)^2}
 +\frac{2400w}{\rho^2}.
$$

二つの関数値は §§1–2 の方法で新たに包含する。

**正の係数。** $u=4\beta_*$、$t=1-\beta_*$ とすると

$$
 \gamma=\frac1{1-u},\qquad
 C_*=\frac{2(1-2\beta_*)^4\mathrm B(t+1,t)}{t}\, Z(u),\qquad
 Z(u)=\sum_{j=1}^\infty\left(\int_{j-1}^j x^{-u}\,dx-j^{-u}\right).
$$

$f(x)=x^{-u}$ とし、$m=1024$ 項までを直接計算する。$j>m$ では部分積分を4回行うと

$$
\begin{aligned}
 &\int_{j-1}^j f(x)\,dx-\frac{f(j-1)+f(j)}2+\frac{f'(j)-f'(j-1)}{12}\\
 &\qquad=\frac1{24}\int_{j-1}^j(x-j+1)^2(j-x)^2 f^{(4)}(x)\,dx .
\end{aligned}
$$

右辺の多項式因子は $1/16$ 以下であり、$f^{(4)}$ は正である。従って第 $m$ 項までを除いた残りは

$$
 \frac{m^{-u}}{2}-\frac{u m^{-u-1}}{12}+R,\qquad
 0\le R\le\frac{u(u+1)(u+2)}{384}m^{-u-3}.
$$

これらの式に零点を含む実数球を代入すれば、上の定数を全て包含できる。
