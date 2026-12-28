# 勾配の一次係数の対角成分を評価する補題

[English](../../../generalN/residual_proof/diagonal.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/residual_proof/](../../../generalN/residual_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

## 1　結論

$`n\ge500`$ とする。記号 $C,X,A,B,R,t,G,W$ と固有ベクトル $`v_i`$ は『toeplitz_proof/report.md』第 I 部に従う。特に $B$ は規格化前である。
以下はすべて **$C$ の固有基底での対角成分** に関する主張である。

$$
\begin{gathered}
\lambda_i=\lambda_i(C),\quad p_i=v_i^{\mathsf T}e_1,\quad
l_i=v_i^{\mathsf T}t,\quad
e_i^*=2np_i^2-2,\quad f_i^*=2nl_i^2/R-2,\\
a_i=v_i^{\mathsf T}[X,A]v_i,\quad
d_i=v_i^{\mathsf T}[X,B/R]v_i,\quad v_i^*=a_i/2+d_i,\qquad
\mathbb E h=n^{-1}\sum_i h_i .
\end{gathered}
$$

ここでの $`a_i`$ は行列の対角成分で、勾配の変数とは異なる。添字を省いて書くと、次の一様評価が成り立つ。

| $h$ | $`\mathbb E h^2`$ の上界 |
|---|---:|
| $`d-.30\lambda`$ | .405 |
| $`v^*-.45\lambda`$ | .634 |
| $`e^*+3d-.90\lambda`$ | 4.32 |
| $`f^*-1.5v^*-1.105\lambda`$ | 2.24 |
| $`e^*`$ | 1.43 |
| $a$ | 2.27 |
| $`f^*-1.78\lambda`$ | .65 |

小数は有限小数で表した有理数。ノルムの二乗を $n$ で割っている。対角以外の成分はこの表に含めていない。

## 2　対角成分の同時表示

$S$ を下シフト、 $`c_i=v_i^{\mathsf T}Sv_i`$、 $`m=n+1`$、
$`w_{ik}=v_i^{\mathsf T}(mI/2-X)v_k`$ と置く。第 I 部 §2、§3、§4 の結果より、

$$
p_i>0,\quad l_i=q_i p_i>0,\quad
w_{ik}\ge0,\quad
wp=(n-1)p/2,\quad wl=(n+1)l/2-u,\quad
u_i=v_i^{\mathsf T}\mathbf 1\ge0,\quad
nq_i p_i^2=1+c_i .
$$

反転符号を $`\sigma_i=\pm1`$ とする。第 I 部の拡大区間 $`0,\ldots,m`$ 上の行列 $`W=W(\lambda)`$ とその逆行列 $`L=W^{-1}`$ で

$$
z=e^{-\lambda},\quad r=L_{00},\quad
H_\sigma=r+\sigma L_{0m},\quad q_\sigma=1/H_\sigma
$$

と書く。 $`q_i=q_{\sigma_i}(\lambda_i)`$、 $`\bar q_i=q_{-\sigma_i}(\lambda_i)`$ とし、各行 $i$ の式では $r$ も $`\lambda_i`$ で取る。
$`\delta_{ik}=\lambda_i-\lambda_k`$ とする。
以下の和はすべて $`\sigma_k=-\sigma_i`$ のみについて取る。 $`w_{ik}`$ はそれ以外でゼロである。

$$
\theta_i=2p_i\sum_k w_{ik}p_k
   \frac{\bar q_i-q_k}{\delta_{ik}},\qquad
\varepsilon_i=-\sigma_i L_{0m}/r,\qquad
b_i=\frac{q_i\theta_i}{\bar q_i(1+c_i)}.
$$

**重要な点**は差商の両端で **同じ反転符号** $`-\sigma_i`$ を取ったことである。 $`\varepsilon=\varepsilon_i,\ c=c_i,\ b=b_i`$ とすると

$$
\begin{aligned}
a_i&=r\{(1-\varepsilon^2)c+(1-\varepsilon)^2(1+c)b\},\\
d_i&=\frac{c-(1+c)b}{rR},\\
e_i^*+2&=2(1+c)r(1-\varepsilon),\qquad
f_i^*+2=\frac{2(1+c)}{r(1-\varepsilon)R}.
\end{aligned} \tag{1}
$$

実際、第 I 部の $Q$ は $C$ の固有基底で $`\operatorname{diag}(q_i)`$。 $`P=S-S^{\mathsf T}`$ として
$`\{Q,A\}=\{Q^{-1},B\}=P`$ を $X$ と交換し、第 $i$ 対角を取る。 $`[X,P]=S+S^{\mathsf T}`$、
$`A_{ik}=2p_ip_k/\delta_{ik}`$、 $`B_{ik}=2l_il_k/\delta_{ik}`$ なので

$$
 q_i a_i=c_i+2p_i\sum_k w_{ik}p_k\frac{q_i-q_k}{\delta_{ik}},
 \qquad
 q_i^{-1}R d_i=c_i+2l_i\sum_k w_{ik}l_k\frac{q_i^{-1}-q_k^{-1}}{\delta_{ik}} .
$$

ここで $`a_i=4p_i\sum_k w_{ik}p_k/\delta_{ik}`$、 $`R d_i=4l_i\sum_k w_{ik}l_k/\delta_{ik}`$ を使い、分子を $`\bar q_i`$ または $`\bar q_i^{-1}`$ で分割すれば

$$
 \tfrac12(q_i+\bar q_i)a_i=c_i+\theta_i,\qquad
 rR d_i=c_i-(q_i/\bar q_i)\theta_i.
$$

$`q_i^{-1}=r(1-\varepsilon_i)`$ と合わせると (1) を得る。

$`z_i=\exp(-\lambda_i)`$ と書くと

$$
\frac{n}{n+1}(2-z_i/2)\le 1+c_i\le 2-z_i/2. \tag{2}
$$

これも確認しておく。 $`x=2-2\cos t`$、 $`w(x)=(\log x+\lambda)/(x-z)`$ として円周上の平均を $`\langle\cdot\rangle`$ で表す。 $`v_i`$ のフーリエ多項式を $V$ とすると $`(z_i-x)V`$ は第 I 部 §2.1 の差分列の多項式で、その両端係数は $`p_i,\sigma_i p_i`$。この差分列は両端を固定した $W$ の二次形式の最小化ベクトルであるため

$$
2p_i^2 q'_{\sigma_i}(\lambda_i)
 =\left\langle (x-z_i)^2\,\partial_\lambda w(x)\, |V|^2\right\rangle
 =2-2c_i-z_i .
$$

最後は $`(x-z)^2\partial_\lambda w=x-z-z\log(x/z)`$ と $`\langle\log(x/z_i)|V|^2\rangle=0`$ を用いた。 $`0\le q'_\sigma\le q_\sigma`$ と $`nq_i p_i^2=1+c_i`$ から (2) が従う。

## 3　同じ符号の関数の導関数

ここでは $`\lambda\in[-\log4,2\log n]`$。第 I 部 §2 で定めた $`W_j=W_{0j}`$ について

$$
W_j=\int_0^\infty\frac{e^{-jy}}{z+2\cosh y-2}\,dy,\qquad
W_0=\frac{\arccos(z/2-1)}{\sqrt{z(4-z)}},\quad
W_1=(1-z/2)W_0-\lambda/2 .
$$

$z=4$ は連続値。 $`\gamma=\sqrt z\,W_0\ge1`$ で、 $`z\le.01`$ なら $`\gamma\ge1.5`$。これは $`\gamma=\arccos(\sqrt z/2)/\sqrt{1-z/4}`$ から分かる。
第 I 部 §2.2 の両端の評価を使う。 $`m\sqrt z\ge1`$、 $`W_m\le1/(mz)`$ より

$$
 |L_{0m}|\le\frac{W_m}{W_0(W_0-W_m)}
 \le\frac{1}{m\gamma(\gamma-1/(m\sqrt z))}
 \le1.34/m. \tag{3}
$$

最後の評価は $`z\le.01`$ なら $`\gamma\ge1.5`$、それ以外なら $`m\sqrt z>50`$ から従う。

$`\lambda`$ に関する導関数をダッシュで表す。以下の二つを示す。

$$
 0\le q'_\sigma\le .72 q_\sigma,\qquad q'_\sigma\le 2.5 . \tag{4}
$$

$U$ を両端の係数が $`(1,\sigma)/\sqrt2`$ である次数 $m$ 以下の多項式の中で $`\|U\|_W^2=\langle w|U|^2\rangle`$ を最小化するものとする。 $`q_\sigma=\|U\|_W^2`$、
$`q'_\sigma=\langle h w |U|^2\rangle`$ である。 $`xw=\phi(\lambda+\log x)`$、
$`\phi(y)=y/(1-e^{-y})`$ とすると

$$
 h=\partial_\lambda\log w=\frac1{\lambda+\log x}-\frac1{\exp(\lambda+\log x)-1},\qquad
 h_0=\frac1{\lambda+\log4}-\frac1{\exp(\lambda+\log4)-1}\le h\le1 .
$$

$h$ は $x$ に関して非増加。微分した符号は $`|2\sinh(y/2)|\ge|y|`$ に帰着する。 $`0<h_0\le1/2`$ である。

### 3.1　下界と試行値

$1/r$ は定数項を $1$ とする多項式での $`\|\cdot\|_W^2`$ の最小値なので、第 I 部 §2.2 の平均対数の議論で

$$
 r\le \exp\langle\log(1/w)\rangle,\qquad q_\sigma\ge 1/(r+1.34/m). \tag{5}
$$

$`x\mapsto 1/w=\int_0^1 x^s z^{1-s}\,ds`$ は増加する。従って $`\langle\log(1/w)\rangle`$ を $`[0,\pi]`$ の等分割の右端和で上から抑えられる。

$`\xi=e^{it}`$、 $`v\in[0,1]`$ とし、試行多項式を
$`V=(1-v\xi+\sigma\xi^{m-1}(\xi-v))/\sqrt2`$ とする。
$`T=\|V\|_W^2`$、 $`T'=\langle hw|V|^2\rangle`$（ $v$ を固定した微分）と書く。
$`t_*=(1+v^2)W_0-2vW_1`$ と置けば

$$
 T=t_*+\sigma E,\qquad
 E=\int_0^\infty
 \frac{e^{-(m-2)y}(e^{-y}-v)^2}{z+2\cosh y-2}\,dy,\qquad
 0\le E'\le E\le\frac{(1-v)^2/(n-1)+2/(n-1)^3}{z}.
$$

最後は $`(e^{-y}-v)^2\le(1-v)^2+y^2`$ を用いた。 $v=1$ なら
$`E=1/n-zW_n\le1/n`$、 $`t_*=\lambda+zW_0`$、 $`t_*'\le1`$ である。
$`W_0'=(1+(2-z)W_0)/(4-z)`$、 $`W_1'=(1-z/2)W_0'+zW_0/2-1/2`$。 $z=4$ で $`W_0=1/2,\ W_0'=1/3`$ を用いる。

### 3.2　二つの導関数上界

$D=V-U$ と置くと最小性から $`D\perp_W U`$ で、 $`\|D\|_W^2=T-q_\sigma`$ である。
正規化した $V,U$ の内積は $`\sqrt{q_\sigma/T}`$。従って

$$
 \frac{q'_\sigma}{q_\sigma}\le
 \frac{T'}{T}+(1-h_0)\sqrt{1-q_\sigma/T}. \tag{6}
$$

実際、二つの単位ベクトルへの階数 1 射影の差の二つの非零固有値は $`\pm\sqrt{1-q_\sigma/T}`$（一致する場合は両方ゼロ）。これに $`0\le h-h_0\le1-h_0`$ を掛けてトレースを取ればよい。
また、 $U=V-D$ を用いて二次形式を展開し、交差項を $`h-h_0`$ と定数 $`h_0`$ とに分けると

$$
 q'_\sigma\le T'+2\sqrt{(1-h_0)(T'-h_0 T)(T-q_\sigma)}
             +(1-2h_0)(T-q_\sigma). \tag{7}
$$

これは $`(h-h_0)^2\le(1-h_0)(h-h_0)`$ と $`\langle V,D\rangle_W=T-q_\sigma`$ による。

### 3.3　区間の検算

同梱の diagonal.py の slopes は $`-\log4`$ から幅 $1/150$ で $20$ までを覆う。各左端 $`\lambda_0`$ で $`\lambda_0<4`$ なら $`v=W_1/W_0`$、それ以外で $v=1$ を固定する。(5) の右端和は 256 等分。 $r$ は $`\lambda`$ が増すと非増加で、 $`m^{-1}\le\min(1/500,\sqrt{z(\lambda_0)})`$ なので左端の下界を区間全体に使える。
$T$ は非減少、 $T,T'$ の上界は左端での上界に $`\exp(1/150)`$ を掛ければよい。 $`T'\le T`$ に加え $`W''\le W'`$ が成立するためで、後者は
$`w=\int_0^\infty db/((x+b)(z+b))`$ で $`\lambda`$ 微分後の被積分関数の対数微分が $`(z-b)/(z+b)\le1`$ であることから分かる。
$`h_0`$ の下界は右端で取る。(6)、(7) を全区間で外向き丸めにより検査すると、順に $.687$ 未満、 $2.40$ 未満である。

### 3.4　 $`\lambda\ge20`$ の解析評価

$`Y=-\log x`$ とすると $`\langle Y\rangle=0,\ \langle Y^2\rangle=2\zeta(2)<3.29`$。後者はフーリエ係数の二乗和による。
$`y\le .65`$ で $`\log(1-y)\ge-y-y^2`$。微分と端点の値から確認できる。
$`\phi(s)\ge s`$、 $`(\log\phi)'\le1`$ より

$$
\begin{aligned}
 \langle\log\phi(\lambda-Y)\rangle
 &\ge\log\lambda-\frac{3.29}{\lambda^2}
       -\langle(Y-.65\lambda)_+\rangle\\
 &\ge\log\lambda-\frac{3.29}{\lambda^2}-.68e^{-.325\lambda}.
\end{aligned}
$$

最後は $`s\ge1`$ で $`\Pr(Y>s)=(2/\pi)\arcsin(e^{-s/2}/2)\le .34e^{-s/2}`$ を積分した。
これと (5)、 $`1/m\le e^{-\lambda/2}`$ および $`\langle\log x\rangle=0`$ から

$$
 q_\sigma\ge\lambda-3.29/\lambda-.68\lambda e^{-.325\lambda}-1.34\lambda^2 e^{-\lambda/2}
 >\lambda-.22 .
$$

実際、 $`1/r\ge\lambda-\delta>0`$ なら $`q_\sigma\ge(\lambda-\delta)/(1+1.34(\lambda-\delta)/m)`$ とできる。
$v=1$ で $`T\le \lambda+.001,\ T'\le1.001`$ となる。 $`zW_0\le2\sqrt z`$ を用いた。
$W'$ ノルムの三角不等式から $`q'_\sigma\le(\sqrt{1.001}+\sqrt{.221})^2<2.5`$。これで (4) が従う。

## 4　共通の変数 $`b_i`$ の区間

$`y_i=\lambda_i+\log4`$、 $`D_i=|\varepsilon_i|`$ とする。
$`h\ge h_0`$ から $`q_\sigma(\lambda)/\phi(\lambda+\log4)`$ は非減少である。よって同一符号の差商は

$$
 \frac{\bar q_i-q_k}{\lambda_i-\lambda_k}
 \ge \bar q_i\frac{\phi(y_i)-\phi(y_k)}
                    {(y_i-y_k)\phi(y_i)}
 \ge \bar q_i\frac{y_i-1+e^{-y_i}}{y_i^2}.
$$

右端は $`y_i=0`$ で $1/2$ の連続値を用いる。二つ目は $`y_k\ge0`$ と $`\phi`$ の凸性による。 $`y\ge0`$ で $`\phi''\ge0`$ は $`(y-2)e^y+y+2\ge0`$ から従う。
また (4) から差商の上界は $2.5$ と $`.72(\bar q_i+q_k)/2`$ の小さい方。後者は対数平均が算術平均以下であることを使う。

$wp,wl$ の式を正の重みについて用いると

$$
 (1-1/n)\frac{y_i-1+e^{-y_i}}{y_i^2}
 \ \le b_i\le\
 \min\left\{2.5\,r(1+D_i),\ .72\frac{1+D_i/n}{1-D_i}\right\}. \tag{8}
$$

例えば算術平均の上界を代入すると中間式は
$`.72((n-1)+(n+1)q_i/\bar q_i)/(2n)`$ である。左端の関数は
$`\int_0^1 (1-t)e^{-ty_i}\,dt`$ に比例するので $`y_i`$ に関し非増加である。

## 5　固有値の総和を全サイズで囲む

ここでは添字 $i$ を固有値の降順に取る。 $`z_i=4\sin^2(\pi s_i/2)`$ とすると、
『codex_proof/small_gradient.md』§1 のディリクレ・ノイマン比較から

$$
 (i-1)/n\le s_i\le i/(n+1),\qquad
 \lambda_1\le2\log n.
$$

$`x\in[(i-1)/n,i/n]`$ に対して $`s_i\in[x-1/500,x+1/500]`$ であり、 $`i\ge2`$ なら $`s_i\ge x/2`$。 $i=1$ も $`\pi s_1\ge\sqrt{z_1}\ge1/n`$ から $`s_i\ge x/4`$。従って各二乗の平均は、 $`[0,1]`$ を分割し、各小区間で許される全ての $`s_i`$ について上界を取り、その上界に区間長を掛けて加えればよい。

diagonal.py の integrate では分割点を $`j/2000\ (1\le j\le2000)`$ と $`1/(2000\cdot 2^j)\ (1\le j\le15)`$ に取る。bounds は許される $`s_i`$ の区間を、対応する $`\lambda_i`$ の幅が $.12$ 程度以下になるまで必要に応じて二分する。
各区間で $r$ は (5) の上界と $`1/r\le W_0-W_1^2/W_0`$ による下界で囲む。後者は定数項を 1 に固定した試行多項式 $`1-(W_1/W_0)\xi`$ による。どちらも $z$ に対して $r$ の上界・下界として非減少である。
(3) と $`m^{-1}\le\min(1/500,\sqrt z)`$ から $`D_i`$ を上から囲み、(2)、(8) を適用する。
(1) と表の各線形結合は $b,c$ を一方ずつ固定すると他方の一次式になるため、二乗の上界にはこの二変数の長方形の四隅だけを使えばよい。他は区間演算で囲む。

最初の分割点 $`\delta=1/(2000\cdot2^{15})`$ より小さい部分は、 $`Y=2\log(2/x)`$ と置くと $`\lambda_i\le Y`$。
$`1/r\le\lambda_i+z_i W_0\le Y+2`$、 $`r\le4`$、
$`D_i\le1.34(2\log n+2)/n<.04`$、 $`b_i<.76`$。
従って (1) から $`|a_i|\le11,\ |d_i|\le1.54(Y+2)`$、 $`|e_i^*|\le18.64`$、 $`|f_i^*|\le2.55(Y+2)+2`$。検査する七つの式は全て絶対値で $7(Y+2)$ 以下となるので、二乗の積分は $`49\delta(Z^2+4Z+8)<.002`$。ここで $`Z=2\log(2/\delta)+2`$ である。

以上の計算で得られる上界を示す。

| $h$ | $`\mathbb E h^2`$ の上界 |
|---|---:|
| $d$ | .695 |
| $`v^*`$ | 1.30 |
| $`e^*+3d-.35\lambda`$ | 5.30 |
| $`f^*-1.5v^*-1.4\lambda`$ | 2.49 |
| $`e^*`$ | 1.43 |
| $a$ | 2.27 |
| $`f^*-1.78\lambda`$ | .65 |

最後に $`\lambda`$ 方向の係数を移す。 $`H_n=\sum_{i\le n}1/i`$ であり

$$
\begin{aligned}
 3.25 &\le \mathbb E\lambda^2=2R-2H_n/n\le3.29,\\
 \mathbb E(\lambda d)&=1+1/n-2H_n/(nR)\ge .983,\qquad
 \mathbb E(\lambda v^*)=\mathbb E(\lambda d)+(n-1)/(2n)\ge1.482,\\
 \mathbb E(\lambda e^*)&=0,\qquad
 \mathbb E(\lambda f^*)=2t^{\mathsf T}Ct/R\le8\zeta(3)/R<5.856 .
\end{aligned}
$$

二行目は $`\langle C,[X,A]\rangle=-\langle X,[C,A]\rangle`$ と $B$ の対応式で確認できる。 $`H_{500}<6.8,\ R_{500}>1.6429,\ \zeta(2)<1.645,\ \zeta(3)<1.2021`$、 $`H_n/n`$ の単調性を用いた。上の数値定数は最初の 500 項と積分比較で確認できる。
二乗を展開して $`\lambda`$ の係数を変えれば §1 の表が得られる。

## 6　実行

同じフォルダーで python -X utf8 -B diagonal.py を実行する。python-flint の Arb 区間演算を 112 ビット精度で用いる。最終判定には assert を使うため最適化オプションを付けない。実測した固有値や対角成分は証明に用いない。
