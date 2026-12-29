# 切断和の二つの評価

[English](README.en.md) · **日本語**

[有理数による確認](check.py) · [出力](results.txt)

以下は $0<b\le111/500=0.222$ の範囲で一様に成立する。特に $b=0.22,0.221,0.222$ を含む。ここでの結論は切断和の上界であり、輸送係数の符号判定には他の項の評価も要る。

## 記法と有限次元の恒等式

$s=2b,\ \alpha=1-s,\ u=1-2s>0,\ h=1/n,\ x_i=ih$ とする。$k_j=(f_j/f_n)^2$ を用いるので $k_n=1$ であり、

$$
1\le k_j/k_{j+1}\le ((j+1)/j)^s,\qquad
1\le k_j\le x_j^{-s},\qquad \rho=h\sum_{p=1}^n k_p .
$$

二点 $x=x_i,\ t=x_j$ に対し $m=\min(x,t),\ \ell=\max(x,t)$ と書き、切断和を

$$
G(x,t)=m(1-\ell),\quad
M_h(x,t)=h^2\!\!\sum_{p\le \min(i,j),\ q>\max(i,j)}k_{q-p},\quad
H_j=h\sum_{p=1}^j(k_p-\rho)
$$

とする。$0\le i,j\le n$ で定義し、$M_h$ の第二引数を隣接格子点の間で線形補間する。内部添字で行列を表すときは $G,M_h$ と略す。

任意のベクトル $v$ に対し $(\nabla v)_i=v_i-v_{i+1}$、内積を $\langle v,w\rangle=h\sum v_iw_i$ とする。$L$ は

$$
(Lv)_p=h\sum_{q\ne p}k_{|p-q|}(v_p-v_q)
$$

とする。$p<q$ で $v_p-v_q=\sum_{p\le i<q}(\nabla v)_i$ と展開すれば

$$
\langle v-\overline v,w-\overline w\rangle=(\nabla v)^T G(\nabla w),\qquad
\langle v,Lw\rangle=(\nabla v)^T M_h(\nabla w)
$$

を得る。実際、二つの切断 $i,j$ をともに横切る対は $p\le\min(i,j),\ q>\max(i,j)$ のものだけである。

$LF=k-\rho$、$\overline F=0$ に対して $\nu=\nabla F,\ \eta=\nabla k$ とおくと $M_h\nu=G\eta=H$ となる。後者は $v$ を最初の $i$ 点の指示関数に取ることで確認できる。従って

$$
\boxed{\displaystyle
\langle k,F\rangle=\frac{\operatorname{Var}(k)}{\rho}+
 \sum_{i=1}^{n-1}\nu_i A_i,\qquad
 A_i=\sum_{j=1}^{n-1}\left(G(x_i,x_j)-\frac{M_h(x_i,x_j)}{\rho}\right)\eta_j .
} \tag{1}
$$

実際 $\eta^T M_h\nu=\eta^T G\eta=\operatorname{Var}(k)$ である。$A_i$ の上界を (1) に代入する際は $\nu_i\ge0$ を用いる。これは [既存の勾配行列の最小値原理](../../general_coupling/ratio/README.md) から従い、同じ議論は $k_j$ が正かつ非増加であれば成立する。

## 1　部分和による $A_i$ の上界

任意の $n\ge2,\ 1\le i<n$ に対し、$x=x_i$ として

$$
\boxed{\displaystyle
 A_i\le\frac{s^2}{\alpha u}\,x(1-x^u)+s x(h^\alpha-h).
} \tag{2}
$$

末項は $s x h^\alpha$ と緩めてもよい。§1.3 は局所的な上限を加えた場合を扱い、さらに格子誤差を省けることを示す。

### 1.1　離散分布の累積比

$t=x_j$ で

$$
\frac{h}{\rho}\sum_{p\le j}k_p\le t^\alpha . \tag{3}
$$

正の列 $a_p,b_p$ の比 $a_p/b_p$ が非減少なら、任意の $p\le j<q$ に対して $a_p b_q\le b_p a_q$ である。これを加えて整理すれば $\sum_{p\le j}a_p/\sum_p a_p\le\sum_{p\le j}b_p/\sum_p b_p$ を得る。

まず $a_p=k_p,\ b_p=x_p^{-s}$ では仮定から比が非減少である。次に $a_p=x_p^{-s}$、$b_p=h^{-1}\int_{(p-1)h}^{ph} z^{-s}dz$ とすると

$$
 b_p/a_p=\int_0^1(1-v/p)^{-s}\,dv
$$

は $p$ について非増加である。$p=1$ での広義積分も $s<1$ なので有限である。二回の比較の最後は連続純べき分布の累積比 $t^\alpha$ になり (3) が従う。

### 1.2　切断の位置と格子誤差

$q-p\le q$ なので $k_{q-p}\ge k_q$ である。$r=\max(i,j)$ とすると

$$
 M_h(x,t)\ge m h\sum_{q>r}k_q=m\big((1-\ell)\rho-H_r\big).
$$

これに (3) を適用すると

$$
 G(x,t)-M_h(x,t)/\rho \le m H_r/\rho
 \le K_x(t),\qquad K_x(t)=m(\ell^\alpha-\ell)\ge0 .
$$

また $z_j=x_j^s k_j$ は非減少かつ $z_j\le1$ である。この節の $z_j$ は [行補題](../finite/row.md) で使う振幅に対する比の二乗である。$k_{j+1}\ge z_j x_{j+1}^{-s}$ より

$$
 0\le\eta_j\le z_j(x_j^{-s}-x_{j+1}^{-s})\le x_j^{-s}-x_{j+1}^{-s}.
$$

$K_x$ は $0\le t\le x$ で非減少、$x<t\le1$ で導関数が $x(\alpha t^{-s}-1)\ge-sx$ であり、$t=x$ で連続である。従って $x_j\le t\le x_{j+1}$ で、$j<i$ なら $K_x(x_j)\le K_x(t)$、$j\ge i$ なら $K_x(x_j)\le K_x(t)+sxh$ である。このため

$$
\begin{aligned}
 A_i &\le\sum_{j=1}^{n-1}K_x(x_j)\int_{x_j}^{x_{j+1}}s t^{-s-1}\,dt\\
 &\le\int_0^1K_x(t)s t^{-s-1}\,dt+sxh\int_h^1s t^{-s-1}\,dt .
\end{aligned}
$$

第一積分は $t=x$ で分けて

$$
\frac{s}{\alpha} x^\alpha(x^\alpha-x)
+s x\left(\frac{1-x^u}{u}-\frac{1-x^\alpha}{\alpha}\right)
=\frac{s^2}{\alpha u}\,x(1-x^u).
$$

第二項は $s x(h^\alpha-h)$ である。これで (2) を得た。

### 1.3　局所上限と最初のセルの補正

$h\le Y\le1$ とし、$x_j\le Y$ の全ての $j$ で $z_j\le Z\le1$ とする。例えば $Y=x_r$ なら $Z=z_r$ を取れる。$w(t)$ を $0\le t\le Y$ で $Z$、$Y<t\le1$ で $1$ とおく。$x_j\le t\le x_{j+1}$ なら $w(t)\ge z_j$ であり、$Y$ が格子点に一致する必要はない。

$$
 I_Y(x)=\int_0^Y K_x(t)s t^{-s-1}\,dt=
 \begin{cases}
   s(x^\alpha-x)Y^\alpha/\alpha,&Y\le x,\\
   s x\left(Y^u/u-Y^\alpha/\alpha-s x^u/(\alpha u)\right),&Y\ge x.
 \end{cases}
$$

§1.2 で使った $\eta_j$ の上界に $z_j$ を残し、$w(t)$ に置き換えると

$$
 \boxed{\displaystyle A_i\le I_1(x)-(1-Z)I_Y(x)+s x(h^\alpha-h).} \tag{2a}
$$

実際に誤差が必要な範囲は $j\ge i$ だけである。さらに $[0,h]$ の積分を差し引くと

$$
 A_i\le \int_0^1 w(t)K_x(t)s t^{-s-1}\,dt
 -Z\int_0^hK_x(t)s t^{-s-1}\,dt+sxh\int_x^1s t^{-s-1}\,dt .
$$

$h\le x$ なので

$$
 \int_0^hK_x(t)s t^{-s-1}\,dt=
 \frac{s h^\alpha}{\alpha}(x^\alpha-x),\qquad
 sxh\int_x^1s t^{-s-1}\,dt=sxh(x^{-s}-1).
$$

従って

$$
 \boxed{\displaystyle
 A_i\le I_1(x)-(1-Z)I_Y(x)
 -s x(x^{-s}-1)\left(\frac{Z h^\alpha}{\alpha}-h\right).
 } \tag{2b}
$$

$Z\ge z_1=h^s k_1\ge h^s$ より $Z h^\alpha/\alpha\ge h$ であり、格子誤差を加える必要はない。特に $Z=1$ とすれば $A_i\le I_1(x)=s^2 x(1-x^u)/(\alpha u)$ となる。複数の局所上限を併用する場合にも、$z_j\le w(x_j)$ および $h^s\le w(t)\le1$ を満たす非減少階段関数を取れば、同じ議論で $A_i\le\int_0^1 w(t)K_x(t)s t^{-s-1}\,dt$ を得る。

#### 粗い格子上の上界を線形補間するとき

$$
 \frac{K_x(t)}x=
 \begin{cases}
 t^\alpha-t,&0<x\le t,\\
 t(x^{-s}-1),&t\le x\le1
 \end{cases}
$$

は $x$ について非増加である。従って $D(x)=\int_0^1 w(t)K_x(t)s t^{-s-1}\,dt/x$ も非増加である。$D(0)$ は右極限で定義できる。実際に $0\le D(x)\le I_1(x)/x\le s^2/(\alpha u)$ である。

粗い格子を $0=y_0<y_1<\dots<y_L=1$ とし、各区間の左端で $d_j\ge D(y_{j-1})$ とする。このとき節点値 $0,y_1d_1,\ldots,y_Ld_L$ の線形補間は $xD(x)$ の上界となる。$y_{j-1}\le x\le y_j$ で $d_{j-1}$ と $d_j$ はいずれも $D(x)$ 以上だからである。最初の区間では $x d_1$ を使う。各 $d_j$ を作る際に、局所上限の一部を省略して上から押さえてもよい。$d_j$ 自体が非増加である必要はない。

### 1.4　先頭係数の鋭さ

連続純べき $k(p)=p^{-s}$、$\rho=1/\alpha$ に対する (1) の連続版は

$$
A(x)=\int_0^x\int_x^1
 [1-\alpha(q-p)^{-s}](p^{-s}-q^{-s})\,dq\,dp .
$$

$B(v)=v^\alpha-v$ とおくと

$$
 A(x)=\int_0^x p^{-s}[B(x-p)-B(1-p)]\,dp
 +\int_x^1 q^{-s}[B(q)-B(q-x)]\,dq .
$$

第一項は $x\downarrow0$ で $O(x^{2\alpha})$ である。これは $0\le B(x-p)\le x^\alpha$、$0\le B(1-p)\le p$ から従う。第二項を $x$ で割ったときの被積分関数は、区間外をゼロとすれば $q^{-s}(q^{-s}+1)$ で絶対値が抑えられる。実際 $0\le q^\alpha-(q-x)^\alpha\le x q^{-s}$ であり、$2s<1$ なので優収束定理が使える。よって

$$
 \lim_{x\downarrow0}\frac{A(x)}x
 =\int_0^1 q^{-s}(\alpha q^{-s}-1)dq
 =\frac{s^2}{\alpha u}.
$$

有限系でも $x\in(0,1)$ を有理数に固定し、$nx$ が整数となる $n$ の列で $k_p=x_p^{-s}$ を取れば $A_{nx}\to A(x)$ である。実際、(1) の切断和を展開すると $h^2\sum_{p\le nx<q}(1-k_{q-p}/\rho)(k_p-k_q)$ となる。セル上の点 $w\in((p-1)h,ph],\ v\in((q-1)h,qh]$ について $k_p\le w^{-s},\ k_q\le v^{-s}$ で、$v-w\le h(q-p+1)\le 2h(q-p)$ より $k_{q-p}\le2^s(v-w)^{-s}$ である。従って絶対値を $C(1+(v-w)^{-s})w^{-s}$ で抑えられる。これは $0<w<x<v<1$ で可積分である。$\rho\to1/\alpha$ と優収束定理から極限が従う。このため (2) の関数形と固定 $x$ で消える格子誤差を保って先頭係数だけを一様に小さくすることはできない。

## 2　連続切断和との比較

$M_*$ を連続純べきの切断和

$$
 M_*(x,y)=\int_0^{\min(x,y)}\int_{\max(x,y)}^1(v-w)^{-s}\,dv\,dw
$$

とする。$0\le x\le y\le1$ なら

$$
 M_*(x,y)=
 \frac{1-(1-x)^{1+\alpha}-y^{1+\alpha}+(y-x)^{1+\alpha}}{\alpha(1+\alpha)} .
$$

$h\le 2^{-18}$、$\delta=1/4096$、$\delta\le y\le1-\delta$、$x=x_i$ を仮定する。このとき第二引数を線形補間した $M_h$ は

$$
\boxed{\displaystyle M_h(x,y)\le(1+1/25000)\,M_*(x,y).} \tag{4}
$$

### 2.1　格子点での比較

$x,y$ がともに格子点なら、各対 $p<q$ で $(w,v)$ を対応する二つの長さ $h$ のセルの直積に一様に取ると $\mathbb E(v-w)=h(q-p)$ となる。凸性から

$$
 k_{q-p}\le (h(q-p))^{-s}\le\mathbb E[(v-w)^{-s}] .
$$

隣接セルの角でも $s<1$ により積分は有限である。各セルの面積を掛けて足すと $M_h(x,y)\le M_*(x,y)$ を得る。

### 2.2　格子点間の補間

$x=0,1$ では両辺がゼロである。反射 $(x,y)\mapsto(1-x,1-y)$ によって $0<x\le y$ としてよい。$y$ を含む長さ $h$ の補間区間を $[a,c]$ とする。$x$ が格子点なので $x\le a$ と仮定できる。区間上の関数 $g(z)=M_*(x,z)$ は

$$
 g'(z)=-\frac{z^\alpha-(z-x)^\alpha}{\alpha},\qquad
 g(y)\ge x(1-y).
$$

導関数は右端まで非減少であり、$a=x$ でも右微分は有限である。区間の両端を結ぶ直線を $P$ とすると

$$
 P(y)-g(y)\le\frac{(y-a)(c-y)}{h}\,[g'(c)-g'(a)]
 \le \frac h4[g'(c)-g'(a)] .
$$

実際、最初の不等式は $g(c)-g(y)$ に右端の傾き、$g(y)-g(a)$ に左端の傾きを使えばよい。格子点での比較により $M_h(x,y)\le P(y)$ である。

* $x\ge y/2$ なら、$r^\alpha$ の劣加法性から $g'(c)-g'(a)\le h^\alpha/\alpha$ である。従って相対誤差は $h^{1+\alpha}/(2\alpha\delta(1-\delta))$ 以下。
* $x<y/2$ なら、$z\ge y-h$ より $g''(z)=(z-x)^{-s}-z^{-s}\le s x(y/2-h)^{-1-s}$ である。従って相対誤差は $s h^2/(4(1-y)(y/2-h)^{1+s})$ 以下。

$\bar h=2^{-18},\ \bar s=111/250,\ \underline\alpha=139/250$ とおく。後者を $y\le1/2$ と $y>1/2$ に分けると、必要な三つの上界は順に

$$
 \frac{\bar h^{1+\underline\alpha}}{2\underline\alpha\,\delta(1-\delta)}<14\cdot10^{-6},
 \qquad
 \frac{\bar s\bar h^2}{2(\delta/2-\bar h)^{1+\bar s}}<2\cdot10^{-6},
 \qquad
 \frac{\bar s\bar h^2}{4\delta(1/4-\bar h)^{1+\bar s}}<5\cdot10^{-8}.
$$

いずれも正の数の $250$ 乗を比較すれば有理数演算だけで確かめられる。三つは場合分けなので最大値が一様な上界となる。これで (4) を得た。

## 再現

リポジトリ直下で次を実行する。

~~~sh
python -B generalN/ratio_threshold/alternative/check.py
~~~

三つの定数評価は有理数で検査する。別に、小さい $n$ の有理列について (1) の二通りの展開と符号規約を検査する。後者は恒等式の実装確認であり、全サイズの証明は上の議論による。
