# 中間サイズを一括で検証する補題

[English](README.en.md) · **日本語**

[係数の有限和](../../../ja/generalN/claude_beta_star/report.md) §1 を出発点とする。$n=N-1,\ s=2\beta$ とおく。
[check_blocks.py](check_blocks.py) の有限回の不等式検査を併用して、次を示す。

$$
2^{10}\le n\le 2^{34},\quad 0\le s\le 236/512
\quad\Longrightarrow\quad
\frac{c_N(\infty,\beta)}{n^{1+\beta}}>\frac1{32}.
$$

各検査は $n$ と $s$ の長方形全体を覆う。区分関数を格子点に近似的に対応させる誤差は生じない。格子に対応する関数と区分関数を同じ区間上に定め、大小関係を証明する。

## 1. 二つの単調な解と入口の跳び

出口から数えて $p=N-i=1,\ldots,n$ とし、元の $u,v$ もこの順に並べる。
$\eta=1/n,\ A_p=(p\eta)^{-s},\ B_p=(\max(1,p-1)\eta)^{-s}$ とおき、
$r=\eta\sum_p A_p,\ t=\eta\sum_p B_p=r-\eta+\eta^{1-s}$ とする。
平均ゼロの $f,z$ を

$$
(\mathcal L_n f)_p=\eta\sum_{q\ne p}(|p-q|\eta)^{-s}(f_p-f_q),
\qquad
\mathcal L_n f=1-A/r,\qquad \mathcal L_n z=1-B/t
$$

で定める。完全グラフのラプラシアンなので平均ゼロの解が一意に存在する。$\bar p=n+1-p$ とすると、加法定数を除き

$$
n^{1-s}v_p=f_p,\qquad
n^{1-s}n u_p=f_p-z_{\bar p}+\frac n t\,\mathbf 1_{p=n}.
$$

実際、後者の右辺に $\mathcal L_n$ を作用させると、
$p<n$ では $B_{\bar p}/t$ と跳びの寄与が相殺する。
$p=n$ では $B_1+n(r-\eta)=nt$ なので、全体で $n\mathbf 1_{p=n}-A_p/r$ となる。

$f,z$ はともに非減少である。実際、$\Delta f_i=f_{i+1}-f_i$ とし
$a_j=\eta(j\eta)^{-s},\ H_i=\sum_{j=1}^i a_j$ と書くと、差を取って和を並べ替えることで

$$
\Delta(\mathcal L_n f)_i=(H_i+H_{n-i})\Delta f_i
-\sum_{k<i}(a_{i-k}-a_i)\Delta f_k
-\sum_{k>i}(a_{k-i}-a_{n-i})\Delta f_k .
$$

右辺の行列 $M$ の非対角成分は非正である。$\Delta$ は平均ゼロの空間から $\mathbb R^{n-1}$ への同型なので、$M$ の固有値は全て正である。$\lambda$ を最大固有値と最大対角成分の両方より大きく取れば、$I-M/\lambda$ は成分ごとに非負でスペクトル半径が 1 未満になる。従って幾何級数から $M^{-1}\ge0$ が成分ごとに従う。どちらの右辺も非減少なので主張を得る。

## 2. 同じ区間上で格子解を挟む

長方形を $\ell=2^{-b}\le\eta\le h=2^{-a},\ \sigma\le s\le S$ と表す。以下で $x,y\in(0,1]$ とし、$p=\lceil nx\rceil,\ q=\lceil ny\rceil,\ X=p\eta,\ Y=q\eta$ とする。$f(x)=f_p,\ z(x)=z_p$ などと延長する。係数には次の評価が使える。

$$
r_-=\frac1{1-\sigma}
-\left(\frac1{1-\sigma}-\frac12\right)h^{1-\sigma}
\le r\le r_+=\frac1{1-S},\qquad
r_-\le t\le t_+=r_++h^{1-S}.
$$

上界は右端和と積分の比較による。下界には $r(s)\ge r(\sigma)$ を使い、$[\eta,1]$ で凸関数 $x^{-\sigma}$ の積分を台形和で上から抑えると、
$r(\sigma)\ge\int_\eta^1 x^{-\sigma}dx+\eta(\eta^{-\sigma}+1)/2$ を得る。
また $x\le X\le\min(1,x+h)$ および $\max(\eta,X-\eta)\ge\max(\ell,x-h,x/2)$ より

$$
\begin{split}
\min(1,x+h)^{-\sigma}&\le A_p\le\max(\ell,x)^{-S},\\
\max(h,x)^{-\sigma}&\le B_p\le\max(\ell,x-h,x/2)^{-S}.
\end{split}
$$

右辺 $g=1-A/r$ または $1-B/t$ の上下界 $g_+,g_-$ はこれらを代入して作る。両方とも $x$ の非減少関数となる。

次の作用素を全ての区分関数に対して考える。

$$
(TF)(x)=F(x)+\int_0^1 K(x,y)(F(x)-F(y))\,dy,\qquad
K(x,y)=\big(\max(1,|p-q|)\eta\big)^{-s}-1\ge0.
$$

平均ゼロの格子解については $Tf=1-A/r,\ Tz=1-B/t$ となる。同じ格子セル内の $K$ も式の通りに定める。格子と検査用分割の共通細分で最小値を見ると、$TF\ge0$ なら $F\ge0$ が従う。従って $TU\ge g,\ TV\le g$ を満たす区分関数があれば、真の解は $V$ と $U$ に挟まれる。

$d=|x-y|,\ D=\max(1,|p-q|)\eta$ とおくと、同じセル内でも

$$
\max(d/2,d-h)\le\max(\eta,d-\eta)\le D\le\min(1,d+h).
$$

これより $K$ の下界と上界を得る。

$$
K_-(d)=\min(1,d+h)^{-\sigma}-1,\qquad
K_+(d)=\max(d/2,d-h)^{-S}-1.
$$

$d=0$ での上界は積分可能な特異点として扱う。どちらも距離について非増加である。0 から $d$ までの積分は $v=\min(d,1-h)$ として

$$
P_-(d)=\frac{(v+h)^{1-\sigma}-h^{1-\sigma}}{1-\sigma}-v,\qquad
P_+(d)=
\begin{cases}
2(d/2)^{1-S}/(1-S)-d & d\le2h,\\
(h^{1-S}+(d-h)^{1-S})/(1-S)-d & d\ge2h .
\end{cases}
$$

検査用分割を $I_i=(L_i,H_i]$ とする。上側の候補 $U$ は非減少な区分定数関数で、全ての $i$ で

$$
U_i+\sum_{j<i}(U_i-U_j)\int_{I_j}K_-(|H_i-y|)\,dy
+\sum_{j>i}(U_i-U_j)\int_{I_j}K_+(|H_i-y|)\,dy
\ge g_+(H_i)
$$

を確認する。$x\in I_i$ で、左側の正の項は $H_i$ で下から抑えられ、右側の負の項も $H_i$ で下から抑えられる。同じブロック内は差がゼロなので $TU\ge g$ となる。下側の候補 $V$ は $H_i$ を $L_i$ に、$K_-,K_+$ をそれぞれ $K_+,K_-$ に、右辺を $g_-(L_i)$ に替え、不等号を逆にして検査する。これで $TV\le g$ となる。$x=0$ での値は右極限とする。

コードの weights が上の積分を計算し、barriers が $f^-\le f\le f^+,\ z^-\le z\le z^+$ を検査する。候補生成の反復は有限回で打ち切ってよく、収束速度の仮定を用いない。

## 3. 係数の正規化と重みの評価

$X<Y$ で $D=Y-X,\ B=1-\beta,\ e=1-S/2,\ E=1-\sigma/2$ とおき、次を定める。

$$
G(u)=\frac{[u(u+D)]^B}{B},\qquad
g_D(u)=G'(u)=(2u+D)[u(u+D)]^{-\beta},\qquad
J(X,Y)=D^B(XY)^{-\beta}.
$$

[三角形の和の恒等式](../../../ja/generalN/claude_beta_star/report.md) §2 により、正規化した内部重み $W=W_{N-q,N-p}/n^{2-3\beta}$ の正負の部分 $W^+,W^-$ は

$$
W^+=D^{-\beta}\eta\sum_{m=n-q+1}^{p-1}g_D(m\eta),\qquad
W^-=D^{-\beta}\eta\sum_{m=p}^{n-q}g_D(m\eta),\qquad W=W^+-W^- .
$$

空和はゼロとする。$X=Y$ なら $W=J=0$ とおく。
$F=f(y)-f(x),\ Z=z(1-x)-z(1-y)$ とすると、端点を除き両者は非負で、$1-x$ が $\bar p$ のセルに入る。従って有限和は次の積分に厳密に等しい。

$$
\begin{aligned}
\frac{c_N}{2 n^{1+\beta}}
={}&\int_{0<x<y<1} \left(WF(F+Z)+\frac{J}{r}(2F+Z)\right)\,dx\,dy\\
&+\frac1t\int_0^1 W(X,1)(f_n-f(x))\,dx
+\frac1{rt}\int_0^1 J(X,1)\,dx .
\end{aligned}
$$

分割は $x\mapsto1-x$ で対称に取る。$i\le j$ で $x\in I_i,\ y\in I_j$ なら、$F$ の下界は $\max(0,f^-_j-f^+_i)$、上界は $f^+_j-f^-_i$ である。$Z$ は添字を反転し、差の順序も入れ替えて同様に評価する。

### 3.1 内部の重み

$u\in[m\eta-\eta,m\eta]$ なら $g_D(m\eta)\le g_D(u)+2h u^{-s}$ である。$u\in[m\eta,m\eta+\eta]$ なら $g_D(m\eta)\ge g_D(u)-2h u^{-s}$ である。いずれも分母の単調性と分子の変化幅から従う。$C=2h/(1-S)$ とおけば、$W^-$ の和を $[X-\eta,1-Y]$、$W^+$ の和を $[1-Y+\eta,X]$ の積分で評価できる。

ブロックの端点を $P=L_i,\ p'=H_i,\ Q=L_j,\ q'=H_j$ とし、$[v]_+=\max(0,v)$ とする。積分の端点で $G$ を評価し、各因子の範囲を使うと

$$
\begin{split}
W^-&\le D^{-\beta}
\left[\frac{((1-P)(1-Q))^e-([P-h]_+[Q-h]_+)^E}{e}+C\right]_+,\\
W^+&\ge \min(1,q'-P+h)^{-\sigma/2}
\left[\frac{(PQ)^E-(\min(1,1-P+h)\min(1,1-Q+h))^e}{E}-C\right]_+ .
\end{split}
$$

最初の式は $W^-$ の和が非空なら分子の上界が非負になる。二つ目の式は括弧内が正のときだけ使い、その場合は $X>1-Y+\eta$ が従う。$X=Y$ を含むブロック対では、$i=j$ のときと同じく $F,Z$ の下界がゼロなので正の項には使わない。

負の項に現れる $D^{-\beta}$ は、ブロックの幅を $w_i=H_i-L_i,\ w_j=H_j-L_j,\ w=\max(w_i,w_j)$ として、積分の上界に次の係数を用いる。いずれも $w_iw_j$ を掛けて使う。

- $i<j$ なら $A=(w/2)^{-S/2}/e$ が使える。長い方の区間について $(|x-y|/2)^{-S/2}$ を積分し、他方の点が区間の端にある場合に上から抑えればよい。$\delta=[Q-p']_+>0$ なら $\max(\delta-h,\delta/2)^{-S/2}$ も上界なので小さい方を取る。
- $i=j$ なら $A/(1+e)$ を使う。これは同じ関数の三角領域上の積分を $w^2$ で割った値である。

跳びの項は $Y=1$ なので $W^-=0$ である。$X<1$ なら

$$
W(X,1)\ge(1-P)^{-\sigma/2}
\left[\frac{P^E-h^e}{E}-C\right]_+ .
$$

$f_n-f(x)$ の下界は最後のブロック番号を $m$ として $\max(0,f^-_m-f^+_i)$ である。$X=1$ を含むブロックならこの下界がゼロとなり、積の評価は引き続き有効である。

### 3.2 出口の重み

$X_+=\min(1,p'+h),\ Y_+=\min(1,q'+h)$ とすると

$$
J(X,Y)\ge[\delta-h]_+^E(X_+Y_+)^{-\sigma/2},
\qquad
J(X,1)\ge(1-X_+)^E X_+^{-\sigma/2}.
$$

これらの評価を正規化した式に入れる。コードでは二重積分中の負の寄与の絶対値を neg で上から抑える。正の内部・出口および跳びの内部・出口の寄与をそれぞれ pos, ex, ij, ej で下から抑える。最終検査は $2(\mathrm{pos}+\mathrm{ex}+\mathrm{ij}+\mathrm{ej}-\mathrm{neg})>1/32$ である。

## 4. 計算の検証条件と再実行

Python 3 と NumPy を使い、リポジトリ直下から次を実行する。

~~~sh
python generalN/beta_positivity/blocks/check_blocks.py
~~~

- 検査に必要な仮定は通常の IEEE 754 binary64 の四則演算（最近接丸め）、比較、各項を一度ずつ加算する非負和である。候補生成用の行列積や分割生成の超越関数に誤差仮定は置かない。実際の分割は $2^{-52}$ の整数倍に丸め、昇順と反射対称性を確認する。分割端点、幅、距離、$h,\ell$ の加減算はこの格子上で厳密である。
- lo, hi は四則演算の結果 $x$ を $x\mp2^{-50}|x|$ に広げる。単位丸め誤差は $2^{-53}$ で、広げる際の丸めを含めても外側に出る。ゼロは厳密に扱い、浮動小数点の例外はエラーにする。非負の積と商は単調な向きに、差では引く側の端点を逆にして用いる。
- power は二進有理数の指数のビットを下位から読み、積と平方根で片側評価を作る。平方根の候補は二乗して逆向きの丸めで大小を検査する。負の指数には逆向きの正指数と逆数を用いる。
- total の非負和は高々 $2^{20}$ 項である。各加算の相対誤差を最長の経路で重ねても $(1-2^{-53})^{-2^{20}}-1<2^{-30}$ なので、$1\pm 2^{-30}$ 倍した上で外向きに丸めれば十分である。
- $512s$ の区間 $[0,224]$ は全ての $10\le\log_2 n\le34$ で共通の 9 区分に分ける。$[224,236]$ は $10\le\log_2 n\le18$ で 3 区分、$18\le\log_2 n\le34$ で 5 区分に分ける。境界は両側で検査する。

実行時に 17 領域全てで合格した。最小の表示値は $18\le\log_2 n\le34,\ 235\le512s\le236$ の 0.03678059 であった。判定には表示用に丸める前の下界と厳密な $1/32$ の比較を用いている。
