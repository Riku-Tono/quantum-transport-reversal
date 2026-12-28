# 全地点数に共通な小勾配領域の解析証明

[English](../../../generalN/codex_proof/small_gradient.md) · **日本語** · [研究概要](../../README.md)

## 主張

$n=N-1\ge30,\ m=n+1,\ a=d/J>0,\ \beta=1$ とする。添付報告書の記号で $K(a)=C_n+a\,\mathrm{diag}(1,\ldots,n)$、$(C_n)_{ij}=1/|i-j|$（対角は 0）、$t_i=1/i$ とする。次が成り立つ。

$$
0<a n^3\le 1/20
\quad\Longrightarrow\quad
\frac{B(-a)-B(a)}{2a}>0.04\,n^3 .
$$

この領域では両側に暗状態がない。この結果を追加報告書 §3.3 と §2 の強ノイズ側の結果に合わせれば、任意の $J,d,\kappa>0$ で上の勾配条件を満たすとき、十分大きい任意の有限な出口ノイズ比で逆転が生じる。以下は $B$ の不等式についての独立な証明である。

## 1　シフトとスペクトル

反転を $R_0$、単位下シフトを $S$ とする。$K(a)$ の実単位固有ベクトル $v$ に対し

$$
p=v_1,\quad q=v_n,\quad L=t^\mathsf{T}v,\quad R=(R_0t)^\mathsf{T}v,\quad c=v^\mathsf{T}Sv.
$$

$[K(a),S]=aS+e_1t^\mathsf{T}-(R_0t)e_n^\mathsf{T}$ なので

$$qR-pL=ac.$$

後で全モードで $LR\ne0$ を示す。従って全固有値が単純で、$K(-a)=R_0 K(a)R_0-a(n+1)I$ により

$$
\frac{B(-a)-B(a)}{2a}
=-\sum_j c_j\,h_j,\qquad h_j=\frac{p_jL_j+q_jR_j}{2L_j^2 R_j^2}.
\tag{1}
$$

以後、添字 $j$ は固有値の降順とする。$C_n$ の固有値を $\lambda_j^0$ とし、

$$
z_j=\exp(-\lambda_j^0)=4\sin^2(\theta_j/2),\qquad
\frac{(j-1)\pi}{n}\le\theta_j\le\frac{j\pi}{m},\quad 0<\theta_j<\pi .
\tag{2}
$$

この評価を説明する。両側無限鎖のラプラシアン $D$ の記号は $x=2-2\cos u$。$-\log x$ のフーリエ係数は $C_n$ の対角ごとの値である。これは $-2\operatorname{Re}\log(1-r e^{iu})$ を展開し $r\uparrow1$ とすればよい。$D+bI,\ b>0$ の逆行列を長さ $n$ の区間に圧縮した行列は、両端をディリクレ条件にした有限鎖の逆行列以上、ノイマン条件にした逆行列以下である。前者はシュール補行列、後者は区間の両端を外部と結ぶ辺を外してから逆行列を取れば分かる。

$-\log(x+\delta)=\int_0^\infty[(x+\delta+t)^{-1}-(1+t)^{-1}]\,dt$ にこれを適用し $\delta\downarrow0$ とする。最小最大原理と両境界条件の正弦・余弦固有ベクトルから (2) を得る。ノイマンの零モードは上限が無限大になる。そこで最大行和も使う。$H_k=\sum_{i=1}^k1/i$ は $k\ge2$ で $H_k<\log(k+1/2)+0.6$ を満たす。$k=2$ で確認し、以降は凸関数 $1/x$ の中点近似で従う。中央の行和を使えば $\exp(\lambda_1^0)\le e^{1.2}(n/2)^2<5n^2/6$。

この結果と $\sum_{i=1}^{b-1}[4\sin^2(i\pi/(2b))]^{-1}=(b^2-1)/6$（$\sin(2b u)$ の正弦積の対数微分を再度微分して $u\to0$ とする）より

$$
\sum_j 1/z_j<n^2,\quad
\sum_j 1/(4-z_j)\le(m^2-1)/6,\quad
\sum_j 1/\sin^2\theta_j<1.2 n^2 .
\tag{3}
$$

最後の式では $1/\sin^2\theta=1/z+1/(4-z)$ を使った。$z_j<2$ のモード数は高々 $(n+1)/2$ である。

## 2　正の重みと逆行列の両端

以下、$z=z_j$、$\theta=\theta_j$ を固定する。フーリエ係数を添字に持つテプリッツ行列を $T$ と書き、特に

$$
w(x)=\frac{\log x-\log z}{x-z}=\int_0^\infty\frac{db}{(x+b)(z+b)},\qquad
f(x)=1/w(x)=\int_0^1 x^s z^{1-s}\,ds,
\quad W=T_{[0,m]}(w),\quad Q=W^{-1}.
$$

$w$ は可積分、$Q$ は正定値で $\|Q\|_2\le4$。$Q$ は対角以外が非正、各行和が非負である。さらに $s=\pm1$ とし $D^{(s)}=Q(e_0+s e_m)$ とおくと、最初の半分の内部成分は

$$
D^{(s)}_1\le D^{(s)}_2\le\cdots\le D^{(s)}_{\lfloor m/2\rfloor}\le0 .
\tag{4}
$$

**証明。** 両側無限の $T(f)$ の非対角係数を $-b_k,\ k\ge1$ と書く。$b_k$ は非負、減少、凸である。実際 $0<s<1$ では $x^s$ は $x/(x+t)$ の正の混合である（$\int_0^\infty x t^{s-1}/(x+t)\,dt$ を $t=xu$ で変数変換）。$(x+t)^{-1}$ の第 $k$ フーリエ係数は

$$\frac{\rho(t)^{|k|}}{\sqrt{t(t+4)}},\qquad \rho(t)=(2+t-\sqrt{t(t+4)})/2\in(0,1)$$

であり、従って $b_k$ は指数列の正の混合になる。$f(0)=0$ なので $2\sum b_k$ は対角値に等しい。これはフーリエ級数のアーベル平均を使ってもよい。

まず $T(f)+\delta I,\ \delta>0$ を取り、区間 $[0,m]$ 以外の座標を消去する。得られるシュール補行列は $Q_\delta=T_{[0,m]}(1/(f+\delta))^{-1}$ で、$\delta\downarrow0$ の極限は $Q$。消去する部分の逆行列は非負である。対角を取り出すと残りは非負行列を引く形で、その行和は対角より厳密に小さいため、ノイマン級数が使える。従って $Q_\delta$ の非対角は非正、行和は非負（内部値 1 を外部へ調和拡張した値は 0 以上 1 以下）。また $Q_\delta\le T_{[0,m]}(f)+\delta I$。

内部に $e_0+s e_m$ を与え、外部の調和拡張を左側 $-k$ では $g_k$、右側 $m+k$ では $s g_k$ と書く。両符号で $g_k\ge0$。$s=+1$ は上で示した。$s=-1$ では左半分の式の非対角が $-b_{|i-k|}+b_{m+i+k}\le0$、対角は増加し、右辺は $b_i-b_{m+i}\ge0$ なので同じ級数が使える。従って $1\le j\le m/2$ において

$$
-(Q_\delta(e_0+s e_m))_j
=b_j+s b_{m-j}+\sum_{k\ge1}g_k(b_{j+k}+s b_{m-j+k})
$$

は非負で $j$ について非増加。$s=+1$ では凸性、$s=-1$ では単調性を使った。極限で (4) を得る。

$P=Q_{00}$、$H=D^{(s)}_0=P+sQ_{0m}$ とする。各行和の性質から $\|Qe_0\|_1\le 2P$、また

$$
\sum_{j=1}^{\lfloor(m-1)/2\rfloor}|D^{(s)}_j|\le P-|Q_{0m}|\le H .
\tag{5}
$$

ここで $Q$ の反転対称性と三角不等式を使った。両端値については

$$
\frac{z}{2+1/m}\le H\le F(z):=\int_0^1 2^s z^{1-s}\,ds\le 3,\qquad P\le3 .
\tag{6}
$$

上限は $Q\le T_{[0,m]}(f)$ に $(e_0+s e_m)/\sqrt2$ を代入し、重み $1+s\cos(mu)$ に関して凹関数 $x^s$ のイェンセンの不等式を適用すればよい（べき指数は端の符号とは独立）。重み付き $x$ の平均は 2。下限は同じ単位ベクトルで $H\ge1/(W_{00}+sW_{0m})$ を使う。上のフーリエ係数に $b=2\cosh y-2$ を代入すると

$$
W_{0k}=\int_0^\infty\frac{e^{-ky}}{z+2\cosh y-2}\,dy .
$$

$W_{0m}\le1/(mz)$、$W_{00}=\int_0^1 2\,du/[z+(4-z)u^2]\le2/z$ が得られる。

## 3　摂動時の両端値の制御

$\alpha=a n^3\le1/20$、単位固有ベクトル $v$ の固有値を $\lambda_j(a)$ とする。順序比較から $\lambda_j^0+a\le\lambda_j(a)\le\lambda_j^0+na$ なので $\|(C_n-\lambda_j^0)v\|_2\le\alpha/n^2$。
$v$ を区間 $1,\ldots,n$ の外で 0 に延長し、

$$d_i=v_{i-1}+v_{i+1}-2\cos\theta\,v_i\qquad(0\le i\le m)$$

とおく。$(z-x)w(x)=-\log x+\log z$ より、有限列の畳み込みで厳密に

$$Wd=L e_0+R e_m+E,\qquad E_0=E_m=0,\qquad \|E\|_2\le\alpha/n^2.$$

$d_0=p,\ d_m=q$。差分を左から解くと

$$v_i=\sum_{k=0}^{i-1}d_k\frac{\sin((i-k)\theta)}{\sin\theta}.\tag{7}$$

反転した式も成り立つ。各座標は近い端から計算する。$b=\lceil n/2\rceil$ とすると各端で使用する $d$ は高々 $b$ 成分で、$QE$ のこの部分の 1 ノルムは $4\sqrt b\,\alpha/n^2\le2.88\alpha n^{-3/2}$。また $\sum_{i=1}^n\min(i,m-i)^2\le0.31^2n^3$ は偶奇別の平方和から従う。このため (7) における $QE$ の寄与の 2 ノルムは $0.9\alpha$ 以下である。

$\eta=\max(|L|,|R|)$、$\Delta=||L|-|R||$ とする。$Q(Le_0+Re_m)$ の使用部分の 1 ノルムは $2P\eta$ 以下である。実際、端では $(P+|Q_{0m}|)\eta$、その先の半分の絶対値の和は (5) と同じ理由で $(P-|Q_{0m}|)\eta$ 以下である。従って

$$1\le0.62 n^{3/2}P\eta+0.9\alpha,\qquad P\eta\ge1.53 n^{-3/2}.$$

$qR-pL=ac$ では $Q_{0m}$ を含む項が消える。従って

$$P\Delta\le\frac{\alpha}{n^3(|L|+|R|)}+\frac{4\alpha}{n^2}.$$

ここに $P\le3$ と $|L|+|R|\ge\eta$ を用いれば $\Delta<0.09\eta$。もう一度 $|L|+|R|\ge1.91\eta$ を用いれば $\Delta<0.06\eta$、$P\Delta\le1.76\alpha n^{-3/2}$。特に全モードで両端の分母はゼロにならない。

$L>0$ とし $s=\operatorname{sign}R$、$A=(|L|+|R|)/2$ と書く。$d$ を反転に対する二つの成分に分けると、$QE$ を除いた項は $A D^{(s)}+[(|L|-|R|)/2]D^{(-s)}$ である。各端の 1 ノルムは (5) より $2HA+P\Delta$ 以下。従って $1\le0.31 n^{3/2}(2HA+P\Delta)+0.9\alpha$ より $HA\ge1.48n^{-3/2}$。ここから

$$
0.97H/A^2\le h_j\le1.10F(z)/\eta^2,\qquad
\eta^{-2}\le\frac{4(13/18)P^2n}{(1-0.9\alpha)^2\sin^2\theta}.
\tag{8}
$$

最初の下界は、$(pL+qR)/2$ で $QE$ を除いた二次形式が $H A^2+(P-sQ_{0m})\Delta^2/4$、誤差が $4\alpha A/n^2$ 以下、$L^2R^2\le A^4$ であることから従う。上界では両方の固有値 $P\pm Q_{0m}$ を $F(z)$ で上から押さえる。$t_*=\min(|L|,|R|)/\eta\ge0.94$ とすれば、$F(z)/\eta^2$ に掛かる係数は

$$
\frac{1+t_*^2}{2t_*^2}\left(1+\frac{4\alpha}{1.53\,t_*\sqrt n}\right)<1.10 .
$$

(8) の最後の上界は、(7) の畳み込みで各端の 2 ノルムを評価して得る。$QE$ を除く部分について三角不等式を使うと

$$(1-0.9\alpha)^2\le 2(2P\eta)^2 \frac{\sum_{i=1}^b\sin^2(i\theta)}{\sin^2\theta}.$$

ここで $\phi=\min(\theta,\pi-\theta)$ とすると、分子の和は $(2b+1)/4-\sin((2b+1)\phi)/(4\sin\phi)$。第 2 項が和を増やすときは $\phi\ge\pi/(2b+1)$、従って $\sin\phi\ge3/(2b+1)$。いずれの場合も和は $(2b+1)/3\le(n+2)/3$ 以下で、$2(n+2)/(3n)\le13/18$ となる。

## 4　最小固有値のモードと残りの比較

イェンセンの不等式を $\exp(-x)$ に使うと

$$
2-2c=\int (2-2\cos u)\left|\sum_{k=1}^n v_k e^{\mathrm{i}ku}\right|^2\frac{du}{2\pi}
\ge\exp(-v^\mathsf{T}C_n v)\ge z\,e^{-\alpha/n^2}.
\tag{9}
$$

まず $j=n$。(2) より $\pi/m\le\epsilon=\pi-\theta\le\pi/n$。$z\ge4-\pi^2/n^2$ なので $c\le-0.99$、(6) より $H\ge2n/m$（$\pi^2/n^2\le 2/m$）。ここでは $v$ を反転の符号 $s$ の部分空間に直交射影して $v^{(s)}=(v+sR_0 v)/2$ を使う。これに対応する $d$ は $A D^{(s)}+Q(E+sR_0 E)/2$ となる。$R_0$ はそれぞれの長さでの反転であり、射影により誤差ノルムは増えない。

$i\le m/2$ について (7) の主部を $(-1)^{i-1}$ 倍すれば

$$
A\left[H\frac{\sin(i\epsilon)}{\sin\epsilon}
+\sum_{k=1}^{i-1}(-1)^k D^{(s)}_k\frac{\sin((i-k)\epsilon)}{\sin\epsilon}\right].
$$

括弧中の和は非負である。$k\ge1$ では $(i-k)\epsilon\le\pi/2$、かつ (4) より正項から始まる絶対値非増加の交代和になっているためである。$u_n=1-\pi^2/(8n^2)$ とおく。$i\pi/m\le i\epsilon\le\pi/2+\pi/(2n)$ から $\sin(i\epsilon)\ge u_n\sin(i\pi/m)$ である。左右両端から同じ評価をして $\sum_{i=1}^n\sin^2(i\pi/m)=m/2$ を使うと

$$
1\ge \|v^{(s)}\|_2\ge A H\frac{nu_n}{\pi}\sqrt{m/2}-0.9\alpha .
$$

従って (8) より (1) のこの 1 項だけで

$$
-c_n h_n\ge\frac{0.99\cdot0.97}{(1+0.9\alpha)^2}\frac4{\pi^2}
\left(\frac{n u_n}{m}\right)^2 n^3>0.331\, n^3 .
\tag{10}
$$

残りの負の寄与を上から押さえるためのスカラー不等式は

$$
\frac{1-z/2}{1-z/4}F(z)^3\le0.04+2.5 z\qquad (0<z\le2).
\tag{11}
$$

実際 $t=(z/2)^{1/16}$ とおくと、台形則による凸関数の積分上界から $F(z)\le G(t)/16$、$G(t)=(1+t)\sum_{j=0}^{15}t^j$。従って

$$
P_*(t)=16^3(2-t^{16})(1+125t^{16})-50(1-t^{16})G(t)^3
$$

が非負ならよい。$(1+x)^{64}P_*(x/(1+x))$ の全 65 係数が正（最小 8142）。添付の整数検算スクリプトで確認できる。$t=1$ は直接従う。

(9) より $c_j\le (1-z_j/2)_++z_j\alpha/(2n^2)$。$c_j>0$ なら $z_j\le2e^{\alpha/n^2}<2.001$、$F(z_j)\le(2+z_j)/2$ より $F(z_j)^3/[2(1-z_j/4)]<9$。よって (3)、(6)、(8)、(11) に $\sin^2\theta=z(1-z/4)$ を組み合わせると

$$
\frac{\sum_{c_j>0} c_jh_j}{n^3}
\le \frac{4(13/18)\cdot1.10}{(1-0.9\alpha)^2}
\left(0.04+2.5\frac{n+1}{2n^2}+\frac{9\alpha}{n^3}\right)
<0.290 .
$$

誤差項では $n$ 個のモード全てを数えた。(10) と合わせると (1) の右辺は $0.041\,n^3$ を上回る。これで主張が従う。
