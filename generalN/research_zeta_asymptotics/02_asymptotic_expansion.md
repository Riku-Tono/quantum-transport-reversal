# 02　係数に残る三つのゼータ補正

[English](02_asymptotic_expansion.en.md) · **日本語**

## 定理

[記号](00_definition_audit.md) に従い $b=\beta,\ n=N-1,\ h=1/n$。
$0<b<1/4$ の任意のコンパクト部分区間で一様に

$$
\boxed{
 C_n(b)=K(b)+A_1(b)h^{1-4b}+A_2(b)h^{1-3b}
             +A_3(b)h^{1-2b}+o(h^{1-2b}).
}
$$

$Z_j=-\zeta(j)$、$w_0=B/t$、$M_0=\int W(0,y)z(y)\,dy$、
$u_0=(\int x^{-s}z(x)\,dx-A)/A$ とすれば、

$$
\begin{aligned}
 A_1&=\frac{2w_0}{A^4}Z_{4b}>0,\qquad
 A_2=-\frac{2}{tA^3}Z_{3b}<0,\\
 A_3&=\frac{2Z_{2b}}{A^3}\left[B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)
                  +2(w_0u_0-M_0)\right].
\end{aligned}
$$

最初の二つは [従来の三項予測](../../ja/generalN/claude_beta_star/report.md) の係数と一致する。三つ目は、格子解を連続解に取り替えるだけでは得られない。下の計算では $H_h$ を $C_n$ に戻すときに内部二次形式が相殺する。
$A_3$ は全域で非零とは限らない。[検査](08_numerical_verification.md) も参照。

## 1　準備

[03 の作用素評価](03_operator_correction.md) を先に使う。
$\delta_j=x^{-j}-X^{-j}$、$D_j=\int\delta_j$、$z-z_h=P+r_h$、$P=\delta_s/m$。
$z_h=f_h/m+u_h,\ u_h\to u$ 一様、$r_h/h^a\to r_*=(Z_s/A)(z-1)$ が $L^2$ と端点で成立する。
重みの差の行絶対積分は $\sup_x\int|W-W_h|=O(h^t)$。
実際、距離因子の行比較は 03 §1、残りの因子は増加項 $2v^{1-b}(v+D)^{-b}$ と減少項 $D[v(v+D)]^{-b}$ の右端和に分け、さらに積分端点を $h$ だけ動かす。[既存証明 §4](../../ja/generalN/beta_positivity/proof.md) と同じ評価である。
従って $Q_h(z_h,z_h)$ を $Q(z_h,z_h)$ に替えても $o(h^a)$ である。
また

$$
 \int x^\gamma\delta_j(x)\,dx
 = O\!\left(h^{\min(1,1-j+\gamma)}(1+|\log h|)\right)
$$

が $0<j<1,\ \gamma>0$ のコンパクト範囲で成立する。最初のセルを積分し、残りで $\delta_j\le j h x^{-1-j}$ を使う。
以下 $j=2s,3b$、$\gamma=a$ でのこの評価はいずれも $o(h^a)$ となる。

## 2　二次形式

$w(x)=\int W(x,y)dy$ とし、$\mathcal W$ を核 $W$ の積分作用素とする。
$w(0)=w_0$、$w(x)-w_0=O(x^t)$。これは $|x-y|^{-b}$ の $y^{-b}$ との差を $y<x$ と $y>x$ で積分すれば従う。
$Q(z,z)-Q(z_h,z_h)$ のうち $r_h$ を含む部分は
$Q(r_h,z+z_h+P)=2h^a Q(r_*,z)+o(h^a)$。
残りは

$$
 Q(P,2z_h+P)=\int \frac{w}{m^2}\delta_{2s}
      +2\int wP u_h-\int P\,\mathcal W(2z_h+P).
$$

第一項は $w_0 D_{2s}/A^2+o(h^a)$。後二項は $P/h^a$ の端点集中を使う。
$\mathcal W(2z_h+P)\to2\mathcal W z$ は行の $L^2$ 有界性から一様であり、極限は連続。
従って

$$
 Q(z,z)-Q_h(z_h,z_h)=\frac{w_0}{A^2}D_{2s}
 +\frac{2Z_s}{A}h^a\left[Q(z,z)+w_0u_0-M_0\right]+o(h^a).
$$

## 3　出口項

$e(x)=x^{-b}\ell(x)$、$\ell(x)=\int\operatorname{sgn}(y-x)|y-x|^t y^{-b}dy$ とすると $\mathcal E(z)=\int e z$。
$e_h=X^{-b}\ell_h$ は同じ式で格子端点を用いる。
符号付き冪の $t$ 次 Hölder 連続性と右端和の評価から
$\|\ell-\ell_h\|_\infty=O(h^t)$、$\ell(x)-\ell(0)=O(x^t)$。
$\ell(0)=1/(2t)$、$e(1)=-B$。
$\|X^{-b}\|_2,\|z_h\|_2$ が有界なので $\ell_h$ を $\ell$ に替える誤差は $o(h^a)$ である。そこで

$$
 x^{-b}z-X^{-b}z_h
 =\frac{\delta_{3b}}m+\delta_b u_h+x^{-b}r_h
$$

を使う。中央の項は積分で $O(h^t)$ である。
第一項には $\ell/m-\ell(0)/A=O(x^a)$ を用いる。
反射側では $\int \ell\,\delta_b\,\mathcal Rz_h=O(h^t)$。
これは $x\le1/2$ で $\mathcal Rz_h$ が有界、残りで $\delta_b=O(h)$ だからである。
さらに $\int e\,\mathcal RP/h^a\to e(1) Z_s/A$。原点付近では $\mathcal RP=O(h)$ を使える。
$V=2z-\mathcal Rz,\ V_h=2z_h-\mathcal Rz_h$ と書き、$\int e=0$ を使うと

$$
 \mathcal E(V)-\mathcal E_h(V_h)
 =\frac{D_{3b}}{tA}+\frac{Z_s}{A}h^a\left[\mathcal E(V)-e(1)\right]+o(h^a).
$$

## 4　入口と規格化

$B-B_h=O(h^t)$。$\int(T-T_h)(z_h-z_h(1))=O(h^t)$ も成立する。
実際 $x\le1/2$ では距離因子が有界で重みの一様誤差は $O(h^t)$、$x>1/2$ では $z_h$ が有界で重みの行絶対積分誤差を使える。
$T(0)=0$ と $P(1)=0$、および $r_*$ の式から

$$
 \mathcal T(z)-\mathcal T_h(z_h)
   = (Z_s/A)h^a\mathcal T(z)+o(h^a).
$$

ここでも $x=1$ 寄りでは $P=O(h)$ を用いた。入口の一格のずれは 03 §3 により $o(h^a)$ である。
従って

$$
\begin{aligned}
 H_h-H={}&\frac{w_0}{A^2}D_{2s}-\frac{D_{3b}}{tA}\\
 &+\frac{Z_s}A h^a[2Q(z,z)+2w_0u_0-2M_0-\mathcal T(z)-\mathcal E(V)+e(1)]
 +o(h^a).
\end{aligned}
$$

$A_h=A-D_s$ なので $2/A_h^2=(2/A^2)(1+2D_s/A+O(h^{2a}))$。
一次の規格化項は上の角括弧に $2H$ を足す。$e(1)=-B$ を使うと二次形式が消え、[01](01_exact_representation.md) の $D_j=Z_j h^{1-j}+O(h)$ から冒頭の定理を得る。

この精度までに偶奇依存項も $\log n$ 項もない。$n=N-1$ を $N$ に替える相対誤差は $O(1/N)$ で、ここでの三つの次数より小さい。$b=0$ と $1/4$ をまたぐ一様式は主張しない。
