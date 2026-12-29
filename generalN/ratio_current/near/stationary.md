# 正の値の一階停留点も局所的に除く

[English](stationary.en.md) · **日本語**

[記号と比較定理](README.md) · [区間検査](verify.py) · [記録](results.txt)

$s\le.0015$ は [既存の局所定理](../../ratio_swell/global/README.md) に含まれる。以下 $.0015\le s\le.007$ とする。[本文](README.md) により両端で指数を戻す必要がなく $H[\widetilde F]>0$ である。$\mu,h$ を固定したまま $f(v)=H[F_*\sqrt{1+v h}]$ と置く。$0\le v\le s$ で端点により規格化した形は許容される。[二乗振幅補間の一階条件](../../ratio_reef/comparison/stationary.md) から
$$
 0\ge f'(s)-\frac{3h(1)}{2(1+s h(1))}f(s)
 \ge f'(s)-\theta f(s),\qquad \theta=\frac{1.5}{1+s}.
$$
最後は $f(s)>0$ と $h(1)\le1$ による。従って
$$
 0\ge \frac{f'(s)-\theta f(s)}{s(1-\theta s)}
 =\frac Js+\rho\, q(s)+\frac{s(1+s)}{1-.5s}\,q'(s),\qquad
 \rho=2+\frac{1.5s}{1-.5s}.
 \tag{1}
$$

## 1　三因子で有利な部分を残す

本文の記号を使い、$\mu_f=\mu(r\notin[.63,.70])$ とする。三因子の $h_3$ をゼロにした $\kappa_0$ について、$H$ のうち $-W$ が負の領域は有利な寄与を持つ。その一部で
$$
 0<x<h_0=1/128,\quad d,v\le.63,\quad .70\le d+v\le.98
$$
を考える。$y=x+d$ とすると $x<v<1-y$ が満たされ、$W$ の原始関数の共通部分を消した後の積分に含まれる。$d,v\ge.07$ なので $y>h_0$。$P_*=F_*^2$ とし $p=P_*(h_0)$ とすると、[主解の減少分](../../ratio_reef/comparison/prefix.md) より
$$
 \Delta z\ge\frac{P_*(x)-p}{A+h_0p/(1-2\beta)}.
$$
この不等式は $x$ から $h_0$ までの行和上界と、そこから $y$ までの非増加性だけでよい。$F_*(d)F_*(v)\ge F_*(.49)^2>1.1$、対称な領域で $2v+d$ の平均は $1.05$ 以上。従ってこの負の質量の大きさは
$$
 1.1\cdot1.05\cdot\frac{.56^2-.28^2}{2}
 \frac{h_0 p^2(1/(1-4\beta)-2/(1-2\beta)+1)}
 {(A+h_0p/(1-2\beta))^2}>.19 .
$$
二つの大きい引数は $[.63,.70]$ 内の段差を全てまたぐので、$h_1-h_2$ は $2\ell-1$ との差が $\mu_f$ 以下。二乗は $(2\ell-1)^2-2\mu_f$ 以上。$-\kappa_0\ge(h_1-h_2)^2/(8\cdot1.07)$ より本文 (3) の損失に次を加えてよい。
$$
 -.022\sigma_i\sigma_j+.044\mathbf1_{i\notin[.63,.70]}.
$$
二乗の下界が負ならこの修正は平均したとき損失を増やすだけで、やはり有効である。

## 2　$q'(s)$ の上界

$V=sM$ とする。本文の各係数の期待値をバーで表す。例えば $\bar B=\mathbb E B_i,\ \bar d=\mathbb E |d_i|,\ \bar c=\mathbb E |c_i|,\ \bar\kappa=\mathbb E\kappa_i$。三因子に対し、積の三階微分から
$$
 |\kappa'|\le \frac{4.125(1.07)^{3/2}}{6(.93)^3}<1.1,\qquad |j'|<.586 .
$$
$h_3=0$ のときは本文の分母を微分して $|\kappa_0'|\le .16M^2$。実際 $(1+1.07/.93)/(16\cdot.93^2)<.16$ である。最小引数を戻す際は $g(s)=\sqrt{(1+s h_1)(1+s h_2)/(1+s h_3)}$ とすると $\partial_{h_3}\kappa=(g(s)-1)/(2s)$、よって $\left|\partial_s\partial_{h_3}\kappa\right|\le\sup |g''|/4$ であり、$|g''|\le2.75\cdot1.07/.93^{5/2}$ から $1.3$ 以下。従って
$$
 |q_{\rm dir}'|\le5.38\left(.16 M^2+1.3\delta\right).
$$
本文の $R_2$ の式を微分する。$|h-a_h|\le1,\ |\kappa|\le.635$ を使って
$$
 \|R_2'\|_*\le B'=7.41\cdot1.1+
 2.92\left(\frac{1.07\cdot.586+.532\cdot.635}{.93}
 +\frac{.532\cdot.635\cdot1.07+\bar c}{.93^2}\right).
$$

$N_0=\bar m+\bar e$ とおくと $\|w\|_{\mathcal L}\le N_0$ である。$w'=-(\mathcal L+s\mathcal L_h)^{-1}\mathcal L_h w$ より $\|w'\|_{\mathcal L}\le MN_0/(1-V)$。$s\le.007$ より $\|\widetilde U'\|_{\mathcal L\to *}\le .715\cdot1.007^{3/2}(1.5/.993)M\le1.25 M$ となる。$w'$ に掛ける量は
$$
 \|R+sR_2-2\widetilde U w\|_*\le
 \bar r+s\bar B+2.24 V\bar m+1.6\bar e=:T_0.
$$
従って本文 (1) の商と残差項を微分して
$$
\begin{aligned}
 |q'|\le{}&
 5.38(.16M^2+1.3\delta)+
 \bar d\left(\frac{.532\bar\kappa+.586s}{1-V}
 +\frac{M(\bar c+.532s\bar\kappa)}{(1-V)^2}\right)\\
 &+(\bar B+s B')N_0+1.25 M N_0^2+\frac{T_0 M N_0}{1-V}.
\end{aligned}
$$
微分の通過は $1+s h\ge.993$ と本文にある絶対積分・作用素ノルムの評価による。

## 3　判定

この上界は期待値同士の積の和なので、本文 (3) と同じ二座標の平均で扱える。$s\in[h,S]$ なら修正後の (3) に $[2,2+1.5S/(1-.5S)]$ を掛け、上の変化率に $S(1+S)/(1-.5S)$ を掛けたものを足す。これを対称化し、本文 §4 と同様にして感度を配分する。ここでは左右いずれの上端も $2.5$ とする。[検査記録](results.txt) で (1) の右辺が全ての区間で $.003$ より大きく、停留条件に矛盾する。
