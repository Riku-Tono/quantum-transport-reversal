# 一般結合の有限サイズの臨界指数は極限に上側から近づく

[English](critical.en.md) · **日本語**

[前々巻の最小値と連続極限](../../ratio_wave/global.md) の記号で $B=b_\infty,\ r=1-4B>0$ と置く。 $m_n(b)$ は $n=N-1$ における規格化係数 $H_n$ の全許容列での最小値である。この章では一折れ点が最悪かどうかを仮定しない。

## 1　結論

$F(1)=1,\ \log F(x)=\int_x^1\alpha(t)dt/t,\ 0\le\alpha\le B$ を満たす全ての連続形のうち、 $H[F]=0$ となるものの集合を $\mathcal M$ とする。この集合は空でなく、局所一様収束についてコンパクトである。各 $F\in\mathcal M$ は短距離で $F(x)=c_F x^{-B}$、長距離で定数となる。 $c_F>0$ はこの短距離係数である。[格子補正](transfer.md) §5 の $Z$ を用いて

$$
 K_F=\frac{I_F}{A_F^2}\,c_F^4 Z(4B),\qquad
 D_F=-\left.\frac{d}{db}H[F^{b/B}]\right|_{b=B}
$$

とする。ここで $D_F$ はこの章のスカラーであり、他の章の変分密度と区別する。これらは $\mathcal M$ 上の正の連続関数である。任意の固定実数 $t$ に対して

$$
 \boxed{\lim_{n\to\infty}n^r m_n(B+t n^{-r})
       =\min_{F\in\mathcal M}(K_F-tD_F).}
 \tag{1}
$$

特に、 **$b=B$ では十分大きな全ての有限サイズで一般結合の係数が厳密に正** になる。固定サイズの臨界指数を $B_n=\inf\{b\ge0:m_n(b)\le0\}$ とする。空集合の下限は $+\infty$ とする。 $B_n$ は十分大きい $n$ で有限となり

$$
 \boxed{\lim_{n\to\infty} n^r(B_n-B)
             =\min_{F\in\mathcal M}\frac{K_F}{D_F}>0.}
 \tag{2}
$$

従って $B_n$ は最終的に $B$ より上にある。列の単調性は主張しない。また $B_n\le B$ となる $n$ は有限個だが、この論証はそれらの具体的な上限を与えない。[振幅比を使う別の定理](cutoff.md) によって、残る有限サイズでも $B$ で正値性が成立し、 $b_{\rm sup}=B$ が従う。

## 2　感度の符号と指数の変動

$S_F(x)$ を対数振幅の方向 $\mathbf1_{y<x}$ に沿った $H$ の感度とする。[前々巻の両端での評価](../../ratio_wave/global.md) §§2–5 から、任意の $F\in\mathcal M$ と $F_j\in\mathcal A_B$ が $F_j\to F$、 $x_j\to0+$ を満たすとき

$$
 \frac{S_{F_j}(x_j)}{\int_0^{x_j} F_j^4}
          \longrightarrow -4\,\frac{I_F}{A_F^2}.
 \tag{3}
$$

同巻の (6) の左端の証明で極限の形に使う性質は $F(0+)=\infty$ である。実際 $F_j(x_j)\to\infty$ が単調性から成立し、主解を $z_j$、随伴解を $\lambda_j$ とすれば、両方程式を行の次数で割って $0<x\le x_j$ で一様に $z_j/F_j^2\to1/A_F,\ \lambda_j/F_j^2\to-2I_F/A_F^2$ を得る。前者は距離核の各行と解の $L^2$ ノルムの共通上界による。後者ではさらに $W_j$ の行積分が $I_F$ に近づき、 $e_j=O(F_j)$ であることを使う。感度の主項は $2\int_0^{x_j}F_j^2\lambda_j$、他の項は同巻 §2 と同じく $\sum_{p=1}^3 O(\int_0^{x_j}F_j^p)$ であり比を取ると消える。

$\mathcal M$ のコンパクト性と (3) により全ての最小点で $S_F<0$ となる共通区間 $(0,\delta_0)$ が存在する。そうでなければ違反点と収束部分列を取って (3) に反する。最適性の条件からそこで $\alpha=B$ なので $c_F=\delta_0^B F(\delta_0)$。従って $c_F$、さらに $K_F$ の連続性と正値性が従う。

指数方向の微分には [対数振幅の変分密度](../../ratio_surf/middle/approx.md) (3) を使う。ここでは密度を $V_F(x)$ と書く。全ての $b\le0.23$ で

$$
 |V_F(x)|\le C_0\{x^{-0.92}+(1-x)^{-0.92}\},
 \qquad S_F(y)=\int_0^y V_F(x)dx .
$$

[内点の同時連続性](../../ratio_surf/local/README.md) と $\log F(x)\le-B\log x$ から、 $F_j\to F,\ F_j\in\mathcal A_B,\ b_j\to B$ なら

$$
 H[F_j^{b_j/B}]-H[F_j]=(b_j-B)
 \left(\int_0^1 V_F(x)\frac{\log F(x)}B\,dx+o(1)\right).
 \tag{4}
$$

有界方向に対する変分式を適用するには、まず $\log F_j(x)$ を $\log F_j(\max(x,\eta))$ に切り詰め、指数について線分上で積分する。切り詰めた形も許容形なので上の可積分な上界が使える。 $\eta\downarrow0$、次に $j\to\infty$ として (4) を得る。よって $D_F$ は連続であり

$$
 D_F=-\int_0^1 S_F(y)\frac{\alpha(y)}B\,\frac{dy}y>0
$$

となる。実際、極小の必要条件から $S_F>0$ なら $\alpha=0$、 $S_F<0$ なら $\alpha=B$ がほとんど至る所で成立し、原点側には後者の開区間がある。


## 3　短距離で不足した減衰を補う

$h=1/n$ とし、格子の右端和との差を

$$
 J_h(G)=\int_0^1\big(G(x)^4-G(h\lceil x/h\rceil)^4\big)dx
$$

と書く。 $G_j\to F\in\mathcal M,\ G_j\in\mathcal A_B$、 $h_j=1/n_j\to0$ とする。 $c=I_F/A_F^2$ として、次の不等式が核心になる。

$$
 \liminf_{j\to\infty} h_j^{-r}\big\{H[G_j]+cJ_{h_j}(G_j)\big\}\ \ge K_F .
 \tag{5}
$$

右端和の差を小さくするために原点での振幅を落とすと、連続量が増える。両方を同時に比較する。

$0<\eta<c$ を取る。 $\delta\in(0,\delta_0)$ を十分小さく取り、 $0<x<\delta$ で $G_j$ を $G_j(\delta)(\delta/x)^B$ に置き換えた形を $P_j$ と書く。局所指数を $G_j$ から $P_j$ に線形補間した途中の全ての形 $V$ に対し、十分大きい全ての $j$ で

$$
 S_V(x)\le-4(c-\eta)\int_0^x V^4\qquad(0<x<\delta)
$$

となるように $\delta$ を選べる。実際、これが不可能なら $\delta$ をゼロに近づけつつ $j$ を無限大へ送り、 $V$ が $F$ に局所一様収束するのに (3) が破れる列を得る。原点から離すため $(\epsilon,\delta)$ のみで指数を補間する場合も含めて同じである。

指数を増やす方向で、 $\int V^4$ の感度は $4\int_0^x V^4$ である。従って補間に沿って $H[V]+(c-\eta)\int V^4$ は増えない。まず $(\epsilon,\delta)$ で行い、 $\epsilon\downarrow0$ で連続性と可積分な優関数を用いれば

$$
 H[G_j]\ge H[P_j]+(c-\eta)\int(P_j^4-G_j^4).
$$

$P_j\in\mathcal A_B$ なので $H[P_j]\ge0$。また $J_h(G_j)\ge0$、 $P_j\ge G_j$ だから

$$
 H[G_j]+cJ_{h_j}(G_j)
 \ge(c-\eta)\Big(\int(P_j^4-G_j^4)+J_{h_j}(G_j)\Big)
 \ge(c-\eta)J_{h_j}(P_j).
$$

最初の $\lfloor n_j\delta\rfloor$ セルの寄与だけで

$$
 h_j^{-r}J_{h_j}(P_j)\ge
 (\delta^B G_j(\delta))^4
 \sum_{i=1}^{\lfloor n_j\delta\rfloor}
 \left(\int_{i-1}^i t^{-4B}dt-i^{-4B}\right).
$$

右辺は $c_F^4 Z(4B)$ に収束する。最後に $\eta\downarrow0$ として (5) が従う。

## 4　有限最小値への適用

$b_j=B+t h_j^r$ とし、 $G_j\in\mathcal A_B,\ G_j\to F\in\mathcal M,\ V_j=G_j^{b_j/B}$ と置く。 $G_j$ と $V_j$ は規格化してある。 $J_{h_j}(G_j)=O(h_j^r)$ は単調性より明らかで、さらに

$$
 J_{h_j}(V_j)-J_{h_j}(G_j)=o(h_j^r).
$$

実際、指数方向の線分で $G_j^{4b/B}$ を微分すると、関数そのものと右端標本の双方で $4G_j^{4b/B}\log G_j/B$ に対応する式を得る。両者は全ての内点で共通の極限 $4F^4\log F/B$ を持ち、絶対値は $4x^{-0.92}|\log x|$ 以下である。従って積分の差は $o(1)$ である。

[転送定理](transfer.md) (1) と本章 (4) より

$$
 H_{h_j}[V_j]=H[G_j]-tD_F h_j^r+\frac{I_F}{A_F^2}J_{h_j}(G_j)+o(h_j^r).
 \tag{6}
$$

ここで $1/2-b_j>r$ が一様な正の余裕を持ち、 $A_{V_j},I_{V_j}$ は極限値に収束する。 $G_j=F$ を固定すれば [転送定理](transfer.md) §5 により $J_{h_j}(F)/h_j^r\to c_F^4 Z(4B)$。これを各 $F\in\mathcal M$ で用いて (1) の上極限を得る。

逆に $m_{n_j}(b_j)$ を実現する格子列を両対数で線形補間し、 $x<h_j$ で一定延長したものを $V_j$ とする。 $G_j=V_j^{B/b_j}$ は $\mathcal A_B$ に属する。[収束定理](../../ratio_wave/global.md) §1 から収束部分列の極限は必ず $\mathcal M$ に属する。下極限を与える列からさらにそのような部分列を取り、(6) に (5) を用いれば (1) が成立する。

最後に $T_{\ast}=\min_{\mathcal M}K_F/D_F$ は正。 $t<T_{\ast}$ なら (1) の右辺は正、 $t>T_{\ast}$ なら負である。 $m_n$ は非増加なので $t$ を両側から $T_{\ast}$ へ近づけることにより (2) を得る。

**帰結。** $B_n$ は十分大きな $n$ では $B$ より大きく、無限大で $B$ へ収束する。従って $b_{\rm sup}=\inf_{n\ge2} B_n$ を決める際、この漸近公式だけでも $B$ と競合し得る有限サイズは有限個に限られる。さらに [全サイズの比較](cutoff.md) から、どの有限サイズでも $B$ で厳密に正になり、固定した $n$ での連続性によって実際には全ての $B_n>B$ も従う。一般結合の中間域に別の連続最小点があっても、結論 (1) と (2) は変わらない。
