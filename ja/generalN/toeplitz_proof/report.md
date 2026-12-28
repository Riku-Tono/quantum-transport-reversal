---
title: "逆転の閾値とテプリッツ行列の交換子"
subtitle: "全サイズでの重み付き評価と偶奇の残差"
lang: ja
---

[English](../../../generalN/toeplitz_proof/report.md) · **日本語** · [研究概要](../../README.md) · [HTML](report.html)

> 検算用のファイルはリポジトリ直下の [generalN/toeplitz_proof/](../../../generalN/toeplitz_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

## 結論と適用範囲

$\beta=1,\ N\ge14,\ J,d,\kappa>0$ とする。 $a=d/J,\ n=N-1$ と書く。

**既報と合わせた結論。** $a\ge1/10$ なら、十分大きい全ての有限な出口ノイズ比 $r$ について、内部ノイズを変えると少なくとも一度は流束の大小が逆転する。従ってこの範囲で逆転の有限な消滅境界は存在しない。十分大きい $r$ の下限は各パラメータに依存してよい。さらに地点数が大きい場合、第 II 部 §6 から次の範囲まで保証できる。

| 総地点数 $N$ | 消滅境界の不存在を保証する勾配 |
|---:|---:|
| $N\ge14$ | $d/J\ge0.10$ |
| $N\ge321$ | $d/J\ge0.09$ |
| $N\ge769$ | $d/J\ge0.08$ |
| $N\ge3073$ | $d/J\ge0.07$ |

表は十分条件を示す。各行の数値は逆転の生じる真の閾値を表していない。

本稿は二つの構成を使う。

| 構成 | 証明したこと | 範囲 |
|---|---|---|
| 第 I 部の交換子の厳密解 | 重み付き二乗ノルムは $O(n)$、混合残差は $O(\lvert a\rvert(1+\lvert a\rvert n))$ | $n\ge2$ |
| 第 II 部の明示的な流れと $K^2$ | $\Delta F/a>0.03$ | $n\ge186$ で $0.11\le a\le19$、 $n\ge212$ で $0.10\le a\le19$、ほか §6 の三範囲 |

第 I 部は解析証明である。第 II 部（finite.md）は端に現れる無限和の一部を整数演算で囲む計算機援用証明で、地点数に上限を設けていない。二つの構成は独立に使える。第 II 部では記号を定義し直す。

### 既報との接続

1. $14\le N\le213$ については、既報『claude_final_proof/report.md』の定理 6 の議論と、同フォルダーの results/cert*.txt に残る地点数別の検証結果を使う。既報本文の表は $N=168$ までの版で、追加分は summarize_certs.py の集計で確認した。必要なのは $13\le n\le152$ で $[1/(20n^3),2]$、 $153\le n\le212$ で $[1/(20n^3),0.3]$ の証明書である。今回の作業でこれらの証明書を全件再生成してはいない。
2. $N\ge213$ で $0.10\le a<2$ なら第 II 部から $\Delta F>0$。既報定理 1 により、十分大きい有限の $r$ では $g_1=\Gamma_1/J=r^{-1/4}$ で下りが優勢となる。 $a\ge2$ の下り優勢には既報の結果 (L) を使う。
3. 同じ $r$ に対して十分大きい $g_2>g_1$ で上り優勢になることは既報の強ノイズ側 (S) による。流束の連続性から間に逆転がある。

小勾配側でも既報『codex_proof/small_gradient.md』の結果 (W) がある。上表で適用できる最小の下端を $a_0(N)$ と書く。これらを合わせると、未解決の候補は次の帯に絞られる。ここには追加の個別証明で既に覆われた地点数も含めている。

$$
 N>213,\qquad \frac{1}{20(N-1)^3}<\frac dJ<a_0(N).
$$

# 第 I 部　交換子方程式の厳密解

## 1　定理

$\beta=1,\ n=N-1\ge2$ とする。 $e_i$ は標準基底、 $E_i=e_i e_i^{\mathsf T}$、 $J_0$ は順序の反転、 $t_i=1/i$、 $t'=J_0t$、 $R=t^{\mathsf T}t$ と書く。
行列、交換子、反交換子を

$$
 C_{ij}=\begin{cases}1/|i-j|&i\ne j,\\0&i=j,\end{cases}
 \qquad X=\operatorname{diag}(1,\dots,n),\qquad
 [U,V]=UV-VU,\quad\{U,V\}=UV+VU
$$

とする。 $\|\cdot\|_F$ はフロベニウスノルム、 $\|\cdot\|_{\mathrm{op}}$ は作用素ノルムとする。 $\lesssim$ と $O$ の定数は $n$、勾配 $a=d/J$ に依存しない。

**定理 1（奇の右辺）。** 実反対称行列の範囲で次の方程式はそれぞれ唯一解を持つ。

$$
 [C,A]=E_1-E_n,\qquad [C,B]=tt^{\mathsf T}-t't'^{\mathsf T}.
 \tag{1}
$$

絶対定数 $c$ が存在し、すべての $n\ge2$ について

$$
 \boxed{\ \|[X,A]\|_F^2+\|[X,B/R]\|_F^2\le c n\ }.
 \tag{2}
$$

さらに $G=[X,C]$ とすると $\|GA\|_F^2+\|GB\|_F^2\lesssim n$ も成り立つ。
これは『claude_final_proof/report.md』§8.2 (i) と §8.3 の課題 1 を解く。§8.1 の符号まで含む補題全体は未証明である。 $B$ は式 (1) では規格化していない。

**定理 2（偶の右辺と残差）。** $T=tt^{\mathsf T}/R,\ T'=t't'^{\mathsf T}/R$ と置く。四つの源を

$$
 s_f=T'+T,\quad s_e=E_1+E_n,\quad s_d=T'-T,\quad
 s_v=s_d+(E_n-E_1)/2
$$

とする。 $K=C+aX$、 $\mu_s=\operatorname{tr}(s)/n$ とするとき、 $a$ に依存しない実反対称行列 $A_s$ を選んで

$$
 M_s=s+[K,A_s]-\mu_s I,\qquad
 \operatorname{diag}M_s=0
$$

とでき、次が同時に成り立つ。

$$
 \begin{aligned}
 \|M_d\|_F+\|M_v\|_F&\lesssim |a|\sqrt n,\\
 \|M_e\|_F+\|M_f\|_F&\lesssim n^{-1/2}+|a|\sqrt n .
 \end{aligned}\tag{3}
$$

従って同報告 §3 の $\Delta F=m_1(n)a+\rho$ に対し

$$
 \boxed{|\rho|\lesssim |a|(1+|a|n)} .
 \tag{4}
$$

特に $|a|n\le L$ の帯で $\rho/a$ は地点数によらず有界になる。**式 (4) の定数と $m_1(n)$ の大小までは決まらない。** 全勾配での $\Delta F>0$ や、全パラメータでの逆転の消滅境界の不存在は、この二定理だけからは結論できない。

### 証明の見取り図

1. $C$ と可換な正定値行列 $Q$ を作り、式 (1) を $\{Q,A\}=P$ と $B=QAQ$ に変換する。 $P$ は隣接点の差を取る行列である。
2. $C$ の固有基底で $G$ の成分の絶対値を取った行列を $|G|$、端点 $e_1$ の係数を $p$ とする。固有値のどこに切れ目を入れても、それを横切る重みの和が $1$ 以下になる。これと階数 2 の恒等式を重ねて $\||G|p\|_2^2\lesssim n$ を示す。ここが主要な評価である。
3. $\|[X,Q]\|_F$ 自体には $O(n)$ しか使わない。隣接差を掛けた $\|[X,Q]P\|_F$ を $O(\sqrt n)$ に落とし、式 (2) を導く。最後に偶の源を構成する。

## 2　端点のスペクトル係数

$S$ を下シフト $Se_i=e_{i+1}$（ $Se_n=0$）、 $P=S-S^{\mathsf T}$、 $D=2I-S-S^{\mathsf T}$、 $m=n+1$ とする。以下では全固有値が単純であることも証明する。

### 2.1　正の重み

$\langle\cdot\rangle$ を円周上の平均、 $x=2-2\cos\theta$ とする。 $-\log x$ のフーリエ係数は $C$ の各対角線の値になる。実際、 $-2\operatorname{Re}\log(1-r e^{i\theta})$ を展開し $r\uparrow1$ とすればよい。
固有値 $\lambda$ では $-\log4<\lambda\le2H_{n-1}$ である。下限は記号の二次形式から、上限は行和から従う。 $H_k=\sum_{j=1}^k1/j$、 $H_0=0$ とする。

$z=e^{-\lambda}\in(0,4)$ とし、添字 $0,\ldots,m$ のテプリッツ行列 $W$ とその逆行列 $L$ を置く。

$$
 w(x)=\frac{\log x-\log z}{x-z}
 =\int_0^\infty\frac{db}{(x+b)(z+b)},\qquad
 W_{ij}=\langle w(x)\cos((i-j)\theta)\rangle,\qquad L=W^{-1}.
$$

$x=z$ では連続値を取る。 $w\ge 1/4$ なので $0<L\le4I$。端の係数を

$$
 g(\lambda)=1/L_{00},\qquad
 q_\sigma(\lambda)=1/(L_{00}+\sigma L_{0m})\quad(\sigma=\pm1)
 \tag{5}
$$

と定める。いずれも $1/4$ 以上である。

$Cv=\lambda v,\ J_0v=\sigma v$ を満たす実単位ベクトルを区間外ではゼロとして、
$d_i=v_{i-1}-(2-z)v_i+v_{i+1}$ を $0\le i\le m$ で作る。
$(z-x)w=-\log x-\lambda$ のフーリエ係数を取ると

$$
 Wd=(t^{\mathsf T}v)(e_0+\sigma e_m).
$$

ここだけ $e_0,e_m$ は拡大区間の両端である。 $t^{\mathsf T}v=0$ なら $d=0$ となり、 $d_0=v_1$ と漸化式から $v=0$ となる。従って

$$
 v_1\ne0,\qquad t^{\mathsf T}v=q_\sigma(\lambda)v_1 .
 \tag{6}
$$

同一の反転符号で重複固有値があれば、線形結合で $v_1=0$ にできて矛盾する。異なる符号での重複も

$$
 [C,P]=e_1t^{\mathsf T}+te_1^{\mathsf T}
             -e_nt'^{\mathsf T}-t'e_n^{\mathsf T}
 \tag{7}
$$

から排除される。実際、その二つの固有ベクトルで挟むと左辺はゼロ、右辺は $2v_1\widetilde v_1(q_++q_-)\ne0$ である。 $C$ は反転と可換なのでこれで単純性が従う。

### 2.2　符号による差と導関数

これから $-\log4<\lambda\le 2H_{n-1}$ の全区間で、一様に

$$
 \begin{aligned}
 &g,\ q_\sigma\lesssim 1+\lambda_+,\qquad
 |q_\sigma-g|\lesssim (1+\lambda_+)^2/m,\\
 &0\le g',\ q_\sigma'\lesssim 1 ,
 \qquad\lambda_+=\max(\lambda,0)
 \end{aligned}\tag{8}
$$

を示す。微分は $\lambda$ に関するものである。

**逆行列の符号。** $L$ は非対角成分が非正で、行和が非負である。これを確認するため

$$
 f(x)=1/w(x)=\int_0^1 x^s z^{1-s}\,ds
$$

を考える。 $0<s<1$ で $x^s$ は $x/(x+b)$ の正の混合である。これは $x t^{s-1}/(x+t)$ の積分で $t=xu$ として分かる。 $(x+b)^{-1}$ の第 $k$ フーリエ係数は $e^{-|k|y}/\sqrt{b(b+4)}$、 $b=2\cosh y-2$ である。幾何級数を足せば確認できる。従って $f$ の非対角係数は非正で、 $f(0)=0$ よりその絶対値の総和は対角係数に等しい。最後の等式にはアーベル平均と単調収束を使える。

両側無限行列で記号 $f+\varepsilon$ を取り、 $[0,m]$ の外部を消去する。外部ブロックは正の定数倍の単位行列から、行和がその定数より小さい非負行列を引いた形なので、逆はノイマン級数で成分ごとに非負である。内部の定数 $1$ を外部で方程式の右辺がゼロになるように延長すると、その外部値は $0$ 以上 $1$ 以下である。よってシュール補行列は非対角成分が非正で、行和も非負となる。この行列は記号 $1/(f+\varepsilon)$ の有限圧縮の逆行列である。 $w$ は可積分だから $\varepsilon\downarrow0$ で $L$ が得られる。

**離れた端点の影響。** $W_k=W_{0k}$、 $h=\sqrt z$ と置くと、上のフーリエ係数より

$$
 W_k=\int_0^\infty\frac{e^{-ky}}{h^2+2\cosh y-2}\,dy .
$$

$0<h<2$ なので、 $h/2\le y\le h$ での積分と、分母を $h^2$ で下から抑える評価から

$$
 W_0\gtrsim 1/h,\quad W_m\le1/(mh^2),\quad
 W_0-W_m\gtrsim \min(m,1/h).
$$

$Le_0=r e_0+\sum_{k=1}^m b_k(e_0-e_k)$ と書くと、先の符号から $r,b_k\ge0$。
$WLe_0=e_0$ の両端を読むと $W_0r\le1$ および
$(W_0-W_m)b_m\le W_m r$。 $mh\ge1$ では上の三評価、 $mh<1$ では $W_m/W_0\le1$ を使い

$$
 |L_{0m}|=b_m\lesssim 1/m .\tag{9}
$$

**変分評価。** $W$ の二次形式を係数ベクトルの多項式 $U(\xi)$、 $\xi=e^{i\theta}$ で書くと $\langle w|U|^2\rangle$ となる。次数は $m$ 以下とする。 $g$ は定数項を $1$ に固定したときの最小値、 $q_\sigma$ は定数項と第 $m$ 係数を $1,\sigma$ に固定したときの最小値の半分である。後者の最小化ベクトルは $q_\sigma L(e_0+\sigma e_m)$ となる。

$y=\lambda+\log x$、 $\phi(y)=y/(1-e^{-y})$ とすると $xw=\phi(y)$ である。 $\phi(y)\le 1+\max(y,0)$、 $0\le\phi'(y)\le1$ が成り立つ。導関数の下限は $e^y\ge1+y$、上限は $\phi'(y)+\phi'(-y)=1$ から従う。
$g$ には $U=1-\xi$、 $q_\sigma$ には $U=(1-\xi)(1-\sigma\xi^{m-1})$ を試す。いずれも規格化した試行値は $\lambda_++1+\log4$ 以下、試行値の微分は $1$ 以下である。これと式 (9) から $|q_\sigma-g|=q_\sigma g |L_{0m}|\lesssim(1+\lambda_+)^2/m\lesssim 1$ を得る。

最小値と試行値の差を一様に抑える。定数項が $1$ の多項式では $\langle\log|U|\rangle\ge0$ である。各因子 $1-c\xi$ の平均対数が $\log\max(1,|c|)$ になることから分かる。 $\langle\log x\rangle=0$ より

$$
 g\ge \exp\langle\log w\rangle=\exp\langle\log\phi(\lambda+\log x)\rangle
 \ge\lambda_+-O(1).
$$

最後の評価を詳しく見る。 $\lambda\ge1$ とし、 $Y=(-\log x)_+$ と置く。 $\Pr(Y>s)\lesssim e^{-s/2}$ は $x=4\sin^2(\theta/2)$ から従う。 $(\log\phi)'(y)=1/y-1/(e^y-1)$ は $0$ と $1$ の間にあり、 $y>0$ では $1/y$ 以下である。従って平均対数の $\log\phi(\lambda)$ からの減少は

$$
 (2/\lambda)\langle Y\rangle+\langle (Y-\lambda/2)_+\rangle=O(1/\lambda)
$$

以下である。 $\phi(\lambda)\ge\lambda$ より所望の下限を得る。 $\lambda<1$ では下限は自明である。 $q_\sigma$ にも $g$ との差の評価から同じ下限が成り立つ。

$W$ の積分表示で微分すると $0\le W'\le W$。最小値の微分は最小化ベクトルに $W'$ を適用した二次形式に等しい。最小化ベクトルの微分は固定した成分でゼロなので、交差項が消えるためである。試行ベクトルと最小化ベクトルの差の $W$ ノルムの二乗は、最小性による直交性から試行値と最小値の差に等しい。ここでは $q_\sigma$ のとき両ベクトルを $\sqrt2$ で割っている。この差は $O(1)$ であり、試行ベクトルの $W'$ ノルムは $1$ 以下なので、三角不等式で式 (8) の導関数評価が従う。

### 2.3　交換子の解

固有値を $\lambda_1>\cdots>\lambda_n$、対応する実正規直交固有ベクトルを $v_j$、反転符号を $\sigma_j$ とする。
$Qv_j=q_j v_j$、 $q_j=q_{\sigma_j}(\lambda_j)$ と定めると
$Q\ge I/4,\ Qe_1=t,\ Qe_n=t'$ である。 $\mathcal E=Q-g(C)$ と書くと

$$
 \|Q\|_F\lesssim\sqrt n,\qquad
 \|\mathcal E\|_F+\|\mathcal E Q\|_F\lesssim n^{-1/2}.
 \tag{10}
$$

実際、固定した正整数 $k$ に対して $\sum_j(1+(\lambda_j)_+)^k=O_k(n)$。これは各固有ベクトルのフーリエ多項式の絶対値二乗を重みとして、凸関数 $(1+y_+)^k$ にイェンセンの不等式を適用し、正規直交基底について和を取れば分かる。重みの和は各角度で $n$ となり、 $(1+(-\log x)_+)^k$ は可積分である。式 (8) を使えば式 (10) が従う。

式 (7) は $[C,P]=\{Q,E_1-E_n\}$ である。従って

$$
 \boxed{\ \{Q,A\}=P,\qquad B=QAQ\ }
 \quad\Longleftrightarrow\quad
 A_{ij}=\frac{P_{ij}}{q_i+q_j},\quad
 B_{ij}=\frac{q_iq_j P_{ij}}{q_i+q_j}
 \quad\text{（固有基底）}
 \tag{11}
$$

と置けば式 (1) を満たす。実際、第一式に $C$ との交換子を取って $\{Q,\cdot\}$ の可逆性を使えばよい。反対称行列での一意性は $C$ の単純性による。また
$A=\int_0^\infty e^{-sQ}P e^{-sQ}\,ds$ なので $\|A\|_{\mathrm{op}}\le4$。

## 3　切れ目を横切る和から得る一様評価

この節ではベクトル $\mathbf1$ を全成分 $1$ の列とし、

$$
 \eta_i=H_{n-i}-H_{i-1},\qquad
 p_j=v_j^{\mathsf T}e_1,\quad u_j=v_j^{\mathsf T}\mathbf1,\quad b_j=v_j^{\mathsf T}\eta
$$

とする。 $G=[X,C]$ は地点基底では $G_{ij}=\operatorname{sgn}(i-j)$ である。直接和を取ると

$$
 [C,G]=\mathbf1\eta^{\mathsf T}+\eta\mathbf1^{\mathsf T},\qquad
 Ge_1=\mathbf1-e_1 .
 \tag{12}
$$

以下、特に断らない行列成分は **$C$ の固有基底** で取り、 $|G|$ はこの基底で各成分の絶対値を取った行列を表す。

### 3.1　正の重みと切断の恒等式

$u$ と $b$ は反転でそれぞれ偶、奇のモードにのみ支えを持つ。固有ベクトルの符号を選び、両者を成分ごとに非負にする。
$W_*=(m/2)I-X$ とし、ここからは $W_*$ の成分を $w_{ij}^*$ と書く。対角は反転によりゼロで、 $\delta_{ij}=\lambda_i-\lambda_j$ とすると、 $i\ne j$ で

$$
 G_{ij}=\delta_{ij}w_{ij}^*,\qquad
 \delta_{ij}^2 w_{ij}^*=u_i b_j+b_i u_j .
 \tag{13}
$$

従って $W_*$ は成分ごとに非負である。最大固有値 $(n-1)/2$ に対応する $p$ は、非負行列のレイリー商を考えると全成分が同符号となる。実際、絶対値を取っても商は減らず、最大固有値は単純で、式 (6) からゼロ成分はない。 $p^{\mathsf T}u=1$ なので $p>0$ である。

$Gp=u-p$ と反対称性から、任意の実数 $x_0$ に対して

$$
 0\le \sum_{\lambda_i>x_0\ge\lambda_j}G_{ij}p_i p_j
 =\sum_{\lambda_i>x_0}p_i(u_i-p_i)\le 1 .
 \tag{14}
$$

最大固有値の固有ベクトルは全成分が正になるように取れる。これは $C$ の非対角成分が正であることから従う。従って $u_1>0,\ b_1=0$。 $s_i=\lambda_1-\lambda_i$ と置くと、 $Gp=u-p$ の第 1 行から

$$
 \sum_{j>1}\frac{b_jp_j}{s_j}=1-p_1/u_1\le1 .
 \tag{15}
$$

### 3.2　上端からの距離のモーメント

固定した整数 $k\ge0$ に対し

$$
 \sum_i (1+s_i)^{2k}(u_i^2+b_i^2)\lesssim_k n .
 \tag{16}
$$

以下はこの補助評価の自足的な証明である。地点ベクトルを整数全体へゼロ延長し、平行移動を $\tau_h$、区間 $[1,n]$ への切り取りを $\Pi$ とする。 $0<\gamma\le1$ に対し

$$
 \|f\|_2\lesssim \sqrt n,\qquad
 \|(\tau_h-I)f\|_2\lesssim\sqrt n (|h|/n)^\gamma
 \quad(1\le |h|\le n)
 \tag{17}
$$

を満たす列を考える。 $\mathbf1$ のゼロ延長は $\gamma=1/2$ で満たす。

係数 $|c_r^\pm|\le 1$ の任意の作用素

$$
 U=\sum_{r=1}^{n-1}\frac{c_r^+(\tau_r-I)+c_r^-(\tau_{-r}-I)}r
$$

は式 (17) を指数 $\gamma/2$ に変えて保つ。ノルムは $n^{-\gamma}\sum_{r<n}r^{\gamma-1}=O_\gamma(1)$ から従う。差分では平行移動の可換性により、各項の二重差分のノルムは $O(\sqrt n\,(\min(r,|h|)/n)^\gamma)$。従って和の評価には $1+\log(n/|h|)$ が掛かるだけであり、指数を半分にすれば吸収できる。

切り取り $\Pi$ でも、ある正の指数で式 (17) が保たれる。実際、長さ $h$ の任意の整数区間 $I_0$ で $f$ を $0,\dots,L-1$ の移動平均に置き換えると

$$
 \|1_{I_0} f\|_2\lesssim
 \sqrt n\big((L/n)^\gamma+\sqrt{h/L}\big).
$$

第一項は差分、第二項は各点で移動平均の絶対値が $\|f\|_2/\sqrt L$ 以下であることによる。 $L=\lceil\sqrt{nh}\rceil$ を選べば、切り取りによる差分の追加分は両端の長さ $h$ の区間なので、指数 $\min(\gamma/2,1/4)>0$ が使える。

$\eta$ は $\mathbf1$ に左右の移動を逆符号で足す上の $U$ を作用させ、切り取ったものとなる。また $(1+\lambda_1)I-C$ は区間上で $(1+\lambda_1-2H_{n-1})I$ と、左右の係数をともに $-1$ とした $\Pi U$ の和である。前者の係数は有界である。実際、全成分 $1$ のベクトルのレイリー商を使うと
$2H_{n-1}-2(n-1)/n\le\lambda_1\le2H_{n-1}$。
以上を固定回数だけ繰り返し、固有基底に直すと式 (16) を得る。

### 3.3　絶対値を取った後の評価

ここで

$$
 \boxed{\ \||G|p\|_2^2\lesssim n\ }
 \tag{18}
$$

を示す。各行 $i$ で $r=\lfloor s_i\rfloor,\ h_r=(1+r)^{-4}$ とする。

**離れた対。** $|\delta_{ij}|\ge h_r$ である列の寄与は、式 (13)、(15) と $\sum_j u_jp_j=1$ より

$$
 \sum_{|\delta_{ij}|\ge h_r}|G_{ij}|p_j
 \le u_i(1+s_i/h_r)+b_i/h_r .
$$

実際、 $s_j\le|\delta_{ij}|+s_i$ を使えばよい。式 (16) の $k=5$ により、これらの行の寄与の二乗和は $O(n)$ である。

**近い対。** $W_*p=(n-1)p/2$ なので、各行でコーシー・シュワルツを使うと

$$
 \left(\sum_{|\delta_{ij}|<h_r}|G_{ij}|p_j\right)^2
 \le\frac{n-1}{2}\sum_{|\delta_{ij}|<h_r}
       w_{ij}^*\delta_{ij}^2 p_i p_j .
 \tag{19}
$$

任意の区間 $I$ に対し $U_I=\sum_{s_i\in I}u_i p_i,\ V_I=\sum_{s_i\in I}b_i p_i$ とする。順序付きの対について

$$
 \sum_{s_i,s_j\in I} w_{ij}^*\delta_{ij}^2p_i p_j
 \le 2\min\{|I|,U_I V_I\}.
 \tag{20}
$$

一つ目の上界は、式 (14) の切れ目を $\lambda_1-I$ の上で積分すると、各対が長さ $|\delta_{ij}|$ だけ寄与することによる。両順序を数えるので係数 $2$ が付く。二つ目は式 (13) の積の形から直ちに従う。

$[r,r+1)$ を長さ $h_r$ に等分し、それぞれ左右に $h_r$ ずつ広げた区間 $I$ を取る。各近接対は対応する拡大区間内にあり、重複度は高々 $4$ である。 $\sum_I U_I\le4$、式 (15) から $\sum_I V_I\le4(r+2)$。従って式 (20) の右辺の和は

$$
 \lesssim\sqrt{h_r}\sum_I\sqrt{U_I V_I}
 \lesssim (1+r)^{-2}\sqrt{r+2}.
$$

これは $r\ge0$ で総和可能である。式 (19) の総和は $O(n)$ となり、離れた対と合わせて式 (18) が証明された。**隣接固有値間隔の一様な下限は使っていない。**

## 4　重み付き交換子の証明

### 4.1　差を一つ掛ける効果

ここでも固有基底での成分を使う。 $D=2I-S-S^{\mathsf T}$ の非対角成分には

$$
 |D_{ij}|\lesssim p_i p_j,\qquad i\ne j
 \tag{21}
$$

が成り立つ。反転符号が違えばゼロであり、同じなら $[C,S]=e_1t^{\mathsf T}-t'e_n^{\mathsf T}$ とその転置から
$D_{ij}=2p_i p_j(q_i-q_j)/(\lambda_i-\lambda_j)$ である。式 (8) を同符号の関数に適用すればよい。

地点基底で $D$ はゼロ境界を含む一階差分の二乗である。 $G$ の各行は符号列なので

$$
 \operatorname{tr}(GDG^{\mathsf T})=O(n).
$$

一方、固有基底でこのトレースを展開したとき、非対角の項の絶対値の和は式 (18)、(21) によって $O(n)$ である。従って

$$
 \sum_{ij}G_{ij}^2D_{jj}\lesssim n .
 \tag{22}
$$

$M=[X,Q]$ とする。式 (8) から $[X,g(C)]$ は成分の絶対値が定数倍の $|G|$ で抑えられ、式 (10) から $\|[X,\mathcal E]\|_F\lesssim\sqrt n$ である。 $\|p\|_2=1,\ \|D\|_{\mathrm{op}}\le4$ に注意すると

$$
 \|M\|_F\lesssim n,\qquad
 \||M|p\|_2^2+\sum_{ij}M_{ij}^2D_{jj}\lesssim n .
$$

地点基底で左右の差を二つの一階差分に分けると $PP^{\mathsf T}\le4D$。再び式 (21) で非対角の項を抑えて

$$
 \|MP\|_F^2\le4\operatorname{tr}(MDM^{\mathsf T})\lesssim n .
 \tag{23}
$$

### 4.2　端点の項

$L_A=[A,Q]$ と置く。式 (1) から $A_{ij}$ は反転符号が同じならゼロで、異なれば $2p_i p_j/\delta_{ij}$ である。従って

$$
 L_A=L_0+L_1,\quad L_0=[A,g(C)],\quad L_1=[A,\mathcal E],
 \qquad |(L_0)_{ij}|\lesssim p_i p_j,\quad
 \|L_1\|_F\lesssim n^{-1/2}.
$$

最後に $\|A\|_{\mathrm{op}}\le4$ を用いた。式 (11) より $2AQ=P+L_A$ なので $\|AQ\|_{\mathrm{op}}\lesssim1$。また

$$
 \|L_1Q\|_F
 \le\|A\|_{\mathrm{op}}\|\mathcal E Q\|_F+
 \|\mathcal E\|_F\|AQ\|_{\mathrm{op}}\lesssim n^{-1/2}.
$$

$M L_0$ は絶対値が成分ごとに定数倍の $(|M|p)p^{\mathsf T}$ で抑えられる。 $M L_1$ には $\|M\|_{\mathrm{op}}\lesssim n$ を使う。式 (23) と合わせて

$$
 \|MAQ\|_F+\|MA\|_F\lesssim\sqrt n .
 \tag{24}
$$

ここで $\|Q^{-1}\|_{\mathrm{op}}\le4$ を使った。

$G$ に対しても $\|G L_A\|_F+\|G L_A Q\|_F\lesssim\sqrt n$ となる。 $L_0Q$ には $\|Qp\|_2=\|t\|_2\le\sqrt2$ を使えばよい。地点基底で

$$
 GP=-2I-S-S^{\mathsf T}+\mathbf1(e_1+e_n)^{\mathsf T}
$$

なので、式 (10) と $Qe_1=t,\ Qe_n=t'$ から $\|GP\|_F+\|GPQ\|_F\lesssim\sqrt n$ である。 $2AQ=P+L_A,\ 2B=(P-L_A)Q$ を用いると

$$
 \|GA\|_F+\|GB\|_F\lesssim\sqrt n .
 \tag{25}
$$

### 4.3　定理 1 の結論

$U=[X,A]$ と置く。式 (11) から

$$
 \{Q,U\}=[X,P]-MA-AM .
$$

$[X,P]=S+S^{\mathsf T}$ であり、 $M$ は反対称である。式 (24) から右辺のノルムは $O(\sqrt n)$。固有基底で $q_i+q_j\ge1/2$ で割ると $\|U\|_F\lesssim\sqrt n$ を得る。

さらに $QUQ$ は右辺の各成分に $q_iq_j/(q_i+q_j)\le\min(q_i,q_j)$ を掛けたものである。従って

$$
 \|QUQ\|_F\le \|[X,P]Q\|_F+\|MAQ\|_F+\|QAM\|_F
 \lesssim\sqrt n .
$$

$[X,B]=MAQ+QUQ+QAM$ と $R\ge1$ から式 (2) が従う。

**端点の追加恒等式。** $c_j=v_j^{\mathsf T}S v_j$ とすると $n q_j p_j^2=1+c_j\le2$。実際、 $GP$ の第 $j$ 対角を直前の地点基底の式から読むと $-2-2c_j+2u_jp_j$ である。一方、式 (7)、(13) を使うと
$-2p_j\sum_k w_{jk}^*(q_j+q_k)p_k$ となる。 $W_*p=(n-1)p/2$ と $Xt=\mathbf1$ を代入すると $-2n q_j p_j^2+2p_j u_j$ なので一致から分かる。

## 5　偶の源と逆転判定への接続

奇の源には $A_d=B/R,\ A_v=B/R+A/2$ を取れば、式 (1)、(2) から式 (3) の第一行が従う。偶の源には $s_e$ に対して $U=A$、 $s_f$ に対して $U=B/R$ とし、

$$
 x_c=X-(n+1)I/2,\qquad V=\{x_c,U\}/(n-1),\qquad
 Z=s+[C,V]-2I/n
$$

と置く。 $V$ は反対称で、 $\|[X,V]\|_F\le\|[X,U]\|_F$ である。
$[C,V]=(\{x_c,[C,U]\}-\{G,U\})/(n-1)$ だから、式 (25) と転置によって後半の寄与は $O(n^{-1/2})$。前半と $s$ の和は $s_e$ ならゼロ、 $s_f$ なら

$$
 \frac{\mathbf1t^{\mathsf T}+t\mathbf1^{\mathsf T}
 +\mathbf1t'^{\mathsf T}+t'\mathbf1^{\mathsf T}
 -2tt^{\mathsf T}-2t't'^{\mathsf T}}{R(n-1)}
$$

で、これも $O(n^{-1/2})$ である。従って $\|Z\|_F\lesssim n^{-1/2}$。

**対角の補正。** $z_i=Z_{ii}/2,\ y_i=\sum_{k\le i}z_k$ とする。 $\operatorname{tr}Z=0$ より $y_0=y_n=0$。
$Y_{i,i+1}=y_i=-Y_{i+1,i}$ 以外をゼロにすると $[C,Y]_{ii}=-2z_i$ であり、 $\|[X,Y]\|_F\le\sqrt2\,n\|z\|_2$ を得る。
$c_0=0,\ c_r=1/r$ として $r\ge1$ では

$$
 [C,Y]_{i,i+r}
 =(y_{i+r-1}-y_i)(c_{r-1}-c_{r+1})
 -(z_i+z_{i+r})c_{r+1}.
$$

第一項は $r=1$ ならゼロ、 $r>1$ なら $r-1$ 個の $z$ の和に $2/(r^2-1)$ を掛けたものなので、各上対角の 2 ノルムは両項を合わせて $4\|z\|_2/(r+1)$ 以下となる。二乗和により $\|[C,Y]\|_F\lesssim\|z\|_2$。よって $A_s=V+Y$ が式 (3) の第二行を与える。

**判定式。** $K$ と可換な実対称行列の非対角部分全体へのフロベニウス直交射影を $\mathcal P_a$、そこから $C$ 方向を除いた射影を $\mathcal P_a^\perp$ とする。トレースゼロで $K$ と可換な $Y_0$ に対し $\langle s,Y_0\rangle_F=\langle M_s,\operatorname{off}Y_0\rangle_F$。これは $[K,A_s]$ との内積と定数対角の寄与がゼロになるためである。従って既報の変分形式で

$$
 G^\perp(s,s')=\langle\mathcal P_a^\perp M_s,\mathcal P_a^\perp M_{s'}\rangle_F .
$$

ここで $G^\perp$ は既報の双線形形式で、式 (12) の行列 $G$ とは別の記号である。 $u_0=t^{\mathsf T}Ct/R,\ z_0=(n+1)/2-H_n/R$ を使うと

$$
 \begin{aligned}
 \Delta F&=F(-a)-F(a)=m_1(n)a+\rho,\qquad
 m_1(n)=\frac{u_0(4z_0+n-1)}{\|C\|_F^2},\\
 \rho&=G^\perp(s_f,s_v)-\tfrac12G^\perp(s_e,s_d),\\
 |\rho|&\le\|M_f\|_F\|M_v\|_F+
              \tfrac12\|M_e\|_F\|M_d\|_F .
 \end{aligned}
$$

式 (3) から式 (4) を得る。ここで使った $F$ は『claude_final_proof/report.md』§2–4 の出口ゼノン極限の判定量である。

## 6　数値による照合

表の各値は倍精度での検算値であり、証明の定数としては用いない。第 4 列は $A_v=A/2+B/R$、最後は式 (14) の切れ目を全て調べた最大値である。

| $n$ | $\|[X,A]\|_F^2/n$ | $\|[X,B/R]\|_F^2/n$ | $\|[X,A_v]\|_F^2/n$ | 式 (14) の最大値 |
|---:|---:|---:|---:|---:|
| 13 | 1.491650 | 0.245722 | 0.761929 | 0.638749 |
| 64 | 1.638037 | 0.314113 | 0.867900 | 0.662527 |
| 256 | 1.664596 | 0.338142 | 0.899086 | 0.683647 |
| 1024 | 1.670685 | 0.346909 | 0.909641 | 0.704162 |
| 2048 | 1.671566 | 0.348761 | 0.911791 | 0.713261 |

同じディレクトリの check.py は NumPy のみを使用する。交換子、式 (14)、偶の対角補正をまとめて再計算する。

~~~text
python -X utf8 -B check.py 13 64 256 1024 2048
~~~

この証明では $n$ の上限を置いていない。残る課題は、特に $a\downarrow0$ のときの混合項を $m_1(n)a$ より小さく抑えるか、混合項の符号を直接決めることである。
