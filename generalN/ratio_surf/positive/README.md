# 全サイズ正値証明　短距離の差と中距離の振幅を残す

[English](README.en.md) · **日本語**

$n=N-1\ge2$、 $a_j=f(j)/f(n)$、 $k_j=a_j^2$、 $h=1/n,\ \rho=h\sum k_j$ とする。ここで検査する命題は

$$
 H_n=\frac{\rho^2 f(n)c_N[f]}{2n}>\frac1{1000}
$$

である。 $b=113/500=0.226$ を含む今回の指数で $f$ は正、隣接比が $(j/(j+1))^b$ 以上、 $1$ 以下とする。

[既存の有限サイズ証明](../../ratio_break/finite/README.md)は $b\le0.230$ で $n\le 2^{24}$ までを覆う。以下は $n\ge2^{24}$ とする。[前巻の主証明](../../ratio_wave/positive/README.md)に三つの下界を加える。短距離の結合が大きければ、解の差も大きくなり、出口の線形項と二次形式の評価の両方に余裕が生じる。中距離の結合が小さければ、行の係数と切断核の両方が小さくなる。いずれも同じ結合から生じるため、最後は同じ変数で合わせて評価する。

[主検査](verify.py) ・ [追加項の計算](refine.py) ・ [参照用の行検査](rowref.py) ・ [三角形の評価](triangle.md)

## 1　記号と前巻から使う部分

$s=2b,\ \alpha=1-s,\ r=1-2s,\ h_0=2^{-24},\ L=1024,\ \delta=1/L,\ Y=17/32$。振幅 $a(x)$ は $x=jh$ での $a_j$ を両対数線形補間し、最初の格子点の左で一定延長したもの。 $k=a^2$、 $k_h(x)=k_{\lceil nx\rceil}$、 $Z(x)=x^s k(x)$ とする。 $a$ は非増加、 $Z$ は非減少である。二つの区間

$$
 \ell\le Z(\delta)\le u_1,\qquad \ell_2\le Z(Y)\le u
$$

により領域を分割する。 $U(x)=\min(x^{-s},u\min(x,Y)^{-s})$ とすれば $k_h\le k\le U$。粗セルを $C_i=(i/L,(i+1)/L]$、 $0\le i<L$ と書く。前巻の粗セル振幅下界 $f'_i$ は右端で

$$
 \sqrt{\max(1,\ell\max(x,\delta)^{-s},\ell_2\max(x,Y)^{-s})}
$$

を $1/1280$ 単位で切り捨てた値である。 $x\in C_i$ で $a_{\lceil nx\rceil}\ge(1-1/30000)f'_i$ となる。 $w$ は $\max(1,0.9999(f'_i)^2)$ を $10^{-5}$ 単位で切り捨てた $k_h$ の下界、 $A$ はその積分を同じ単位で切り捨てたもの。

[前巻の (1)](../../ratio_wave/positive/README.md) で平均ゼロ解 $F$ は

$$
 (L_hF)_p=h\sum_{q\ne p}k_{|p-q|}(F_p-F_q)=k_p-\rho,\qquad
 \nu_i=F_i-F_{i+1}\ge0
$$

を満たす。 $F$ はこの章では有限次元の解である。行の参照定数を $c$ とする。[重み付き行補題](../../ratio_next/row/README.md) を $Y=17/32$、重みの位置 $1000/8192$ とし、[前々巻の表](../../ratio_break/large/rows.py) の各係数に $2/1000$ を足して各指数で再検査する。より小さい係数 $c_{\ast}\le c$ の選択は §3 で述べる。

[前々巻](../../ratio_break/large/README.md) §§1–3 の切断核・正の三項・誤差評価と、[前巻の移動平均](../../ratio_wave/positive/shift.md)を使う。変更する定数は $h_0^\alpha<1/8500$、 $e_0=1/900$ である。 $6h_0^\alpha+(2h_0^\alpha+2h_0)/(1-b)^2<e_0$、 $h_0^\alpha+2/30000\le0.0002$ 等を有理冪の整数比較で検査する。正の三項の共通倍率 $0.9998-Lh_0$ は保てる。 $c_{\ast} A_i$ の上界には、非負の上界に参照定数 $c$ を掛ける。原点の控除も前巻と同じ $c$ を使う。

前巻の双対重みを $v_y\ge0$ とし、 $V^{\ast}(x)=\sum_y v_y(\mathbf1_{x\le y}-y)$、 $V$ をその $10^{-5}$ 単位の切り捨てとする。切断核の上界 $\overline M$ を使う全粗節点での双対検査から

$$
 H_n\ge B_0-e_0+\int_0^1 V k_h
      -c_{\ast}\operatorname{Var}(k)/\rho,\qquad
 \operatorname{Var}(k)=\int_0^1(k_h-\rho)^2
 \tag{1}
$$

を得る。 $B_0$ は $\lambda B$ の下界から原点の控除を引いた値。以下では、(1) に至る三つの別々の操作で捨てていた量を回収する。

## 2　差分方程式からの下界

$\eta_i=k_i-k_{i+1}$ とする。隣接する二つの行を引いて、 $F_p-F_q$ を隣接差で展開すると

$$
 \eta_i\le D_i\nu_i,\qquad
 D_i=h\left(\sum_{d=1}^i k_d+\sum_{d=1}^{n-i} k_d\right)\le\frac{2(1/2)^\alpha}{\alpha}<\frac52 .
 \tag{2}
$$

実際、 $\nu_i$ の係数は表示どおりで、 $j<i$ に対する $\nu_j$ の係数は $h\sum_{p\le j}(k_{i+1-p}-k_{i-p})\le0$。 $j>i$ については反射で同じである。総和には $x^{-s}$ の右端和と凹性を使った。

$\rho_U$ を $\int U$ の上界とし、 $ih\le e\le Y$ なら

$$
 D_i\le D(e)=\rho_U+u e^\alpha/\alpha .
$$

$z=\min(1,Yu^{-1/s})$ としたとき、 $U$ は $Y$ まで $u x^{-s}$、 $Y$ から $z$ まで $uY^{-s}$、それより右で $x^{-s}$ である。従って $\rho_U$ と $M$ を

$$
 \rho_U\ge\int_0^1 U,\qquad M\ge\int_0^1 2xU(x)\,dx+2h_0\rho_U
$$

として有理冪で計算できる。 $u\ge Y^s$ を確認できないときは §§4–5 の追加分をゼロとする。

## 3　中距離と長距離の寄与を分散と合わせる

$X=5/32,\ \phi(x)=(x-X)_+\mathbf1_{x<Y}/2,\ \gamma=8/25$ とする。
[三角形の末尾和補題](triangle.md)の表のうち上端が $u$ 以上、下端が $\ell$ 以下のものから $C$ が最小のものを選ぶ。補題の $\Psi$ を小さくしても上界は成立するので、ここでは **領域の上端 $u$** で作った $U$ を使い

$$
 \begin{aligned}
 \bar c&=\lceil 1000(C+10^{-6})\rceil/1000,\qquad
 \Psi_h=\int_X^Y \phi(x)\big(u(h\lceil x/h\rceil)^{-s}-k_h(x)\big)_+\,dx,\\
 d_h&=\int_Y^1(k_h-w),\qquad
 c_{\ast}=\min(c,\bar c+\gamma d_h-\Psi_h)
 \end{aligned}
$$

とする。実際、前巻と同じく $\Delta\le d_h+2h_0$。また
$\Psi_h\le\Psi+\|\phi\|_\infty h_0 k(X)$
は $U$ が非増加、 $k$ と $k_h$ の積分差が $h_0 k(X)$ 以下であることから従う。 $2\gamma h_0+(3/16)h_0 X^{-s}<10^{-6}$ より、 $c_{\ast}$ は全ての末尾和で有効である。

この選択は表があり $\bar c<c,\ \gamma A\le\bar c$ の場合にだけ使う。その他は $\bar c=c_{\ast}=c,\ d_h=\Psi_h=0$ とする。
$H_n\le\tau=1/1000$ を仮定する。 $D$ を $B_0-e_0+\int V k_h-\tau$ の下界、 $P_0=\max(0,D)/c$ とすれば (1) より $\operatorname{Var}(k)/\rho\ge P_0$。 $\rho-A\ge d_h$ なので、 $0\le g\le\bar c P_0/A$ に対し

$$
 \frac{c_{\ast}\operatorname{Var}(k)}{\rho}
 \le\frac{\bar c}A\int(k_h-A)^2-g(\rho-A-d_h)-P_0\Psi_h .
 \tag{3}
$$

これは $c_{\ast}\le\bar c(1+d_h/A)-\Psi_h$ による。 $P_0\phi$ は各粗セル左端で下に丸めてよい。 $t=h\lceil x/h\rceil$ が $Y$ をわずかに超えるときも $u t^{-s}\le U(t)$ である。§6 では正部分の中身と切断核の差に共通の下界を使う。


## 4　最初のセルでの出口の増加

$x\in(0,\delta]$、 $p=\lceil nx\rceil$ とする。 $q$ 側の積分変数は左端が $1/16$ 以上の粗セルに制限する。従って $qh>1/16$。五つの数を

$$
 (e_j)_{j=1}^5=(\delta,1/512,1/128,1/32,1/16)
$$

とし、 $d_j$ は $D(e_j)$ を上向きに丸めた非減少な値、 $r_j=1/d_j,\ r_6=0$ とする。

$$
 K_0\ge\frac1{r_1}\sum_{j=1}^5 (r_j-r_{j+1})u e_j^{-s}.
$$

(2) の $\nu_i\ge\eta_i/D_i$ の右辺を $p\le i<q$ で加える。各 $r_j-r_{j+1}$ は $i\le\lfloor ne_j\rfloor$ まで使える。 $k_{\lfloor ne_j\rfloor+1}\le u e_j^{-s}$ は単調性による。従って

$$
 F_p-F_q\ge r_1(k_p-K_0)_+ .
$$

特に最初の $e_j$ について和が空でもその差の下界は非正である。

[出口のセル対の下界](../../ratio_threshold/large/README.md) §3 に使った $p$ 側の振幅を除き、追加で $(a_p-f'_0)_+$ を残せる。実際 $a_p\ge(1-1/30000)f'_0+(a_p-f'_0)_+$。 $q$ 側を $C_i$ とすると、 $(q-p)h\ge(i-2)/L$、 $a_{q-p}\ge a_q\ge(1-1/30000)f'_i$。そこで

$$
 0<\kappa\le 2\cdot0.9997\,r_1
     \sum_{i=L/16}^{L-1}\frac{(i-2)(f'_i)^2}{L^2}
$$

と選べば、 $2\mathcal E(F)$ の従来の下界に
$\int_0^\delta\kappa(\sqrt{k_h}-f'_0)_+(k_h-K_0)_+$
を追加できる。 $\lambda B$ にも最初のセルの $a_p$ について同じ余りがある。 $a_{n-p}\ge1,\ \lambda/2>0.49$ なので $0.49\int_0^\delta(\sqrt{k_h}-f'_0)_+$ を追加できる。ここでは $p<n$ である。

両者を合わせ、 $K\ge K_0-0.49/\kappa,\ B_1\ge f'_0$ を取り、 $0\le K\le w(0+)$ を検査した場合は、最初のセルで次の関数の積分を (1) の右辺に加えてよい。

$$
 R_J(k_h)=\kappa(\sqrt{k_h}-B_1)(k_h-K) .
 \tag{4}
$$

$\sqrt{k_h}<B_1$ のとき右辺が負になることは問題にならない。

## 5　短距離の二次形式の余りを取り出す

$\Psi_h\le (u-\ell)\int_X^Y\phi(x)x^{-s}dx\le0.065(u-\ell)$。実際、 $t=h\lceil x/h\rceil$ で $Z(t)\ge\ell$ を使い、積分には原始関数を使う。§3 の改良時に $c_0=\bar c-0.065(u-\ell)$、それ以外に $c_0=c$ とすれば $c_0\le c_{\ast}$ である。

$z=dh\le1/16$ では、[元の定義](../../general_coupling/ratio/README.md) から

$$
 W_{p,p+d}\le a_d h\sum_{j=1}^{n-d}(2jh+z)k_j\le a_d M .
$$

実際、 $a_{j+d}\le a_j$。全 $j$ での $2jh$ の和は $\int_0^1 2xU(x)\,dx+2h_0\rho_U$ 以下。最後の $d$ 項を除くと少なくとも $z(2-z)$ 減り、追加の $z\rho$ を吸収できる。 $\rho\le 1/\alpha<2-1/16$ を使った。

$[2^{-16},2^{-4}]$ を二進帯ごとに64等分し、距離の区間を $(x,y]$ とする。 $z\in(x,y]$ に対し

$$
 w_d^- \le\ell\max(y,\delta)^{-s}\le k_d,\quad
 K_d^+\ge u x^{-s}\ge k_d,\qquad
 r_d=(c_0 w_d^- -M\sqrt{w_d^-})_+ .
$$

$r_d>0$ なら $c_{\ast} k_d-W_{p,p+d}\ge r_d$。関数 $c_0 w-M\sqrt w$ が正となった後は増加するからである。 $w_d^-$ は距離について非増加で、最終的に正の下界を使った区間の右端までは **全ての** 距離で余りが非負になる。分割よりも小さい距離もこれに含む。その先は §3 の末尾和比較を使い、 $(F_p-F_{p+d})^2$ が非減少なので合計の余りは非負である。端数丸めで一部の $r_d$ をゼロにしても同じである。

$x_p=ph$ とする。 $p<d$ なら (2) を $p\le i<d$ で加えて

$$
 (F_p-F_{p+d})^2\ge (k_p-K_d^+)_+^2 /D(y)^2.
$$

$p\ge d$ なら右辺はゼロである。使用する $p$ は最初の粗セルだけで、 $p+d\le n$ が成立する。各距離区間に含まれる格子点数と $h$ の積は $y-x-h_0$ 以上である。以上より

$$
 c_{\ast}\langle F,L_h F\rangle-Q(F,F)
 \ \ge\ \int_0^\delta \sum_{(x,y]} W_{xy}(k_h-K_d^+)_+^2,\qquad
 W_{xy}=(y-x-h_0)\frac{r_d}{D(y)^2}
$$

となる。積分の変数は $p$ 側であり、 $W_{xy}$ はこの節だけの区間係数である。これを下に丸めてから、 $v\mapsto(1-K_d^+ v)_+^2$ の $v=1/120$ における接線を使う。 $z_d=(1-K_d^+/120)_+$ と置くと

$$
 (k-K_d^+)_+^2\ge (2-z_d)z_d\,k^2-2K_d^+ z_d\,k .
$$

よって各項を足し、二次係数を下に、一次の控除係数を上に丸めて

$$
 R_Q(k)=\zeta k^2-\eta k
 \tag{5}
$$

を得る。(4) と同じ最初のセルでこの式を積分して (1) に加える。記号 $\eta$ は隣接差 $\eta_i$ と別である。

## 6　切断核が実際の振幅を上回る分

$U_d=U(dh)$ とする。[切断核の上界の証明](../../ratio_break/large/README.md) §3 を、 $k_d$ を $U_d$ に置いた格子核にそのまま適用できる。連続核のセル平均との比較と補間にはこの上界しか使わないためである。よって全節点の双対条件から得る (1) において、主方程式で $\int V^{\ast} k_h$ を取り出した後にも

$$
 h^2\sum_{p<q}(U_{q-p}-k_{q-p})(F_p-F_q)
     (\overline V_p-\overline V_q)
 \tag{6}
$$

を加えられる。 $\overline V_p$ は第 $p$ 格子セルでの $V^{\ast}$ の平均。これは切断の第2引数を線形補間した重みが、そのセルを切断の左側に含める割合に一致するためである。各項は非負である。

$d=q-p$ ごとに $z\in((d-1)h,dh]$ とし、 $z$ を $[\xi,\xi+1/32]$ の帯に分ける。 $\xi=j/32$、 $1\le j\le30$ とする。 $p$ 側の実変数 $x$ は $x\le1-\xi-1/32-\delta$ に制限する。このとき $x+dh\le1$ で、 $x+dh\ge x+\xi$。 $V^{\ast}$ の非増加性と (2) から、帯の係数を

$$
 T_j\le\frac25\int_0^{1-\xi-1/32-\delta}
 [V(x)-V(x+\xi)-10^{-5}]_+
 [w(x)-U(x+\xi)]_+\,dx
$$

と非負に取れる。実際、 $k_p-k_q\le(5/2)(F_p-F_q)$ であり、 $\overline V_p-\overline V_q$ は $V^{\ast}(x)-V^{\ast}(x+dh)$ の格子セル平均。 $V$ は下向きに丸めてあるので差からさらに一目盛を引く。各粗セルで $U(x+\xi)$ の左端上界を使って積分を下に丸める。これで (6) は $\int T(z)(U(h\lceil z/h\rceil)-k_h(z))\,dz$ 以上となる。使用しない帯では $T=0$ とする。

$z\in C_i$、 $z\ge1/32$ のとき、

$$
 M_i^-=(1-32h_0)U((i+1)/L)\le U(h\lceil z/h\rceil).
$$

実際 $x^sU(x)$ は非減少である。 $X\le z<Y$ では $M_i^-\le u(h\lceil z/h\rceil)^{-s}$ でもある。従って §3 の $P_0\Psi_h$ と (6) の合計で、 $P_0\phi$ の粗セルごとの下界を $P_i$ として

$$
 \int (T+P_i)(M_i^--k_h)
 \tag{7}
$$

を加えられる。負になるセルでも有効である。 $M_i^-$ はさらに下に丸める。


## 7　一次元の積分にまとめる

$J=[Y,1]$ を §3 の表を使う場合に取り、それ以外では $J=\varnothing$ とする。 $P_i$ も表を使わないときはゼロである。

$$
 \begin{aligned}
 V'&=V-T-P_i,\qquad
 C_{\rm add}=\int_0^1 (T+P_i)M_i^-+g\int_J(w-A),\\
 \Phi_x(v)&=\frac{\bar c}{A}(v-A)^2-V'(x)v
       -g\mathbf1_{x\notin J}(v-A)
       -\mathbf1_{x\le\delta}\{R_J(v)+R_Q(v)\}.
 \end{aligned}
$$

ここで $V'$ は修正した重みであり微分を表さない。(3) の $\rho-A-d_h$ は $\int_{J^c}(k_h-A)+\int_J(w-A)$ と書ける。(1)、(3)–(7) を合わせると、 $H_n\le\tau$ の仮定の下で

$$
 H_n\ge B_0-e_0+C_{\rm add}-\int_0^1\Phi_x(k_h(x))\,dx.
 \tag{8}
$$

§§4–5 を使うのは $\ell\ge0.300,\ u\ge Y^s,\ 0\le K\le w(0+),\ w(0+)\ge4$ その他の検査が通ったときだけである。この場合、最初の粗セルでは

$$
 \begin{aligned}
 e&=\bar c/A-\zeta,\quad
 m=2\bar c+V'(0+)+g-\kappa B_1-\eta,\quad d=(\bar c+g)A-\kappa B_1 K,\\
 \Phi_x(v)&=e v^2-\kappa v^{3/2}-m v+\kappa K\sqrt v+d,\\
 \Phi_x''(v)&=2e-\kappa(3v+K)/(4v^{3/2})\ge 2e-\kappa/2>0 .
 \end{aligned}
$$

最後の行では $v\ge w(0+)$ を使った。他のセルは凸二次式である。

原点側 $\xi=2^{-20}$ までの積分について、 $m\ge0$ と
$e u_1\xi^{-s}\ge\kappa\sqrt{u_1}\xi^{-b}+m$
を確認する。 $M=u_1x^{-s}$ とすれば $0<x<\xi$ で $eM-\kappa\sqrt M-m\ge0$。関数 $v\mapsto ev-\kappa\sqrt v-m$ は凸でゼロでの値が非正なので、 $0\le v\le M$ では $v=M$ で最大になる。最大値が非負なので $v$ を掛けた後も同様である。従って積分の上界は

$$
 \frac{e u_1^2\xi^r}{r}
 -\frac{\kappa u_1^{3/2}\xi^{1-3b}}{1-3b}
 -\frac{m u_1\xi^\alpha}{\alpha}
 +\frac{\kappa K\sqrt{u_1}\xi^{1-b}}{1-b}+d\xi .
$$

検査を満たさないときは両追加項を捨て、[従来の原点側の積分](../../ratio_break/large/README.md) §4 を使う。

残りは二進帯20本を各2048等分し、 $k_h$ の上下界での値の最大を積分する。 $[\delta,1/8]$ ではさらに [前々巻の単調性を使う評価](../../ratio_break/large/README.md) を適用し、二つの上界の小さい方を取る。この区間では $T$ があっても $V'$ は粗セル上で定数、 $P_i=0$ で、 $v$ に関する凸性は保たれる。単調な $Z$ の両端を一度だけ切り替えて評価できるのは、ここで作った割線による上界に限る。元の $H_n$ の最悪形を仮定していない。

## 8　計算証明の検証

|指数|閉領域数|空と判定|条件付き下界の最小値（切捨て）|証明書と検算|
|---|---:|---:|---:|---|
|$113/500$|452|7|$0.00104750$|[重み](witness226.csv) ・ [検算](crosscheck.txt)|
|$31/137$|1046|7|$0.00106476$|[重み](witness_plus.csv) ・ [検算](crosscheck_plus.txt)|

いずれも (8) が $\tau$ を上回るので仮定に矛盾する。表の最小値はこの背理法に使った量であり、主張する無条件の下界は $1/1000$ である。 $b$ が小さければ許容集合が狭くなるので、 $0\le b\le31/137$ 全体で証明が成立する。

**丸めと積の範囲。** [前巻の整数検査](../../ratio_wave/positive/README.md) と同様に、有理冪の丸めは整数冪の比較で決定する。 $S=10^5$ は最終積分、 $T_s=10^6$ は追加項の係数の単位を表す。平方根の候補は両隣の整数平方で挟む。 $R_J$ では、まず $\kappa(\sqrt v-B_1)$ を下に丸めた後、非負の $v-K$ を掛ける。 $R_Q$ でも一次係数を上に丸めて引く。

- $|V|\le2000,\ w\le24$。§6 の和は整数で $2L\cdot4000\cdot24 S^2<2^{63}$ 以下。 $T<100,\ P_i\le1.5,\ g\le5$ を使う。
- 有限メッシュで $v<550,\ |V'|\le2102$。二次項の分子は $601(550S)^2$ 以下。和の前にブロックごとの絶対値上限を検査する。
- §5 で $X'=T_s K_d^+\le160T_s$。 $2X'(120T_s-X')_+$ は符号付き64ビットに収まる。重みの密度は $14T_s$ 以下、線形係数は $61T_s$ 以下、幅の整数和は $2^{20}$ 以下である。最終判定は任意精度有理数で行う。

[領域と双対重みの検算](crosscheck.py) は順序付きの最小区画 500,500 個を覆うこと、距離帯の積分、全粗節点の条件などを調べる。[短距離項の検算](check_bonus.py) と [末尾和の検算](check_triangle.py) を併用した。検算には共通の設定や処理も含まれる。各指数について次を実行する。2回目は各行の末尾に --plus を付ける。保存済みの係数表と重みを読み込む検査には候補の再生成は不要である。

~~~sh
python -B generalN/ratio_surf/positive/rowref.py
python -B generalN/ratio_surf/positive/triangle.py
python -B generalN/ratio_surf/positive/check_triangle.py
python -B generalN/ratio_surf/positive/verify.py
python -B generalN/ratio_surf/positive/crosscheck.py
python -B generalN/ratio_surf/positive/check_bonus.py
~~~

[有限部分を含む主記録](results.txt) ・ [追加指数の主記録](results_plus.txt) ・ [短距離の検算](check_bonus_plus.txt) ・ [三角形の検算](check_triangle_plus.txt)
