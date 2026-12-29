# 大サイズでの証明　切断の原点と距離ごとの単調性

[English](README.en.md) · **日本語**

ここでは $n=N-1\ge2^{24}$ を一括して扱う。$b=28/125=0.224$ と $b=37/165$ のそれぞれについて、全ての許容列で
$$
 H=\frac{\rho^2 f(n)c_N[f]}{2n}>\tau,\qquad
 \tau=1/1000,\quad a_j=f(j)/f(n),\quad k_j=a_j^2,\quad \rho=n^{-1}\sum_{j=1}^n k_j
$$
を示す。以下の検査は **各指数で一回ずつ** 行う。小さい指数への拡張は許容列の包含から従う。

[行の検査](rows.py) ・ [主検査](verify.py) ・ [0.224 の証明書](witness224.csv) ・ [37/165 の証明書](witness_plus.csv) ・ [検算](crosscheck.py)

## 1　出発点と定数

$h=1/n,\ h_0=2^{-24},\ s=2b,\ \alpha=1-s,\ r=1-2s,\ t=1-b$ とする。
$k_h(x)=k_{\lceil x/h\rceil}$、$\operatorname{Var}(k)=\int_0^1(k_h-\rho)^2$。グラフラプラシアン
$(LF)_p=h\sum_{q\ne p} k_{|p-q|}(F_p-F_q)$ に対し $LF=k-\rho$ を平均ゼロで解く。
[勾配に対する最小値原理](../../general_coupling/ratio/README.md) により $\nu_i=F_i-F_{i+1}\ge0$。

$x_i=ih$ とし、二つの切断をまたぐ重みの合計を
$$
 M_h(x_i,x_j)=h^2\sum_{p\le\min(i,j),\,q>\max(i,j)} k_{q-p}
$$
と書く。第2引数を線形補間する。$G(x,y)=\min(x,y)-xy$、
$P_h(y)=\int_0^y(k_h-\rho)$ とすると、最初の $j$ 行を足せば
$$
 \sum_{i<n}\nu_i M_h(x_i,y)=P_h(y).
 \tag{1}
$$
[有限次元の切断和の恒等式](../../ratio_threshold/alternative/README.md) を用いると
$$
 \langle F,LF\rangle=\frac{\operatorname{Var}(k)}{\rho}+\sum_{i<n}\nu_i A_i,\qquad
 A_i=\sum_{j<n}(G(x_i,x_j)-M_h(x_i,x_j)/\rho)(k_j-k_{j+1}).
$$
内積の重みは $h$ である。[反射による分解](../../ratio_threshold/large/README.md) §1 で定義した出口の定数項 $B$、切断ごとの出口・反射出口・入口の正項 $J_i,J_i^r,T_i$ を使い、$\mu=h(k_1-1),\ \lambda=\rho/(\rho+\mu)$ とする。二次形式の行上界を $c$ とすれば
$$
 H\ \ge\ \lambda B-e_0-\frac{c\operatorname{Var}(k)}{\rho}
 +\sum_{i<n}\nu_i\left(2J_i+\lambda J_i^r+\lambda T_i-c A_i\right).
 \tag{2}
$$
ここで $c$ は行比較の係数であり $c_N[f]$ と異なる。

$m=1024,\ \delta=1/m,\ \gamma=1/30000,\ e_0=1/950$ と取る。準備段階で有理冪の整数比較により
$$
 \begin{gathered}
 \mu\le h_0^\alpha<1/9000,\quad bmh_0\le\gamma,\quad
 h_0^\alpha+2\gamma< 2/10000,\qquad s\,2^{1+s}<2,\\
 \frac{2^b s}{t^2\alpha\sqrt r}<6,\qquad
 6 h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0
 \end{gathered}
$$
を確認する。従って (2) のずれの二項に上記の $e_0$ を使える。

$a(x)$ は $(jh,a_j)$ を両対数で線形補間し、$x<h$ では一定とする。
$Z(x)=x^s a(x)^2$ は非減少、$a(x)$ は非増加である。
$Y_1=\delta,\ Y_2=Y=17/32$ として $\ell_j\le Z(Y_j)\le u_j$ で領域分割する。
全ての $0<x\le1$ で
$$
 \max(1,\max_j \ell_j \max(x,Y_j)^{-s})\le a(x)^2
 \le\min(x^{-s},\min_j u_j\min(x,Y_j)^{-s}).
 \tag{3}
$$
右端は非増加なので $k_h(x)$ の上界にもなる。

**行比較。** [前回の重み付き行補題](../../ratio_next/row/README.md) §§1–3 の証明で、距離 $3/8$ を $17/32$ に代え、行比較の指数だけ $\bar b=9/40$ とする。
$b\le\bar b$ なので同じ $a_j$ はこの緩い制約にも従い、$Y^{2\bar b}a(Y)^2\le Z(Y)\le u_2$。同補題の距離因子は
$$
 B_U(w)=\min\{w^{1-\bar b},\sqrt U\max(w^{1-\bar b},w/Y^{\bar b})\}.
$$
$U$ は表のうち $u_2$ 以上の最小値である。これが非減少であることと $Y$ が分割点であること以外に旧位置の性質は使わない。三角形の組み合わせ、最後の四分の一の負性、右端和の変動による評価は同じである。
分割数 $8192$、重みの位置 $1000/8192$、短い行との境 $16384$ で [全26行](rows.txt) を検査する。これにより $n\ge65536$ で $Q(F,F)\le c\langle F,LF\rangle$。
表の二つの整数はそれぞれ $1000U,1000c$ を表す。

## 2　最初のセルでの損失を合計して抑える

[切断和補題](../../ratio_threshold/alternative/README.md) (2b) は $0<s<1/2$ と $u_j\ge Z(h)\ge h^s$ で使える。
$K_x(v)=\min(x,v)(\max(x,v)^\alpha-\max(x,v))$、
$I_y(x)=\int_0^y K_x(v)s v^{-1-s}\,dv$ と置く。
$$
 \frac{A_i}{x_i}\le D(x_i),\qquad
 D(x)=\min_{j=1,2}\frac{I_1(x)-(1-u_j)I_{Y_j}(x)}x,\qquad
 \frac{I_1(x)}x=\frac{s^2}{\alpha r}(1-x^r).
$$
$K_x(v)/x$ は $x$ で非増加なので $D$ も非増加である。
$0<x\le\delta$ では各 $(I_1-I_{Y_j})/x$ が定数で、$u_1\le u_2$ より
$$
 D(x)\le D(\delta)+\frac{s^2 u_2}{\alpha r}(\delta^r-x^r).
 \tag{4}
$$
ここで $D(\delta)$ の最小値を与える $j$ を固定して右側を作ればよい。

$A_i$ を抑える折れ線の節点 $j/m$ には、$D(\max(1,j-1)/m)$ を上向きに丸めて $j/m$ を掛ける。原点の値はゼロとする。第2セル以降は両端の比がセル内の $D$ 以上である。最初のセルだけ (4) の第2項を別に見込む。
実際、$x_i\le y$ なら $M_h(x_i,y)\ge x_i(1-y)$。これは $k_d\ge1$ と線形補間から従う。(1) と (3) により $0<y\le\delta$ で
$$
 \sum_{x_i\le y}\nu_i x_i \le\frac{P_h(y)}{1-y}
 \le\frac{u_1 y^\alpha}{\alpha(1-\delta)} .
$$
従って $\delta^r-x_i^r=\int_{x_i}^\delta r y^{r-1}\,dy$ を用い、(2) で別に引くべき量は
$$
 \frac{c s^2 u_2}{\alpha r}
 \sum_{x_i\le\delta}\nu_i x_i(\delta^r-x_i^r)
 \le E=\frac{c u_1u_2 s^2\,\delta^{\alpha+r}}
                 {\alpha^2(\alpha+r)(1-\delta)}.
 \tag{5}
$$
この評価は $h$ に下限を設けない。コードは切断の配列の先頭を次の値で置き換え、$E$ の上界を定数項から一度だけ引く。

正の三項の下界は [セル和の導出](../../ratio_threshold/large/README.md) §3 と [前回の倍率の説明](../../ratio_next/large/README.md) §2 に従う。$f'_j$ は (3) 左端の平方根を $x=j/m$ で下向きに丸めた値。真の格子振幅は $(1-\gamma) f'_j$ 以上である。ずれを要する振幅二本と $\lambda$ の損失を合わせて、切断の三項の共通倍率を $0.9998-mh_0$ とする。こうして (2) の括弧に対する折れ線 $R(x)$ を作り、定数部分には
$$
 B_0=\frac{0.9998}{2m}\sum_{j=1}^m f'_j f'_{m+1-j}
       -\frac{h_0}{2}(f'_1)^2-E
$$
を使う。すなわち $\lambda B+\sum_i\nu_i(\cdots)\ge B_0+\sum_i\nu_i R(x_i)$ である。

## 3　距離の上界を連続関数で補間する

この節では $M_g(x,y)$ を、$0\le p\le\min(x,y),\ \max(x,y)\le q\le1$ 上で $g(q-p)$ を積分したものとする。$M_*$ は $g(d)=d^{-s}$ の場合である。
$$
 z_+(d)=\min\{1,u_2\max(1,(d/Y)^s)\},\qquad
 g(d)=d^{-s}z_+(d).
$$
$g$ は非増加である。さらに $d^{-s}-g(d)$ も非増加である。実際、$Y$ より左では $(1-u_2)d^{-s}$、右では $[d^{-s}-u_2Y^{-s}]_+$ で、$Y$ では連続である。従って $M_g$ と $M_*-M_g$ はいずれも各変数について他の切断をまたがない区間で凸となる。例えば $x<y$ で第1変数の微分は $\int_y^1 g(q-x)dq$ で非減少となる。

一組の格子セルを取り、格子距離を $d_0$、セル内の距離を $d$ とする。$d_0\le d+h$ であり、$z_+$ の比の増加は
$$
 z_+(d_0)\le (1+h/Y)^s z_+(d)\le(1+\varepsilon)z_+(d),\qquad
 \varepsilon=s h_0/Y
$$
を満たす。$d=0$ は測度ゼロとしてよい。$d_0$ はセル対の平均距離である。純べきに Jensen を適用すると (3) より
$$
 k_{d_0/h}\le z_+(d_0)d_0^{-s}
 \le z_+(d_0)\operatorname{avg} d^{-s}
 \le (1+\varepsilon)\operatorname{avg} g(d).
$$
よって格子点同士で $M_h\le(1+\varepsilon)M_g$ となる。

$y$ は $\delta$ の整数倍とし、真の格子点の間にあればその両端で補間する。第1引数 $x_i$ は格子点なので補間区間の内部にはない。$M_*-M_g$ の凸性により $M_g$ の補間による超過は純べきの超過以下である。[補間の評価](../../ratio_threshold/alternative/README.md) §2.2 により
$$
 e=\max\left\{
 \frac{h_0^{1+\alpha}}{2\alpha\delta(1-\delta)},
 \frac{s h_0^2}{2(\delta/2-h_0)^{1+s}},
 \frac{s h_0^2}{4\delta(1/4-h_0)^{1+s}}\right\}
$$
とすれば超過は $e M_*$ 以下。$(1+\varepsilon)(1+e)<1+1/25000$ を検査するので
$$
 M_h(x_i,y)\le M_g(x_i,y)+ M_*(x_i,y)/25000 .
$$
この右辺自体が $x$ の各粗セル上で凸である。したがって両端の上界を線形補間できる。

**節点での計算。** $d\le17/32$ と、$(k-1)/32<d\le k/32$（$18\le k\le32$）の計16帯に分ける。各帯では $z_+(d)$ を右端の値以下とする。$M_g$ の上界は $M_*$ から各帯の純べき積分に $1-z_+(k/32)$ を掛けたものを引けばよい。[旧版の原始関数](../../ratio_next/large/README.md) §3 で $w=\min(v,k/32)$ とし、積分矩形を切断位置どおりに取る。すなわち $l=\min(x,y),\ R_0=\max(x,y)$ として
$$
 P(v)=w^\alpha\left(\frac v\alpha-\frac w{1+\alpha}\right),\qquad
 \int_{q-p\le k/32}(q-p)^{-s}\,dp\,dq
 =P(1)-P(1-l)-P(R_0)+P(R_0-l)
$$
である。積分は上記の矩形上とする。各 $P$ を $10^9$ 倍の尺度で誤差 2 未満に抑え、帯の差の下界には 24 を引いて非負部を取る。
この手順では **連続上界を補間してから** 節点で距離帯に分ける。階段状の倍率を使った核の凸性は仮定しない。

節点での上界を $\overline M(x_j,y)$ と書く（ここだけ $x_j=j/m$）。証明書の非負重み $v_y$ に対し全節点で
$$
 \sum_y v_y\overline M(x_j,y)\le R(x_j)
$$
を調べる。補間、$\nu_i\ge0$、(1) の順に使うと
$$
 H\ge B_0-e_0+\int_0^1 V(x)k_h(x)\,dx-\frac{c\operatorname{Var}(k)}{\rho},
 \qquad V(x)=\sum_y v_y(\mathbf1_{x\le y}-y).
 \tag{6}
$$
$V$ を下向きに丸めてもよい。

## 4　距離ごとに別々の列を選んでしまう損失を減らす

[前回の分散を使う手順](../../ratio_next/large/README.md) §4 に従い、$H\le\tau$ と仮定する。$A$ は $\rho$ の正の下界、$D_0$ は $B_0-e_0-\tau+\int V k_h$ の下界とする。$0\le g_0\le\max(0,D_0)/A$ と取れば (6) より
$$
 \frac{c\operatorname{Var}(k)}{\rho}
 =\frac{c\operatorname{Var}(k)}{A}
 -\frac{\rho-A}{A}\frac{c\operatorname{Var}(k)}{\rho}
 \le \frac cA\int(k_h-A)^2-g_0(\rho-A).
$$
従って仮定の下で
$$
 H\ge B_0-e_0-\int_0^1\Phi_x(k_h(x))\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g_0(w-A).
 \tag{7}
$$
$A$ には粗セルごとの振幅二乗の下界 $\max(1,0.9999(f'_j)^2)$ を下に丸めて平均した下界を使う。$1-2\gamma>0.9999$ が根拠である。
$\eta=2^{-20}$ とし、$[\eta,1]$ では20個の二進区間を各2048等分する。各小区間は一つの粗セルに収まる。(3) の右辺は小区間の左端で評価する。$D_0$ のためには $V$ の符号で $k_h$ の上下端を選ぶ。通常の積分上界には $\Phi_x$ の凸性により両端の大きい方を使う。

**追加の積分上界。** $I=[1/1024,1/8]$ で $X=h\lceil x/h\rceil$ とおく。$X$ は非減少で $Y_1\le X\le Y_2$。よって
$$
 k_h(x)=X^{-s}z(x),\qquad z(x)=Z(X)\ \text{は非減少},\qquad
 \ell_1\le z(x)\le u_2.
$$
小区間 $C$ ごとに $p_C\le X^{-s}\le q_C$ を求める。上界には左端の $-s$ 乗、下界には右端の $-s$ 乗の $1-mh_0$ 倍を使える。後者は $x\ge1/m$ と $(1+mh_0)^{-s}\ge1-mh_0$ による。
各 $z\in\{\ell_1,u_2\}$ で
$$
 L_C(z)=\max\{\Phi_x(p_C z),\Phi_x(q_C z)\}
$$
の上界を取る。積を下側で下向き、上側で上向きに丸めてから比較する。$\ell_1<u_2$ なら $\theta(x)=(z(x)-\ell_1)/(u_2-\ell_1)$ とする。$\Phi_x$ の凸性より
$$
 \Phi_x(k_h(x))\le(1-\theta(x))L_C(\ell_1)+\theta(x)L_C(u_2).
$$
ここで右辺の $L_C$ は計算した上界でもよい。$0\le\theta\le1$ は非減少であり、
$\theta(x)=\int_0^1\mathbf1_{\theta(x)>v}\,dv$ である。各 $v$ でこの指示関数は右側の一区間の指示関数になる。積分上界は従って
$$
 \max_z\left\{\int_{I\cap\{x\le z\}}L_C(\ell_1)\,dx+
              \int_{I\cap\{x>z\}}L_C(u_2)\,dx\right\}.
 \tag{8}
$$
$C$ は $x$ を含む小区間である。最大値は小区間の境界だけで調べられる。$\ell_1=u_2$ の場合には同じ定数を使う。通常の上界と (8) の小さい方を $I$ で採用する。この「切替が一回で足りる」という主張は **(7) の積分の上界** に限る。元の $c_N$ の最悪列が折れ点一つであることは導いていない。

$0<x<\eta$ では $V=V_1\ge0$ を検査し、$D_0$ の積分にはゼロを使う。$0<k_h\le u_1 x^{-s}$ で、$c u_1\eta^{-s}\ge A(2c+V_1+g_0)$ なら $\Phi_x$ は両端のうち右端で大きい。積分上界は
$$
 \frac{c u_1^2}A\frac{\eta^r}{r}
 -(2c+V_1+g_0)u_1\frac{\eta^\alpha}{\alpha}
 +(c+g_0)A\eta.
$$
条件を確認できなければ負項を省く。これで原点からの全区間が覆われる。

## 5　証明書と丸め

[行定数](rows.txt) は $n\ge65536$ で使える。主検査では $0\le Z(Y_1)\le Z(Y_2)\le1$ を整数目盛 $0,\dots,1000$ の長方形で覆う。長方形を二分するとき両側を検査し、順序条件で不可能な部分だけ除く。$k_h$ の下界が上界を超える区間が一つでもあれば領域は空である。それ以外では (7) の右辺を検査する。

|指数|証明書の領域数|空の領域数|(8) が改善した領域数|条件付き下界の最小値を下に丸めた値|
|---|---:|---:|---:|---:|
|$28/125$|487|6|471|0.00100731|
|$37/165$|1542|6|1526|0.00101081|

したがっていずれの指数でも非空の全領域で $H\le0.001$ の仮定と矛盾する。[有限範囲](../finite/README.md) は $b\le0.230$ で $n=2^{24}$ までを覆うので、全ての $n\ge2$ で $H>0.001$ が従う。

有理冪は床の候補を浮動小数点で作ってから整数の冪比較で確定する。重みの提案に用いる連立一次方程式は証明書の再検査時には解かない。切断の倍率は $10^9$、重みの倍率は $10^8$、最終の積分には $S=10^5$ を使う。

- [畳み込みと積和の範囲](../../ratio_threshold/large/README.md) §6 と同じ制約を検査する。振幅の倍率 $1280$、切断核の上界 $1$、重みの総量上界 $2000$ を使い、積和は重みを二分して計算する。
- $[\eta,1]$ で $k_h<550,\ |V|\le2000,\ 1\le A\le2,\ g_0\le5$。従って二次項の分子は $599(550 S)^2$ 以下、一次項の積は $2000\cdot550 S^2$ 以下で、符号付き64ビットの範囲に入る。各帯の2048項の和は絶対値の最大との積で検査する。
- (8) は区間を左から並べて共通分母 $2^{31}$ で長さを整数化する。$L_C$ の上下端を使う二つの配列と通常の費用配列について、絶対値の最大の2倍と整数幅の総和との積が $2^{63}$ 未満であることを確認してから、接頭和の最大値を取る。両上界の差の最終計算には Python 整数を用いる。係数の選択と各帯の合成は有理数比較である。

[主検査の記録](results.txt) に加え、[検算1](crosscheck.txt) と [検算2](crosscheck_plus.txt) では、各指数について順序付き単位区画500,500個の被覆、距離帯の積分1,194,864成分、切替区間の14,336小区間の冪の包囲を再検査した。重みの積和は Python 整数で、(8) は前半と後半の和を別々に計算して照合する。振幅や切断の計算など主検査と共有する処理もある。

~~~sh
python -B generalN/ratio_break/large/rows.py
python -B generalN/ratio_break/large/verify.py
python -B generalN/ratio_break/large/verify.py --plus
python -B generalN/ratio_break/large/crosscheck.py
python -B generalN/ratio_break/large/crosscheck.py --plus
~~~

証明書の再生成時だけ、対応する verify.py のコマンドに --generate を追加する。
