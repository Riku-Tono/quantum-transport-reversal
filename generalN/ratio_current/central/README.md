# 臨界指数で中央の任意の変動を覆う

[English](README.en.md) · **日本語**

[全体の証明](../README.md) ・ [試行関数と求積誤差](trial.md) ・ [区間検査](verify.cpp) ・ [範囲の検査](run.py) ・ [全出力](replay.txt)

$b=b_*,\ s=2b,\ \delta=1/1024,\ a_0=.998$ とする。$G(1)=1,\ \log G(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b$ に対して
$$
 Z(x)=x^sG(x)^2,\quad t=Z(\delta),\qquad
 T_0=\int_\delta^{u_*}(b-\alpha)\frac{dx}x+
      \int_{u_*}^{a_0}\alpha\frac{dx}x
$$
と置く。[近傍の定理](../near/README.md) の $L+P$ がここでの $T_0$ である。この章で示すのは
$$
 \boxed{\left.
 \begin{array}{l}
 \alpha=b\ \text{a.e. on }(0,.01),\quad
 \alpha=0\ \text{a.e. on }(a_0,1),\\
 t>.561,\quad t\le.66\ \Longrightarrow\ Z(1/4)-t<.114,\\
 T_0\ge.029
 \end{array}
 \right\}\quad\Longrightarrow\quad H[G]>0 .}
 \tag{1}
$$
第2行の $t>.561$ は常に課す。中央部分の指数は任意の可測関数である。

## 1　左の係数に合わせて二つの基準を選ぶ

$V=t^{1/s}$ とすれば $V\le a_0$。折れ点 $r$ の形を $F_r(x)=(r/\min(x,r))^b$ とする。$V$ を [表](summary.csv) の隣り合う位置 $u_i,u_j$ の間に取る。最後の右端は $u_{1000}=1$ とする。各 $u_i$ は $i/1000-2\cdot10^{-6}<u_i^s\le i/1000$ を満たし、最初は $i=560$ である。**区間をつなぐ座標は表の位置**である。$u=u_i,\ c=u^s,\ F=F_u,\ P=F^2$ として
$$
 p=G^2/P-1,\qquad \bar p=F_V^2/P-1,\qquad
 c_0=t/c-1,\quad m_0=j/(1000c)-1 .
$$
$Z$ は非減少、$G$ は非増加だから $0\le\bar p\le p$。ともに先頭 $.01$ では $c_0\le m_0$、$u$ まで非減少でその後は非増加、$[a_0,1]$ でゼロである。

$w=p(u)$ は $1/c-1$ 以下。$j\le660$ のとき $u>1/4$ と (1) から $w\le4^s(j/1000+.115)-1$ も使う。この範囲を全て覆うように、以下では $w\le m$ の下で評価を行う。$M(x)=m$ を $x<u$ に、$M(x)=\min(m,x^{-s}-1)$ を $x\ge u$ に使えば $p(x)\le M(x)$。また $t_*=u_*^s$ とすると
$$
 T_0=2\log G(u_*)+\tfrac12\log(t_*/t),\qquad
 p(u_*)\ge\left[
 \frac{(1+r+r^2/2+r^3/6)\sqrt{c/t_*}}{\max(1,c/t_*)}-1
 \right]_+
 \quad (0\le r\le T_0).
 \tag{2}
$$
検査の $r$ は $0,.024,.029$ のいずれかである。

各高さ $0<y<w$ に対し $h_y=\mathbf1_{\{p\ge y\}}$ は区間 $[a,d]$ の指示関数である。端点自体は積分に影響しない。$p=\int_0^w h_y\,dy$ であり、次が必要となる。
$$
 \begin{gathered}
 0\le a\le u\le d\le a_0,\qquad
 y\le M(d),\quad 1+y\ge (1+w)(u/d)^s,\\
 a=0\ \Longrightarrow\ y\le c_0,\qquad
 a>0\ \Longrightarrow\ a\ge .01,\quad 1+y\ge (1+w)/P(a).
 \end{gathered}
$$
右の制約は $Z(d)\ge Z(u)$、左は $G(a)\ge G(u)$ から従う。(2) の下界より低い層は必ず $u_*$ を含む。$\bar p$ の層は $y<c_0$ で $[0,x_y]$、$x_y=V/(1+y)^{1/s}\in[u,V]$ である。従って $p-\bar p$ の寄与は $a=0$ の層では $[x_y,d]$ に限られる。

## 2　固定した試行関数による恒等式

[連続変分](../../ratio_wave/variation/README.md) §2 の記号を用いる。反射を $\mathcal R$、距離核 $P$ のラプラシアンを $\mathcal L$ とし、$U=L_W,\ Q(v,v)=\langle v,Uv\rangle$ とする。$A=\int P,\ C=I/A$、$z,\lambda$ は [平均ゼロの試行関数](trial.md) とし、端点値 $z_1$ も固定する。
$$
 \begin{aligned}
 D&=\mathcal Lz-P+A,& D(1)&=A(1+z_1)-1-\langle\mathcal RP,z\rangle,\\
 Y&=-T-2e+\mathcal Re+2Uz,& R&=\mathcal L\lambda+Y+C\mathcal RP,\\
 H_F[z]&=B+\langle T,z-z_1\rangle+\langle2e-\mathcal Re,z\rangle-Q(z,z),\\
 J&=H_F[z]+C D(1)-\langle\lambda,D\rangle .
 \end{aligned}
$$
$D(1)=0$ は基準形 $F$ でのみ課す。基準での $\|D\|_2,\|R\|_2$ の上界を $\epsilon,\eta$ とすると、表の Hlo は真の値の下界であり
$$
 J\ge J_-=\mathrm{Hlo}-\epsilon(\eta+1.30\epsilon).
$$
添字 $G$ は形だけを変えた量を表す。$D_G,R_G$ は平均ゼロで、同じ空間で逆を取ると [端点を含む残差の式](../../ratio_reef/central/README.md) §2 より
$$
 H[G]=J_G+\langle R_G,\mathcal L_G^{-1}D_G\rangle
 -Q_G(\mathcal L_G^{-1}D_G,\mathcal L_G^{-1}D_G).
 \tag{3}
$$

各三重積の変化を三つの引数に配る。$r_i=\sqrt{1+p_i}$ とすると
$\sum(r_i-1)\le\prod r_i-1\le\sum(r_i^3-1)/3$。両端の内分比を全引数で共有し
$$
 \prod r_i-1=\sum_i\theta_i p_i,\qquad
 \ell(p_i)=\frac1{1+r_i}\le\theta_i\le E(p_i)=\frac{1+r_i+r_i^2}{3(1+r_i)} .
$$
同じ三引数には置換によらず同じ係数を使い、$B$ には端点1を含める。各積に $\sum_i\theta_i h_y(x_i)$ を掛けた量を $\delta_y I,\delta_yY$ 等と書く。$W$ の共通部分は先に消す。

$k_y=P h_y,\ g_y=\int k_y$ とすると
$$
 \begin{aligned}
 d_y&=\int k_y(1+z_1-\mathcal Rz),& c_y&=(\delta_y I-C_G g_y)/A,\\
 D_y&=\mathcal L_{k_y}z-k_y+g_y,&
 R_y&=\mathcal L_{k_y}\lambda+\delta_yY+C_G\mathcal R k_y+c_y\mathcal RP,\\
 v_y&=D_y-\mathbf1_{a=0}D,& l_y&=R_y-\mathbf1_{a=0}R.
 \end{aligned}
$$
$C_G\in[.5,.605]$ は [分布の比較](../../ratio_reef/central/README.md) §3 と [行の上界](../../ratio_peak/slope/README.md) による。$\int\delta_yY=-\delta_y I$ から各残差も平均ゼロ。高さについて積分すれば
$$
 \begin{aligned}
 D_G(1)&=\int d_y\,dy,\quad C_G-C=\int c_y\,dy,\\
 D_G&=(1+c_0)D+\int v_y\,dy,\qquad
 R_G=(1+c_0)R+\int l_y\,dy .
 \end{aligned}
 \tag{4}
$$
先頭を含む層で $D,R$ を引くのは距離核の原点の特異部を消すためである。各交換は $p$ の有界性、$4b<1$ と元の積の絶対可積分性から正当化できる。

## 3　二つの平方完成

任意の実関数について $|Q_G(v,v)|\le\gamma\langle v,\mathcal L_G v\rangle$ を使う。$G$ を $F_V$ に替えてもよい。[整数検査](energy.py) の行は左から $i$ 以下の最大の番号を選ぶ。

|下端の番号 $i_0$|540|610|660|760|830|900|940|
|---|---:|---:|---:|---:|---:|---:|---:|
|$\gamma$|.72|.71|.69|.67|.65|.63|.62|

[二次形式の検査法](../../ratio_reef/central/README.md) §5 と同じく256分割し、距離 $x$ での振幅の下界を $\max(1,\sqrt{i_0/1000-.000002}\,x^{-.229})$、積分の上界には $x^{-.23}$ を使う。行和の正値性と整数行列の分解後の狭義対角優位性を検査する。反射で $W$ の符号が逆になり距離核は保存されるので両側に有効である。

$\mathcal L_0$ は核 $P(\max(x,y))$ のラプラシアンとする。平均ゼロ上で $\mathcal L_G,\mathcal L_{F_V}\ge\mathcal L_0\ge1$ である。$m_F=xP(x)+\int_x^1P$ と置けば [同章 §6](../../ratio_reef/central/README.md) より
$$
 \|f\|_*^2=\langle f,\mathcal L_0^{-1}f\rangle
 =\int_0^1\frac{f^2}{m_F}+
 \int_0^1\frac{(\int_0^x f)^2}{x}\,d(1/m_F).
$$
$\xi=1.7$ とする。(3) の補正では $\xi D_G$ を一度引いて戻せば
$$
 H[G]-J_G\ge-\frac{\|R_G-\xi D_G\|_*^2}{4(\xi-\gamma)},\qquad
 (C_G-C)D_G(1)\ge-\frac{(D_G(1)-4(C_G-C))^2}{16}.
$$
前者は $\mathcal L_G^{-1}D_G$ についての平方完成である。$w$ の入る区画の上端を $h$ とし、$(w,h)$ は全ての層の量をゼロとする。(4) と積分の Cauchy–Schwarz により、二項を合わせた損失は $\int_0^h E_y\,dy$ 以下である。
$$
 E_y=h\left\{\frac{(d_y-4c_y)^2}{16}
 +\frac{\big(\|l_y-\xi v_y\|_*+(1+h)(\eta+\xi\epsilon)/h\big)^2}
 {4(\xi-\gamma)}\right\}.
 \tag{5}
$$
空の層にも試行誤差を配る。

## 4　二つの直接項を作る

$J_G^0=J_G-(C_G-C)D_G(1)$ と置く。端点の係数は $C$ に固定された。$D_v$ を [試行密度](trial.md) §3、$B_v$ を同節の三重積の絶対寄与の和の上界とする。

### 左の表の位置からの比較

$\theta_i=1/2$ の項と二乗振幅の一次変化で $D_v/2$ になるから
$$
 J_G^0\ge J_-+\int_0^h A_y\,dy,\qquad
 A_y=\frac12\int_a^d D_v-\int_a^d B_v\max\{1/2-\ell(M),E(M)-1/2\}.
 \tag{6}
$$
空なら $A_y=0$。不確かな端点では負の寄与は全て、正は確実に入る部分だけを数える。

$a=0$ の場合、線形項には [全積分の式](../../ratio_reef/central/interval.md) §2 から
$$
 \int_0^d D_v\ge 3J_- -4\epsilon-B+2C-\int_d^1 D_v
$$
を使う。最後の3セルの上界は $.12$。先頭 $[0,\delta]$ の費用には $.38\min(m,m_0)$ を加える。実際 $\max\{1/2-\ell(p),E(p)-1/2\}\le p/8$ で、ここでは $p=c_0$。同節の絶対寄与の計算で $\|z\|_2\le1.8,\ |z_1|\le1,\ |z(1-x)|\le2$ とできる。$\int_0^\delta F<.0063,\ \int_0^\delta P<.044$、従って $\int_0^\delta F|z|<.52$。二次項に使う $8\|z\|_2^2$ は48以下のままで、総計は
$$
 .0063(1+49\cdot2.62+2.6+16\cdot3.5\cdot2.45)+1.002(1.04+.0126)<3 .
$$

$u\ge.666198$ なら [位置微分の符号](../../ratio_reef/stationary/README.md) から $S_F(u)\ge0$ である。この場合はもう一つの下界
$$
 \tfrac12\int_0^u D_v\ge-120\epsilon-20\eta
$$
に $[u,d]$ の線形下界を足してもよい。根拠を記す。真の主解、随伴解を $z^*,\lambda^*$ とし、ノルムを $\mathcal L$ のエネルギーで取る。$v=z-z^*$ はノルム $\epsilon$ 以下、端点差は $3.5\epsilon/A$ 以下、$z^*$ はノルム $3.5$ 以下。$\mathcal L(\lambda-\lambda^*)=R-2Uv$ より随伴差は $\eta+2.6\epsilon$ 以下。対数方向 $\mathbf1_{x<u}/2$ で $k=P\mathbf1_{x<u}$ とすれば $|\dot W|\le1.95P$、$|\dot T|\le1.95\mathcal RF$、$|\dot I|\le1.65$、$|\dot e|\le1.5 AF$。従って固定主解での直接項の差は
$$
 (1.95\sqrt A+1.65\cdot3.5+4.5 A\sqrt A+1.95(7+\epsilon))\epsilon
$$
以下。端点の差は $2\cdot.605\cdot3.5\epsilon$ 以下。随伴項の差は $\mathcal L_k\le\mathcal L\le4A$ と $\|\lambda\|_2\le2.2$ により
$7(\eta+2.6\epsilon)+2.2\sqrt{4A}\epsilon$ 以下である。和を切り上げた。

### 原点の係数まで一致する位置からの比較

バーを $F_V$ での量とし、$c_X=\min(m,m_0)$ とする。$0\le y\le c_0$ で $a=0,\ d=x_y\in[u,V]$ の箱を調べ、$\|\bar v_y\|_*,\|\bar l_y+\gamma\bar v_y\|_*$ の上界を $m_D,m_R$、$\bar d_y,\bar c_y$ と0を含む区間を $D_b,C_b$ とする。(3) の補正の**上界**を $\|\bar D\|_*\|\bar R+\gamma\bar D\|_*$ で評価する。よって
$$
 \bar J^0\ge B_-:=h_-
 -[(1+c_X)\epsilon+c_Xm_D][(1+c_X)(\eta+\gamma\epsilon)+c_Xm_R]
 -c_X^2\sup(D_bC_b).
 \tag{7}
$$
$h_-$ は真の $H[F_V]$ の下界である。[二次下界](../../ratio_tide/global/README.md) により $[u,(j/1000)^{1/s}]$ と $[.666197,.666198]$ の距離の二乗の $.04$ 倍が使える。さらに [単調性](../../ratio_reef/stationary/README.md) から $j\le829$ なら実際の右端 $u_j$、$u\ge.666198$ なら左端 $u_i$ の Hlo を使い、大きい方を採用する。

三因子の差は $\bar p$ を基準に $(p_i-\bar p_i)/(1+\bar p_i)$ で展開する。$p_i-\bar p_i$ の係数は §2 の係数に $\prod_j\sqrt{1+\bar p_j}/(1+\bar p_i)$ を掛けたものなので
$$
 \frac{\ell(M(x_i))}{\sqrt{1+c_X}}\ \le\ \theta'_i\ \le\
 (1+c_X)E(M(x_i)).
$$
(6) の係数範囲をこの上下端に替え、$a=0$ の場合だけ積分域を $[x_y,d]$ に狭めたものを $B_y$ と書く。すると $J_G^0\ge B_-+\int_0^h B_y\,dy$。$x_y$ が未定のため、負の項と費用は $u$ から、正の項は $(j/1000)^{1/s}$ 以右の確実なセルだけを使う。

## 5　全区間の検査

二つの比較を高さについて**積分した後で**大きい方を採る。
$$
 \boxed{ H[G]\ge\max\left\{
 J_-+\int_0^h(A_y-E_y)\,dy,\quad B_-+\int_0^h(B_y-E_y)\,dy
 \right\}.}
$$
[検査コード](verify.cpp) は $[0,m]$ を192等分し、各ピーク区画で $[0,h]$ を384等分する。高さごとに §1 と両立し得る全ての端点箱からそれぞれ下端の最小を取る。ピーク下端より低い層は空にはできない。ピーク上端が (2) に届かない区画は除く。端点箱の高さ範囲は外へ広げる。下界を5で上から切る操作は下界を増やさない。

位置は $1/1024$ 単位で $0,0,1,2,4,8$ に続き、8より大きい16の倍数と刻み8、12、16のいずれかの倍数を併合し、最後に $1016,1020,1022,1024$ のうち未到達のものを足す。$[0,0]$ は左端0専用。$a>0$ の箱では $.01$ に届かない箱を飛ばす。右端箱は最大でも $1022/1024$ まで。距離核の指示関数、三因子の前方積分、端セルの符号と冪のモーメント、ノルムの部分積分、非負累積和の誤差 $10^{-7}$ は [区間演算の詳細](../../ratio_reef/central/interval.md) §§3–5 と同じである。

非整数冪だけは今回、仮数 $z$ を $.99<z<2.01$ に収め、$\log z$ を $2\operatorname{atanh}((z-1)/(z+1))$ の45次までで包む。$\log 2$ は $[.6931471805599451,.6931471805599456]$ とする。同じ級数で確認できる。指数関数は引数を16で割り絶対値 $.7$ 未満を検査し、21次までの後に4回二乗する。両級数の打切りにそれぞれ $\pm10^{-20}$ を加える。実際 $2(.336)^{47}/(47(1-.336^2))$ と $3(.7)^{22}/22!$ はこれより小さい。演算は binary64 最近接、縮約と再結合なしとし、通常の四則と平方根の端は $10^{-15}|x|$ と絶対誤差の余裕を加えて外へ広げる。

[実行手順](run.py) は31区間を覆う。初回は全ピークを含む $.999$ と §1 の上界の小さい方を $m$ に取る。下界が正と判定できなかった最後の区画の右端を $10^{-6}$ 単位で上へ丸める。番号820、825、830、835、840ではこの残りを含む $m=.045$ で再分割した。他の26区間には再分割は要らない。[記録](replay.txt) の最後の2列は残りの幅の百万倍と、その右側の合格した区画での下界の最小表示値である。途中の負の数は再分割前の下界である。各位置で残りがゼロになることを検査し、合格部分での最小表示値は約 $9.955\cdot10^{-6}$。符号の判定は十進表示に丸める前に行った。これで (1) が従う。
