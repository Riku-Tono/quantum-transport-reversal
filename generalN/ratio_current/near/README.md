# 原点を揃えた二乗振幅の符号付き比較

[English](README.en.md) · **日本語**

[符号付き二次項の検査](cells.md) · [停留点](stationary.md) · [一折れ点族からの距離](distance.md) · [区間計算](verify.py) · [検査記録](results.txt)

$b=\beta=b_*$、$u=u_*$ は [一折れ点の定理](../../ratio_tide/upper/README.md) の臨界指数と折れ点とする。$0\le\alpha\le\beta$ は任意の可測関数で、$F(x)=\exp\int_x^1\alpha(y)\,dy/y$。振幅の上限、切替回数、左右の釣り合いに仮定を置かない。

$$
\begin{aligned}
 t&=1/1024,\qquad a=.998,\qquad F_*=(u/\min(x,u))^\beta,\\
 L&=\beta\log(u/t)-\log(F(t)/F(u)),\qquad P=\log(F(u)/F(a)),\\
 s&=e^{2L}-1+e^{2L}(1-e^{-2P}).
\end{aligned}
$$

**定理。** $s\le .066$ なら $H[F]\ge0$ で、等号は $F=F_*$ に限る。特に $L+P\le .0319$ なら成立する。さらに $s\le .007$、特に $L+P\le .00348$ なら一階停留点も $F_*$ に限る。後半は $H>0$ の場合を含む。換算には $s\le e^{2(L+P)}-1$ を使った。

## 1　左右の段差の測度

$s\le.0015$ なら $L+P\le s/[2(1-s)]<.001$ で [既存の局所定理](../../ratio_swell/global/README.md) に含まれる。実際 $2L\le e^{2L}-1$、$2P\le(1-e^{-2P})/(1-s)$。以下 $.0015\le s\le.066$ とする。$L,P<.1$ なので [両端を戻す操作](../../ratio_reef/comparison/README.md) を使える。右端を一定にして $F(a)=1$ に規格化し、左端 $(0,t)$ の指数を $\beta$ にした形を $F_0$ とする。$H[F]\le0$ なら $H[F_0]\le0$。一階停留点は [原点からの延長と末尾の符号](../../ratio_reef/comparison/stationary.md) により既にこの形である。ここで $F_0(t)=e^{P-L}(u/t)^\beta>4$。

原点側の倍率を一致させて
$$
 \widetilde F=e^{L-P}F_0=F_*\sqrt{1+s h},\qquad
 h(x)=\int \sigma_r h_r(x)\,d\mu(r),\quad h_r(x)=\mathbf1_{r<x}
$$
と書く。$\sigma_r=1$ は $t<r<u$、$\sigma_r=-1$ は $u<r<a$ に対応する。$\mu=|dh|$ は確率測度で、左の質量を $\ell=(e^{2L}-1)/s$、右の質量を $1-\ell$ とする。$h$ は $0$ から $\ell$ まで増加して $2\ell-1$ まで減少する。$M\ge\max(\ell,1-\ell)$ とすると $|h|$ と $h$ の最大値と最小値の差はともに $M$ 以下である。

[基準形の展開式](../../ratio_reef/comparison/method.md) の $m$ を $s$ とし、同節に従って $A,C,z,\lambda,D,R,c,d$ を使う。以下では指数の不足 $L$ と区別してラプラシアンを $\mathcal L$、二乗振幅を $P_*=F_*^2$、三因子の二次形式の作用素を $U$ と書く。$a_h=\int P_*h/A$ とする。$H[F_*]=0$ なので端点を含む段差の一次項は $-S_*(r)/2$。よって
$$
\begin{aligned}
 H[\widetilde F]&=sJ+s^2 q(s),\qquad J=\tfrac12\int |S_*(r)|\,d\mu(r),\\
 q(s)&=q_{\rm dir}+d\frac{c+s j}{1+s a_h}
    +\langle R+s R_2,w\rangle-\langle w,\widetilde U w\rangle,\qquad
 w=(\mathcal L+s\mathcal L_h)^{-1}D.
\end{aligned}\tag{1}
$$
$S_*$ の符号は [感度の包囲](../../ratio_reef/comparison/balanced.md) による。$q_{\rm dir}$ は端点を含む $z$ を固定した $H$ の各三因子に次の係数を掛けた積分である。
$$
 \kappa=\frac{\prod_{k=1}^3\sqrt{1+s h_k}-1-\tfrac{s}{2}\sum_{k=1}^3 h_k}{s^2}.
$$
$j$ は同じ係数を $I/A$ の積分に掛けたもの。$R_2=(\widetilde R-sR)/s^2$ は上記の展開式の残差である。

## 2　三因子の二次項

三引数を大きい順に並べる。$B$ は $1,x,1-x$、他の項は $d,v,d+v$、$d+v\le1$ である。$W$ は二つの原始関数の共通部分を消す。最小引数は $.5$ 以下なので $0\le h_3\le\delta=\mu(r<.5)$。まず $h_3=0$ とおくと
$$
 \kappa_0=-\frac{(h_1-h_2)^2}{4(1+s(h_1+h_2)/2+\sqrt{(1+s h_1)(1+s h_2)})},
 \qquad |\kappa_0|\le .135(h_1-h_2)^2 .
$$
$h_3$ に関する偏微分は
$$
 \frac{\sqrt{(1+s h_1)(1+s h_2)/(1+s h_3)}-1}{2s}
 \in[-(1-\ell/2)/2,\ \ell/2].
$$
下側は $h_i\ge-(1-\ell)$ と $(1+s h_3)^{-1/2}\ge1-s\ell/2$ から従う。従って $|\kappa|\le .135 M^2+\delta/2$。基準形の正負の総質量はそれぞれ $2.69$ 未満である [既存の比較式 §2](../../ratio_reef/comparison/method.md)。よって最小引数を復元するとき、$r<.375$ の段差一つに課す損失は $2.69(1/2+\ell/4)<2.02$ 以下。

$.375\le r<.5$ の段差には $.75$ で足りる。実際、最小引数も $.375$ 以上の部分だけが関与する。$F_*(.375)^2<1.35$、$Z=z-z(1)\ge0$ は非増加で $\int Z<.554$、従って $Z(.375)<1.48$。$B$ は $.125\cdot1.35$ 以下。残りでは $d,v\ge.375,\ d+v\le1$、面積 $1/32$、$F_*(d+v)=1$ で、$T,E$ は合わせて
$$
 1.35\left((2+2\cdot .625)\cdot1.48/32+.625\cdot .25\cdot .554\right)
$$
以下。最後の項は $Z(1-d-v)$ を先に積分した。$W$ では $x<y=x+d$ に対し $(\Delta z)^2\le Z(x)^2$ であり、絶対積分は $2\cdot1.35\cdot3.24/32$ 以下。総和に偏微分の上界 $.5$ を掛ければよい。

段差 $r$ を上の二引数がまたぐ基準形の正の質量の上界を $C_r^+$ とする。$h_1-h_2$ はこの二引数間の左の質量から右の質量を引いたもの。二乗の際、左右間の項は非正であり、各側の二乗はその側の総質量と区間質量の積以下。よって $i,j$ を $\mu$ から独立に取れば
$$
 q_{\rm dir}\ge-\mathbb E_{i,j}
 [b_i+.135 C_i^+\mathbf1_{\sigma_i=\sigma_j}],\quad
 b_i=2.02\mathbf1_{i<.375}+.75\mathbf1_{.375\le i<.5}.
 \tag{2}
$$

## 3　主解の誤差を残した符号付き交差項

$\|v\|_{\mathcal L}^2=\langle v,\mathcal L v\rangle$ とし、平均ゼロ上の双対ノルムを $\|\cdot\|_*$ と書く。$\mathcal L\ge1$ なので $\|\cdot\|_*\le\|\cdot\|_2$。[混合項の評価](../../ratio_swell/global/hessian.md) および [基準の作用素比較](../../ratio_reef/comparison/method.md) により
$$
 \|\widetilde U\|_{\mathcal L\to *}\le .715(1+sM)^{3/2}<.8,\qquad
 \|\widetilde U-U\|_{\mathcal L\to *}\le1.12sM.
$$
後者は三因子の変化が $(1+sM)^{3/2}-1$ 以下であることを用いた。$\kappa_i=.135 M^2+.5\mathbf1_{i<.5}$ とおく。$D_i,R_i,c_i,d_i$ は符号を付ける前の $h_i$ に対する量で、$\mathbb E\sigma_i D_i=D$ などが成立する。$V=sM$ として
$$
 |j|\le.532\mathbb E\kappa_i,\qquad
 \|R_2\|_*\le\mathbb E B_i,\quad
 B_i=7.41\kappa_i+\frac{2.92}{1-V}\left((1+V)\,.532\kappa_i+M|c_i|\right).
$$
実際 $1.45+3\cdot1.05+2\cdot.82\cdot1.71<7.41$ で、反射される残りは $P_*[j(1+s h)+c(h-a_h)]/(1+s a_h)$。ここで $|h-a_h|\le M$。

[区間検査](cells.md) により各段差ごとの平均ゼロの試行関数 $w_i$ について
$$
 \|D_i-\mathcal Lw_i\|_2\le\epsilon_i,\quad
 \|w_i\|_{\mathcal L}\le m_i,\quad
 \|R_i-2Uw_i\|_2\le r_i,\quad
 K_{ij}=\langle R_i-Uw_i,w_j\rangle
$$
の包囲を得る。$w_0=\mathbb E\sigma_i w_i$ とおく。$\mathcal L_{h_i}$ の $\mathcal L\to *$ ノルム上界と $|a_{h_i}|$ の上界をそれぞれ
$$
 \eta_i=\begin{cases}1&i<.5,\\ \min(1,1.71(1-i)P_*(i))&i\ge.5,\end{cases}\quad
 A_i=\min(1,(1-i)P_*(i)/1.56)
$$
とする。$i$ は切断座標で、測度の各帯で上界を計算するときは帯の左端を代入する。$i\ge.5$ ならば左右の区間の内部は交わらない。核の対角行和は $(1-i)P_*(i)$ 以下。非対角部は左右を結ぶ二つの互いに転置な積分作用素で、そのノルムは片側の三角形の Hilbert–Schmidt ノルム $(1-i)P_*(i)/\sqrt2$ 以下でよい。

$$
\begin{aligned}
 p_i&=\begin{cases}Mm_i & M\le .6875,\\
 (1.25\eta_i^2+m_i^2/1.25)/2 & M>.6875,\end{cases}
 & e_i&=\frac{\epsilon_i+s p_i}{1-V},\qquad
 g_i=(.5 A_i^2+2|c_i|^2)/2 .
\end{aligned}
$$
実際、$\|\mathcal L_h w_0\|_*$ は $M\mathbb E m_i$ および $\mathbb E\eta_i\mathbb E m_i$ の各々以下なので $\mathbb E p_i$ 以下。よって $\|w-w_0\|_{\mathcal L}\le\mathbb E e_i$。また $|a_h c|\le\mathbb E g_i$。これらの絶対値評価は高次の補正だけに使う。

(1) に $w=w_0+(w-w_0)$ を代入し、(2) と合わせると $q(s)\ge-\mathbb E_{i,j}D_{ij}$ となる。ただし
$$
\begin{aligned}
 D_{ij}={}&-\sigma_i\sigma_j(K_{ij}+c_i d_j)
 +b_i+.135 C_i^+\mathbf1_{\sigma_i=\sigma_j}\\
 &+\frac{s(g_i+.532\kappa_i)|d_j|}{1-V}
 +s B_i m_j+1.12 V m_i m_j\\
 &+(r_i+sB_i+2.24 V m_i)e_j+.8 e_i e_j .
\end{aligned}\tag{3}
$$
特に $K_{ij}$ と $c_i d_j$ は符号を残した。全ての重ね合わせは段差の有界性と上記の積分・ノルムの一様上界により交換できる。

## 4　感度の利得を左右別に配分する

[感度下界の証明](../../ratio_reef/comparison/balanced.md) から $x=|y-u|\le.1$ で
$$
 |S_*(y)|\ge 1.67 x + c x^2-.000023,\qquad
 c=4\ (y<u),\quad c=-5\ (y>u).
$$
$x\ge.1$ では左は $.20$、右は $.10$ 以上である。左の強化は $[t,1160/2048]$ に対し同じ累積和を検査した。

左右の切断を別々に $u$ に近い順に並べ、各側の累積質量を $z$ とする。$u$ での二乗振幅比は $1+s\ell$、そこから外へ累積質量 $z$ だけ進むと $1+s\ell-sz$ となる。二乗比の対数変化が $2\beta|d\log y|$ 以下なので、$v=sz/(1+s\ell)$、$k=1/(2\beta)$ と書けば
$$
 x\ge u[1-(1-v)^k]\quad\text{左},\qquad
 x\ge u[(1-v)^{-k}-1]\quad\text{右}.
$$
密度ゼロの区間があっても成り立つ。$uk>1.45,\ 2.17<k<2.18$。$s\in[h,S]$、$\ell\le p$ とすると二次までの Taylor 不等式より $x/s$ は次以上。
$$
 G_L=\frac{1.45z}{1+Sp}(1-.59Sz),\qquad
 G_R=\frac{1.45z}{1+Sp}\left(1+\frac{1.58hz}{1+S}\right).
$$
$p=1$ を左が多いとき、$p=.5$ を右が多いときに使う。

左右の上端を $c_L=1.75,\ c_R=1.5$ とし、感度のうち $\min(|S_*|/s,c_{\rm side})$ に対応する $J/s$ の部分を評価する。各側の質量 $v_0=\ell,1-\ell$ に対して
$$
 \tfrac12\int_0^{v_0}\min(c_{\rm side},[1.67G+c'G^2-.000023/h]_+)\,dz,
 \qquad c'=4h,\ -5S
$$
以上である。$x\le.1$ で二次式は増加し、外側では $Sc_{\rm side}$ が対応する下界以下である。積分内の式も $0\le z\le1$ で非減少。残りは (3) を対称化した後に各座標について
$$
 \tfrac14[|S_*(i)|/S-c_{\rm side}]_+
$$
ずつ引く。区間ごとの感度下界は [既存の累積和検査](../../ratio_reef/comparison/check.py) の関数 side_weights による。

補正後の最大値を左右の順に $D_{LL},D_{LR},D_{RR}$ と書く。左右の積分下界の和から
$$
 D_{LL}\ell^2+2D_{LR}\ell(1-\ell)+D_{RR}(1-\ell)^2
$$
を引けば $H[\widetilde F]/s^2$ の下界になる。[検査](verify.py) は $\ell$ を2048等分し、各区間を含むよう $M$ を $1/32$ 単位で切り上げる。積分は $1/2048$ 刻みの左端和で、積分上限を下側へ丸める。各 $s$ 区間の検査結果は [記録](results.txt) の通り全て $.008$ より大きい。これにより $H[F]\le0$ の候補を排除できた。
