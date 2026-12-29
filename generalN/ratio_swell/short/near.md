# 指数差を利用した一折れ点近傍の正値性

[English](near.en.md) · **日本語**

この章の一次評価に [左端の積分](../global/gap.md) を加え、さらに [左右の指数差を分ける](sides.md) と許容範囲が広がる。

$b=0.229$ とし、$u=u_*$、$\beta=b_*$ には [臨界候補の包囲](../../ratio_tide/upper/README.md) を使う。$a=0.998$ とし、局所指数 $\alpha$ から
$$
 d_b(t)=\int_t^a|\alpha-b\mathbf1_{r<u}|\frac{dr}{r}
       = b\log(u/t)-\log F(t)+2\log F(u)-\log F(a)
$$
を作る。次のどれか一行を満たせば $H[F]>0.0005$ となる。振幅比、切替回数、区間外の指数には、もとの許容条件以外の制約はない。

|$t$|$d_b(t)$ の上限|感度積分の下界 $J_t$|
|---|---:|---:|
|$2^{-16}$|0.0069|44|
|$2^{-12}$|0.0070|34|
|0.002|0.0061|23|

したがって [連続側からの転送](../../ratio_crest/upper/cutoff.md) で全ての有限サイズでも $H_n>0.0005$。位置は $u_*$ に固定する。[前巻の全位置での判定](../../ratio_tide/branch/distance.md) は位置の選び方が自由な別の条件として残る。

## 1　両端の処理

$d=d_\beta(t)=d_b(t)+(\beta-b)\log(u/t)$ である。まず $x<t$ の指数を $\beta$ に置き換える。これは臨界候補と比較するための操作で、$b$ より大きい指数を用いる。$t=2^{-16}$ は [純べきへの置換](../../ratio_peak/stationary/extend.md) を使える。$t=2^{-12}$ では $F(t)\ge (u/t)^\beta e^{-d}>3.75$ により [先頭区間の評価](../stationary/prefix.md) の $M\ge2$ の場合を使える。$t=0.002$ では $d<0.01$ により [近傍での先頭区間の評価](../global/README.md) を使う。従っていずれも $H$ は増えない。次に $a<x<1$ の指数をゼロにし、末端を1に規格化した形を $G$ とする。[右端の補題](../../ratio_peak/stationary/tail.md) により $H[G]>0.0005$ なら元の形にも同じ下界が通る。

## 2　臨界候補のまわりの残差

$F_*(x)=(u/\min(x,u))^\beta$ と書き、$G$ をさらに定数倍して $\widetilde G=e^g F_*$ と置く。
$$
 g(x)=\int_t^a(\alpha-\beta\mathbf1_{r<u})(\mathbf1_{x<r}-1/2)\frac{dr}{r},
 \qquad |g|\le d/2.
$$
$G$ に戻す際の三次斉次性による係数は $e^{-3d/2}$ 以上である。以下 $d\le0.025$ とする。$P,L,z,\lambda,I,A,C=I/A$ は基準形の量、チルダは $\widetilde G$ の量とする。[基準形のノルムと混合項](../global/hessian.md) によって
$$
 \|z\|_2\le X=1.71,\quad \|\lambda\|_2\le Y=1.96,\quad
 \|P\|_2\le p=2.92,\quad \|P-A\|_2\le V=2.48,\quad
 I<0.832,\quad C<0.532 .
$$
$P$ は凸であるため $L$ の上界には最大行和 $2u^{2\beta}2^{2\beta-1}/(1-2\beta)<2.2$ を使える。従って $E=\sqrt{VX},\,J=Y\sqrt{2.2}$ はそれぞれ主解、随伴解の $L$ エネルギーノルムの上界である。

[端点を消去した恒等式](../../ratio_surf/upper/derivation.md) で、試行関数として基準の真の $z,\lambda$ を用いる。
$$
 \begin{aligned}
 D&=\widetilde Lz-\widetilde P+\widetilde A,\quad w=\widetilde L^{-1}D,\\
 R&=\widetilde L\lambda-
 (\widetilde T+2\widetilde e-\mathcal R\widetilde e-2\widetilde U z-
                 \widetilde C\mathcal R\widetilde P),\\
 H[\widetilde G]&=H_{\widetilde G}[z]+\widetilde C D(1)
 -\langle\lambda,D\rangle+\langle R,w\rangle-\langle w,\widetilde U w\rangle .
 \end{aligned}
$$
ここで $\mathcal R$ は反射。$D,R$ は基準でゼロとなる。$d_0=0.025,\ f(j)=(e^{jd_0}-1)/d_0$ とする。$L$ に関する双対ノルムで
$$
 \begin{aligned}
 \|D\|_{L,*}&\le d D_0,\quad D_0=f(1)(p+E),\\
 \|R\|_{L,*}&\le d R_0,\quad
 R_0=f(1.5)(1.45+3\cdot1.05+2\cdot0.82 X)+Cp f(3.5)+J f(1).
 \end{aligned}
$$
実際、二因子の倍率の変化は $df(1)$、三因子は $df(1.5)$ 以下である。$C\mathcal RP$ は分母の逆数を含め $df(3.5)$ を使う。$W$ の二つの積分は先に共通範囲を消去するから残りの符号は固定され、倍率の差には [混合項](../global/hessian.md) §3 をそのまま使える。$\widetilde L\ge e^{-d}L$ より $\|w\|_L\le e^d dD_0$。最後の二項の絶対値は合わせて
$$
 d^2(e^{d_0}D_0R_0+0.86e^{3.5d_0}D_0^2)
$$
以下となる。ここで $|W|\le0.86P$ は基準形だけに使った。

最初の三項の一次までを除いた余りは絶対値で
$$
 d^2\left[
 2\cdot0.82EX\cdot1.125 e^{1.5d_0}
 +(pY+EJ+2I)e^{d_0}/2+2I f(1) f(2.5)
 \right]
$$
以下である。第一項は $H[F_*]=0$ により、状態固定の三因子の絶対積分が $2\cdot0.82EX$ 以下だからである。第二項は $e^h-1-h$ の二次評価で $D$ と $CD(1)$ を評価したもの。端点については $Z=z-z(1)\ge0,\ \int (\mathcal RP)Z=A-1$ なので、$D(1)$ の二因子の係数の絶対積分は端点自身の1も含め $1+A+(A-1)=2A$ 以下である。最後の項は $(\widetilde C-C)D(1)$ を抑えている。合計の係数は [計算](near.py) により $144.913$ 未満となる。

## 3　指数差が与える下界

$H[F_*]=0$ より定数倍方向の一次項は消える。[一階感度の全域符号](../../ratio_crest/sensitivity/README.md) から一次項は非負の積分になり
$$
 H[\widetilde G]\ge
 \int_t^a |S_*(r)|\,|\alpha-\beta\mathbf1_{r<u}|\frac{dr}{r}
 -145d^2
 \ \ge\ (\beta-b)J_t-145d^2.
$$
$J_t$ には $\int_t^u |S_*|\,dr/r$ の下界を使った。8192分割の [感度密度の既存表](../../ratio_crest/sensitivity/density.csv) を折れ点の左へ累積し、各セルの両端の小さい下界から試行誤差 $0.00003$ を引き、正の部分を $1.324$ で割る。対数幅の下界は $\log(1+1/i)\ge2/(2i+1)$。$t=0.002$ の行は $17/8192$ から先だけで足りる。$t=2^{-16}$ の行には [感度の下界](../global/README.md) $3.6\log(16)$ を加える。表のそれぞれで $e^{-3d/2}((\beta-b)J_t-145d^2)>0.0005$ を確認した。[結果](near.txt)
