# 一折れ点の一階停留条件を全域で決める

[English](README.en.md) · **日本語**

[計算の誤差](bounds.md) ・ [位置区間への補間](interpolation.md) ・ [検算](check.py)

$b=b_*$、$F_u(x)=(u/\min(x,u))^b$、$h(u)=H[F_u]$ とする。$u=0$ では定数形を取る。臨界位置 $u_*$ と指数は [既存の区間](../../ratio_tide/upper/README.md) で囲われた真の値を使う。

$$
 \boxed{\quad h'(u)<0\quad(0<u<u_*),\qquad
 h'(u_*)=0,\qquad h'(u)>0\quad(u_*<u<1).\quad}
$$

これは [前巻の局所的な微分符号](../../ratio_swell/branch/README.md) を **全位置** に広げる。既知の一意な大域最小性に加えて、正の値にある停留点も排除できる。証明は以下の解析的な評価と、有限和と誤差を用いる計算機援用証明を組み合わせる。

**一般形に対する帰結。** [感度](../../ratio_wave/variation/README.md) を $S_F(t)=DH_F[\mathbf1_{x<t}]$ とする。$u h'(u)=b S_{F_u}(u)$ なので、折れ点が内点にあるとき、一階停留条件を満たすには $u=u_*$ が必要である。実際、感度の連続性から左右の符号が変わる位置でゼロになる。$u_*$ では [既知の感度の符号](../../ratio_crest/sensitivity/README.md) により条件が成立する。$u=1$ では [一折れ点の非負性](../../ratio_tide/global/README.md) と [末端の正符号](../../ratio_peak/stationary/tail.md) により停留しない。

さらに任意の非定数停留点は [原点から純べきで始まる](../../ratio_swell/stationary/window.md)。したがって候補以外の非定数停留点が存在すれば、局所指数 $\alpha$ は $0,b$ の間の値を正測度で取るか、一度 $0$ になった後で $b$ に戻る必要がある。中間値を許す場合や複数回の切替がある場合はこの定理の対象外である。

[一般形への適用](distance.md) では、$R=1/1600,\ a_0=0.998$ とし、候補以外の非定数停留点について
$$
 \min_{0<r\le1}\operatorname{osc}_{[R,a_0]}\log(F/F_r)>0.00002
$$
を示した。全ての一折れ点との中央部分の距離に共通の下界である。また [遠方の場合](far.md) では、$u=\sup\{x:F(x)>1\},\ v=R F(R)^{1/b}$ と置くと、全ての非定数停留点で $v/u>0.045$、$\log F(v)\le b\log(u/v)<0.71212$ を得た。

## 1　小さい位置の直接不等式

$0<u\le1/100$ とする。$P=F_u^2,\ A=\int P=1+k,\ C=\int(F_u-1),\ J=\int xP(x)dx$ とおく。$F=F_u$、$s=2b$、$p_i=\int_0^u F^i=u/(1-ib)$ とすると
$$
 0.84u<k<0.852u,\qquad C<0.3u,\qquad
 2J=1+\frac{s}{2-s}u^2<1.00004,\qquad B\le A/2<0.505 .
$$
以下の記号は [主解の単調性と変分](../../ratio_swell/stationary/terminal.md) に合わせる。$z$ は主解、$w$ は $F\exp(\theta \mathbf1_{x<u})$ による主解の微分。$Z=z-z(1),\ V=w-w(1)$ を用い、$L_p$ は核 $p(d)=\mathbf1_{d>u}$ のラプラシアンとする。
$$
 Lw=2(\mathbf1_{x<u}-u+L_pz).
$$
$z,w$ は平均ゼロで非増加である。$\int Z=-z(1)\le k$。$\ell=\int V=-w(1)$ を抑える。反射を $R$ とすると端点の式は
$$
 A w(1)=\langle RP,w\rangle+2[(1-u)z(1)-\langle Rp,z\rangle-u] .
$$
$\langle RP,w\rangle\ge-k\ell$、$\langle Rp,z\rangle=-\int_{1-u}^1 z\le uk$ より
$$
 \ell\le 2(u+k)<3.704u.
$$

非負非増加な $j$ に対し $\langle j,w\rangle\le\langle j,Lw\rangle$、$\int j Z\le\int j(P-1)$ が成り立つ。核が1以上で、両者の差が同符号であることによる。$L_p z(x)\le Z(x)$ なので $j=F-1$ で
$$
 \int(F-1)V\le (2+\ell)C+2\int(F-1)(P-1)
 \le (2+\ell)C+2(p_3-p_2-p_1+u)<2.81u.
$$
ここで $p_3<3.226u,\ p_2>1.84u,\ p_1>1.29u$。従って $e\le JF,\ -e\le B$ と $T$ の非減少性から
$$
 \langle 2e-Re,w\rangle\le 2J(\ell+2.81u)+B\ell<8.4u,\qquad
 \langle T,V\rangle\le I\ell<2.27u .
$$

ここで [行の比較](../../ratio_crest/caprow/README.md) $I\le0.605A$ と $A<1.009$ を用いた。

**主要な負の項。** $D=1+2k<1.018$ とすれば $m_L\le D$。$x<u<y\le1-u$ で
$$
 z(x)-z(y)\ge (P(x)-1)/D,\qquad
 w(x)-w(y)\ge\frac2D\left(1+\frac{1-2u}{D}(P(x)-1)\right).
$$
実際、$-dz\ge(-dP)/D$。また $0<x<u$ で $(L_p z)(x)=\int_{x+u}^1(z(x)-z(y))dy$ の減少分は $(1-2u)(-dz)$ 以上である。残りの位置でも非増加であることと、$-d(Lw)$ の $u$ での跳びによる質量2を使った。非有界な場合も $P$ を切断して単調性を適用し、$L^2$ で極限を取ればよい。

同じ領域で $W(x,y)\ge1-x-y$ である。原始関数の差の残る積分で全ての $F$ を1に下げればよい。この下界の $u\le y\le1-u$ の積分は $(1-2u)^2/2$ 以上である。一方、負の領域には [行の評価](../../ratio_swell/stationary/origin.md) $1.18x$ を使うと損失は $1.18\int x ZV\le1.18k\ell$ 以下。よって
$$
 \begin{aligned}
 2Q(z,w)&\ge\frac{2(1-2u)^2}{D^2}\left[k+\frac{1-2u}D(p_4-2p_2+u)\right]-2.36k\ell\\
 &>(18.59-0.08)u .
 \end{aligned}
$$
最終行では $p_4>u/0.0816,\ p_2<u/0.54$ を用いた。

**重みだけの微分。** $\dot B=p_1<1.3u$。$\langle\dot T,Z\rangle$ を三つの積の位置で分ける。$d=1-x<u$ の項は $G\le1.3,\ Z(x)\le k/(1-u)$ から $1.32kp_1$ 以下。$G$ 内の $t<u$ の項では $(2t+d)F(t+d)\le1+u^{1-b}$、$t+d<u$ の項では $2u^{1-b}$ を使う。$\int RF Z\le1.3 k$ より合計は
$$
 \langle\dot T,Z\rangle
 \le[1.32+1.3(1+3u^{0.77})]kp_1<0.031u .
$$
$W$ の負の側は共通範囲を消し、その絶対値の3倍まで増やせるので $-\dot Q(z,z)\le3\cdot1.18\int xZ^2\le1.77k^2<0.013u$。

[直接微分の三方向](../../ratio_swell/stationary/prefix.md) §3 と同じく $x<y,\ d=y-x$ とし、解の差を $2Z(x)+Z(1-y)$ で上げる。$x<u$ の項は $dF(d)\le yF(y)$ と $dF(d)F(y)\le1$ を使う。$y<u$ の項は $Z(1-y)\le k/(1-u)$、$dF(d)\le u^{0.77}$ を使う。$d<u$ の項は $\|P\|_2\le3.54,\ \|Z\|_2\le2.5$ を使う。この順で
$$
 \langle 2\dot e-R\dot e,z\rangle\le
 2J(p_3-p_1)+kp_1+u^{0.77}p_1(2p_3+1.02kp_1)+26.6u p_1 < 2.31u .
$$
ゆえに
$$
 S_{F_u}(u)<(1.3+0.031+2.31+0.013+8.4+2.27-18.59+0.08)u<-4u .
$$

## 2　中央と右端

[前巻](../../ratio_swell/branch/README.md) により $0.626697\le u\le0.705697,\ u\ne u_*$ なら $h'(u)/(u-u_*)>0.17$。$0.998\le u<1$ では $h(u)\ge0$ と末端の感度の定理により $S_{F_u}(u)>2/385$。

残る二つの区間 $[0.01,0.626697]$ と $[0.705697,0.998]$ では、位置を動かす一次変分を直接評価する。[主解と応答の誤差](bounds.md) と [区間の覆い方](interpolation.md) を参照。
