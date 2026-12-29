# 一折れ点との振れ幅を終端感度で制限する

[English](depth.en.md) · **日本語**

[前提と記号](README.md) ・ [検査](depth.cpp) ・ [出力](depth.txt)

$b=b_*$ とする。非定数停留点は $H$ の符号によらず
$$
 \boxed{d:=\log F(v)<0.39}
$$
を満たす。ここで $v=(\lim_{x\downarrow0}x^bF(x))^{1/b}$ である。$F_v(x)=\max(1,(v/x)^b)$ との対数振幅比の振れ幅は $d$ に等しい。実際、比の対数は原点側で0から非減少、$v$ からは非増加で、終点で再び0である。従って [中央だけで最小化した振れ幅](../../ratio_reef/stationary/distance.md) もこの上界に従う。

## 1　高さが大きいときに必ず残る分布

背理法で $d\ge0.39$ とする。[前提](README.md) §6 と同じ $s=0.46,\ r=1-s,\ p=1-s/2,\ K=s/r,\ s_*=2b,\ K_*=s_* /(1-s_*),\ t=v/u,\ \kappa=k/u$ を使う。定数を
$$
 \theta=0.184,\quad J=5.44,\quad L=(189/128)^2,\quad K_-=45/53
$$
とする。$e^{d/b}\ge e^{39/23}>J,\ e^{2d}\ge e^{0.78}>L,\ \theta J>1$ は正の指数級数の16次までで検査する。$F(v)\le (u/v)^b$ から $1/8<t<\theta$。また $F(a)\ge F(v)$ より $v=aF(a)^{1/b}>J/100$ なので、$u$ の各区画の右端を $U$ としたとき $D=100\theta U<J$ ならその区画は除ける。

以下 $X_+=D^s,\ \tau_l=l^{-r/s},\ \tau_+=X_+^{-r/s}$。前と同じく $\sigma(l)=|\{P>l\}|$ は
$$
 \sigma(l)/u=t l^{-1/s_*}+\eta(l),\qquad l^{1/s}\eta(l)\ \text{非負非増加},\qquad
 \eta(l)=0\quad(l>X_+).
$$
$v\le x\le u$ で $F(x)\ge e^d(v/x)^b$ なので、$1<l<L$ なら $\sigma(l)\ge vJ l^{-1/s_*}$。従って
$$
 \eta(l)\ge t(J-1)l^{-1/s_*}\mathbf1_{l<L},\qquad
 \kappa\ge t M_0,\qquad M_0=K_-+0.986(J-1)K(1-\tau_L).
$$
これは $K_*\ge K_-$ と、$1\le l\le36$ での $l^{1/s-1/s_*}>0.986$ による。以後 $t_0=\min(\theta,\kappa/M_0)$ とする。

## 2　分布の比較を三箇所で使う

第一に $q(l)=\int_l^\infty\sigma$ に対して
$$
 q(l)\le q_+(l):=\min\left(k\tau_l,\ u\left[Kt_0\tau_l+
 (\kappa-t_0K_-)\frac{(\tau_l-\tau_+)_+}{1-\tau_+}\right]\right).
$$
実際、$\eta$ の総量は $\kappa-tK_*$ で、$[1,X_+]$ 上での末尾の割合は $l^{-1/s}$ の末尾の割合以下である。角括弧内は $t_0$ に対して非減少なので、$t$ の代わりに $t_0$ を使える。[終端の式](../../ratio_swell/stationary/terminal.md) (9)–(10) で $d_l=A-q_+(l)$ とする。$t_l$ は [前の下界](README.md) §6 の $\theta$ を $t_0$ に替えたものとする。$x=\sigma(l)$ では $\int_0^x(P-1)=q(l)+x(l-1)$ なので行和の上界 $m_l$ にさらに $A+q_+(l)+t_l(l-1)$ との小さい方を使う。

第二に $C=\int(F-1)$ と置く。本節以降の $C$ は終端の証明の意味で用いる。同様の比較で
$$
 C/u\ge X:=\max\left(\frac{\kappa}{K}\frac{1-p}{p},\,
 t_0\frac{45}{151}+(\kappa-t_0K)
 \frac{(1-p)(1-D^{-p})}{p K(1-\tau_+)}\right).
$$
実際、$\sigma/u$ に $1/(2\sqrt l)$ を掛けて積分する。純べき側では $b/(1-b)\ge45/151$、残りには右端を $X_+$ で切った分布の平均を使う。切った平均は切らない平均以上なので第2候補は $t_0$ について非増加である。

第三に $1<l\le\infty$ に対して
$$
 \int_1^l\sigma(y)^2dy\ \ge\,
 R_l\left(\int_1^l\sigma(y)dy\right)^2,\qquad
 R_l=\frac{s}{2-s}\frac{1-\tau_l^2/l}{K^2(1-\tau_l)^2}.
$$
総量が一致するように $c$ を取ると、$\sigma(y)-c y^{-1/s}$ は正から負へ高々一度しか符号を変えず、両者の和は非増加である。従って平方差を積分すると非負になる。$R_l$ は $w(y)=y^{-1/s}$ の二乗積分を積分の二乗で割ったものなので、微分の符号は $w(l)\int_1^l w-2\int_1^l w^2\le0$ で決まる。各セルでは右端の $R_l$ を使う。

## 3　正の積分の下界

[終端の証明](../../ratio_swell/stationary/terminal.md) (6) の $\dot\Omega(x)$ について、$z<x<y<u$ では $2E(z,y)$ の三つの因子が全て微分に寄与する。そこで使った $F(y)F(y-z)\ge1$ を $F(y)F(y-z)\ge P(y)$ に強める。$F(z)$ と $y-z$ がともに $z$ について非増加なので、追加分の下界は
$$
 3x\overline F_x\int_x^u(2y-x)(P(y)-1)dy
 =3x\overline F_x\int_1^l \sigma(w)(\sigma(w)-x)dw,\qquad x=\sigma(l).
$$
よって (9) の一次式 $G_l(Y)$ に $g_lY/m_l$ を追加できる。ただし
$$
 M_l=(k-q_+(l))_+,\qquad g_l=3M_l(R_l M_l-t_l)_+ .
$$
$l=1$ に接する最初のセルでは追加分を使わない。$Y$ についての導関数にも $g_l/m_l$ を加える。

また $u\ge1/2$ では $\dot T(x)\ge T(x)\ge x$。$x\le u$ なら $G(1-x,x)$ の積分変数が $u$ 以下であり、$x>u$ なら $1-x<u$ である。$D_*=1+2k$ として、$-dz\ge-dP/D_*$ と §2 から
$$
 \frac1u\int \dot T Z\ge\frac{\int_1^\infty\sigma(l)^2dl}{2uD_*}
 \ge \frac{u(\kappa/K)^2s}{2(2-s)D_*}.
$$

最後に $g=F-1$、$B_0$ を $\int_{1-u}^1g/u$ の下界とする。$u<1/2$ では $B_0=0$、$u\ge1/2$ では $y=(1-u)/u$ として
$$
 B_0=\left(X+y-y^p/p+\mathbf1_{y\ge1/D}(1-\theta)(1-p)D^{-p}/p\right)_+
$$
を使える。実際、$[0,1-u]$ 上の $g$ の積分を純べきで上げるとき、$y\ge1/D$ なら水準 $l\ge X_+$ の全ての寄与が入る。この部分では $\sigma(l)/u\le\theta l^{-1/s}$ だから、純べき上界から表示の補正量の $u$ 倍を引ける。検査では $y-y^p/p$ を各区画での $y$ の上端で評価し、補正は $y$ の下端が $1/D$ より大きい場合だけ加える。

$T$ の三つの因子で $g$ について一次まで残す。$F(z)$ からの項の重みは $(u-z)(1-u/2+3z/2)$ である。これの $[0,x]$ での平均は全ての $x\le u$ で $u/2$ 以上になる。実際、平均は $x$ の凹二次式であり、両端で $u(1-u/2),u/2$ である。よってこの項は $uC/2$ 以上。残る二因子からの一次項は $y\in[1-u,1]$ での重み
$$
 1-y+\int_{1-u}^y(2y-z)dz\ \ge\ W_0:=1+(1-u)^2/2-(3-2u)^2/6
$$
を持つ。従って $\int_0^u T\ge u^2/2+uC/2+uB_0(W_0)_+$。[終端の証明](../../ratio_swell/stationary/terminal.md) (8) で $B_{\rm extra}=B_0$、分子の $(1-u/2)uX$ の代わりに $uX+2B_0(W_0)_+$ とする。

## 4　水準ごとの積分の下界と区間検査

積分の分割と $w_i,y_i,H_0,N_{\mathrm{int}},N_{36}$ は [前の終端検査](README.md) §6 の定義を使う。$y_i$ の計算には §§2–3 の強化を含める。$q_+$ は各セルの左端で評価し、$R_l$ は右端で評価する。$36$ より上での負の項には従来の $N_{36}$ が引き続き上界になる。

大きい水準での積分には $45/98\le s_*<79/172$ を使い分ける。$l\ge36$ では $t_l\le0.001u,\ m_l\le A+0.01$ なので (9) から
$$
 G_l(\sqrt l)\ge c_0\sqrt l,\qquad c_0=0.999(1+2u^2)/(A+0.01).
$$
$Y_l$ の負の項には $N_{\mathrm{int}}+(l-36)N_{36}$ が絶対値の上界である。従って $\int_1^\infty l^{-1/s_*}Y_l\,dl$ の下界は
$$
 \begin{aligned}
 T_*={}&\sum_i w_i\big(y_i-0.014(y_i)_+\big)
 +\frac{90}{61}36^{-61/90}c_0\\
 &-\frac{79}{93}36^{-93/79}N_{\mathrm{int}}
 -\left(\frac{79}{14}-\frac{79}{93}\right)36^{-14/79}N_{36}.
 \end{aligned}
$$
最初の和のうちセルの右端が $L$ 以下の部分和を $T_L$ とする。$L$ はセル端点なので $\int_1^L l^{-1/s_*}Y_l\,dl\ge T_L$ である。

$H_1=\min(0,\min_{l_i<X_+}y_i)$ と置く。次の二つはともに $\int_1^\infty (\sigma(l)/u)Y_l\,dl$ の下界である。
$$
 \begin{aligned}
 &\kappa H_0+t_0\min(0,T_*-K_- H_0),\\
 &\kappa H_1+t_0\min(0,T_*+(J-1)T_L-M_0 H_1).
 \end{aligned}
$$
第1式は $\eta$ に対して従来のように前方の平均の最小値を使った。第2式は $\eta$ から §1 の下界を引き、残りの総量が $\kappa-tM_0$ 以下であることと各セルでの最小値を使った。この残りには単調性を仮定していない。二つの下界の大きい方を使う。

[検査](depth.cpp) は $u$ を128等分し、$\kappa/K$ に
$$
  M_0/(8K)\le\kappa/K\le1-(1-\theta)\tau_+
$$
を課して再帰的に二分する。全3,476箱で $S(u)/u>0.0000729$ となり、停留条件に反する。非有界形や $u=1$ の扱いは [前の終端検査](README.md) §6 のままである。特に終端を $\xi$ 倍に縮める近似では $v$ も $\xi$ 倍になり $F(v)$ は不変である。

これで $d\ge0.39$ を排除した。この計算だけでは $d<0.39$ の中の別の停留点は排除できない。

リポジトリ直下から [同じ演算条件](README.md) で検査する。

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/far/depth.cpp /Fe:current-depth.exe
.\current-depth.exe
~~~
