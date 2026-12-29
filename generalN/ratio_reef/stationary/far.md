# 遠方の停留点を初期振幅と終端位置の比で排除する

[English](far.en.md) · **日本語**

[主定理](README.md) ・ [近い場合の排除](distance.md) ・ [包絡の検査](far.py) ・ [終端の区間検査](far.cpp) ・ [出力](far.txt)

$b=b_*$、$R=1/1600$ とする。**全ての非定数の一階停留点**について $H$ の符号を問わず
$$
 u=\sup\{x:F(x)>1\},\qquad
 v=\left(\lim_{x\downarrow0} x^b F(x)\right)^{1/b}=R F(R)^{1/b}
$$
と置くと
$$
 \boxed{\quad \frac vu>0.041,\qquad
 \log F(v)\le \int_0^u(b-\alpha(x))\frac{dx}{x}
 = b\log(u/v)<0.7335 .\quad}
$$
この $u$ は最後に振幅1に達する位置である。上の $v$ は原点の純べきの係数から求めており、折れ点が有限個という仮定はない。実際 [前巻の初期区間](../../ratio_swell/stationary/window.md) により $F=(v/x)^b$ が $(0,R)$ で成り立つ。$R\le v\le u$ であり、指数不足の積分の等式は $(R,u)$ 上で直接積分して得る。$\log F(v)$ の上界は $\alpha\le b$ による。さらに §§3–4 で $v/u>0.045$ と $b\log(u/v)<0.71212$ まで強める。

[中央だけを測る距離](distance.md) の $m$ は、全域での比較形 $F_v$ との対数振幅差の振れ幅 $\log F(v)$ 以下である。従って候補以外に非定数停留点があれば、$0.00002<m<0.7335$ が必要になる。この間の全排除までは得られていない。

## 1　四次モーメントの上界

$s=0.46$、$\rho=R/u,\ t=v/u$ とする。$z=x/u$ に対し $P=F^2$ は
$$
 P(uz)\le \Phi_{t,\rho}(z)=
 \begin{cases}
 (t/z)^s &0<z\le \rho,\\
 \min((t/\rho)^s,z^{-s})&\rho<z\le1.
 \end{cases}
$$
最初は純べき、後は $F(uz)\le F(R)$ と $F(uz)\le z^{-b}$ を使う。右辺は $t$ について非減少、$\rho$ について非増加である。実際 $\Phi_{t,\rho}(z)=\min\{z^{-s},(t/\min(z,\rho))^s\}$ である。

$t\le\theta,\ u\le U$ と仮定し、$D=1600U\theta,\ M=D^s>4$ とする。$\Phi_{\theta,R/U}$ は初期の純べき、長さ $(1-\theta)/D$ の高さ $M$ の平坦部、最後の純べき $z^{-s}$ からなる。$V_4=\int_0^1(P-4)_+^2$ と置き、この包絡を積分すると
$$
 \begin{aligned}
 V_4/u\le E(\theta,U)
 &=16\cdot4^{-1/s}\left(\frac1{1-2s}-\frac2{1-s}+1\right)\\
 &\quad-\frac{1-\theta}{D}
 \left[M^2\left(\frac1{1-2s}-1\right)
       -8M\left(\frac1{1-s}-1\right)\right].
 \end{aligned}
$$
第一項は $z^{-s}$ だけで積分した値である。$z<1/D$ では $M>4$ なので正部分を外せる。この区間の純べき積分のうち、初期側の長さを $\theta$ 倍に縮め、残りを定数 $M$ で置き換えた差が第二項になる。

$E(0.031,1)<0.346$ なので、既知の [必要条件](../../ratio_swell/stationary/moments.md) $V_4>0.35u$ だけでも $t>0.031$ が従う。同じく $E(0.041,1/2)<0.349$ だから $u\le1/2$ では $t>0.041$ が従う。

## 2　終端位置が右半分にある場合

前巻の [終端の計算](../../ratio_swell/stationary/terminal.md) と [非有界な形のモーメントの証明](../../ratio_swell/stationary/moments.md) をそのまま使う。記号 $B_4,N_{36}$ も同じとし、$k=\int(P-1)$ とする。$N_{36}>0$ で
$$
 \frac{2S_F(u)}{uN_{36}}+\frac{V_4}{u}\ge\frac{2B_4}{N_{36}} .
$$
$u=1$ では左極限を取る。停留条件から $S_F(u)\le0$ なので、もし $t\le0.041$ なら
$$
 \frac{2B_4}{N_{36}}\le \frac{V_4}{u}\le E(0.041,U)\qquad(u\le U).
$$
[追加検査](far.cpp) は $u\in[i/128,(i+1)/128],\ i=64,\ldots,127$ の各区間で $U=(i+1)/128$ に固定する。[既存の検査](../../ratio_swell/stationary/check.cpp) の関数 lower を mode 4 で呼ぶと $2B_4/N_{36}-0.35$ の下界が得られる。そこで $0.35$ を戻し、$E(0.041,U)$ の上界を引く。変数は $u$ と $f=k/(u\cdot23/27)\in[0,1]$ で、余裕が足りない区間は二分する。元の分割の係数と640個の振幅区間を保ったまま、合計3,323箱で差の下界は $3.84\cdot10^{-6}$ を超えた。よって上の不等式は成立しない。これで全域の $v/u>0.041$ を得る。

最後に $b<0.229635$ と $0.229635\log(1/0.041)<0.7335$ を使う。検査は [前巻の演算条件](../../ratio_swell/stationary/README.md) と同じである。リポジトリ直下から再検査する。

~~~powershell
python -B generalN/ratio_reef/stationary/far.py
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_reef/stationary/far.cpp /Fe:reef-far.exe
.\reef-far.exe
~~~

前巻の C++ をインクルードして旧 main 関数を previous_main に改名する。MSVC ではこの旧関数の末尾に明示的な return がないため C4715 の警告が出る。追加検査から旧関数を呼び出す箇所はない。

## 3　振幅比の必要条件から原点の区間を再び延長する

ここまでで $v/u>0.041$ が得られた。これを [前巻の短距離の式](../../ratio_swell/stationary/window.md) (1) に入れると、**全ての非定数停留点で最初の純べき区間は $1/1024$ を超える**。原点側が初めて終わる位置を $y$ とし、$y\le R'=1/1024$ と仮定する。$M=F(y),\ X=1/M,\ \beta=0.229634$ と置く。$v=yM^{1/b}$ であるから $0\le x\le X$ なら
$$
 u\le\min\big(1,R'/(0.041\, x^{1/\beta})\big)=u_+ .
$$
さらに $y\le t\le u$ では $F(t)\le\min(M,(u/t)^{0.23})$。前巻の $k=\int(F^2-1)$ には、$(0,y)$ での二乗積分を $p$ で上から抑え、残りの上界を $(0,u)$ に延ばして
$$
 p=\min(0.044,R'/(0.54x^2)),\qquad
 k\le\min\left(0.852,\frac{23}{27}u_+(1-x^{54/23})+p\right)
$$
を使える。$x=0$ では分母に $x$ を含む候補を省く。

[検査](extend.py) では $X\in[x,x+1/5000]$ で全範囲を覆い、前巻の式 (1) に $\beta$ と上の $p,k$ の上界を用いる。$e=0.02449,\ j=139/32$ を使えること、前巻の単調性条件も検査した。全5,000区間で $S_F(y)/(yM^4)<-0.032$ となり、停留条件からさらに純べき区間が延びる。よって $y\le R'$ ではあり得ない。

## 4　四次モーメントに再適用する

いまや $R'=1/1024$ と取れる。§1 の包絡で $s=79/172>2b_*$、$D=1024U\theta$、$\theta=0.045$ とする。$U=1/2$ で $M>4$ かつ $E(0.045,1/2)<0.340$。従って $u\le1/2$ の範囲は既存の $V_4>0.35u$ から除ける。$u\ge1/2$ は §2 で **終端の下界を与える旧定数を全て保持し**、包絡の上界だけを更新する。[同じ検査](far.cpp) の二巡目では1,874箱で差の下界が $3.19\cdot10^{-6}$ を超えた。以上より

$$
 \boxed{v/u>0.045,\qquad b\log(u/v)<0.71212}
$$

となる。最後の定数は $0.229635\log(1/0.045)$ の上界である。既存の $R$ と $R'$ の間でも純べきになったため、[距離の定理](distance.md) の $v$ を計算する際に $R$ は $R'$ に置き換えられる。どちらで計算しても同じ値となり、最小の振れ幅も変わらない。

~~~powershell
python -B generalN/ratio_reef/stationary/extend.py
~~~
