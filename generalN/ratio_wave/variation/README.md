# 一折れ点の最小点と一般結合への変分

[English](README.en.md) · **日本語**

$$
 F(x)=\min(x,u)^{-b},\qquad H(\beta(u),u)=0,\qquad
 u_0=0.6661973,\quad J=[0.666179,0.666216].
$$

ここで $\beta(u)$ は [前巻で存在を示した連続極限の零点](../../ratio_break/variation/branch.md) の近傍の枝である。悪さは臨界指数の小ささで測る。**ちょうど $0.6661973$ は最悪ではない。** 一折れ点の範囲でも、少し左に動かすと悪くなる。

| 証明できた量 | 厳密な範囲 |
|---|---|
| $J$ 上の曲率 | $0.0029<\beta''(u)<0.012$ |
| $J$ 上での唯一の最小点 $u_*$ | $0.6661972915<u_*<0.666197292$ |
| $\beta(u_0)-\beta(u_*)$ | $(2.17\cdot10^{-19},2.44\cdot10^{-19})$ |
| 一般結合の $b_{\rm sup}$ | $b_{\rm sup}<0.229634852894990941689$ |

[凸性・零点移動・有限格子の証明](convexity.md) と [定数の検算](convexity.py) を参照。$u_-=0.6661972915,\ u_+=0.666197292$ と書く。上限の反例は $b_*=0.229634852894990941689$ として

$$
 \boxed{m\ge2^{2048},\qquad f(j)=\min(j,u_+m)^{-b_*},\qquad c_{m+1}[f]<0 .}
$$

**未解決の点。** $J$ の外を含む一折れ点全体、さらに一般結合全体に対し、最適化後の $u_*$ が最悪かどうかは未確定である。以下で与える二折れ点の改善は $u_0$ と比較した結果である。

## 1　折れ点を二つにしても $u_0$ より悪くできる

まず $b_c=\beta(u_0)$ に固定する。$C=F(1)$、$H/C^3$ の局所減衰率に対する一階変分を $S_F(r)$ とする。定義と導出は §2 にある。[折れ点移動の微分](../../ratio_break/variation/README.md) と $H(b_c,u_0)=0$ から

$$
 S_F(u_0)=\frac{3H+(u_0/b_c)H_u}{C^3}
         =\frac{u_0H_u(b_c,u_0)}{b_c C^3}>0.
 \tag{1}
$$

最後は [中央の微分と零点への移動](convexity.md) §4 の厳密な正符号である。連続性により、ある $\epsilon>0$ について $(u_0-\epsilon,u_0)$ 全体で $S_F>0$。局所減衰率を

$$
 \alpha_{b,t}(x)=
 \begin{cases}
 b&0<x<u_0-\epsilon,\\
 b-t&u_0-\epsilon<x<u_0,\\
 0&u_0<x
 \end{cases}
 \qquad
 F_{b,t}(x)=\exp\!\left(\int_x^1 \alpha_{b,t}(r)\frac{dr}{r}\right)
$$

とする。$t=0$ では $F_{b,0}(x)=\min(x,u_0)^{-b}/u_0^{-b}$。この定数倍は $S_F$ を変えない。$b=b_c$ での $t=0$ における $H(F_{b_c,t})$ の導関数は $-\int_{u_0-\epsilon}^{u_0}S_F(r)\,dr/r<0$。従って十分小さな $t>0$ で $H<0$ となる。$t$ を固定して $b$ を少し下げても、$b<1/4$ で $F^2$ は $L^2$ で連続、$L$ は作用素ノルムで連続である。端点と三重積の積分も連続なので、ある $t<b<b_c$ で $H(F_{b,t})<0$ を得る。

$0\le\alpha_{b,t}\le b$ かつ $\alpha_{b,t}$ が非増加なので $(\log F_{b,t})'=-\alpha_{b,t}/x$ は非減少である。従って標本 $f(j)=F_{b,t}(j/m)/F_{b,t}(1/m)$ は局所減衰率の制約を満たし、正・非増加・対数凸・凸である。$1\le F_{b,t}\le x^{-b}$、$\int F_{b,t}^2\le1/(1-2b)<2$、$x F_{b,t}$ が非減少なので、[格子への転送](../../ratio_threshold/upper/README.md) §3.3 により十分大きな $m$ で負の有限例も存在する。この二折れ点に関する主張は存在証明であり、冒頭の具体的な上限には一折れ点の反例を用いた。

## 2　一般変分を一つの随伴方程式へ帰着する

ここから $F(x)=\min(x,u)^{-b}$、$C=F(1)$ とする。$P=F^2,\ A=\int P,\ s=2b,\ a=1-s,\ q=1-b$。$\int$ は区間 $(0,1)$ での積分、$\int_\triangle$ は $0<x<y<1$ 上の積分を表す。$d=|y-x|,\ \Delta z=z(x)-z(y),\ Rz(x)=z(1-x)$ とする。[元の定義](../../general_coupling/extremal/README.md) を次の形で使う。

$$
\begin{aligned}
 (Lz)(x)&=\int P(d)\Delta z\,dy=P(x)-A,\qquad \int z=0,\\
 A z_1&=P(1)-A+\int P(1-x)z(x)\,dx,\\
 G(d,p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\qquad T(x)=F(1-x)G(1-x,x),\\
 I&=\int T,\quad B=\frac C2\int F(x)F(1-x)\,dx,\\
 E(x,y)&=d F(d)F(x)F(y),\quad W(x,y)=F(d)[G(d,1-y)-G(d,x)]\quad(x<y),\\
 H&=B+\int T(z-z_1)+\int_\triangle E\,\Delta(2z-Rz)-\int_\triangle W(\Delta z)^2 .
\end{aligned}
$$

$W$ は対称に延長する。
$e(x)=F(x)\int(y-x)F(d)F(y)\,dy$、
$U_W(z)(x)=\int W(x,y)\Delta z\,dy$ とおく。
随伴解 $\lambda$ は

$$
 L\lambda=T+2e-Re-2U_W(z)-\frac IA RP,\qquad\int\lambda=0 .
$$

右辺の平均はゼロである。$T,e,P$ は $L^2$ に属し、$|W|\lesssim d^{-b}$ の行積分は一様有界なので $U_W$ は $L^2$ 上で有界。$L$ は平均ゼロ空間で自己共役かつ $L\ge 1$ だから $\lambda$ が一意に定まる。

$F\mapsto Fe^{th}$ の微分を $D H[h]$ と書く。$h$ は有界で $h(1)$ も指定する。$H_{\rm dir}[h]$ は $z,z_1$ を固定して $B,T,E,W$ だけを微分した項の和とする。各三重積に三つの引数での $h$ の和を掛ければよい。すると

$$
\begin{aligned}
 DH[h]={}&H_{\rm dir}[h]+2\int Ph\lambda
 -2\int_\triangle P(d)h(d)\Delta z\,\Delta\lambda\\
 &-\frac{2I}A\left[P(1)h(1)+\int P(x)h(x)(z(1-x)-1-z_1)\,dx\right].
\end{aligned}
\tag{2}
$$

実際、$z_1$ の式を微分すると $z$ の微分に掛かる項が $A^{-1}\int (RP) Dz[h]$ となり、これ以外の端点項が (2) の二行目になる。従って $Dz[h]$ に掛かる係数は $L\lambda$。自己共役性から $\langle\lambda,L Dz[h]\rangle$ に移して $Lz=P-A$ を微分すれば一行目を得る。

正規化した量 $\mathcal H=H/C^3$ を用いる。$0<r<1$ で

$$
 S_F(r)=\frac{DH[\mathbf 1_{x<r}]}{C^3}
       =\frac{3H-DH[\mathbf 1_{x>r}]}{C^3},\qquad
 \delta\mathcal H=\int_0^1 S_F(r)\,\delta\alpha(r)\,\frac{dr}{r}.
\tag{3}
$$

ここで $\log(F(x)/C)=\int_x^1\alpha(r)\,dr/r$。二つの表示の一致は三次斉次性による。変分は原点から離れた台をもつ有界関数でよく、(2) から積分順序の交換と $S_F$ の連続性が分かる。[一階必要条件](../../ratio_break/variation/README.md) は $\alpha=b$ の領域で $S_F\le0$、$\alpha=0$ の領域で $S_F\ge0$ である。特に一折れ点で局所最小なら $S_F(u)=0$ が必要になる。

## 3　両端の符号は解析的に決まる

$u=u_0$ とし、指数は $\beta(u_0)$ または前巻の $b_0=0.229634852896$ とする。すると

$$
 \boxed{\displaystyle
 S_F(r)\sim-\frac{4I}{A^2 C^3(1-2s)}r^{1-2s}\quad(r\downarrow0),\qquad
 S_F(1-)=\frac{3H-B+2IC^2/A}{C^3}>0.}
$$

**左端。** $m(x)=\int P(d)\,dy$ とおく。$P\in L^2$ なので $\int P(d)z(y)\,dy$ と $\int P(d)\lambda(y)\,dy$ は Cauchy–Schwarz により一様有界。$m(x)-A=x^a/a-C^2x$ が原点近傍で成り立ち $a>s$ なので、$z=x^{-s}/A+O(1)$。原点から離れた場所では $z$ は有界である。$\int W(x,y)\,dy\to I$ は $W(0,y)=T(1-y)$ と $|W|\lesssim d^{-b}$ から従う。実際、対角線近傍の行積分は一様に小さくできる。$\int W(x,y)z(y)\,dy$ は有界。よって $U_W(z)(x)\sim I x^{-s}/A$。$e(x)=O(x^{-b})$、$Re,T,RP$ は原点近傍で有界なので、随伴方程式から $\lambda(x)\sim-2I x^{-s}/A^2$ を得る。

(2) で $h=\mathbf1_{x<r}$ とする。従って $2\int Ph\lambda$ から表示した主項が出る。残りはすべて低次である。

* 端点の行は $O(r^{1-s})$。$\Delta z\,\Delta\lambda$ の項も、$d$ 固定で $x$ について Cauchy–Schwarz を用いれば同じ上界になる。
* $B$ の項は $O(r^{1-b})$。$G$ の内部で $t<r$ または $t+d<r$ の寄与は $(2t+d)F(t+d)\lesssim1$ により一様に $O(r^{1-b})$。従って $W,T$ でこの変分に由来する項も $O(r^{1-b})$。外側の因子の変分では $d<r$ に限られ、$\int_\triangle$ では $d$ 固定で $\int(\Delta z)^2\,dx\le4\|z\|_2^2$、$T$ では $x>1-r$ で $z$ が有界なので同じ上界である。
* $E$ で $x<r$ または $y<r$ の寄与は $dF(d)\lesssim1$ と $F|2z-Rz|\in L^1$ から $O(r^{1-3b})$。$d<r$ の寄与は $O(r^{2-b})$。実際 $F(x)F(x+d)$ の $x$ に関する $L^2$ ノルムは $\|P\|_2$ 以下である。

**右端。** (2) に $h=\mathbf1_{x>r}$ を入れ $r\uparrow1$ とする。優収束から $h(1)$ を含む $B$ と $-2IP(1)/A$ だけが残る。(3) が右端の表示を与える。符号には $B\le CA/2$ と

$$
 I\ge\frac1q\int_0^1 d^{-b}(1-d)^q\,dd
 \ge\frac1q\left(\frac1{1+q}+\frac b{2+q}\right)>0.84
$$

を用いる。最初は三つの $F$ を純べき $x^{-b}$ に下げた値、次は $d^{-b}\ge1+b(1-d)$ である。$1.09<C<1.1$、$A=C^2(1-u+u/a)<1.9$、[前巻の評価](../../ratio_break/narrow.md) から $|H|<10^{-9}$ なので符号が決まる。

## 4　折れ点微分の認証

[前巻の区間証明](../../ratio_break/variation/certificate.md) §§2–4 と同じ微分方程式、領域分割、残差評価を使う。右側 $x>u$ のみ $F$ を $e^t$ 倍し、ドットで $t$ 微分を表す。$H_u=-(b/u)\dot H$。$v,w$ はそれぞれ $z,\dot z$ の試行関数で、

$$
 V=Lv-P+A,\qquad D=Lw+\dot L v-\dot P+\dot A,\qquad
 \rho=-\dot A/A .
$$

試行関数は前巻 §3 の三分割で局所変数の通常の多項式を10次、両端の各4個の分数冪に掛ける多項式を4次にした。係数は低次から $11+8\cdot5=51$ 個の整数を $10^{15}$ で割る。$v$ と $w$ の二表があり、各行の絶対値和は11未満。第一区間の特異項 $x^{-s}/A,\rho x^{-s}/A$ は別に加える。[核と試行解](kernel.py)・[三角形ごとの求積](shape.py)・[残差評価と判定](verify.py) を用いる。

| 折れ点 | 整数表 | 有限和 | 誤差込みの検査 |
|---|---|---|---|
| $u_0$ | [中央](trial.json) | [和](sums.txt) | [出力](results.txt) |
| $u_-$ | [左](left.json) | [和](left_sums.txt) | [出力](left_results.txt) |
| $u_+$ | [右](right.json) | [和](right_sums.txt) | [出力](right_results.txt) |

### 4.1　誤差定数の変更

外側と内側のロジスティック変換後の無限台形則をそれぞれ $(n,h)=(840,0.145),(350,0.24)$ とする。添字は $-n,\ldots,n$。境界線 $|\Im z|=2.4$ での絶対積分 $M$、実軸の尾の係数 $B_*,\gamma$ を前巻 §4 と同じ意味で用いる。誤差は

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+\frac{4B_* e^{-(1-\gamma)nh}}{1-\gamma}.
$$

| 対象 | $M$ | $B_*$ | $\gamma$ | 誤差上界 |
|---|---:|---:|---:|---:|
| 内側 | $10^{12}$ | $10^4$ | $s$ | $3\cdot10^{-15}$ |
| 外側 $V^2,D^2$ | $10^{19}$ | $10^{18}$ | $0$ | $2\cdot10^{-26}$ |
| 外側 $\dot H$ の試行値、補正後 | $10^{19}$ | $10^5$ | $3b$ | $5\cdot10^{-11}$ |
| 外側 $\dot I+2\rho I$ | $10^{19}$ | $10^5$ | $b$ | $2\cdot10^{-26}$ |

内側は前巻の $J,\dot J$ 以外に $x^{-s}$ を別に掛ける。**複素帯での変更** は $11\cdot3^{10}+2<650000$ から $|v|,|w|\le650000x^{-s}$ とした点である。前巻 §4.1 の三つの行は、ロジスティック微分の倍率9を入れる前に

$$
\begin{aligned}
 3\cdot2\cdot3\cdot650000\cdot19 &<2.3\cdot10^8,\\
 3\cdot2\cdot3\cdot 2^2/q &<100,\\
 3\cdot500\cdot650000(4+8)x^{-s} &<1.2\cdot10^{10}x^{-s}.
\end{aligned}
$$

$V,D$ は第一区間で $m-A=x^a/a-C^2x,\ \dot m-\dot A=-2C^2x$ による特異項の相殺を使い、他の区間では $x>0.33$ とする。$|m|\le24,\ |\dot m|\le3$ より $|V|,|D|\le4\cdot10^8$。従って二乗の境界積分は $9(4\cdot10^8)^2$ 以下。微分した二次項は $9\cdot3\cdot650000\cdot1.2\cdot10^{10}\cdot13$ 以下で、他は補正も含め各項 $10^{14}$ 以下。$M=10^{19}$ が使える。

**実軸の変更** はない。$|v|,|w|\le12x^{-s}$ は変わらず、前巻 §4.2 の補正項 $(\dot I+2\rho I)x^{-2s}/A^2$ を二次形式から差し引き、積分値を厳密なモーメント $1/(1-2s)$ で戻す。参考出力の無微分の $H$ では $I x^{-2s}/A^2$ を用い、同じ上界で足りる。

前巻 §4.3 の重み付きモーメント $S[x^{-2s}]<100$ も成り立つ。ここで $S$ は外側の求積和である。$\delta=3\cdot10^{-15}$ とし、内側の近似をハットで示すと

$$
 \|V\|_2\le\sqrt{(\sqrt{S[\widehat V^2]}+10\delta)^2+2\cdot10^{-26}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta
$$

で $D$ も同様。$\dot H$ の求積誤差は

$$
 100(36+1.1\cdot3\cdot36)\delta
 +113\cdot2\cdot10^{-26}+5\cdot10^{-11}<10^{-10}.
$$

これに前巻 §2 式 (1) の試行解の誤差を足してから $-b/u$ を掛ける。判定の際、$u_0$ に対しては前巻の零点包囲のみ、左右の二点では [今回の零点包囲](../upper/README.md) と [凸性の証明](convexity.md) を併用する。

### 4.2　再現方法

リポジトリのルートから Python と python-flint を使う。次のコマンドでは保存済みの球から誤差の合成を再計算する。各行で --saved を外すと、整数係数から二重積分を再計算できる。凸性の検算は Python 標準ライブラリのみで動く。

~~~sh
python -B generalN/ratio_wave/variation/verify.py --saved
python -B generalN/ratio_wave/variation/verify.py --saved --left
python -B generalN/ratio_wave/variation/verify.py --saved --right
python -B generalN/ratio_wave/variation/convexity.py
~~~

[反射による短縮の照合](check.py) は、左右両向きの小さな求積和を直接計算して比較する。三点それぞれで198個の行が一致した。実行時は verify.py を check.py に置き換え、--saved を外す。[照合と再検査の出力](checks.txt) を参照。

[試行解の生成](trial.py) では NumPy の最小二乗を使い、候補を標準出力へ書き出す。証明は整数表を固定しており、最小二乗の精度には依存しない。

## 5　一般変分の数値探索

[随伴法の計算](switch.py) は **数値探索** である。ここでは前巻の $b_0=0.229634852896,\ u=u_0$ で $S_F(r)$ を121点で調べた。[全点の値](survey.csv)・[実行記録](survey.txt) に粗い分割と細かい分割の結果がある。

| $r$ | $S_F(r)$ の細かい分割での概算 |
|---:|---:|
| 0.1 | $-4.0127$ |
| 0.5 | $-0.52567$ |
| 0.65 | $-0.03839$ |
| 0.66619 | $-1.65\cdot10^{-5}$ |
| 0.6661973 | $+1.70\cdot10^{-8}$ |
| 0.66620 | $+5.80\cdot10^{-6}$ |
| 0.68 | $+0.03109$ |
| 0.9 | $+0.37695$ |

切替点以外の120点で必要条件に反する符号は見つからなかった。$u_0$ のごく近くでは §1 の厳密な改善がある。切替点をさらに最適化したときの全 $r$ での符号、および大域最適性はこの走査からは決まらない。

実装では [前巻の試行解](../../ratio_break/upper/trial0.json) とその $H$ の試行値を使う。随伴解の近似には $j_0=\int yP(y)\,dy$ とし、左端で $-2Ix^{-s}/A^2+2j_0x^{-b}/A$、右端で $-I(1-x)^{-s}/A^2+j_0(1-x)^{-b}/A$ を明示的に加え、残りを選点法で求める。$h=\mathbf1_{x>r}$ に対する $G$ の変分は

$$
 D_h G(d,p)=2G(d,p)-G(d,\min(p,r))-G(d,\min(p,(r-d)_+)).
$$

積分変数や距離が $r,u$ 等と交差する場所で分割し、外側は12乗、内側は7乗で各半区間の端に節点を寄せて Gauss–Legendre 求積を使う。二重積分の $x^{-2s}$ の項には係数 $(-D I[h]+4I\int_r^1 P/A)/A^2$ と厳密なモーメントを用いる。粗細二通りの差の最大値は約 $0.00289$。この差は誤差保証ではない。

~~~sh
python -B generalN/ratio_wave/variation/switch.py
~~~
