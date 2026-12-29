# 臨界候補の指数で、折れ点の位置を全区間で比較する

[English](README.en.md) · **日本語**

[前巻の臨界候補](../../ratio_peak/upper/README.md) の臨界指数 $b=b_*$ と折れ点 $u_*$ を用いる。ここでは末端を 1 に規格化し、
$$
 F_u(x)=\left(\frac u{\min(x,u)}\right)^b,\quad 0<u\le1,\qquad
 F_0(x)=1,\qquad h(u)=H[F_u]
$$
とする。$H$ は [連続側の汎関数](../../ratio_wave/variation/README.md) である。

**定理 1**　折れ点 $u$ の全範囲で

$$
 \boxed{h(u)\ge0.04\,(u-u_*)^2\qquad (0\le u\le1).}
$$

$h(u_*)=0$ は既知なので、**この指数で、初めに純べきで後が定数という一折れ点の間では $u_*$ が唯一の大域最小点**である。端の一定形と純べきも比較に入っている。折れ点が $[0.666179,0.666216]$ に入るという前提は、候補そのものを指定する際にだけ使う。全ての指数での零点の枝の一意性や、任意の形に対する $b_{\rm sup}=b_*$ はこの定理からは従わない。

**定理 2**　[任意の許容形に対する比較と停留点の除外](exclusion.md) を得た。一折れ点の局所指数からの重み付き距離が $10^{-4}$ 以下なら、一階停留点は候補だけである。ここで距離を測るのは $[2^{-16},0.998]$ のみでよい。離れた形についても、競合するには**全ての折れ点位置**との距離に下限がある。仮に同率または逆転があるなら、候補に加えて少なくとも二つの非定数停留点が必要で、その一つには $H\ge1.5\cdot10^{-9}$ が成り立つ。

## 1　計算の分担と再検算

[有限和と誤差の証明](quadrature.md) ・ [試行関数の整数表](trials.txt) ・ [有限和の区間](sums.txt) ・ [Python 検算](check.py) ・ [定数検査](bounds.py) ・ [実行記録](results.txt)

プロジェクトのルートから Python と python-flint を用いる。次の一行で、保存した求積和に解析的な誤差を加え、試行関数の残差、全ての位置への補間、および一般形の感度変化の上界を検査できる。

~~~sh
python -B generalN/ratio_tide/global/check.py
~~~

有限和を再計算する場合は [C++17 のプログラム](sums.cpp) を別途コンパイルし、実行ファイルのパスを渡す。IEEE 754 binary64 の最近接丸めを用い、式の再結合、高速演算オプション、積和の縮約は使わない。例えば GCC の場合は次の通り。

~~~sh
g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off generalN/ratio_tide/global/sums.cpp -o sums
python -B generalN/ratio_tide/global/check.py --run ./sums
~~~

Windows x64 では Visual C++ の開発環境から次を使える。

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_tide/global/sums.cpp
python -B generalN/ratio_tide/global/check.py --run ./sums.exe
~~~

全94点の整数表から有限和を計算した。結果はコンパイラと演算環境を含む計算機援用証明である。証明支援系による形式検証は行っていない。前巻までの局所的な零点の存在、複素円板の評価、および一般形の比較に使う [感度表](../../ratio_crest/sensitivity/mesh.md) は既存の結果として利用している。感度表そのものの再生成は [前巻の照合](../../ratio_peak/global/recompute.py) で行える。

|位置の範囲|方法|
|---|---|
|$[0,0.08]$|分散による直接評価|
|$[0.08,0.626697]$ と $[0.705697,1]$|78点での残差証明と対数座標の76本の弦|
|$[0.626697,0.705697]$|残り16点と既知の二重零点を使う複素補間|

## 2　小さい位置と中央

$s=2b,\ P=F_u^2,\ A=\int P=1+su/(1-s)$ とする。$u=0$ では $h=1/2$。$0<u\le0.08$ では [二次形式の行の評価](../../ratio_peak/stationary/README.md) と同じく $Q(z,z)\le0.605\|z\|_L^2$。$T,E$ の寄与は $z$ の単調性から非負である。よって
$$
 h(u)\ge\frac12-0.605\operatorname{Var}(P)
 \ge\frac12-0.605u\left(\frac{2s}{1-2s}-\frac{2s}{1-s}\right)
 >0.04\cdot0.667^2 .
$$

中央では $v=0.666197,\ l=0.0395,\ t=(u-v)/l$ とする。[正則性と円板の評価](../../ratio_peak/upper/curve.md) を中心 $v$ に適用する。そこでの汎関数には規格化のため $u^{3b}$ を掛ける必要があるが、$|u-v|\le0.08$ でこの因子の絶対値は 1 未満。$h(u_*)=h'(u_*)=0$ なので
$$
 g(t)=\frac{h(v+lt)}{(v+lt-u_*)^2}
$$
は $R=0.08/l$ の閉円板の近傍で正則であり、円周上 $|g|\le M_0=3000/0.079^2$ である。

対称な有理点 $t_i$ を16個取り、補間多項式を $p$、$\omega(t)=\prod_i(t-t_i)$ とする。Cauchy の積分公式の留数をとれば $g-p=\omega f$ であり、実区間 $[-1,1]$ 上で
$$
 |f|\le K=\frac{M_0R}{(R-1)\prod_{t_i<0}(R^2-t_i^2)},\qquad |f'|\le K/(R-1).
$$
ここで $f$ は円周上の $g(z)/(\omega(z)(z-t))$ の積分を $2\pi i$ で割ったもの。対称な節点の組ごとに $|z^2-t_i^2|\ge R^2-t_i^2$ を使った。

[検査](check.py) は $g-0.36$ を Lagrange 補間して定数を戻し、4096個の閉区間で評価する。$u_*$ は前巻に基づき $0.66619729175655\pm10^{-13}$ で包囲した。その結果
$$
 g>0.33\quad (|t|\le1),\qquad
 \frac{h'(u)}{u-u_*} = 2g+\frac{u-u_*}{l}g'>0.5
 \quad (|t|\le0.019,\ u\ne u_*)
$$
を得る。二式目では $|(u-u_*)/l|<0.02$ を用い、$|t|<0.02$ に含まれる全検査区間で $|g'-p'|\le K(|\omega'|+|\omega|/(R-1))$ を加えた。幅 $2/4096$ なので対象区間を覆う。

## 3　外側で使う上側の二階微分評価

以下では正規化済みの $F=F_u$ を使う。$0<u<1,\ t=\log u,\ \psi(t)=h(e^t)$ とし、$p=\mathbf1_{x>u},\ k=1-p$ とする。$DH,D^2H$ は対数振幅による微分、$D_F(x)$ は [変分の密度](../../ratio_crest/sensitivity/README.md) である。感度 $S_F(u)=DH[k]$ と
$$
 \psi'=b S_F(u),\qquad
 \psi''=b^2 D^2H[k,k]+b u D_F(u) \tag{1}
$$
が成り立つ。実際、$k$ を固定したまま $F_u$ を変化させる分は、有界な対数差商の各点収束で微分できる。核と右辺は $P\in L^2$ および積分作用素の行和評価により微分でき、平均ゼロ上の逆作用素も連続である。三重積には絶対積分できる同じ優関数が使える。残りは動く端までの密度積分で、[密度の同時連続性](../../ratio_surf/local/README.md) による。$L^\infty$ ノルムで折れ点移動の差商が収束すると仮定していない。

### 固定した指示関数の部分

[右端の定数](../../ratio_peak/stationary/tail.md) を使う。平均ゼロ解 $z,\lambda$ と $Z=z-z_1$ について
$$
 \|z\|_L\le z_0=2.332,\quad \|Z\|_2<2.5,\quad 1-A\le z_1\le0,\quad
 \|\lambda\|_2\le8.04,\quad \|P\|_2/A<1.91,\quad I<1.122.
$$
内積は $L^2(0,1)$、$\mathcal R$ は反射。$F\exp(\theta k)$ における $\theta$ 微分をドットで表す。距離核 $p$ のラプラシアンを $L_p$ とすれば $\dot P=2(P-p)$ であり、$w=1-u$ として
$$
 L\dot z=2(L_p z-p+w),\qquad L\ddot z=(4L_p-2L)\dot z .
$$
$0\le L_p\le L$ と $\|p-w\|_2\le1/2$ により $\|\dot z\|_L\le d=1+2z_0,\ \|\ddot z\|_L\le2d$。後者では $L^{-1/2}L_pL^{-1/2}$ のスペクトルが $[0,1]$ にあることを使う。$A(1+z_1)=1+\langle\mathcal RP,z\rangle$ から
$$
 \begin{aligned}
 A\dot z_1&=\langle\mathcal RP,\dot z\rangle-2\langle\mathcal Rp,z\rangle+2(w(1+z_1)-1),\\
 A\ddot z_1&=\langle\mathcal RP,\ddot z\rangle+
 2\langle\mathcal R(P-2p),\dot z\rangle+(4w-2A)\dot z_1 .
 \end{aligned}
$$
従って $|\dot z_1|\le g=1.91d+z_0+2,\ |\ddot z_1|\le j=4\cdot1.91d+2g$。$|P-2p|=P$ を用いた。

三因子積を一回、二回微分した上界は元の絶対積分の 3 倍、9 倍。$W$ の二つの原始関数は共通範囲を消し、$|W|\le1.3P(|x-y|)$ とする。$T$ のノルムは $1.3\sqrt A$ 以下。$e$ の積分の内部で絶対値を取ったもののノルムは $1.05$ 以下である。実際、[一次項の評価](../../ratio_peak/slope/README.md) と [前巻の右端](../../ratio_peak/stationary/tail.md) で正負両成分の二乗積分の和が $0.738^2$ 以下なので、その和のノルムは $\sqrt2\cdot0.738$ 以下である。$D=1.3\cdot1.37+3\cdot1.05$ と置くと、$T$ の非減少性から $\int TZ\le -Iz_1$ であり
$$
 \begin{aligned}
 |D^2H[k,k]|
 &\le4+9(I\cdot0.86+3\cdot1.05 z_0)
       +6(Dd+Ig)+2Dd+Ij\\
 &\quad+1.3(9z_0^2+12z_0 d+2d^2+4z_0d)<950 .
 \end{aligned}
$$
各項は順に $B$、一次項の重みだけの微分、混合微分、解だけの二階微分、二次形式に対応する。

### 動く端の密度

$x=u,\ y_0=1-x,\ m=\int P(|x-y|)dy$ とする。$F(x)=1,\ 0\le Z(x)\le -z_1/x\le (A-1)/u<0.86$。以下は $x$ が右端に近い場合を含むため、発散しかねない $Z(y_0)$ と $F(y_0)$ をまとめて扱う。

[前巻の右端評価](../../ratio_peak/stationary/tail.md) §2 の随伴式で $g_0(y)=\Delta_x z(y)$ を $0<y<1-x$ の外でゼロとする。単調性から $\|g_0\|_2\le\|Z\|_2$。従って
$$
 \|P(|x-\cdot|)/m-1-g_0+g_0(\cdot-x)\|_2^2
 \le2(1.91)^2-1+2(2.5)^2+2\cdot1.91\cdot2.5 < 5.4^2.
$$
正の交差項では平行移動した $g_0$ の台だけで距離核のノルムを取った。$L_Wz(x)$ の負の寄与は $y<\min(x,1-x)$ と $y>\max(x,1-x)$ に限られ、$-L_Wz(x)\le1.3(1.37\cdot2.5+0.86\cdot1.3)$。また $T(x)\le1.3 F(y_0),\ |e(r)|\le1.3 F(r)$。$I/A\ge0.27$ として
$$
 F(y_0)+\frac{2}{m}\bigl(T(x)-e(y_0)-(I/A)P(y_0)\bigr)
 \le\frac{(m+5.2)^2}{2.16m}<18
$$
が $1\le m\le2.6$ で成り立つ。$e(x)$ の項は $4\cdot1.3$ 以下。$2I/A\le2\cdot0.605$ も加える。

[密度の三方向](../../ratio_peak/stationary/README.md) §4 の $d,t,w=d+t$ を使う。$|R_0|\le 2.5^2,\ Y(t)-Y(w)\le2Z(t)+Z(1-w)$。$w=x$ の $Z(1-x)$ の係数は [右端評価](../../ratio_peak/stationary/tail.md) §3 と同じく $B\le2I/A$ 以下で、密度の負の項と相殺できる。残りは次表の通り。

|固定した引数|寄与の上界|
|---|---|
|$d=x$|$2\cdot1.3(2.5+2.5^2)+3\cdot1.37\cdot2.5$|
|$t=x$|$2(1.37\cdot2.5+1.3\cdot2.5^2)+2\cdot1.3\cdot0.86+1.37\cdot2.5$|
|$w=x$|$2(1.93\cdot2.5+1.86\cdot2.5^2)+2\cdot1.37\cdot2.5$|

第一、第二行の $2t+d$ では $wF(w)\le1$、$d$ の項では順に $dF(w)\le1,\ dF(d)\le1$ とした。第一行は $Z(y_0)\int_0^{y_0}F\le2.5\cdot1.3$ も使う。第三行は $\|F(t)F(x-t)\|_2<1.93$ と $dF(d)\le1$ による。以上で $D_F(u)<270$。式 (1) に代入すると
$$
 \boxed{\psi''(t)<120\qquad(-\infty<t<0).}
$$
定数を丸める前の計算は [有理数検査](bounds.py) を参照。

## 4　弦で閉じる

外側の各隣接対 $u_i<u_j$ に対し、[残差込みの下界](quadrature.md) を $H_i,H_j$ とする。区間全体での $0.04(u-u_*)^2$ の上界として
$$
 m=0.04\left(\max(|u_i-v|,|u_j-v|)+10^{-6}\right)^2
$$
を使う。$a=H_i-m,\ b'=H_j-m,\ d=\log(u_j/u_i)$ とすれば、$t=(1-r)\log u_i+r\log u_j$ で
$$
 \psi(t)-m\ge (1-r)a+r b'-60r(1-r)d^2 .
$$
これは二次式を引いて凹性を使ったもの。$u_j=1$ の際も連続性から同じ評価が使える。$a,b'>0$ かつ $2(\sqrt a+\sqrt{b'})^2/d^2>120$ なら右辺は常に正である。実際、$0<r<1$ で $a/r+b'/(1-r)\ge(\sqrt a+\sqrt{b'})^2$。全76区間で検査値の最小は $125.63$ より大きい。これで定理1が従う。
