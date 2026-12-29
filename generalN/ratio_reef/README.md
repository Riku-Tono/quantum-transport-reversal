# 振幅比無制限での指数 0.229 の正値性と非有界停留点

[English](README.en.md) · **日本語**

**$b=0.229$ で全ての許容結合、全ての $N\ge3$ に対して $c_N[f]>0$ が成立する。** 振幅比、切替回数、格子サイズの上限はいずれも設けない。[前巻](../ratio_swell/README.md) から一般結合の臨界指数の包囲幅を約 **48.89%** 縮めた。

$$
 \boxed{0.2290038587839428
 <\frac{59346121}{259149000}
 < b_{\rm sup}=b_\infty
 \le b_*<0.229634852894990732049344004181 .}
$$

$b=b_*$ では一折れ点族の全位置で微分の符号が確定し、非定数の一階停留点はこの族の中で $u_*$ だけである。一般形について近い側、遠い側の双方に排除条件を得た。**離れた非有界停留点の全面排除と $b_{\rm sup}=b_*$ は未解決**である。

[数式表示版](report.html) ・ [中央の証明](central/README.md) ・ [一折れ点の全域](stationary/README.md) ・ [遠方の排除](stationary/far.md) ・ [一般形との比較](comparison/README.md) ・ [再検査](run.py)

![上段は一般結合の臨界指数の包囲。下段は両端での置換と二点の判定後に残る形に対する下界。](bounds.svg)

## 1　全サイズでの定理

$n=N-1\ge2$ とし、正の列 $f$ が
$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
 \qquad (1\le j<n)
$$
を満たすとする。[強位相緩和の係数](../general_coupling/audit/README.md) を $c_N[f]$ とし、
$$
 \rho_n=\frac1n\sum_{j=1}^n(f(j)/f(n))^2,\qquad H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}
$$
とおく。今回の一様下界は
$$
 \boxed{0\le b\le0.229\quad\Longrightarrow\quad
 H_n>0.001,\qquad c_N[f]>0.000587528\,\frac{n}{f(n)} .}
$$
$b_{\rm sup}$ は全ての許容列と全サイズで正となる指数の上限である。連続側は $F(1)=1,\ \log F(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b$ とし、[連続汎関数](../ratio_wave/variation/README.md) §2 の $H[F]$ を使う。その最小値が初めてゼロとなる指数 $b_\infty$ と $b_{\rm sup}$ は[既存の転送定理](../ratio_crest/upper/cutoff.md)により一致する。

### 連続側で全ての形を覆う

$b=0.229,\ \delta=1/1024,\ Z(x)=x^{2b}F(x)^2$ とする。仮に $H[F]\le0.001$ とする。

1. [二点の判定](../ratio_swell/short/README.md) §1 の二組の整数証明書から $Z(\delta)>0.54$ かつ $Z(1/4)-Z(\delta)<0.125$。再検査した葉はそれぞれ397個と817個である。
2. $Z$ が非減少なので $F(1/750)>\sqrt{0.54}\,750^{0.229}>1/0.299$。[左端の置換](../ratio_swell/stationary/window.md) §§2–4 の最終行はこの振幅条件だけで使える。$(0,1/750)$ で $\alpha=b$ にした形を $F_1$ とすると $H[F_1]\le H[F]-0.28\int_0^{1/750}(b-\alpha)F^4\le0.001$。ここで停留性を仮定していない。
3. $(0.998,1)$ の指数を0とした形を $F_2$ とする。[右端の置換](../ratio_peak/stationary/tail.md) より $\tau=\log F_1(0.998)\ge0$ として
$$
 H[F_2]+\frac{2}{1155}
 \le e^{-3\tau}\left(H[F_1]+\frac{2}{1155}\right)
 \le 0.001+\frac{2}{1155}.
$$
4. 置換後の $F_2$ に二点の判定を再度適用する。この形は第1項の両不等式と、第2、3項の両端の条件を同時に満たす。[中央の定理](central/README.md) (1) から $H[F_2]>0.015$。これは第3項と矛盾する。

よって **全ての連続形で $H>0.001$**。$0.015$ は上記の縮約後に中央へ残る形に対する下界である。

中央で使った事実は、左端の振幅に合わせて基準形 $F_u=(u/\min(x,u))^b$ を選ぶと、$F_2^2/F_u^2-1$ が非負で、$u$ まで非減少、その後は非増加になることである。各高さの上側集合は一つの区間になる。各区間の両端を閉区間で囲い、解と随伴解の残差を同じ高さで評価した。これにより、指数が中央で連続的に変動する場合も扱える。[基準形46点](lower/README.md)、[符号付き核の二次形式](central/energy.py)、[区間演算の誤差](central/interval.md) と [全46区間の出力](central/replay.txt) を参照。

### 有限サイズへの移行

$\tau=f(1)/f(n)\le180$ なら [格子の直接評価](../ratio_crest/cap/README.md) で $H_n>0.001$。$\tau>180$ なら $F(j/n)=f(j)/f(n)$ で格子間を両対数線形補間し、$x<1/n$ で $F(x)=\tau(nx)^{-b}$ とする。[転送の評価](../ratio_crest/upper/cutoff.md) (1)–(3) から
$$
 H_n-H[F]>\frac{\tau^2}{n}
  (9\cdot0.145\,\tau^2-30000-24\tau)>0 .
$$
$\tau\le n^b$ のため適用に必要な $1/n\le1/4$ は自動的に満たす。$\rho_n\le\int_0^1x^{-2b}dx=1/(1-2b)$ より $2(1-2b)^2\,0.001=0.000587528$ を使えば係数の主張が従う。より小さい指数の列は指数 0.229 の許容クラスに含まれる。

### 指数の下界をさらに上げる

[指数微分の証明](../ratio_peak/slope/README.md) の区間を $[0.229,0.229005]$、$c=3.692$、行定数を同証明の $0.605$ とする。[有理数検査](slope.py) は各補題の定数条件を検査し、全ての許容方向 $\ell$ で
$$
 \frac{d}{db}H[\exp(b\ell)]\ge-L,\qquad
 L\le259.148572<259.149
$$
を与える。従って $b=0.229+0.001/259.149$ でも連続最小値は $0.001-L(0.001/259.149)>0$ 以上である。[最小値の連続性](../ratio_wave/global.md) から冒頭の厳密な下界を得る。上側には [臨界候補の既存の包囲](../ratio_tide/upper/README.md) を用いた。一般結合に残る幅は $0.000630995$ 未満である。

## 2　臨界候補での停留点

ここから $b=b_*$ とし、$u_*\simeq0.66619729175655$ とする。$S_F(x)=DH_F[\mathbf1_{t<x}]$ は対数振幅に関する感度である。一階停留条件はほとんど至る所で $S_F<0$ なら $\alpha=b$、$S_F>0$ なら $\alpha=0$。値の符号は条件に含めない。

**一折れ点族。** $h(u)=H[F_u]$ に対し [全位置の検査](stationary/README.md) により
$$
 h'(u)<0\quad(0<u<u_*),\qquad h'(u_*)=0,\qquad
 h'(u)>0\quad(u_*<u<1).
$$
新たに1,348点で有限和を求め、23区間の補間と150区間の直接比較を用いた。原点近く、候補の周囲、右端は別の不等式で処理する。$u=1$ は末端の感度で除外できる。一定形も停留点だが $H=1/2$ である。

**任意の非定数停留点。** [前巻の定理](../ratio_swell/stationary/README.md) により原点で発散し、少なくとも $1/1600$ まで純べきである。さらに [終端の条件を用いた延長](stationary/far.md) §§3–4 により、最初の純べき区間は $R=1/1024$ を超える。$a=0.998$ とし
$$
 d=\min_{0<r\le1}\operatorname{osc}_{[R,a]}\log(F/F_r),\qquad
 U=\sup\{x:F(x)>1\},\qquad V=R F(R)^{1/b}.
$$
振れ幅は区間上の最大値と最小値の差である。$V$ は原点の純べきの係数から求めた位置、$U$ は最終的に振幅が1に達する位置。候補と異なるなら
$$
 \boxed{0.00002<d\le\log F(V)\le b\log(U/V)<0.71212,\qquad V/U>0.045.}
$$
左端は [全ての折れ点に対する距離](stationary/distance.md) の評価で、原点側の延長により $R=1/1024$ でも使える。$d=\log(F(v)/F(a))$, $v=R(F(R)/F(a))^{1/b}$ と三点の値で計算できる。右端は [四次モーメントと終端の比較](stationary/far.md) による。$F(a)>1$ の場合には $v$ と $V$ を区別する。

**臨界形からのずれの分布。** $t=1/1024$ とし、折れ点の左右の局所指数のずれを
$$
 L=\int_t^{u_*}(b-\alpha)\frac{dx}x,\qquad
 P=\int_{u_*}^a\alpha\frac{dx}x,\qquad D=\max(L,P),\qquad m=\tanh D
$$
とする。$D$ は上の全位置に対する距離 $d$ とは別の量である。[感度で重み付けした積分](comparison/stationary.md)
$$
 J_0=\int_t^a |S_{F_{u_*}}(x)|\,|\alpha(x)-b\mathbf1_{x<u_*}|\frac{dx}{x}
$$
には、全ての停留点で $m\le0.01$ なら $J_0\le17m^2$ という必要条件がある。$H>0$ の場合を含む。

一方、[左右のずれが近いときの比較](comparison/balanced.md) では $\min(L,P)\ge0.90D,\ D\le0.011$ なら $H\le0$ となる形は候補だけである。特に $L=P$ の場合には $L+P\le0.044$ まで同じ結論を得た。この比較は正の値で停留する形の排除には使えない。

**残る問題。** 上記の条件を通る複数の切替や中間の指数を持つ非有界形に対して、まだ停留条件との矛盾は得られていない。[連続路を用いた既存の定理](../ratio_swell/global/README.md) より、別の非正の形があるなら、候補とは別に少なくとも二つの非定数停留点が要る。一つは $H\le0$、もう一つは $H\ge8.3\cdot10^{-8}$ を持つ。$b_{\rm sup}=b_*$ のためには、$b=b_*$ で負となる大域最小値の排除だけで足りる。

## 3　再検査

リポジトリ直下で Python、NumPy、python-flint を使う。Visual C++ 2022 x64 の開発環境では次の手順である。

~~~powershell
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_reef/central/check.cpp /Fe:reef-central.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_reef/stationary/far.cpp /Fe:reef-far.exe
python -B generalN/ratio_reef/run.py --central .\reef-central.exe --far .\reef-far.exe --jobs 3
~~~

GCC を使う場合も C++17、IEEE 754 binary64、最近接丸め、式の再結合なし、積和の縮約なしを必要とする。例えば -O2 -fno-fast-math -ffp-contract=off を使う。実行ファイルを指定しなければ該当する C++ 検査は省略される。--quick は既存の行と二点の整数検査を省く。[実行記録](replay.txt) は全体の再検査と、その後に強めた原点・終端の再検査を合わせた。

[基準点](lower/README.md)、[位置の補間](stationary/interpolation.md)、[区間対](comparison/README.md) の表は今回作成した。上記の再検査では保存した求積和、密度のセル表、15,138組の区間表を入力にする。各表を生成から再計算する手順はそれぞれの節にある。以前の証明の補題、求積和、感度表、整数証明書も再利用した。全ての旧データの再生成や証明支援系での形式検証は行っていない。本章は記載した解析評価、計算環境と実行結果を組み合わせた計算機援用証明である。
