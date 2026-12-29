# 一般結合の臨界指数と大域最小点

[English](README.en.md) · **日本語**

**振幅比と局所指数の切替回数に上限を置かず、一般結合の臨界指数は一折れ点から得た $b_*$ に一致する。** 連続問題では規格化した大域最小点が一意に決まり、有限サイズでは臨界指数そのものでも係数が厳密に正になる。

$$
 \boxed{b_{\rm sup}=b_\infty=b_*},\qquad
 \begin{aligned}
 0.229634852894990732049344004111&<b_*\\
 &<0.229634852894990732049344004181 .
 \end{aligned}
$$

[数式表示版](report.html) ・ [短距離の判定](short/README.md) ・ [両端の処理](far/README.md) ・ [中央の証明](central/README.md) ・ [候補の近傍](near/README.md) ・ [停留点の下側](near/distance.md) ・ [上側](far/depth.md) ・ [再検査](run.py)

この結果は解析的不等式と区間演算、整数証明書を組み合わせた計算機援用証明である。以前の各章の未解決事項はその章の時点のものである。今回も **正の値を取る別の非有界一階停留点の全面排除** は残る。第3節でその候補に必要な条件を示す。

![上段は大域最小性を証明する二つの範囲、下段は候補以外の非定数停留点に残る振れ幅。二段で距離の定義が異なる。](bounds.svg)

## 1　連続問題の定理と証明

$F(1)=1$ とし、ほとんど至る所で $0\le\alpha\le b$ となる任意の可測関数を使って
$$
 \mathcal A_b=\left\{F:\ \log F(x)=\int_x^1\alpha(r)\frac{dr}r,\quad 0<x\le1\right\}
$$
と書く。$H$ は [連続変分の定義](../ratio_wave/variation/README.md) §2 の汎関数である。$F$ が原点で発散してよい。$b=b_*$ のとき
$$
 \boxed{H[F]\ge0\quad(F\in\mathcal A_{b_*}),\qquad
 H[F]=0\ \Longleftrightarrow\
 F(x)=F_*(x):=\left(\frac{u_*}{\min(x,u_*)}\right)^{b_*}.}
$$
$u_*,b_*$ は [一折れ点の枝](../ratio_tide/upper/README.md) の臨界位置と指数である。$0.66619729175654992<u_*<0.66619729175655111$、$H[F_*]=0$ が既に示されている。規格化を外す場合、正の定数倍は同じ等号を与える。

### 両端をそろえる

$H[F]\le0$ と仮定する。この段階で停留性を仮定しない。$b=b_*,\ \delta=1/1024,\ a_0=.998,\ R=.01$ とする。

1. $(a_0,1)$ の指数を0にし、それより左の指数は保った形を $F^0$ とする。[右端の不等式](../ratio_peak/stationary/tail.md) から、$\tau=\log F(a_0)$ として
$$
 H[F^0]\le e^{-3\tau}H[F]-(1-e^{-3\tau})\,2/1155\le0.
$$
2. [短距離の二点判定](short/README.md) により $\delta^{2b}F^0(\delta)^2>.561$。これを使うと $(0,R)$ の指数を $b$ に置換できる。置換後を $G$ とすれば、[第一切替の評価](far/README.md) §7 から
$$
 H[G]\le H[F^0]-.01\int_0^R (b-\alpha_{F^0}(x)) F^0(x)^4\,dx\le0.
$$
3. $Z(x)=x^{2b}G(x)^2$ とする。置換後の形にも短距離の判定を適用すると
$$
 Z(\delta)>.561,\qquad Z(\delta)\le.66\ \Longrightarrow\
 Z(1/4)-Z(\delta)<.114.
$$
ここで使う二組の整数証明書はそれぞれ640葉と1014葉を持つ。いずれも $H\le10^{-4}$ まで成立する。

元の $H$ が負なら置換後も負である。どちらかの置換で指数を正の測度の集合で変えた場合も、置換後は厳密に負になる。

### 中央の任意の形を覆う

次の量を **置換後の同じ形** で測る。
$$
 L=\int_\delta^{u_*}(b-\alpha_G)\frac{dx}x,\qquad
 P=\int_{u_*}^{a_0}\alpha_G\frac{dx}x,\qquad
 \Delta=L+P.
$$

- $\Delta\ge.029$ のとき [中央の定理](central/README.md) により $H[G]>0$。上の仮定と矛盾する。ここでは $V=Z(\delta)^{1/(2b)}$ を31区間に分けている。$V$ の左側の表の位置を $u$ とすると、$G^2/F_u^2-1$ の各高さの上側集合が必ず一つの区間になる。表の位置からの比較と、$V$ からの比較の二つを用い、主解と随伴解の残差を含めて高さ積分の下界を与えた。許容形を有限個の形に制限する操作はない。
- $\Delta\le.0319$ のとき [近傍の定理](near/README.md) により $H[G]\ge0$ で、等号は $G=F_*$ だけである。ここでは原点の係数を候補にそろえ、二乗振幅の変化を符号の異なる段差の重ね合わせで表す。左右に配分される質量の全ての比を覆い、二次の交差項を符号込みで評価した。

二つの範囲は $[.029,.0319]$ で重なる。従って $H[G]=0,\ G=F_*$。両端の不等式の厳密性により、元の $F$ もこの形に一致する。これで連続問題の定理が従う。

## 2　一般結合の上限と全ての有限サイズ

$m_\infty(b)=\min_{\mathcal A_b}H$ とする。[コンパクト性と連続性](../ratio_wave/global.md) により最小値は達成される。$b<b_*$ のとき $\mathcal A_b\subset\mathcal A_{b_*}$ かつ $F_*\notin\mathcal A_b$ なので、等号の一意性から $m_\infty(b)>0$。一方 $m_\infty(b_*)=0$ である。従って最初の零点は $b_\infty=b_*$ となる。

$n=N-1\ge2$ とする。[一般結合の係数](../general_coupling/audit/README.md) $c_N[f]$ に対し
$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
 \quad (1\le j<n),\qquad f(j)>0,\qquad
 \rho_n=\frac1n\sum_{j=1}^n\big(f(j)/f(n)\big)^2,\qquad
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}.
$$
$b_{\rm sup}$ を全ての許容列と全サイズで $c_N[f]>0$ が成立する指数の上限とする。[有限と連続の転送定理](../ratio_crest/upper/cutoff.md) は $b_{\rm sup}=b_\infty$ と上限での厳密な正値性を与える。具体的には $\tau=f(1)/f(n)$ とし、$b=b_*$ では
$$
 \begin{array}{ll}
 \tau\le180 & H_n>.001,\\[2pt]
 \tau\ge180 & H_n>H[F]+7962\,\tau^2/n>0 .
 \end{array}
$$
第一行は [有限格子の直接評価](../ratio_crest/cap/README.md)。第二行では格子値を両対数線形補間し、最初のセルを $\tau(nx)^{-b_*}$ で埋めた $F$ に第1節を使う。従って
$$
 \boxed{0\le b\le b_*,\quad N\ge3\quad\Longrightarrow\quad c_N[f]>0 .}
$$
$b>b_*$ では [連続側からの上界](../ratio_wave/global.md) §4 と許容集合の単調性から負の有限例がある。臨界点での $F_*$ の標本は $H_n\to0$ なので、$b=b_*$ で全サイズ共通の正の下限を $H_n$ に課すことはできない。

## 3　ほかの一階停留点に必要な条件

$S_F(r)=DH_F[\mathbf1_{x<r}]$ を対数振幅の感度とする。一階停留条件は、ほとんど至る所で $S_F<0$ なら $\alpha=b$、$S_F>0$ なら $\alpha=0$ である。以下 $F\ne F_*$ は非定数の一階停留点、$b=b_*$ とする。第1節から $H[F]>0$。従って右端は [感度の符号](../ratio_peak/stationary/tail.md) により一定。左端は [原点の評価](far/README.md) により指数 $b$ の区間が $.01$ より長く、形は非有界である。

$$
 u=\sup\{x:F(x)>1\},\qquad
 v=\left(\lim_{x\downarrow0}x^b F(x)\right)^{1/b},\qquad
 d=\log F(v).
$$

$d$ は折れ点を自由に動かしたときの $\log(F/F_r)$ の最小振れ幅である。第1節の $\Delta$ は $u_*$ 固定の指数の距離である。今回の [小さい振れ幅の排除](near/distance.md)、[終端の分布の評価](far/README.md)、[大きい振れ幅の排除](far/depth.md) を合わせると
$$
 \boxed{\begin{gathered}
 .000055<d<.39,\qquad v/u>1/8,\qquad
 2d+b|\log(v/u_*)|\ge\Delta>.00348,\\
 \int_0^1|\alpha(x)-b\mathbf1_{x<u_*}|\,dx>.00055 .
 \end{gathered}}
$$

### 停留値もゼロから離れる

さらに
$$
 \boxed{H[F]>6\cdot10^{-6}.}
$$
実際、$H[F]\le10^{-4}$ としてよい。既に両端の指数がそろっているので、$G=F$ として第1節の判定が使える。$s=e^{2L}-1+e^{2L}(1-e^{-2P})$ と置く。$s\le.007$ は [近傍の停留条件](near/stationary.md) で除外される。$s>.066$ なら $s\le e^{2\Delta}-1$ より $\Delta>.029$、従って [中央の検査](central/replay.txt) から $H[F]>9\cdot10^{-6}$ である。

残る $.007<s\le.066$ では $\widetilde F=e^{L-P}F$。$H$ の三次斉次性から、[近傍の検査](near/results.txt) の下界 $q_0\le H[\widetilde F]/s^2$ を使えば
$$
 H[F]\ge (1-1.5s)s^2q_0.
$$
ここでは $2L\le s$ と $e^{3(P-L)}\ge1-3L$ を使った。各検査区間の右端を第1因子、左端と $.007$ の大きい方を第2因子に使用する。結果は [分数での検査](gap.py) で $10^6 H[F]\ge6.117111$。これで所要の下界を得る。

以上より **$H\le6\cdot10^{-6}$ の一階停留点は $F_*$ だけである**。定数形は $H=1/2$ である。一方、上の必要条件を満たす正の値の別の停留点の有無は未決定である。この点は第1節と第2節の証明の前提に含まれない。

### 停留性を仮定しない場合の安定性

一般の $F\in\mathcal A_{b_*}$ で $H[F]\le6\cdot10^{-6}$ ならば、置換前の中央部分についても
$$
 \int_\delta^{a_0}|\alpha_F(x)-b_*\mathbf1_{x<u_*}|\,\frac{dx}x<.007 .
$$
実際、第1節の置換では $0\le H[G]\le H[F^0]\le H[F]$。置換後の $G$ に対して、上の $s>.066$ と $.007<s\le.066$ の議論は停留性を必要としない。よって $s\le.007$、$\Delta_G\le s/(2(1-s))$。一方、$x\in[\delta,R]$ では $x^{2b}F^0(x)^2>.561$ なので $x F^0(x)^4>.561^2\,\delta^{.0816}>.175$。第1節の左端の置換式から、置換前に戻すときに中央の積分が増える分は $6\cdot10^{-6}/(.01\cdot.175)$ 以下である。右端の置換は中央の指数を変えない。二つを足せば主張が従う。

## 4　再検査

[実行スクリプト](run.py) ・ [中央の全区間](central/replay.txt) ・ [中央の試行関数](central/trial.md) ・ [近傍の行の検算](near/cells.md) ・ [証明書の検査記録](replay.txt)

リポジトリ直下で CPython 3.13、NumPy、python-flint と MSVC x64 を使用する。丸めは IEEE 754 binary64 最近接、再結合や積和への縮約を許さない。以下は現章の検査であり、前の各章の証明は引用する。二つの far の検査で未使用の旧 main に関する C4715 が出ることがある。

~~~powershell
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/central/verify.cpp /Fe:central.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/far/check.cpp /Fe:far.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/far/depth.cpp /Fe:depth.exe
python -B generalN/ratio_current/run.py --central .\central.exe --far .\far.exe --depth .\depth.exe --jobs 3
~~~

通常は求積和、試行密度の表、近傍の行表を保存値から読む。短距離の双対重みは保存した整数を検査する。--audit は三角形の別実装の検査を足す。--sums、--joint、--rows にそれぞれ [求積](central/sums.cpp)、[試行密度](central/joint.cpp)、[近傍の行](near/rows.cpp) を同じ条件でコンパイルした実行ファイルのパスを渡すと、対応する表も再計算する。--quick は配布物の動作確認用で、中央の1区間だけを再検査し、大規模な短距離検査を省く。
