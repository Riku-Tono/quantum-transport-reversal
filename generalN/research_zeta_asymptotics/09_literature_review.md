# 09　ゼータ補正と臨界点の先行研究

[English](09_literature_review.en.md) · **日本語**

## 1　比較の結論

**べき和の補正にゼータ関数が現れることは既知である。** この問題で別に証明する必要があるのは、二つの方程式の解、端点値、内部の二次形式、出口項を合成したあとに、どの特異項がどの係数で残るかである。有限系の $c_N$ は所与の量なので、高精度の積分法で連続解を求めることと、格子点数 $n=N-1$ の元の格子に残る系統差を決めることも区別する。

以下では実際に参照した公開資料に即して適用範囲を整理した。外部文献が保証する内容と、このリポジトリの追加証明を混同しない。

## 2　ゼータ関数と端点のべき和

NIST [DLMF §25.11(i)、特に式 25.11.4](https://dlmf.nist.gov/25.11#E4) の有限シフト公式に $a=1,m=n$ を代入すると、$u\ne1$ で

$$
 H_n^{(u)}=\sum_{j=1}^{n} j^{-u}
 =\zeta(u)-\zeta(u,n+1).
$$

$u=1$ では両者の極の留数が 1 で相殺する。別々に発散した量を数値的に引く操作は使えない。
[DLMF §25.11(xii)、式 25.11.43](https://dlmf.nist.gov/25.11#E43) は引数を大きくした Hurwitz ゼータ関数の漸近展開を与える。$0<u<1$ を固定し $H_n^{(u)}=\zeta(u)-\zeta(u,n)+n^{-u}$ に適用すると

$$
 \frac1{1-u}-n^{u-1}H_n^{(u)}
 =-\zeta(u)n^{u-1}-\frac1{2n}+\frac{u}{12n^2}+O_u(n^{-4}).
$$

したがって既存の [正値性証明 §8](../../ja/generalN/beta_positivity/proof.md) で正項級数として定めた $Z(u)$ は $-\zeta(u)$ と一致する。この同定は既知の公式の直接適用である。$0<u<1$ では定義級数 $\sum j^{-u}$ は発散し、ここでの $\zeta(u)$ は解析接続した値である。$u=0$ では上の最初の二項が相殺する。$u=1$ 周辺を固定パラメータの展開だけで一様に扱うこともできない。

G. Nemes の [Error bounds for the asymptotic expansion of the Hurwitz zeta function](https://arxiv.org/abs/1702.05316) はこの特殊関数の漸近展開の剰余を扱う。一様評価に使う場合はパラメータと打ち切り次数についての仮定を確認する必要がある。この剰余は、輸送係数全体の剰余とは異なる。

## 3　一般化 Euler–Maclaurin 公式と長距離核

A. Sidi の [Euler–Maclaurin expansions for integrals with endpoint singularities, Numerische Mathematik 98 (2004), 371–387](https://asidi.cswp.cs.technion.ac.il/wp-content/uploads/sites/142/2023/03/P084_Numer.Math_.E-M.pdf) は、有限区間の端に代数的・対数的特異性を持つ関数について、台形則の展開を系統的に扱う。端点近傍の展開が分かると、非整数べきや対数項の現れ方を予測できる。元の離散解そのものが $n$ によって変化する場合には、固定した被積分関数についての展開と、離散解を連続解で置いた誤差の双方が必要である。

A. A. Buchheit と T. Keßler の [Singular Euler–Maclaurin expansion](https://arxiv.org/abs/2003.12422) は、長距離相互作用に現れる特異な因子と滑らかな因子の積の和を解析する。ここでも既知の特異因子を分離する方法が有効である。一方、本問題では距離核の対角特異性のほかに、右辺と解に由来する端点特異性が重なる。残りの因子の滑らかさを証明せずに高次の収束率を移植することはできない。

## 4　弱特異 Fredholm 方程式、Nyström 離散化、特異求積

Sidi と Israeli の [Quadrature methods for periodic singular and weakly singular Fredholm integral equations, Journal of Scientific Computing 3 (1988), 201–231](https://cris.biu.ac.il/en/publications/quadrature-methods-for-periodic-singular-and-weakly-singular-fred/) は、周期的特異関数の求積を特異・弱特異 Fredholm 方程式の解法へ伝える。この「求積から解へ」という段階は今回と共通する。ただし本研究の区間の両端は接続していない。周期延長すると入口の跳びと出口近傍の特異性を変えてしまう。

B. Wu と P.-G. Martinsson の [Zeta Correction](https://arxiv.org/abs/2007.13898) は、特異点を抜いた台形則とリーマンゼータ関数を関連づけ、滑らかな閉曲線上の境界積分方程式に対して高次補正を構成する。[滑らかな平面曲線上の弱特異核に対する Nyström 離散化の比較](https://users.oden.utexas.edu/~pgm/Pubs/2011_hao_nystrom.pdf) も、対角付近で係数を補正する複数の方式を扱う。本研究で元の有限格子に高次補正を施すと、調べたい有限サイズ効果そのものを変える。連続係数の評価器には利用できるが、未補正格子の $c_N$ を保証するためには元の重みとの差を戻す必要がある。

I. G. Graham の [Singularity expansions for the solutions of second kind Fredholm integral equations with weakly singular convolution kernels, Journal of Integral Equations 4 (1982), 1–30](https://researchportal.bath.ac.uk/en/publications/singularity-expansions-for-the-solutions-of-second-kind-fredholm-/) は弱特異畳み込み核の第二種方程式の解に生じる特異項を扱う。本研究の
$L=M_m-T_s$、$T_sg=\int |x-y|^{-s}g(y)\,dy$ は $M_m$ が非定数の乗算作用素であり、$m^{-1}$ を掛けると核が $x-y$ だけに依存する形を失う。解の正則性をそのまま引用するには追加の議論が必要である。

## 5　作用素のスペクトル近似

J. E. Osborn の [Spectral Approximation for Compact Operators, Mathematics of Computation 29 (1975)](https://www.jstor.org/stable/2005282) は、コンパクト作用素の固有値や一般化固有ベクトルの近似を扱う。ここで $s=2\beta<1/2$ なら、$T_s$ は二乗可積分核を持つのでコンパクトである。しかし $L$ には非零の乗算部分があり、$L$ 全体がコンパクトだとみなすことはできない。必要なのは平均ゼロ上での強制性、右辺と核の誤差、解と端点値への誤差伝播である。$\beta_*$ はスカラー量 $K$ の零点で、$L$ の固有値がゼロになる条件とは独立である。定数モードは全ての $\beta$ で零モードである。

## 6　有限サイズスケーリング

M. E. Fisher と M. N. Barber の [Scaling Theory for Finite-Size Effects in the Critical Region, Physical Review Letters 28 (1972), 1516](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.28.1516) は、有限サイズの臨界点の移動と丸まりを区別する。今回も $\beta_c(N)$ の移動と $\beta=\beta_*+x n^{-p_*}$ の極限は別に確認すべき事項である。

一様な余りつきで $C_n(b)=K(b)+A(b)n^{-p(b)}+o(n^{-p(b)})$ があり、$K$ の零点は単純、$A$ が連続、$p$ が局所 Lipschitz で $p_*=p(\beta_*)>0$ なら、$b=\beta_*+x n^{-p_*}$ として
$n^{p_*}C_n(b)\to K'(\beta_*)x+A(\beta_*)$ が有界な $x$ 上で一様に従う。
実際 $|p(b)-p_*|\log n=O(n^{-p_*}\log n)$ である。
これは Taylor 展開からの帰結である。最初の零点であることには領域外の符号保証、局所一意性には導関数制御などが別に必要となる。具体的な指数と振幅は、この係数の計算に依存する。

## 7　どこまで既知か

|位置付け|内容|
|---|---|
|既知の公式・方法|Hurwitz ゼータの有限シフト、べき和の漸近展開、特異求積、コンパクト作用素の近似理論|
|直接の応用|正項級数 $Z(u)=-\zeta(u)$、補正の一様式と単純零点を仮定した一次スケーリング|
|この研究の内部で既に得た結果|[既存の証明](../../ja/generalN/beta_positivity/proof.md) の格子誤差 (13)、臨界点での正の係数、最初に負となるサイズの発散則|
|この問題固有の追加導出が必要|$u=4\beta$ が解の積から現れること、$u=3\beta$ の候補が出口項から最終係数へ伝わるか、有限系の最初の正値性喪失点の位置と一意性|
|新規性未確認|同一の入口・出口条件と正規化の下での臨界指数、振幅、全サイズの符号に関する初出|

公開検索では上記各分野に加えて、power-law chain、dephasing、transport、interference、sign reversal、候補零点の数字も組み合わせた。今回確認した文献の範囲で同じ有限和の符号定理を与えるものは見当たらなかった。検索は英語の公開資料中心で、書誌・抄録のみを確認した論文もある。この比較から初出の主張は行わない。各次数の証明の成否は本研究の個別の導出と剰余評価に従う。
