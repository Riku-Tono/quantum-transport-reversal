# 結論　臨界点で残るゼータ補正

[English](FINAL_REPORT.en.md) · **日本語**

結合振幅を $j^{-\beta}$ とする。[定義と監査](00_definition_audit.md) の順に極限を取った $c_N(\infty,\beta)$ が対象である。
以下 $n=N-1\ge2,\ C_n=c_N(\infty,\beta)/n^{1+\beta}$ とする。指数 $\beta$ は各章で $b$ とも書く。
一般結合に対する [隣接比の問題](../general_coupling/README.md) は別の定理である。

## PROVED　証明済み

### 1　厳密な零点で全ての有限鎖が正になる

$K(\beta)=\lim_{n\to\infty}C_n(\beta)$ は $0\le\beta<1/4$ 上で実解析的であり、**零点は唯一かつ単純**である。

$$
 0.2298032773285294<\beta_*<0.2298032773285295,\qquad
 -84.4063100<K'(\beta_*)<-84.4063096 .
$$

$K$ は零点の左で正、右で負。$1/4$ は単純極である。[04 の証明](04_critical_sign.md) では $(1-4\beta)K$ を正則に延長し、[既存検査](../beta_positivity/root/README.md) の右端 $0.23$ と極の間を [区間演算](results/pole.txt) で覆った。
真の零点で

$$
 c_N(\infty,\beta_*)>\frac{n^{5\beta_*}}{32}\quad(N\ge3),
 \qquad c_N(\infty,\beta_*)\sim A_1(\beta_*) n^{5\beta_*},
 \qquad 2.117515282630<A_1(\beta_*)<2.117515282631 .
$$

全サイズ下界には [再実行した先行証明](../../ja/generalN/beta_positivity/proof.md) を用いる。
漸近同値の理由は、連続項がゼロでも出口近くで生じる二乗の右端和誤差が正に残ることにある。
$0.2298$ は零点より小さく、$0.2298033$ は大きい。後者には十分大きい有限鎖で負になる領域がある。

### 2　最初の三つの次数と相殺

$0<\beta<1/4$ の任意のコンパクト部分区間で一様に

$$
 C_n=K+A_1 n^{-(1-4\beta)}+A_2 n^{-(1-3\beta)}
       +A_3 n^{-(1-2\beta)}+o(n^{-(1-2\beta)}).
$$

$A=(1-2\beta)^{-1},\ t=1-\beta,\ w_0=\mathrm B(t+1,t)/t$ とすると

$$
 A_1=\frac{2w_0[-\zeta(4\beta)]}{A^4}>0,\qquad
 A_2=\frac{2\zeta(3\beta)}{tA^3}<0 .
$$

[有限和とゼータの恒等式](01_exact_representation.md) で解析接続された値と収束級数を区別した。
[第三係数の式と証明](02_asymptotic_expansion.md) には [方程式の解自身の補正](03_operator_correction.md) が入る。入口の一格のずれと規格化の寄与を追うと一部が消える。
$1.9494856899<A_3(\beta_*)<1.9494856902$。
一方 $0<\beta\le0.23$ で $A_3$ は一度だけ消え、[その単根](08_numerical_verification.md) は

$$
 0.1756465071294765<\beta_3<0.1756465071294767 .
$$

従って三つの次数が常に三つの非零項になるわけではない。
$0<\beta\le0.23,\ n\ge2^{34}$ では [第二補正までの残差](07_remainder_bounds.md) は $25000n^{-(1-2\beta)}$ 以下。
$\beta=0$ では厳密に $c_N=N-2$ となる。$\beta=1/4$ で $C_n$ の主項は負の定数倍の $\log n$、$1/4<\beta<1/2$ では負の定数倍の $\zeta(4\beta)n^{4\beta-1}$ となる。

[04 §5](04_critical_sign.md) は極をまたぐ $0.23\le\beta\le0.26$ で一様に $C_n=-D(\beta)n^{4\beta-1}H_n^{(4\beta)}+R(\beta)+o(1)$ を与える。$D=2w_0/A^4$ で、$R$ は極を引いた正則部分である。極付近の幅は $1/\log n$。特に

$$
 C_n(1/4)=-D(1/4)\log n+c_0+o(1),\qquad
 2.144413<c_0<2.144415,\quad D(1/4)=0.1412021807989965\ldots .
$$

### 3　有限サイズの臨界値と二重スケーリング

$\beta_c(N)$ を $c_N\le0$ となる最初の指数とし、存在しない場合は $+\infty$ とする。十分大きい $N$ で最初の零点が存在し、$\beta_*$ の固定近傍内で唯一の単根となる。
$p=1-4\beta_*=0.08078689068588\ldots,\ X=n^{-p},\ c=-A_1(\beta_*)/K'(\beta_*)=0.0250871681\ldots$ として

$$
 \boxed{\beta_c(N)-\beta_*=cX+4c^2X^2\log n+O(X^2).}
$$

[05 の導出（修正版）](../ratio_threshold/review/05_revised.md) は $X^2$ の定数項と第三補正と同じ精度までの再帰も与える。
指数自体が動くため対数が出る。$N$ に関する単調性は仮定しない。

$$
 \boxed{\displaystyle n^p C_n(\beta_*+xX)\to A_1(\beta_*)+K'(\beta_*)x .}
$$

収束は有界な $x$ について一様。固定した $x<c$ で最終的に正、$x>c$ で負。
$x=c$ では極限がゼロとなり、次の $4A_1(\beta_*)cX^2\log n$ が正になる。
[06 の証明](06_double_scaling.md) でさらに細かい尺度と極限の順序を扱った。

## CONDITIONALLY PROVED　前提と計算環境

上記の主定理に未証明の数学的仮説は使っていない。計算機援用部分は、記載した有限不等式の検査と演算の仕様を前提とする。零点の数値区間には Arb による包含、既報の中間サイズ検査には IEEE 754 binary64 の丸めの仮定がある。形式証明支援系での検証は行っていない。
解析部分を独立に読む場合、[05](../ratio_threshold/review/05_revised.md) の局所収束則は $K$ の単純零点と微分の符号を仮定した含意としても使える。今回の係数ではそれらも [04](04_critical_sign.md) で検証済みである。

## NUMERICALLY SUPPORTED　数値的観察

[有限系の独立計算](08_numerical_verification.md) は 55 桁設定で 64 件、うち 30 件を 90 桁でも計算した。16 件は別の密行列解法と三重和で照合した。
[比較 CSV](results/comparison.csv) と [誤差の図](figures/errors.svg) に各補正後の誤差と収束傾向を記録した。
臨界点近傍で第三補正の次の次数に $2-6\beta$ が関わる可能性がある。数表だけでは対数の有無や係数を決定できない。

## DISPROVED　否定された推測

- $K$ の全域単調性。$K(0)=1<K(0.1)$ で、その後負になる。
- 臨界点で全ての補正が消えるという予想。$A_1(\beta_*)>0$ である。
- 有限サイズで補正を一つ加えるたびに近似が良くなるという予想。検証区間の中点で $n=2048$ の絶対誤差は第二補正後が約 $0.00753$、第三補正後が約 $0.02413$ である。これは漸近展開と両立する。

## OPEN　未解決

[優先順位付き課題](OPEN_PROBLEMS.md) に次の次数、臨界値の単調性、退化点と極の近傍をまとめた。
[先行研究比較](09_literature_review.md) では Euler–Maclaurin 公式や既知の求積法と、ここで行った符号付き二次形式への伝播を分けた。文献上の新規性は未確定である。

## 再現手順

リポジトリ直下で通常モードの Python 3.13、python-flint 0.9.0、mpmath 1.3.0 を使用する。既報の検査には NumPy も使う。
最初の二行で既報の全鎖証明と極までの符号を検査する。残りは [08 の詳細](08_numerical_verification.md) に対応し、保存済みの数値表だけを検査する場合は最後の行を使える。

~~~sh
python -B generalN/beta_positivity/verify.py
python -B generalN/research_zeta_asymptotics/src/pole.py
python -B generalN/research_zeta_asymptotics/src/pole_lattice.py
python -B generalN/research_zeta_asymptotics/src/sample.py
python -B generalN/research_zeta_asymptotics/src/compare.py
python -B generalN/research_zeta_asymptotics/src/third_zero.py
python -B generalN/research_zeta_asymptotics/src/third_unique.py
python -B generalN/research_zeta_asymptotics/tests/test_numerics.py
~~~

各章を一冊の HTML にするには Pandoc と [生成スクリプト](../general_coupling/build_reports.py) を用いる。
