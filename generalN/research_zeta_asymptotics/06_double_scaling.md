# 06　二重スケーリングと符号

[English](06_double_scaling.en.md) · **日本語**

$p=1-4\beta_*=0.08078689068588\ldots$、$X=n^{-p}$ とする。
実数 $x$ が任意の有界閉区間を動くとき、一様に

$$
 \boxed{\displaystyle
 n^p\, C_n(\beta_*+x X)\ \longrightarrow\
 \mathcal F(x)=A_1(\beta_*)+K'(\beta_*)x .}
$$

実際 $K(\beta_*+xX)=K'_* xX+O(X^2)$ であり、第一補正を $X$ で割ると
$A_1(\beta_*+xX)\exp(4xX\log n)$。
指数の移動は一様にゼロに近づく。残りは [一様展開](02_asymptotic_expansion.md) から $o(X)$。
等価な規格化 $c_{n+1}(\infty,\beta_*+xX)/n^{5\beta_*}$ でも $e^{xX\log n}\to1$ のため同じ極限となる。

## 境界上で残る項

$c=-A_{1,*}/K'_* =0.0250871681\ldots$ とする。
固定した $x<c$ では十分大きなサイズで正、$x>c$ では負。その区分は $c$ から正の距離を置いた任意の有界閉集合上一様である。
ちょうど $x=c$ でも、[05](05_finite_size_scaling.md) と同じ Taylor 展開により

$$
 C_n(\beta_*+cX)
   =4 A_{1,*} c X^2\log n+O(X^2)>0
$$

が十分大きな $n$ で成立する。次の細かい尺度では

$$
 \frac{C_n(\beta_*+cX+y X^2\log n)}{X^2\log n}
 \longrightarrow K'_* y+4 A_{1,*} c
$$

が有界な $y$ について一様に成り立つ。新たな境界は $y=4c^2$ である。

## 極限の順序

$C_n$ 自身は $\beta_*$ 近傍で一様収束するので、$b\to\beta_*$ と $n\to\infty$ の極限は交換できて値は 0 である。
符号については違う。有限 $n$ を固定して $b\downarrow\beta_*$ とすれば正であり、先に $n\to\infty$ とすれば右側の固定 $b$ で負となる。
これが幅 $n^{-p}$ の臨界領域を区別する理由である。

反対に固定した $b>\beta_*$ に対する最初の負のサイズ $N_c(b)$ は、
$b\downarrow\beta_*$ で $N_c(b)\sim[c/(b-\beta_*)]^{1/p}$ となる。
これは [先行証明 §9](../../ja/generalN/beta_positivity/proof.md) の結果と一致する。ここでも $N$ に関する係数の単調性は使っていない。
