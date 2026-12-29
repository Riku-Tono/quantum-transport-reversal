# 一般結合の先行研究と適用範囲

[English](literature.en.md) · **日本語**

## 1　調査範囲

英語の論文・専門書の公開情報、著者原稿、arXiv で weighted graph Laplacian, inverse-positive matrix, Robinson similarity, Toeplitz, Hausdorff moment sequence, total positivity, regular variation, nonlocal graph limit を照合した。長距離結合と輸送、干渉、符号反転に関する語でも探索した。専門書全章を通読した調査や、有料データベースでの網羅的な被引用調査までは行っていない。個々の手法と、この有限和の符号を判定する命題を分けて整理した。

## 2　既知の結果を直接使える部分

### 行列解析、グラフラプラシアン、離散不等式

重み $w_{ij}=f(|i-j|)^2$ に対する $x^TLx=\sum_{i<j}w_{ij}(x_i-x_j)^2$ と、連結性から平均ゼロ空間で正定値となることは標準的である。D. A. Spielman の [Spectral and Algebraic Graph Theory、第3章](https://cs-www.cs.yale.edu/homes/spielman/sagt/sagt.pdf#page=53) に重み付き二次形式の説明がある。ここでは $w_{ij}\ge w_{\min}>0$ なら平均ゼロ上で $L\ge n w_{\min}I$ が直ちに従う。この評価は解の存在と安定性を保証するが、符号の異なる三角形重みを含む $c_N$ の符号は決めない。

非対角成分が非正で狭義行対角優位な差分方程式では、正の対角成分と合わせて逆行列の非負性を使える。N. J. Higham の [What Is an M-Matrix?](https://nhigham.com/2021/03/16/what-is-an-m-matrix/) は非特異 M 行列と逆行列の符号を解説している。今回の [隣接差の式](experiments/README.md) では行和が正なので、負の最小成分を仮定するだけで同じ比較原理を証明できる。元の $L$ 自体には定数の零モードがあり、そのまま逆行列を使うことはできない。

### Toeplitz 構造、非局所作用素

単調非増加な $f$ では $f(|i-j|)^2$ の対角に十分大きな値を補うと、対角から離れるほど値が下がる Robinson 類似度行列であり Toeplitz 行列でもある。M. Laurent と M. Seminaroti の [Robinson 行列と Toeplitz 構造を持つ二次割当問題](https://arxiv.org/abs/1407.2801) では、対応する非類似度行列などの仮定の下で置換の最適性を示している。本問題の $L$ は境界に応じて対角の次数が変わり、一般には Toeplitz 行列ではない。さらに $u,v$ 自体も $f$ に依存する。固定行列の置換に関する結論から、べき型が最悪の減衰分布になるとは言えない。

G. S. Medvedev の [The nonlinear heat equation on dense graphs and graph limits](https://arxiv.org/abs/1302.5804) は、重み付きグラフの動的方程式を非局所な連続方程式に移す研究である。区分定数関数に埋め込んで作用素を比べる考え方は共通する。本問題で必要なのは定数モードを除いた定常方程式の逆と、端点に集中する右辺を含む量の評価である。時間発展の収束だけでこれらの項の誤差や符号は決まらない。

### 完全単調性、正則変動

Hausdorff のモーメント条件により、$(f_{j+1})_{j\ge0}$ の離散完全単調性は $[0,1]$ 上の非負測度によるモーメント表示に対応する。J.-G. Liu と R. L. Pego の [On generating functions of Hausdorff moment sequences](https://arxiv.org/abs/1401.8052) の冒頭を参照。今回使う方向は、$f_j=\int t^{j-1}\,d\mu(t)$ に差分を作用させるだけで示せる。二乗の遷移率にも積測度と写像 $(s,t)\mapsto st$ によって同種の表示が成り立つ。一方で $L^{-1}$ に相当する解や三角形項は混合に関して線形ではない。

正則変動については Bingham、Goldie、Teugels の [Regular Variation、第1章](https://www.cambridge.org/core/books/abs/regular-variation/karamata-theory/3AE606B1554DD31F5211C1FFE0F0B3C7) と、数列の比に焦点を当てた Hammond、Omey の [Regular Variation and Raabe](https://arxiv.org/abs/1808.01898) を参照した。$f_{\lfloor\lambda r\rfloor}/f_r\to\lambda^{-\alpha}$ は有限個の項を変えても変わらない。今回の比制約からは望遠鏡積で $(i/j)^b\le f_j/f_i\le1$ が全ての $i<j$ で従う。従って正則変動も仮定するなら $0\le\alpha\le b$。逆向きは一般には成り立たず、有限距離での急変を制限するために別の仮定が要る。[反例](experiments/README.md) では指数 0 でも厳密な負値が現れる。

## 3　全正性を使う場合の落とし穴と厳密反例

以下の全正性は、添字を昇順に取った任意の有限正方小行列の行列式が狭義に正であることを指す。Belton、Guillot、Khare、Putinar の [Totally positive kernels, Pólya frequency functions, and their transforms、例 2.3](https://arxiv.org/pdf/2006.16213#page=7) にある一般化 Vandermonde 行列の全正性を使う。二種類の配列で独立に反例を与える。

**Toeplitz 配列。** $f_r=2^{1-r^2}$ として配列だけに $f_0=2$ を補う。$i,j$ を増加順に取れば

$$
 f_{|i-j|}=2\,2^{-i^2} (2^{2i})^j 2^{-j^2}
$$

は正の行列因子を各行と各列に掛けた一般化 Vandermonde 行列である。従って全正であり、成分ごとに二乗した配列も同じ理由で全正である。それでも $c_7\approx -0.15958067<0$。配列に補った対角値は有限和の計算に入らない。対角をゼロにした行列自体やラプラシアンの全正性は主張していない。

**Hankel 配列。** $f_r=r^{-4}$ のとき

$$
 f_{i+j+1}=\int_0^1 t^{i+j}\frac{(-\log t)^3}{6}\,dt,\qquad i,j\ge0.
$$

任意の次数 $k$ の小行列式は、行列式の積を展開して積分すると、
$0<t_1<\cdots<t_k<1$ 上で $\det(t_\ell^{i_a})_{a,\ell}\det(t_\ell^{j_a})_{a,\ell}$ を上記の積測度で積分したものになる。全立方体では $k!$ 回ずつ現れるので順序領域上でこの係数は消える。各行列式が正であり測度の密度も正なので狭義の全正性を得る。それでも $c_6\approx-0.00143159<0$。

数値表示の符号は [有理数の検証記録](experiments/total_positivity.csv) にある。再現にはリポジトリ直下で次を実行する。

~~~sh
python -B generalN/general_coupling/experiments/total_positivity.py
~~~

これらは、どちらか一つの配列の全正性を単独で十分条件にする主張の反例である。二つの反例で用いた $f$ は互いに異なる。局所比を小さい $b$ で制限する仮説は否定していない。

## 4　残る独自の議論と新規性

二次形式、M 行列、モーメント表示、一般化 Vandermonde の行列式の符号は既知である。三次式への消去、単調な先頭列での許容区間、$N\le5$ の係数検査、最小反例 $N=6$ と上の二つの配列の反例には、ここで定義した $c_N[f]$ に固有の計算が必要である。今回調べた資料中に、同じ有限和・境界条件・極限順序でこれらの結論を与える文献は確認できなかった。世界的な初出や網羅的な新規性は未確認である。
