# 補題 A　臨界点を含む全サイズの正値性

[English](README.en.md) · **日本語**

[全証明と付録を収めた HTML](../../ja/generalN/beta_positivity/proof.html) · [証明の Markdown](../../ja/generalN/beta_positivity/proof.md) · [一括実行の記録](verification.txt)

[既報の有限和](../../ja/generalN/claude_beta_star/report.md) について、$n=N-1$ とすると

$$
 0\le\beta\le\beta_*,\quad n\ge2
 \quad\Longrightarrow\quad c_N(\infty,\beta)>n^{5\beta}/32.
$$

$\beta_*$ は連続係数 $K$ の最初の零点で、
$0.2298032773285294<\beta_*<0.2298032773285295$。
丸めた $0.2298033$ は証明範囲外で、$N=2^{400}+1$ で負になる。

## 再検証

リポジトリのルートから実行する。動作確認環境は Python 3.13.17、NumPy 2.5.5、python-flint 0.9.0。
パッケージが未導入なら次の一行で用意できる。

~~~sh
python -m pip install numpy==2.5.5 python-flint==0.9.0
~~~

検証は次のコマンドで行う。リポジトリ直下の .codex_math_dependencies もモジュール探索先に含める。

~~~sh
python -B -u generalN/beta_positivity/verify.py
~~~

最後に「PASS all checks」と表示し、終了コード 0 を返す。
検証順序と役割は次の通りである。

|検証箇所|何を保証するか|計算法|
|---|---|---|
|[小さい鎖](small/README.md)|$2\le n\le1024$|隣接差に対する整数の上下解、整数多項式積|
|[中間の鎖](blocks/README.md)|$2^{10}\le n\le2^{34}$|17 領域の区分定数の上下解、外向き誤差評価|
|[連続方程式](root/README.md)|$K$ の零点の存在と一意性、丸め値の符号|Arb の実数球、残差評価、補間剰余|
|[臨界定数](root/critical.py)|端点での主要係数、傾き、発散指数|実数球、級数の剰余評価|
|[大きい鎖](../../ja/generalN/beta_positivity/proof.md)|$n\ge2^{34}$|解析的な不等式。定数の比較は [verify.py](verify.py) でも有理数で検算|

最初の二つは両方とも $0\le\beta\le0.23$ の全区間で $c_N/n^{1+\beta}>1/32$ を確認する。
中間域では通常の IEEE 754 binary64 の四則演算と非負和を前提とする。候補作成の近似解は検査で改めて上下解であることを確認する。数式の導出は本文と各付録に記載しており、証明支援系による形式検証は行っていない。

## HTML の再生成

証明の閲覧にネット接続は不要である。原稿を編集した場合は Pandoc とリポジトリの共通スタイルを使って再生成できる。

~~~sh
python -B generalN/beta_positivity/build.py
~~~

このコマンドは本文と三つの付録の数式数とリンク先も照合する。
