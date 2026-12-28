# 検証の再現手順

[統合報告書](report.html) と [要約・判定量の定義](report.md) を参照。計算の対象は $\beta=1$、内部地点数 $n=N-1$、無次元勾配 $a=d/J$ である。各スクリプトは証明中の有限個の不等式や区間の接続を検査する。解析部分の論証も含めて結論が成り立つ。

## 実行環境

Python 3.13.17、NumPy 2.5.5、python-flint 0.9.0 で実行した。区間演算には python-flint の Arb を使う。親ディレクトリーに `.codex_math_dependencies` があれば区間計算のスクリプトで読み込む。通常の Python 環境へのインストールでもよい。最適化オプション `-O` は外し、`PYTHONOPTIMIZE` を未設定にする。前報の [finite.py](../toeplitz_proof/finite.py) を隣のフォルダーに置く。

## 一括再計算

このフォルダーで以下を実行する。[reproduce.py](reproduce.py) は各コマンドの終了コードと出力を確認し、新しい記録を `rerun` フォルダーに保存する。配布時の記録は上書きしない。

~~~text
python -X utf8 -B reproduce.py
~~~

| 検証内容 | スクリプトと引数 | 保存済みの結果 |
|---|---|---|
| 前報の中勾配の不等式 | [../toeplitz_proof/finite.py](../toeplitz_proof/finite.py) | [previous.txt](previous.txt) |
| 固有基底での対角成分 | [diagonal.py](diagonal.py) | [diagonal.txt](diagonal.txt) |
| 偶の流れの行列 | [Z_bounds.py](Z_bounds.py) | [Z_bounds.txt](Z_bounds.txt) |
| 極限の二乗積分と内積 | [limit.py](limit.py) | [limit.txt](limit.txt) |
| 528 個の内部地点数、 $0<an\le32$ | [sizes.py](sizes.py) `13 540 32` | [sizes32.txt](sizes32.txt) |
| 中・大勾配と端の補正 | [verify.py](verify.py)、[edge.py](edge.py) | [verify.txt](verify.txt) |
| 小勾配の定数と区間の接続 | [check.py](check.py) | [checks.txt](checks.txt) |

個別に再計算する場合は各スクリプト名の前に `python -X utf8 -B` を付ける。`check.py` は引数なしで保存済みの `sizes32.txt` と `verify.txt`、フォルダーを引数に渡すとその中の同名ファイルを読む。これは二つの出力を照合する検査なので、一括再計算には上記のコマンドを使う。

NumPy は反対称行列の候補を作る段階にも使う。候補の丸め後に整数と有理数で誤差を抑える。数値ライブラリーの違いで候補が変わり、下界の末尾が変動する可能性がある。評価方法は [有限サイズの付録](finite_sizes.md) と [端の補正の付録](edge.md) を参照。

## 文書の再生成

Pandoc 3.9.0.2 を用いた。[build.py](build.py) は Markdown を結合して見出しへのリンクを付け替え、数式を MathML に変換する。スタイルは [既報の CSS](../codex_proof/style.html) を使う。数式の表示に外部サーバーは不要である。

~~~text
python -X utf8 -B build.py
~~~
