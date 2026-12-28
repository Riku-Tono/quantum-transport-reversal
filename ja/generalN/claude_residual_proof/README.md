# 最後の二不等式の検討（Claude、2026-12-28）

[English](../../../generalN/claude_residual_proof/README.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/claude_residual_proof/](../../../generalN/claude_residual_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

後続の[全勾配の証明](../theta_proof/report.md)は、ここで検討した二不等式の全称証明を必要としない方法で結論を導いています。

[報告](report.md) を参照。対象は [../residual_proof/reduction.md](../residual_proof/reduction.md) の条件 I（ $P_n\le2.58$, $n\ge3516$ ）と条件 II（ $Q_m\le2.18$, $m\ge5000$ ）。

**全称証明は未完。** このフォルダーにあるのは、(1) 既存の定数だけで言える小さな厳密な拡張、(2) 帰着を弱める不等式と恒等式、(3) 浮動小数の数値実験、(4) 未完の箇所の一覧である。

## ファイル

| ファイル | 種類 | 内容 |
|---|---|---|
| [report.md](report.md) | 文書 | 結論、数表、補題、未完の箇所 |
| [corollary.py](../../../generalN/claude_residual_proof/corollary.py) | 有理数の検査 | 系 C： $n\ge3516,\ 0<an\le2.37$ で $\Delta F/a>0.0103$ |
| [targets.py](../../../generalN/claude_residual_proof/targets.py) | 有理数の検査 | 一様評価が示せた場合に足りる目標値（§5.1） |
| [check_framework.py](../../../generalN/claude_residual_proof/check_framework.py) | 浮動小数 | 定義からの $\Delta F$ と残差表示の照合 |
| [identities.py](../../../generalN/claude_residual_proof/identities.py) | 浮動小数 | 補題 B などの恒等式の検算 |
| [explore_P.py](../../../generalN/claude_residual_proof/explore_P.py), [explore_Q.py](../../../generalN/claude_residual_proof/explore_Q.py) | 浮動小数 | $P_n$, $Q_m$ の再現 |
| [edge_sharp.py](../../../generalN/claude_residual_proof/edge_sharp.py) | 浮動小数 | edge.md (2),(4) の値と余裕 |
| [leak.py](../../../generalN/claude_residual_proof/leak.py), [delta_part.py](../../../generalN/claude_residual_proof/delta_part.py), [diag_corr.py](../../../generalN/claude_residual_proof/diag_corr.py) | 浮動小数 | 有限サイズ補正の分解 |
| [direct.py](../../../generalN/claude_residual_proof/direct.py) | 浮動小数 | 定義からの $\Delta F/a$ |
| [common.py](../../../generalN/claude_residual_proof/common.py) | 部品 | 厳密解、端の核、候補の生成 |
| [results/](../../../generalN/claude_residual_proof/results/) | 記録 | 上の各スクリプトの出力 |

「浮動小数」と書いたものは丸めを管理していない実験であり、不等式の証明には使えない。

## 実行

Python 3.13 と NumPy 2.5 で実行した。有理数の検査は標準ライブラリだけで動く。

~~~text
python -X utf8 -B corollary.py
python -X utf8 -B targets.py
python -X utf8 -B check_framework.py
python -X utf8 -B identities.py 50 200 800
python -X utf8 -B explore_P.py 128 256 512 1024 2048 3516 6000 8192
python -X utf8 -B explore_Q.py 128 256 512 1024 2048 4096 5000 8192
python -X utf8 -B edge_sharp.py 5000
python -X utf8 -B leak.py 256 1024 2048 4096
python -X utf8 -B delta_part.py 256 1024 2048 4096
python -X utf8 -B diag_corr.py 256 1024 2048
python -X utf8 -B direct.py 8192 2.3 3.4 4.5 6.4 12.8
~~~

添字 8192 の計算は 1 件あたり数分かかり、メモリーを 10 GB ほど使う。既存のフォルダーのファイルは変更していない。
