# theta_proof の査読（2026-12-28）

[English](../../../generalN/claude_theta_review/README.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/claude_theta_review/](../../../generalN/claude_theta_review/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

[../theta_proof](../theta_proof/report.md) の証明（β = 1、N ≥ 14、全ての正の勾配で ΔF/a ≥ 0.01）を査読した記録。
結論は [report.md](report.md) の §0（[HTML 版](report.html)）。既存のファイルは変更していない。

スクリプトはすべて浮動小数の実験で、証明ではない。主張された上界と実際の行列の値を比べるために使う。

| ファイル | 内容 | 記録 |
|---|---|---|
| [width.py](../../../generalN/claude_theta_review/width.py) | 幅 m の厳密解から theta.md、alt.md、weighted_v.md、correction.md、finish.md (2) の表の量を測る。`--lev` で奇符号の関数をレビンソン法で求め、`--sym` で極限記号のテプリッツ行列と比べる | results/width_6652.txt、width_6652_sym.txt、width_8192_sym.txt |
| [chain_check.py](../../../generalN/claude_theta_review/chain_check.py) | 鎖全体で残差と射影を作り、二方向を除いた分解、edge.md (1)、finish.md (3) と §4 を照合する | results/chain_check.txt |
| [symbols.py](../../../generalN/claude_theta_review/symbols.py) | 極限記号 q、β、D_s、Y_s、Q_0 の独立の求積。joint.md §1 の表を照合する | results/symbols.txt、slopes.txt |
| [assemble.py](../../../generalN/claude_theta_review/assemble.py) | finish.py の合算を mpmath で書き直したもの。幅を増やしたときの下界、各入力への感度、M(n) > 2.219 | results/assemble.txt、assemble_measured.txt |
| [small_check.py](../../../generalN/claude_theta_review/small_check.py) | delta_proof/small675.md の各式を鎖全体の行列で確かめる | results/small_check.txt |

results/aux_lemmas.txt と results/formula7.txt は既報の補助補題の数値確認、results/direct_band.txt は
[../claude_residual_proof/direct.py](../../../generalN/claude_residual_proof/direct.py) による帯の内側での ΔF/a の直接計算である。

`width.py` と `chain_check.py` は [../claude_residual_proof/common.py](../../../generalN/claude_residual_proof/common.py) を読み込む。
