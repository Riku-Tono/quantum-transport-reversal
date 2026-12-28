# β=1 の追加検証

[English](../../../generalN/codex_proof/README.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/codex_proof/](../../../generalN/codex_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

ここでは初期の部分証明を扱います。その後の[全範囲の証明](../theta_proof/report.md)と[検討報告](../claude_theta_review/report.md)も参照してください。

[結論と証明を開く](report.html) · [結論の Markdown](overview.md) · [前の報告書](../beta1_threshold_proof.html)

## 再現方法

このフォルダーを作業場所にする。Python 3.13、NumPy 2.5.5、python-flint 0.9.0 で検査した。整数・有理数の検査には Python の assert を使うため、最適化オプションは付けない。標準の環境に依存パッケージがない場合は次で準備できる。

```powershell
python -m pip install -r requirements.txt
```

以下のプログラムは独立して実行できる。`exact_F.py` と `strong_r.py` は同じフォルダーの `weak_bernstein.py` から関数を読み込む。時間のかかるものは地点数を一つずつ指定してもよい。

| 目的 | コマンド | 今回の出力 |
|---|---|---|
| 25〜30地点の両係数 | `python weak_bernstein.py 25 30 AB` | [A](../../../generalN/codex_proof/exact_A.txt) · [B](../../../generalN/codex_proof/exact_B.txt) |
| 新しい十分条件の整数証明 | `python exact_F.py 31 33` | [31〜33](../../../generalN/codex_proof/exact_F.txt) |
| 別経路の照合 | `python exact_F.py 25 25` | [25](../../../generalN/codex_proof/exact_F_25.txt) |
| 全ての出口ノイズ比での強ノイズ側 | `python strong_r.py 25 33` | [25〜32](../../../generalN/codex_proof/strong_r.txt) · [33](../../../generalN/codex_proof/strong_r_33.txt) |
| 強ノイズの一般結果の計算部分 | `python strong_limit_original.py` | [元の報告書のコードを再実行](../../../generalN/codex_proof/strong_limit.txt) |
| 0.3〜0.9 の下り上界 | `python upper_dual.py` | [上界](../../../generalN/codex_proof/upper_dual.txt) |
| 0.3〜0.9 の上り下界 | `python mode_lower.py` | [下界](../../../generalN/codex_proof/mode_lower.txt) |
| 0.9〜2 の比較 | `python certify_modes.py` | [区間の判定](../../../generalN/codex_proof/bounds_log.txt) |
| 小勾配の証明に使う定数 | `python check_small_gradient.py` | [定数](../../../generalN/codex_proof/small_log.txt) |
| 新しい極限の数値照合 | `python verify_F.py` | [数値例](../../../generalN/codex_proof/check_F.txt) |

多項式の出力では地点数、対象、次数、（区間数、最大の深さ）、秒数の順に記録した。時間は実行環境で変わる。出力中の小数は表示用。区間演算で浮動小数点の候補が不適切な場合は検査が停止する。数値照合専用の `verify_F.py` は証明の判定には使わない。

## 各証明のファイル

- [小勾配の解析](small_gradient.md)
- [0.3〜0.9 の下り側](commutator_dual.md) · [上り側](mode_lower.md)
- [0.9〜2 の比較](modes_proof.md)
- [内部と出口のノイズの同時極限](F_criterion.md)
- [有限サイズの整数証明](finite_proof.md)

`strong_limit_original.py` は前の追加報告書に収録された `strong_limit.py` と同じ内容。前提となるモデルの詳細は [元の報告書](../report.md)、強ノイズ側と吸収系の式は [前の追加報告](../beta1_threshold_proof.html) にある。
