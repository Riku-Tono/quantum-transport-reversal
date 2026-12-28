# β=1、N≥34、1/[20(N−1)³] < d/J < 0.3 の領域への挑戦（Claude）

[English](../../../generalN/claude_final_proof/README.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/claude_final_proof/](../../../generalN/claude_final_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

[報告書（HTML）](report.html) · [報告書（Markdown、再検証用）](report.md) · 既存資料：[前報告](../report.md)、[ChatGPT](../beta1_threshold_proof.html)、[Codex](../codex_proof/report.html)

## この段階の結論

後続の[全勾配の証明](../theta_proof/report.md)と[レビュー](../claude_theta_review/report.md)も参照してください。保存済みログの連続範囲は14〜221地点です。本文 §5 の表を作成した後に、[513地点の単独の記録](../../../generalN/claude_final_proof/results/cert03_spot512.txt)も加わりました。

- 全称命題（全ての N≥14）の完全証明には届いていない。反例も見つかっていない。
- 残った領域のうち、地点数に上限を付けた範囲を計算機援用（整数・有理数演算）で証明した。到達範囲は `python summarize_certs.py` が `results/` のログから表にする。
- 証明の骨格：F(−a)−F(a) = m₁(n)·a + 残差。主要項 m₁ は閉じた式で、残差は「流れ」（反対称行列）を与えるごとにフロベニウスノルムで上から押さえられる（報告書 §3、§4）。

## 再現手順

Python 3.13 と NumPy 2.5 だけを使う（SciPy、Matplotlib、python-flint は不要）。このフォルダーで実行する。

```powershell
python certify_F.py 13 152 1 2
```

```powershell
python certify_F.py 153 220 1 3/10
```

```powershell
python summarize_certs.py
```

`certify_F.py n_min n_max [step] [a_hi]` は、各 n について a ∈ [1/(20n³), a_hi] の全域で F(−a)−F(a) > 0 を検査し、1行ずつ出力する。NumPy は流れの候補を作るためだけに使い、判定は全て Python の整数と `Fraction` で行う。`-O` を付けると `assert` が無効になるので付けない。出力を `results/cert*.txt` に保存すると `summarize_certs.py` が拾う。

所要時間（1プロセス）：n=33 で 0.2 秒、n=100 で 5 秒、n=150 で 20 秒。n^3.3 程度で増える。複数プロセスを同時に走らせる場合は `OPENBLAS_NUM_THREADS=1`（スクリプトが既定で設定する）。

数値による検算と図：

```powershell
python check_lindblad.py
```

```powershell
python audit_strong.py
```

```powershell
python audit_weak.py
```

```powershell
python scan_numeric.py
```

```powershell
python make_figure.py
```

報告書の HTML は次で作り直せる（pandoc 3.9）。

```powershell
python summarize_certs.py --write
```

```powershell
pandoc report.md -s --mathml --embed-resources -o report.html
```

## ファイル

| ファイル | 内容 | 種別 |
|---|---|---|
| `report.md` / `report.html` | 研究報告書 | — |
| `report_template.md` | 証明書の表を差し込む前の原稿（`summarize_certs.py --write` が `report.md` を作る） | — |
| `certify_F.py` | 定理5 の証明書 | 厳密計算 |
| `summarize_certs.py` | ログから定理5 の表を作る | — |
| `selftest_certify.py` | 証明書プログラムの健全性検査（主要項を消す・流れを 0 にすると不合格になること） | 検査 |
| `core.py` | G_g、ΔF_g、m₁ の浮動小数計算 | 数値 |
| `check_lindblad.py` | 定理1 と Codex の F 極限を元の方程式で照合 | 数値 |
| `audit_strong.py`、`audit_weak.py` | 既存証明の中間不等式の検算 | 数値 |
| `scan_numeric.py`、`zeno.py`、`ansatz_test.py`、`make_figure.py` | 報告書の表と図 | 数値 |
| `explore1.py`〜`explore4.py`、`proto_flow.py`、`proto_flow2.py` | 探索に使った途中のスクリプト | 数値 |
| `results/` | 実行ログ（`cert*.txt` が証明書の出力） | — |

## 主張の区別

- **解析的証明**：報告書の定理1、命題2、定理3、定理4。
- **計算機援用証明**：定理5（`certify_F.py`）。
- **既存結果を前提にした統合**：定理6。ChatGPT の強ノイズ側と a≥2、Codex の a≤1/(20n³) と 0.3≤a<2 を使う。
- **数値的観察**：§2.3、§7、§8.3、既存証明の検算（§1）。
- **未証明**：N が到達範囲を超える場合の 1/[20(N−1)³] < d/J < 0.3。必要な補題は報告書 §8。
