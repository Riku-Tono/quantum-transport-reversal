# generalN — 量子輸送逆転の任意地点数への一般化（Claude 担当分）

3地点の結果を一般の地点数に拡張できるかを検証した初期の報告書と再現コードです。後続の証明を含めた到達点は[リポジトリの概要](../README.md)、追加証明の検算は[こちら](codex_proof/README.md)にまとめています。

## 読む順番

1. `report.html`（または `report.md`）— 報告書本体。§0 が結論、§10 が仮説ごとの判定表。
2. `fig_zero_curves.svg` — 零点曲線の図（N=3 と N=4 の違い）。
3. `results/` — 各スクリプトの実行ログ。

## 再現

Python 3.13 / NumPy 2.5 / SymPy 1.14 / mpmath 1.3（SciPy・Matplotlib は不要）。このフォルダで実行する。

```
python verify_structure.py      # 定理1・補題2・定理3 の数値検証（約1分）
python verify_three_site.py     # 三地点 A〜E の独立な記号的再導出（約2分）
python exact_strong_noise.py 1 3 13   # F_N の厳密式と境界多項式（約1分）。引数なしでは N=30 まで
python scan_beta_N.py quick     # x_c(N,β) の表と二つの閉じた式（quick を外すと大きな N も走査）
python finite_gamma.py a        # 厳密な反例（有理数演算、数秒）
python finite_gamma.py          # 有限Γの全項目（20〜40分）
python make_figure.py           # 3地点と4地点の零点曲線を再生成
python compare_13_14.py         # 13地点と14地点の流束差を比較（--svg で図を再生成）
```

`exact_strong_noise.py` は実行した範囲で `results/exact_strong_noise_beta1.json` を上書きします。保存済みの結果を変えずに13地点と14地点を検算するには、[ルートの手順](../README.md#手元で再現する)を使ってください。

小さな行列を大量に解くので、BLAS は単一スレッドの方が速い（`finite_gamma.py` は自動で設定する。
他のスクリプトを並列に走らせるときは `OPENBLAS_NUM_THREADS=1` を付ける）。

## ファイル

| ファイル | 役割 |
|---|---|
| `qtransport.py` | 中核ソルバ（リンドブラッド全解／簡約方程式／任意数型の実連立系／三角形和公式／桁落ちしない差分） |
| `verify_structure.py` | 構造定理の数値検証 |
| `verify_three_site.py` | 三地点の結果の独立再導出 |
| `exact_strong_noise.py` | 強ノイズ係数の厳密計算とシュトゥルム列 |
| `scan_beta_N.py` | 結合指数 β と地点数 N の走査 |
| `finite_gamma.py` | 有限 Γ の構造・反例・合体点・発散則・弱ノイズ極限 |
| `make_figure.py` | 図 |
| `report.md` / `report.html` | 報告書（HTML は `pandoc report.md -s --mathml --embed-resources -o report.html` で生成） |
