# 量子輸送の逆転を任意の地点数で調べる

[English](../../generalN/README.md) · **日本語** · [技術付録の日英対照目次](../../APPENDICES.md)

> 検算用のファイルはリポジトリ直下の [generalN/](../../generalN/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

[概要（日本語）](../README.md) · [全範囲の証明](theta_proof/report.md) · [Claude の検討報告](claude_theta_review/report.md)

## 結合の減衰と強位相緩和係数

[符号の読み方](../README.md#結合の減衰と流束差の符号) · [結合の検算手順](../README.md#リポジトリから結合の結果を検算する)

| 調べたいこと | 資料 |
|---|---|
| 14地点で符号が変わる理由 | [定義と導出](../../generalN/general_coupling/audit/README.md) · [有理数での計算表](../../generalN/general_coupling/audit/results.csv) |
| 係数が負になる最初の地点数の発散 | [数値探索](claude_beta_star/report.md) · [全サイズの正値性](beta_positivity/proof.md) · [検算](../../generalN/beta_positivity/README.md) · [検討報告](claude_beta_positivity_review/report.md) |
| 主項が消える臨界点に残る項 | [ゼータ補正](../../generalN/research_zeta_asymptotics/FINAL_REPORT.md) · [第05章の修正版](../../generalN/ratio_threshold/review/05_revised.md) · [有限サイズの数表](../../generalN/research_zeta_asymptotics/results/comparison.csv) |
| べき乗以外の結合 | [最初の反例](../../generalN/general_coupling/README.md) · [評価の改良](../../generalN/ratio_threshold/README.md) · [地点数を変えたときの無限回の符号変化](../../generalN/ratio_next/upper/extra.md) · [折れ点のある結合](../../generalN/ratio_break/README.md) |
| 折れ点を増やすと臨界指数は下がるか | [連続極限の最小点](../../generalN/ratio_wave/global.md) · [局所比較](../../generalN/ratio_surf/local/README.md) · [数値探索](../../generalN/ratio_surf/middle/README.md) |
| 有限サイズで先にゼロになるか | [上限の一致](../../generalN/ratio_crest/upper/cutoff.md) · [有限サイズ補正](../../generalN/ratio_crest/upper/critical.md) |
| 一般の結合で正値性を保証できる範囲 | [指数 0.228 までの結果](../../generalN/ratio_peak/README.md) · [指数 0.228 での正値性](../../generalN/ratio_peak/positive/README.md) · [下界](../../generalN/ratio_peak/slope/README.md) · [上界](../../generalN/ratio_peak/upper/README.md) · [検算記録](../../generalN/ratio_peak/verification.txt) |
| 最小点の一意性と残る停留点の問題 | [最新の証明](../../generalN/ratio_current/README.md) · [数式表示版](../../generalN/ratio_current/report.html) · [検算記録](../../generalN/ratio_current/replay.txt) |

べき乗結合の初期の概算値 0.2298033 は、厳密な臨界指数を上回ります。有限サイズの零点の収束については、出口項の評価を訂正した第05章の修正版を参照してください。

### 全サイズの正値性の上限はどこで決まるか

隣接比条件のもとでは、連続極限で最小値が初めてゼロになる指数が、全サイズの正値性の上限を決めます。上限ちょうどでも、有限の $`N\ge3`$ では係数が厳密に正です。

$$
\begin{aligned}
b_{\mathrm{sup}} &= b_\infty = b_{\ast},\\
0.229634852894990732049344004111 &< b_{\ast}\\
&< 0.229634852894990732049344004181 .
\end{aligned}
$$

| 証明の順序 | 結果 |
|---|---|
| [一折れ点の臨界指数](../../generalN/ratio_tide/README.md) · [区間評価](../../generalN/ratio_tide/upper/README.md) | 折れ点の全範囲で最適な位置を決定します。 |
| [有界な停留点](../../generalN/ratio_swell/README.md) · [非有界な停留点](../../generalN/ratio_reef/README.md) | 全サイズ共通の正値性を 0.2284、さらに 0.229 まで拡張します。 |
| [大域最小性](../../generalN/ratio_current/README.md) · [再現手順](../../START_HERE.md) | 近傍と中央の評価を合わせ、臨界点で規格化した最小点が一意であることを示します。 |

各章には執筆時の未解決事項が残っています。現在も、臨界点で $`H>6\cdot10^{-6}`$ を満たす別の非定数の一階停留点が存在するかは未決定です。

## 証明の読み方

結合指数 $`\beta=1`$ の場合を扱います。総地点数は $`N`$、出口を除いた地点数は $`n=N-1`$、勾配は $`a=d/J>0`$ です。ここでいう「全勾配」は、固定した各 $`N`$ で、任意の正の勾配と再注入率に対して逆転の有限な消滅境界がないという意味です。

1. [判定量の定義と同時極限](codex_proof/F_criterion.md)で、なぜ $`F(-a)>F(a)`$ なら下り優勢の点を確保できるかを確認します。上り優勢の点は[強ノイズ側の結果](beta1_threshold_proof.html)を使います。
2. [全範囲の証明](theta_proof/report.md)の最初の表で、地点数と勾配がどの評価に対応するかを確認します。最後の範囲では[両端の寄与を合わせる計算](theta_proof/finish.md)の §4 が要点です。
3. [検討報告](claude_theta_review/report.md)の §6〜7 で、点検された論証と、既報から引き継いだ前提を確認できます。[数値照合のスクリプトと出力](claude_theta_review/README.md)も収録しています。

## 研究の経緯

各報告は作成当時の結論を残しています。途中の「未証明」は、その段階でまだ覆えていなかった範囲です。

| 報告 | その段階で得られた結果 |
|---|---|
| [初期の部分証明](codex_proof/overview.md) | 14〜33地点で全勾配を扱い、34地点以上では中間の勾配が残った |
| [主要項と残差への分解](claude_final_proof/report.md) | 地点数ごとの証明書で14〜221地点を連続して確認。[保存記録](../../generalN/claude_final_proof/results/)には257、385、513地点の個別計算もある |
| [テプリッツ行列の交換子](toeplitz_proof/report.md) | 地点数に上限を設けず、14地点以上で $`a\ge0.10`$ を保証 |
| [残差の一様評価](residual_proof/report.md) | 全勾配の保証が3,516地点まで拡大。大きな地点数と小さな勾配の同時極限も評価 |
| [有限サイズの補正](claude_residual_proof/report.md) | 小勾配の条件を $`an\le2.37`$ に広げ、3,704地点まで接続。二つの数列の上界は未確定 |
| [厳密解の列和と小勾配](delta_proof/report.md) | 列和の減衰率を評価。別に $`an\le6.75`$ まで広げ、[14,034地点まで接続](delta_proof/coverage.md) |
| [両端の寄与と対角補正](theta_proof/report.md) | 残った範囲で混合項の打ち消しを使い、すべての $`N\ge14`$ と $`a>0`$ で $`\Delta F/a\ge0.01`$ を導出 |
| [Claude によるレビュー](claude_theta_review/report.md) | 最後の不等式と検算コードを点検。既報の解析補題の一部は再点検の対象外 |

### 証明書を確認する

リポジトリのルートから実行する[一括検算の手順](../README.md#逆転の証明を検算する)を参照してください。各段階の記録は [初期の検算](codex_proof/README.md)、[地点数別の証明書](claude_final_proof/README.md)、[残差の検算](residual_proof/README.md)、[最終評価の計算結果](../../generalN/theta_proof/finish.txt) にあります。

## 初期の報告書と数値例

1. [初期報告](report.md)（[HTML](report.html)）の §0 に当時の結論、§10 に仮説ごとの判定表があります。
2. [零点曲線の図](../../generalN/fig_zero_curves.svg)で3地点と4地点の違いを比較できます。
3. [計算記録](../../generalN/results/)には下記のスクリプトの出力があります。

### 初期計算の再現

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

`exact_strong_noise.py` は実行した範囲で `results/exact_strong_noise_beta1.json` を上書きします。保存済みの結果を変えずに13地点と14地点を検算するには、[日本語版の再現手順](../README.md#逆転の例を試す)を使ってください。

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
| `report.md` / `report.html` | 報告書（英語版 HTML は `python build_reports.py generalN` で生成） |

[英語版 HTML の生成スクリプト](../../generalN/build_reports.py) は、Markdown がある報告書を対象とします。`generalN/` で `python build_reports.py` を実行すると、英語版10件を再生成します。日本語版はこのフォルダに保存しています。
