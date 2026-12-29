# Reproducing the transport and coupling results

[English overview](README.md) · [日本語](ja/README.md) · [Bilingual appendix index](APPENDICES.md) · [Global minimum](generalN/ratio_current/README.en.md) · [English report with equations](generalN/ratio_current/report.en.html) · [How to cite](CITATION.cff)

Version 1.1.0 adds the complete English technical appendices. The mathematical results and verification programs are unchanged from version 1.0.0.

Start in the folder containing this file. Use **standard CPython 3.13** with pip and venv. Keep Python assertions enabled. On Windows you can use `py -3.13` in place of `python`.

| Goal | Command | What is checked |
|---|---|---|
| Check the extracted files | `python -X utf8 -B reproduce.py --verify-only` | SHA-256 of the files listed in `SHA256SUMS` |
| Try four examples | `python -X utf8 -B reproduce.py --setup --examples` | Two figures, a four-site counterexample, a coefficient bound and root counts |
| Reproduce earlier results | `python -X utf8 -B reproduce.py --setup` | The examples, 50 coupling checks and 17 checks of the reversal proof |
| Check the new theorem | `python -X utf8 -B reproduce.py --setup --current` | Short-distance, endpoint, local and central estimates for the global minimum, using MSVC x64 |

Both main commands are needed to cover both sets of checks. The default command uses only Python packages. The last command also requires the **x64 Native Tools Command Prompt for Visual Studio 2022**, with the C++ tools installed. It compiles the three interval programs in a temporary directory. An unused earlier entry point may trigger compiler warning C4715. The verification programs do not call that entry point.

Each command with `--setup` creates a temporary environment, uses [four pinned dependencies](requirements.txt) and removes the environment on exit. The portable package and the archived source require compatible wheels from a package index. The Windows x64 offline package includes all four wheels. Neither edition bundles Python or Visual Studio. Use a short extraction path and allow several minutes per suite. Add `--serial` for lower concurrency. A successful run ends in `PASS`.

## What to look for

- **Examples.** The 14-site curves cross at a dephasing rate of 20.88488 in units of J. The four-site example gives the signs −, +, −. The minimum of 65 transformed coefficients is 8142. The positive root counts at 13 and 14 sites are 1 and 0.
- **Earlier results.** Look for `PASS 50 coupling checks` and `PASS: 17 proof checks matched the saved records`. Use `--couplings` or `--proofs` with `--setup` to select one group. Some comparisons use saved quadrature sums. See the [check descriptions](README.md#check-the-coupling-results-from-a-clone).
- **Global minimum.** Look for `PASS 31 of 31 position intervals, 36 peak checks` and `PASS current chapter, with the cited earlier lemmas`. The optional `--current-quick` command instead checks one central interval and omits the large short-distance checks. It is a smoke test only.

The proof requires round-to-nearest IEEE 754 binary64 without reassociation or contraction of multiply-add operations. The current chapter uses saved quadrature sums, trial-density tables and local row tables. The [manual build and replay instructions](generalN/ratio_current/README.en.md#4-replaying-the-checks) explain how to recompute these tables and run the second triangle implementation. The analytical lemmas require separate review. These computations have not undergone independent peer review or proof-assistant verification.

## Reading the archive

Open [the English report](generalN/ratio_current/report.en.html) or [the Japanese report](generalN/ratio_current/report.en.html) in a browser with MathML support. Each contains the ten parts of the final argument and an embedded diagram. Keep the extracted folders together for links to programs, earlier results and data. The [research index](generalN/README.md) places earlier conjectures and partial bounds in chronological context.

## 日本語での再現手順

展開したフォルダーで、標準の CPython 3.13、pip、venv を使用します。検算は次の2系統です。

1. `python -X utf8 -B reproduce.py --setup` で計算例4件、結合の検算50件、逆転の検算17件を実行します。
2. 最新章には Visual Studio 2022 の C++ 開発環境も必要です。x64 Native Tools Command Prompt を開き、同じフォルダーで `python -X utf8 -B reproduce.py --setup --current` を実行します。中央の31区間とピーク36件を含む検査です。

Windows x64 オフライン版には Python パッケージ4種が入っています。Python と Visual Studio は別途必要です。最新章では保存済みの求積和、試行密度表、近傍の行表を使います。[保存値の再計算と証明範囲](generalN/ratio_current/README.en.md)を参照してください。
