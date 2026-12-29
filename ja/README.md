# 量子輸送の逆転と出口ノイズ

[English](../README.md) · **日本語**

**出口のノイズを強めれば、上りのほうが下りより流れやすくなる「逆転」を消せるでしょうか。**

距離に反比例する結合を持つ量子鎖で、入口と出口を固定し、エネルギー勾配の向きだけを変えて定常流束を比べます。

3地点では、出口のノイズがほかの地点の **約2.915倍** になるところに、逆転が消える境界があります。**14地点以上では、どの正の勾配でも、このような有限の境界はありません。** 出口のノイズ比を十分大きな有限値に固定しても、全体のノイズを変えると上りと下りの優劣が入れ替わります。

**2026年12月29日更新**　[距離ごとに結合の減衰率を変えても](#距離によって減衰率を変える場合)、指数の上限が **0.228** なら、3地点以上のすべての有限鎖で強位相緩和係数は正です。正値性の限界は連続極限で決まり、その限界でも有限鎖の係数は正に保たれます。

[逆転の証明](#証明の到達点) · [一般結合の上下界](#距離によって減衰率を変える場合) · [再現用ZIP](#手元で再現する) · [研究資料](#研究資料)

## 13地点と14地点で何が変わるか

出口のノイズをほかの地点の100倍に保ったまま、全体のノイズを強めます。下の計算では、14地点の流束差は $\Gamma/J \approx 20.88488$ で負から正に変わります。13地点では、図に示したすべての計算点で下りが優勢です。

![出口ノイズ比100での流束差。14地点の実線は約20.885でゼロを横切り、13地点の破線は図の範囲でゼロより下にある。](../generalN/fig_13_14.svg)

**図の読み方**　上りの流束から下りの流束を引いた値を $\Delta\Phi$ とします。横軸は $g=\Gamma/J$ です。強いノイズで小さくなる差を見やすくするため、縦軸は $\Delta\Phi/J$ に正の数 $10^4 g^3$ を掛けています。符号と交点は変わりません。[図の計算コード](../generalN/compare_13_14.py)

この違いは強ノイズ極限にも現れます。極限 $\Gamma\to\infty$ で流束差の符号を決める係数は、13地点では出口ノイズ比 $r\approx56.92345$ で符号を変え、14地点では正の $r$ に零点を持ちません。[多項式による根の数え上げ](../generalN/results/exact_beta1_log.txt)

## 何を「逆転」と呼ぶか

入口を地点 $1$、出口を地点 $N$ とします。上りと下りの違いは、隣の地点に進むごとにエネルギーが $d$ ずつ上がるか、下がるかです。

| 記号 | 意味 |
|---|---|
| $N$ | 入口と出口を含む総地点数 |
| $J,\ \beta$ | 地点 $i,j$ の結合は $J/\lvert i-j\rvert^\beta$。逆転の定理では $\beta=1$ |
| $a=d/J$ | 結合の強さを単位にした勾配の大きさ |
| $\Gamma,\ r$ | 出口以外の純位相緩和率は $\Gamma$、出口だけ $r\Gamma$ |
| $\kappa$ | 出口から入口への再注入率 |
| $\Phi_\pm=\kappa\rho^{\mathrm{ss}}_{NN,\pm}$ | 定常流束。添字の ＋ が上り、− が下り |

$J,d,\kappa>0$ とします。出口ノイズ比 $r\ge0$ を固定して $\Gamma>0$ を動かしたとき、流束差 $\Delta\Phi=\Phi_+-\Phi_-$ が正と負の両方をとれば **逆転** です。ゼロに触れるだけの点は数えません。

逆転が起こる $r$ の集合に上限がなければ、**有限の消滅境界がない** といいます。これは「すべての $r$ で逆転する」より弱い主張です。

## 証明の到達点

結合指数 $\beta=1$ とし、各 $N\ge14$ と正の $J,d,\kappa$ を固定します。[全勾配の証明](generalN/theta_proof/report.md)と既報を合わせると、ある有限の $r_0$ が存在し、それを超えるすべての有限な $r$ について次が成り立ちます。

$$
\exists\,0<\Gamma_1<\Gamma_2<\infty,\qquad
\Delta\Phi(\Gamma_1,r)<0<\Delta\Phi(\Gamma_2,r).
$$

この $r_0$ は $N,d/J,\kappa/J$ に依存してよく、交点が一つとは限りません。[14〜24地点](generalN/beta1_threshold_proof.html)の全勾配と、[25〜30地点](generalN/codex_proof/finite_proof.md)の $0<a<2$ では、より強く、すべての有限な $r\ge0$ で逆転が保証されています。

### 何が最後の課題だったか

十分強いノイズで上りが優勢になることは、[強ノイズ側の解析](generalN/codex_proof/overview.md)で示されていました。必要だったのは、同じ出口ノイズ比で **下りが優勢になる点** を、すべての地点数と正の勾配で保証することです。

そのために、内部の行列から計算する[判定量](generalN/codex_proof/F_criterion.md) $F$ を使います。今回得られた下界は次のとおりです。

$$
\boxed{\displaystyle \frac{\Delta F}{a}=\frac{F(-a)-F(a)}{a}\ge0.01
\qquad (N\ge14,\ a=d/J>0)}
$$

この正の下界により、十分大きい $r$ で $\Gamma_1/J=r^{-1/4}$ と選ぶと下りが優勢になります。そこから $r$ を保ったまま $\Gamma$ を十分大きくすれば上りが優勢になるので、流束の連続性から途中で少なくとも一度逆転します。

### 全範囲をどう覆ったか

総地点数を $N$、出口を除いた地点数を $n=N-1$ とします。[前版の部分証明](generalN/codex_proof/overview.md)で残った $N\ge34$ かつ $1/(20n^3)<a<0.3$ も、次の4通りで覆えます。最後の行は総地点数でいうと **14,035地点以上** にあたります。

| 内部地点数 | 勾配の条件 | 判定量 $\Delta F/a$ の下界 | 根拠 |
|---|---|---|---|
| $13\le n\le14033$ | $a>0$ | $\ge0.01$ | [有限サイズと小勾配の接続](generalN/delta_proof/coverage.md) |
| $n\ge14034$ | $0<an\le6.75$ | $>0.024$ | [小勾配の評価](generalN/delta_proof/small675.md) |
| $n\ge14034$ | $a\ge0.000481$ | $\ge0.01$ | [残差の評価](generalN/residual_proof/report.md)と[区間の接続](generalN/delta_proof/coverage.md) |
| $n\ge14034$ | $an>6.75$ かつ $0<a<0.000481$ | $>0.333$ | [両端の寄与を合わせた評価](generalN/theta_proof/finish.md) |

最後の範囲では、鎖の両端から来る誤差をまとめて計算すると、一部の項が正確に打ち消し合います。そのため、以前の候補だった二つの不等式をすべての添字で証明せずに、必要な下界が得られました。

### 検証の範囲

[Claude の検討報告](generalN/claude_theta_review/report.md)では、点検した範囲で証明を崩す誤りや反例は見つかりませんでした。[新規6件](../generalN/theta_proof/checks.txt)と[既報11件](../generalN/theta_proof/previous.txt)の再計算結果は保存記録と一致しました。最後の範囲で選んだ[4点の直接計算](../generalN/claude_theta_review/results/direct_band.txt)では $\Delta F/a$ は約 2.48〜2.50 でした。これは浮動小数による照合です。

レビューの対象は主に $\Delta F>0$ の証明です。既報の解析補題の一部と、判定量から実際の流束へ戻る議論は再点検の対象外です。また、幅 $m\ge6652$ で上界が悪化しないことは本文で論じ、検算コードでは端点を評価しています。詳細は検討報告の §6〜7 にあります。

## 3地点の結果をそのまま使えない理由

**3地点**での境界は $r_c=(9+2\sqrt{133})/11\approx2.91501138$ です。出口ノイズ比が $0\le r<r_c$ ならちょうど1回逆転します。境界を含む $r\ge r_c$ ではすべての有限な $\Gamma>0$ で下り優勢です。[一意性の証明](generalN/reversal_addendum.html) · [境界式の検算](../verification/verify_rc.py)

**4地点**では、強ノイズ極限の係数の零点 $x_c\approx3.23747$ を超えても逆転が起こります。例えば $d/J=3,\ \kappa/J=1/20,\ r=3.3$ とすると、有理数演算で次の符号が確定します。

| $\Gamma/J$ | $0.01$ | $7.5$ | $10^4$ |
|---|---:|---:|---:|
| $\Delta\Phi$ の符号 | 負 | 正 | 負 |
| 流束が大きい方 | 下り | 上り | 下り |

連続性から、途中で少なくとも2回逆転します。強ノイズ側の符号だけでは、有限のノイズで起こる逆転を見落とします。[計算結果](../generalN/results/finite_gamma_log.txt) · [零点曲線の比較図](../generalN/fig_zero_curves.svg)

## 結合の減衰と流束差の符号

13地点と14地点の違いはどこから来るのでしょうか。距離に反比例する結合では、出口ノイズ比を大きくしたときの強位相緩和係数は **13地点で約 +1.211、14地点で約 −4.896** です。14地点では、鎖の内部だけで作る三角形の負の寄与（−78.268）が、出口を含む三角形の正の寄与（+73.372）を上回ります。[有理数による計算](../generalN/general_coupling/audit/results.csv) · [寄与の内訳](../generalN/claude_beta_star/results/check_formula.txt)

距離 $j$ での結合を $J f(j)$、 $f(j)>0$ として、減衰の仕方を変えてみます。 $N\ge3$、 $n=N-1$ とし、[係数の定義](../generalN/general_coupling/audit/README.md)を次のように置きます。

$$
c_N[f]=\lim_{r\to\infty}\lim_{\Gamma\to\infty}
\frac{J\Gamma}{d}\left(\frac{1}{\Phi_+}-\frac{1}{\Phi_-}\right).
$$

**先に出口ノイズ比 $r$ を固定して $\Gamma\to\infty$、次に $r\to\infty$** の順で考えます。十分大きな有限の $r$ を固定し、そこから $\Gamma$ を十分大きくすると、係数が正なら下り、負なら上りが優勢です。逆転には同じ $r$ で流束差が両方の符号をとる必要があり、この係数だけでは判定できません。

### べき乗結合の臨界指数

$f(j)=j^{-\beta}$、 $0\le\beta<1/4$ のとき、規格化した係数 $c_N[f]/n^{1+\beta}$ の極限を $K(\beta)$ とします。この範囲にある唯一の零点は、次の区間に入ります。

$$
0.2298032773285294 < \beta_{\ast} < 0.2298032773285295 .
$$

- **臨界点を含む** $0\le\beta\le\beta_{\ast}$ では、すべての有限鎖で $c_N[f]>n^{5\beta}/32$ です。臨界点で $K$ がゼロになっても、有限サイズの補正が正の値で残ります。
- **臨界点のすぐ上** $\beta_{\ast}<\beta<1/4$ では、十分大きいすべての鎖で係数が負になります。上から臨界点に近づくと、初めて負になる地点数は $1/(\beta-\beta_{\ast})$ のべき乗で発散します。発散指数は $1/(1-4\beta_{\ast})\approx12.37825$ です。

丸めた **0.2298033** をそのまま入力すると、臨界点を超えます。[全サイズの証明 §8](generalN/beta_positivity/proof.md)では $N=2^{400}+1$ で負になることを示しています。[ゼータ関数と有限サイズ補正](../generalN/research_zeta_asymptotics/FINAL_REPORT.md) · [有限サイズの零点に関する修正版](../generalN/ratio_threshold/review/05_revised.md) · [検討報告](generalN/claude_beta_positivity_review/report.md)

### 距離によって減衰率を変える場合

隣り合う距離での結合の比だけを、次の範囲に制限します。

$$
\left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1 \qquad (j\ge1).
$$

条件を満たす **すべての結合列** で、すべての $N\ge3$ に対して $c_N[f]>0$ を保証できる最大の指数を $b_{\mathrm{sup}}$ とします。連続極限では、指数 $b$ ごとに許容されるすべての形の中で規格化した係数を最小化し、最小値が初めてゼロになる指数を $b_\infty$ とします。[計算機援用証明](../generalN/ratio_peak/README.md)で次の範囲が得られました。

$$
\begin{aligned}
0.228004147192143559 &< b_{\mathrm{sup}}=b_\infty \\
&\le b_{\ast}<0.22963485289499073204934400884 .
\end{aligned}
$$

**有限鎖が先にゼロに達することはありません。** 振幅比 $f(1)/f(n)\le180$ なら、[有限鎖を直接評価](../generalN/ratio_crest/cap/README.md)して $b=0.230$ まで正値性を保証できます。振幅比がそれを超えるときは、臨界点付近で[格子点間を補間した連続形と比較](../generalN/ratio_crest/upper/cutoff.md)すると、有限サイズの補正は正です。したがって、**上限 $b=b_{\mathrm{sup}}$ でもすべての有限鎖で係数は厳密に正です。**

$0\le b\le0.228$ では、[全サイズ共通の下界](../generalN/ratio_peak/positive/README.md)は $c_N[f]>0.000591872\cdot n/f(n)$ です。[指数に関する微分の評価](../generalN/ratio_peak/slope/README.md)により、正値性は 0.228 を少し超えても続きます。距離ごとに減衰率を変えると、上限は純粋なべき乗結合の臨界指数 $\beta_{\ast}$ よりも小さくなります。

**折れ点が一つの形で限界が決まるか。** $f(j)=\min(j,u\cdot n)^{-b}$ は、距離 $u\cdot n$ でべき乗から一定値に切り替わります。区間 $[0.666179,0.666216]$ 内で連続極限の臨界指数が最小値 $b_{\ast}=\beta(u_{\ast})$ を取る位置は一意で、次の範囲にあります。

$$
0.666197291756451 < u_{\ast} < 0.666197291756648 .
$$

わずかに大きい指数 $b=0.2296348528949907320493440089$ では、任意の整数 $n\ge2^{1150}$ で、[折れ点のわずかな違いで符号が変わります](../generalN/ratio_peak/upper/README.md)。 $u=0.66619729175$ なら正、 $u=0.66619729175655$ なら負です。折れ点は整数に丸めません。このサイズは十分条件で、初めて負になるサイズは未確定です。

$b=b_{\ast}$ では、この候補の[感度の符号](../generalN/ratio_crest/sensitivity/README.md)は折れ点で一度だけ変わります。[局所比較](../generalN/ratio_peak/global/amplitude.md)により、区間 $[2^{-16},0.998]$ で局所指数の差の絶対値を $dr/r$ で積分した値が $6\cdot10^{-6}$ 以下なら、別の形が同じ値を取ることも、下回ることもありません。離れた形が同率以下になるには、候補のほかに少なくとも二つの非定数停留点が必要です。**一般結合全体で $b_{\mathrm{sup}}=b_{\ast}$ か、最小値を与える形が一意かは未解決です。**

## 手元で再現する

### 再現用ZIPをダウンロードする

両版に同じソースを収録しています。[リリースページ](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/repro-couplings-20261229)で対象コミットと各ZIPのSHA-256を確認できます。標準の CPython 3.13 と pip、venv を用意してください。

- [通常版 ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-couplings-20261229/quantum-transport-reversal-couplings-20261229-portable.zip) は、実行時に指定バージョンの4パッケージをダウンロードします。お使いの環境向けの wheel が必要です。
- [Windows x64 オフライン版 ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-couplings-20261229/quantum-transport-reversal-couplings-20261229-win64-offline.zip) は、Windows 64ビット版 CPython 3.13 用の4パッケージを同梱しています。

すべて展開し、`START_HERE.md` と同じフォルダーで実行します。

```sh
python -X utf8 -B reproduce.py --setup
```

ファイルのハッシュを照合し、一時環境で **計算例4件、結合の検算50件、逆転の検算17件** を実行します。日英の図も保存版と比較します。実行には数分以上かかります。最後に `PASS` が出れば成功です。`--examples`、`--couplings`、`--proofs` で範囲を選べます。GitHub が自動生成する Source code には `reproduce.py` が含まれないため、上のどちらかのZIPをお使いください。

### リポジトリから結合の結果を検算する

```sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 mpmath==1.3.0
python -X utf8 -B verification/check_couplings.py
```

[検算コード](../verification/check_couplings.py)は、べき乗結合の臨界指数、有限サイズ補正、有理数の係数表、一般結合の上下界を調べます。成功時の最終行は `PASS 50 coupling checks` です。最新の上下界に関係する33件に絞るには `--group peak`、順番に実行するには `--jobs 1` を付けます。

[正値性の検査](../generalN/ratio_peak/positive/README.md)では証明書21部の19,887領域を再検算し、[感度表の検査](../generalN/ratio_peak/global/recompute.py)では8,187行を再計算します。中間サイズの証明は IEEE 754 binary64 の演算を前提とします。上界と微分の検査には保存済みの求積和を使います。積分から再計算する場合は[今回の求積](../generalN/ratio_peak/upper/README.md)、[前巻の主求積](../generalN/ratio_crest/upper/README.md)、[折れ点の微分](../generalN/ratio_wave/variation/README.md)を参照してください。解析的な論証は別途確認が必要です。

### 逆転の証明を検算する

以下は Python 3.13 を使い、リポジトリのルートで実行します。検査に `assert` を使うため、Python の `-O` オプションは付けません。

~~~sh
python -m pip install -r generalN/codex_proof/requirements.txt
python -X utf8 -B generalN/theta_proof/check.py
python -X utf8 -B generalN/theta_proof/previous.py
~~~

前者は5本の検算と小行列での数値照合を行い、6行の `matched PASS` を表示します。後者は既報11件を再計算して保存記録と照合し、最後に `PASS` と表示します。既報の再計算には時間がかかります。使用した環境は NumPy 2.5.5 と python-flint 0.9.0 です。[検算の詳細](generalN/residual_proof/README.md)

### 逆転の例を試す

```sh
python -m pip install numpy sympy mpmath
python generalN/compare_13_14.py
python generalN/finite_gamma.py a
python generalN/codex_proof/check_small_gradient.py
```

| コマンド | 確認する結果 |
|---|---|
| `compare_13_14.py` | 14地点の交点 `Gamma/J = 20.88488`。`--svg` を付けると冒頭の図を再生成 |
| `finite_gamma.py a` | 4地点の反例で `signs (-,+,-)` |
| `check_small_gradient.py` | [小勾配の証明](generalN/codex_proof/small_gradient.md)で使う65個の係数の最小値が `8142` |

13地点と14地点の強ノイズ係数について、正の根の個数を厳密に数え直すには次を実行します。順に1個、0個と表示されます。

```sh
python -c "from generalN.exact_strong_noise import analyse_fast; analyse_fast(13); analyse_fast(14)"
```

## 研究資料

| 読みたい内容 | 資料 |
|---|---|
| 一様なノイズで逆転が起きる十分条件 | [証明](quantum-reversal/proof.md) · [3〜128地点の流束比](../quantum-reversal/crossings.csv) · [独立検証 PDF](verification/quantum_audit.pdf) |
| 任意の地点数への拡張と反例 | [一般化の報告](generalN/report.md) · [ソルバ](../generalN/qtransport.py) · [再現手順](generalN/README.md) |
| 3地点と4地点の交点の数 | [補足報告](generalN/reversal_addendum.html) · [境界式と先行研究](verification/transport_prior_art.html) |
| 14地点以上の証明の経緯 | [初期の部分証明](generalN/codex_proof/overview.md) · [各段階の報告と検算](generalN/README.md) |
| 全勾配を覆う証明とレビュー | [統合報告 HTML](generalN/theta_proof/report.html) · [最終評価](generalN/theta_proof/finish.md) · [レビューと数値照合](generalN/claude_theta_review/README.md) |
| べき乗結合と臨界指数 | [数値探索](generalN/claude_beta_star/report.md) · [全サイズの証明](generalN/beta_positivity/proof.md) · [漸近展開](../generalN/research_zeta_asymptotics/FINAL_REPORT.md) |
| 一般の結合 | [定義と符号](../generalN/general_coupling/audit/README.md) · [複数の折れ点](../generalN/ratio_surf/README.md) · [連続極限との一致](../generalN/ratio_crest/README.md) · [最新の上下界と残る課題](../generalN/ratio_peak/README.md) |

検算コードと計算結果は英語版と共通です。各報告書の手順は、リポジトリ直下の [generalN](../generalN/) または [quantum-reversal](../quantum-reversal/) 内の該当フォルダで実行してください。

HTML の報告書はダウンロードしてブラウザで開くと数式を読めます。[独立検証のコード一式](../verification/quantum_audit_code.zip) には別途、実行環境と手順を記した README が入っています。

初期の報告には当時の予想や数値観察も含まれます。証明範囲は上の表と追加報告を参照してください。

モデルの出発点は Lawrence・Wang・Segal の [Design Principles for Enhanced Quantum Transport with Site-Dependent Noise](https://arxiv.org/abs/2604.23005) です。勾配を反転したときの流束比較と消滅境界は、このリポジトリで調べている追加の問いです。

本リポジトリは Claude、ChatGPT、Codex を用いて作成・検算した研究ノートです。独立した学術査読や証明支援系による形式検証は受けていません。
