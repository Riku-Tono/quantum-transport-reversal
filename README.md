# 量子輸送の逆転と出口ノイズ

**出口のノイズを強めれば、上りのほうが下りより流れやすくなる「逆転」を消せるでしょうか。**

距離に反比例する結合を持つ量子鎖で、入口と出口を固定し、エネルギー勾配の向きだけを変えて定常流束を比べます。

3地点では、出口のノイズがほかの地点の **約2.915倍** になるところに、逆転が消える境界があります。**14〜33地点では、このような有限の境界はありません**。34地点以上については、勾配の大きさによって証明の進み具合が異なります。

[部分証明の概要](generalN/codex_proof/overview.md) · [モデルと反例](generalN/report.md) · [検算コード](generalN/README.md)

## 13地点と14地点で何が変わるか

出口のノイズをほかの地点の100倍に保ったまま、全体のノイズを強めます。下の計算では、14地点の流束差は $\Gamma/J \approx 20.88488$ で負から正に変わります。13地点では、図に示したすべての計算点で下りが優勢です。

![出口ノイズ比100での流束差。14地点の実線は約20.885でゼロを横切り、13地点の破線は図の範囲でゼロより下にある。](generalN/fig_13_14.svg)

**図の読み方**　上りの流束から下りの流束を引いた値を $\Delta\Phi$ とします。横軸は $g=\Gamma/J$ です。強いノイズで小さくなる差を見やすくするため、縦軸は $\Delta\Phi/J$ に正の数 $10^4 g^3$ を掛けています。符号と交点は変わりません。[図の計算コード](generalN/compare_13_14.py)

この違いは強ノイズ極限にも現れます。極限 $\Gamma\to\infty$ で流束差の符号を決める係数は、13地点では出口ノイズ比 $r\approx56.92345$ で符号を変え、14地点では正の $r$ に零点を持ちません。[多項式による根の数え上げ](generalN/results/exact_beta1_log.txt)

## 何を「逆転」と呼ぶか

入口を地点 $1$、出口を地点 $N$ とします。上りと下りの違いは、隣の地点に進むごとにエネルギーが $d$ ずつ上がるか、下がるかです。

| 記号 | 意味 |
|---|---|
| $N$ | 入口と出口を含む総地点数 |
| $J,\ \beta$ | 地点 $i,j$ の結合は $J/\lvert i-j\rvert^\beta$。以下では $\beta=1$ |
| $a=d/J$ | 結合の強さを単位にした勾配の大きさ |
| $\Gamma,\ r$ | 出口以外の純位相緩和率は $\Gamma$、出口だけ $r\Gamma$ |
| $\kappa$ | 出口から入口への再注入率 |
| $\Phi_\pm=\kappa\rho^{\mathrm{ss}}_{NN,\pm}$ | 定常流束。添字の ＋ が上り、− が下り |

$J,d,\kappa>0$ とします。出口ノイズ比 $r\ge0$ を固定して $\Gamma>0$ を動かしたとき、流束差 $\Delta\Phi=\Phi_+-\Phi_-$ が正と負の両方をとれば **逆転** です。ゼロに触れるだけの点は数えません。

逆転が起こる $r$ の集合に上限がなければ、**有限の消滅境界がない** といいます。これは「すべての $r$ で逆転する」より弱い主張です。

## 証明の到達点

以下は [14地点以上の解析](generalN/beta1_threshold_proof.html) と [追加証明](generalN/codex_proof/overview.md) を合わせた範囲です。解析的な評価と、整数・有理数演算を用いた計算機援用証明を含みます。

| 地点数 | 勾配 $a=d/J$ | 逆転を保証できる出口ノイズ比 $r$ |
|---|---|---|
| $14\le N\le24$ | $a>0$ | すべての有限な $r\ge0$ |
| $25\le N\le30$ | $0<a<2$ | すべての有限な $r\ge0$ |
| $25\le N\le30$ | $a\ge2$ | 十分大きいすべての有限な $r$ |
| $31\le N\le33$ | $a>0$ | 十分大きいすべての有限な $r$ |
| $N\ge34$ | $0<a\le 1/[20(N-1)^3]$ または $a\ge0.3$ | 十分大きいすべての有限な $r$ |

「十分大きい」の下限は $N,d/J,\kappa/J$ に依存してもよく、逆転の回数は問いません。

### この版の部分証明で残る範囲

$$
\boxed{N\ge34,\qquad \frac{1}{20(N-1)^3}<\frac{d}{J}<0.3}
$$

十分大きい $r$ で、強ノイズ側に上り優勢の点があることは示されています。残る課題は、**同じ $r$ で、もっと弱いノイズにすると下りが優勢になる点を一つ見つけられるか**です。

この区間内にも $34\le N\le100,\ a=10/N$ など個別に証明された例があります。地点数に上限を置かずに区間全体を覆う証明は検討中です。[同時極限から得た判定式](generalN/codex_proof/F_criterion.md) は十分条件なので、式が成立しないだけでは反例になりません。

## 3地点の結果をそのまま使えない理由

**3地点**での境界は $r_c=(9+2\sqrt{133})/11\approx2.91501138$ です。出口ノイズ比が $0\le r<r_c$ ならちょうど1回逆転します。境界を含む $r\ge r_c$ ではすべての有限な $\Gamma>0$ で下り優勢です。[一意性の証明](generalN/reversal_addendum.html) · [境界式の検算](verification/verify_rc.py)

**4地点**では、強ノイズ極限の係数の零点 $x_c\approx3.23747$ を超えても逆転が起こります。例えば $d/J=3,\ \kappa/J=1/20,\ r=3.3$ とすると、有理数演算で次の符号が確定します。

| $\Gamma/J$ | $0.01$ | $7.5$ | $10^4$ |
|---|---:|---:|---:|
| $\Delta\Phi$ の符号 | 負 | 正 | 負 |
| 流束が大きい方 | 下り | 上り | 下り |

連続性から、途中で少なくとも2回逆転します。強ノイズ側の符号だけでは、有限のノイズで起こる逆転を見落とします。[計算結果](generalN/results/finite_gamma_log.txt) · [零点曲線の比較図](generalN/fig_zero_curves.svg)

## 手元で再現する

Python 3.13、NumPy 2.5.5、SymPy 1.14、mpmath 1.3 で動作を確認しました。次のコマンドはリポジトリのルートで実行します。検査に `assert` を使うため、Python の `-O` オプションは付けません。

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
| 一様なノイズで逆転が起きる十分条件 | [証明](quantum-reversal/proof.md) · [3〜128地点の流束比](quantum-reversal/crossings.csv) · [独立検証 PDF](verification/quantum_audit.pdf) |
| 任意の地点数への拡張と反例 | [一般化の報告](generalN/report.md) · [ソルバ](generalN/qtransport.py) · [再現手順](generalN/README.md) |
| 3地点と4地点の交点の数 | [補足報告](generalN/reversal_addendum.html) · [境界式と先行研究](verification/transport_prior_art.html) |
| 14地点以上での部分証明 | [強ノイズ極限と勾配の評価](generalN/beta1_threshold_proof.html) · [25〜33地点の多項式証明](generalN/codex_proof/finite_proof.md) · [追加検証の手順とログ](generalN/codex_proof/README.md) |

HTML の報告書はダウンロードしてブラウザで開くと数式を読めます。[独立検証のコード一式](verification/quantum_audit_code.zip) には別途、実行環境と手順を記した README が入っています。

初期の報告には当時の予想や数値観察も含まれます。証明範囲は上の表と追加報告を参照してください。

モデルの出発点は Lawrence・Wang・Segal の [Design Principles for Enhanced Quantum Transport with Site-Dependent Noise](https://arxiv.org/abs/2604.23005) です。勾配を反転したときの流束比較と消滅境界は、このリポジトリで調べている追加の問いです。

本リポジトリは Claude、ChatGPT、Codex を用いて作成・検算した研究ノートです。独立した学術査読や証明支援系による形式検証は受けていません。
