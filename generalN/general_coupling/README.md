# 結論　隣接比でどこまで正値性を保証できるか

[English](README.en.md) · **日本語**

> この巻には当時の評価を収録しています。[最新の上下界と未解決の点](../ratio_wave/README.md)を参照してください。

$N\ge3,\ n=N-1$。$f(j)>0$ を距離 $j$ の結合振幅とする。
対象は [監査の式 (1)](audit/README.md) の $c_N[f]$ である。
出口比を固定して強位相緩和の極限を取り、その係数で出口比を無限大とする。
振幅を $\lambda>0$ 倍すると係数は $1/\lambda$ 倍になるので $f(1)=1$ としてよい。

## 主結果

$$
 (j/(j+1))^b\le f(j+1)/f(j)\le1\qquad(j\ge1)
$$

を満たす全ての列で全サイズ正となる $b\ge0$ の上限を $b_{\rm sup}$ とする。
許される列の集合は $b$ とともに広がる。以下は解析と有限個の認証計算による結果である。

$$
 \boxed{0.2005\le b_{\rm sup}<0.2297<\beta_*.}
$$

|上限指数|結論|主な根拠|
|---|---|---|
|$0\le b\le 0.2$|全列、全サイズで $c_N[f]>(9/625)n/f(n)$|[隣接差、反射、平方完成と整数検査](ratio/README.md)|
|$0.2<b\le0.2005$|全列、全サイズで $c_N[f]>0.0035n/f(n)$|[余裕の有理数評価](ratio/sharpen.md)|
|$b=0.2297$|一つの列で $c_{2^{1024}+1}[f]<0$|[積分方程式の残差証明](extremal/README.md) と [有限和への明示誤差](finite_negative.md)|
|$b=0.2297$|ゼロへ狭義減少する対数凸な一列でも正負の無限反転が可能|[部分列の構成](oscillation.md)|
|純べき乗 $0\le\beta\le\beta_*$|全サイズで正|[既報の全鎖定理](../../ja/generalN/beta_positivity/proof.md) と [補正の解析](../research_zeta_asymptotics/04_critical_sign.md)|

**なぜ違いが出るか。** 符号を決める有限和には出口への正の寄与と、内部の三角形から生じる符号付きの二次形式がある。距離ごとに指数を変えると両者の釣り合いが変わる。正値性の証明では、内部項を抑えるときに出口項の一部を同時に使った。負の例では短距離をほぼべき乗に保ち、長距離で減衰をなだらかに止めた。純べき乗が許容列のうち常に最も不利だという予想はこれで棄却される。

具体例は $m=2^{1024},\ b=0.2297$ として

$$
 F(x)=x^{-b}\left(1+\frac{15b}{8-b}x^8-\frac{24b}{10-b}x^{10}
                   +\frac{10b}{12-b}x^{12}\right)\quad(0<x\le1),\qquad
 f(j)=F(\min(j/m,1))/F(1/m).
$$

連続量は $H<-0.000176$、正の規格化を施した有限量との距離は $10^6\,m^{-1/25}<10^{-6}$。
このサイズで負となり、固定した有限和の連続性から少し小さい指数でも負が残る。これが上限の厳密な不等号の理由である。
一方、同じ列で $c_3>0$、十分大きい $n$ では $c_{n+1}\sim n/f(m)>0$ となる。
[同じ定数尾部を持つ全サイズ正の列](regular.md) も構成できる。ここで挙げた巨大なサイズは最小値を意味しない。

## 条件の判定

|条件|十分性|必要性|
|---|---|---|
|正の振幅|$f(j)=1/j$ で $c_{14}<0$|基本クラスの仮定。実結合へ拡大すれば不要|
|非増加、離散凸、対数凸、完全単調|各々も四つの同時仮定も不十分。$1/j$ は全て満たす|各々不要。ほぼ定数の交互列が例|
|隣接比の一様制約|上表の通り。小さい上限なら十分|任意の固定した上限に対し不要|
|正則変動|指数 0 でも $N=6$ で負が可能。最終的な単調性を加えると指数で漸近符号が決まる範囲がある|不要|
|全距離の減衰の上限|単なる $j^{-b}\le f(j)\le1$ には下記の反例がある。全振幅の二乗が $[0.99,1.01]$ 内なら十分|後者の狭い振幅帯は不要。べき乗 $j^{-1/5}$ が例|

上記の必要性の反例は [ほぼ定数の列と一か所だけ異なる列](audit/necessity.md) にまとめた。
完全単調性を含む反例、三点の必要条件 $f(2)<\sqrt3$、非増加列で初めて反例が出る最小サイズ $N=6$ は [記号計算と反例一覧](experiments/README.md) を参照。

### 各距離での下限だけを課す場合

任意の $\gamma>0$ に対し、$j^{-\gamma}\le f(j)\le1$ と非増加性、対数凸性を同時に課しても十分でない。
上の $b=0.2297$ とその $F$ を定数延長し、$\theta=\min(1,\gamma/b)>0$ とする。
整数 $n\ge2$ ごとに

$$
 D=\frac{n-n^\theta}{n^\theta-1},\qquad
 f_n(j)=\frac{F((j+D)/(n+D))}{F((1+D)/(n+D))}
$$

と置く。$1\le j\le n$ では $x^\theta$ の凹性により $(j+D)/(1+D)\le j^\theta$。
$F$ の対数微分の上限から $f_n(j)\ge ((1+D)/(j+D))^b\ge j^{-\gamma}$ となり、定数となる尾部でも成立する。
平行移動と尺度変更は対数凸性を保つ。$D/n\to0$ なので [拡大したときの極限](oscillation.md) §1 の形は $F/F(1)$ になる。
実際、隣接比にはもとの上限 $b$ が有効であり、必要な優関数も同じである。
従って十分大きい一つの $n$ を固定すれば $c_{n+1}[f_n]<0$ となる。
各距離でのべき乗下限と、各区間の減衰を制限する隣接比条件の差がここに現れる。

## どこまで分類できたか

1. **必要十分な逐次判定。** 距離 $n-1$ までを与えると、$c_{n+1}>0$ は次の振幅に関する [三次不等式](experiments/README.md) と同値である。非増加の初期部分では正の許容集合は空か一区間。全段の通過が必要十分であり、有限回で終わる一括判定は未解決である。
2. **固定した正則変動列。** 最終的に非増加で指数 $-\alpha,\ 0\le\alpha<1/4$ なら [極限定理](regular.md) により $f(n)c_{n+1}/n\to K(\alpha)$。臨界指数の左右では十分長い鎖の符号が決まる。指数がちょうど $-\beta_*$ でも [交互の符号を実現できる](oscillation.md)。
3. **純べき乗への帰結。** 比の定理から $\beta\le0.2005$ を独立に回収する。それより上の $\beta\le\beta_*$ には既報のべき乗固有の評価を使う。同じ局所上限の全列を対象にして後者の範囲全体を証明することは反例により不可能である。

## 数値的な観察と次の課題

- [有理数による 690 件](experiments/families.csv) のうち 437 件が負。[最初の負値一覧](experiments/first_negative.csv) は各族で確認した最初の反例である。一方、[制約付き探索 400 回](experiments/bounded.csv) では負を発見しなかった。この探索範囲には巨大な反例サイズが含まれない。
- **最優先** は $b_{\rm sup}$ の絞り込みと端点での成立の判定。[連続側の候補](extremal/README.md) $b=0.22965$ は未認証である。下からは平方完成の行評価で捨てた負の重みを回収できるかが課題になる。
- 次に明示反例の最小反転位置、完全単調性と隣接比を同時に課した場合の最適指数、全ての正の初期部分を一括判定する方法が未解決である。[先行研究との比較](literature.md) の範囲では新規性を確定していない。

## 追試

リポジトリ直下で通常モードの Python 3 を使う。最初の二つは標準ライブラリだけで実行できる。残りは各章に記した python-flint、mpmath、NumPy、SymPy などを用いる。最適化で検査文が無効になる設定は使わない。

~~~sh
python -B generalN/general_coupling/ratio/check.py
python -B generalN/general_coupling/ratio/check_sharpen.py
python -B generalN/general_coupling/extremal/certify_profile.py
python -B generalN/general_coupling/audit/check.py
python -B generalN/general_coupling/audit/check_necessity.py
python -B generalN/general_coupling/experiments/symbolic.py
python -B generalN/general_coupling/experiments/search.py
python -B generalN/general_coupling/experiments/total_positivity.py
python -B generalN/general_coupling/extremal/explore.py
~~~

反例の符号に必要な計算は三行目までで完結する。上限指数の正値性検査と反例の検査は独立している。
両研究の数式入り HTML 版を再生成するには Pandoc を用意して次を実行する。

~~~sh
python -B generalN/general_coupling/build_reports.py
~~~
