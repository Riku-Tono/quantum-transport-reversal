# 結論　指数 0.228 での全サイズ正値性と、残る大域問題

[English](README.en.md) · **日本語**

**$b=0.228$ で、全ての $N\ge3$ と全ての許容結合に対して $c_N[f]>0$ が成り立つ。** 一般結合の臨界指数の包囲は

$$
 \boxed{\displaystyle
 0.228004147192143559< b_{\rm sup}=b_\infty
 \le b_{\ast} < 0.22963485289499073204934400884 .}
$$

[前巻](../ratio_crest/README.md) の幅 $0.002573865$ から約 $0.001630706$ へ、 **約 36.64%** 縮まった。 $b_{\ast}$ は一折れ点候補の臨界指数である。 **一般結合全体でこの形が最悪か、すなわち $b_{\rm sup}=b_{\ast}$ かは未解決**。今回は候補の近くの別の停留点を排除し、離れた競合相手に必要な条件を導いた。

[数式表示版](report.html) ・ [検査記録](verification.txt) ・ [正値証明](positive/README.md) ・ [下界](slope/README.md) ・ [上界](upper/README.md) ・ [停留点の三点判定](global/amplitude.md)

![左は一般結合の上限の包囲。右の二軸は折れ点の左右の指数差の積分であり、斜線上も保証範囲に含む。](bounds.svg)

## 1　全ての有限サイズをどう扱うか

正の振幅列 $f$ について、全ての $j\ge1$ で

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

が成り立つとき $f\in\mathcal F_b$ とする。[輸送係数](../general_coupling/audit/README.md) を $c_N[f]$ とし、

$$
 b_{\rm sup}=\sup\{b\ge0:\ \forall N\ge3,\ \forall f\in\mathcal F_b,\ c_N[f]>0\}
$$

と定める。 $n=N-1,\ \rho_n=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2$ とすれば

$$
 \boxed{\displaystyle H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}>10^{-3},\qquad
 c_N[f]>0.000591872\,\frac{n}{f(n)}
 \quad(0\le b\le0.228).}
$$

指数の区間は許容集合の包含による。対数凸性や折れ点の個数を仮定していない。

連続側の形は $F(1)=1,\ \log F(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b$ を満たすもの全体とする。[連続汎関数](../ratio_wave/variation/README.md) を $H[F]$、その最小値を $m_\infty(b)$、最初の零点を $b_\infty$ とする。

|段階|何を保証するか|
|---|---|
|[連続側の新しい証明](positive/README.md)|$b=57/250$ で $H[F]>1/1000$。単調な $x^{2b}F(x)^2$ の最大四点の値で分割し、区間内の全形に共通の不等式を検査した。|
|[格子への転送](../ratio_crest/upper/cutoff.md)|振幅比 $f(1)/f(n)\ge180$ なら、格子点間を両対数線形補間し、最初の格子点の左を純べきにすると $H_n>H[F]$。振幅比が $180$ 以下なら [既存の全サイズ評価](../ratio_crest/cap/README.md) が直接 $H_n>1/1000$ を与える。|
|[指数を動かす評価](slope/README.md)|$\ell=(\log F)/b$ を固定した全形で、 $0.228\le b\le0.2281$ の間は $dH[\exp(b\ell)]/db>-241.127$。従って $b_{\rm sup}=b_\infty>0.228+1/241127=13744489/60281750$。|

格子への転送では、先に連続側の正値性を証明している。前巻の $b\le b_\infty$ という条件を使うのは連続側の符号が必要になる最後の箇所だけである。同じ結論は、 $b_\infty$ が最初の零点であることと今回の連続側の保証からも従う。

## 2　一折れ点をわずかに動かすと符号が変わる

$F_u(x)=(u/\min(x,u))^b$ とする。 $H[F_u]=0$ の枝 $\beta(u)$ のうち、[既知の凸性](../ratio_wave/variation/convexity.md) が成り立つ区間 $[0.666179,0.666216]$ での唯一の最小位置を $u_{\ast}$、 $b_{\ast}=\beta(u_{\ast})$ とする。[新しい包囲](upper/README.md) は

$$
 \begin{aligned}
 0.666197291756451 &<u_{\ast}<0.666197291756648,\\
 0.22963485289499073204934399949 &<b_{\ast}<0.22963485289499073204934400884.
 \end{aligned}
$$

二行目の左端は $b_{\rm sup}$ の下界には使えない。 $b=b_{\ast}$ では、[折れ点の移動だけを考える場合](upper/curve.md) に $[0.66591,0.66688]$ に他の停留点はない。

さらに $\bar b=0.2296348528949907320493440089$ で $f_{u,n}(j)=\min(j,un)^{-\bar b}$ とすると、全ての整数 $n\ge 2^{1150}$ について

$$
 c_{n+1}[f_{0.66619729175655,n}]<0<
 c_{n+1}[f_{0.66619729175,n}].
$$

同じ指数・同じサイズで折れ点を右に $6.55\cdot10^{-12}$ 動かした結果である。折れ点は格子へ丸めていない。サイズは符号を分離するための十分条件であり、最小の反例サイズは特定していない。

## 3　一般結合で除外できた範囲

以下 $b=b_{\ast},\ u=u_{\ast},\ F_{\ast}=F_{u_{\ast}}$。一階停留点とは、対数振幅の感度 $S_F(r)=DH_F[\mathbf1_{x<r}]$ が負なら $\alpha=b$、正なら $\alpha=0$ をほとんど至る所で満たす形をいう。 $R=2^{-16},\ a=499/500$ として、任意の形 $G$ のずれを

$$
 \begin{aligned}
 \delta_L&=\int_R^u(b-\alpha_G)\frac{dr}{r}
 =b\log(u/R)-\log G(R)+\log G(u),\\
 \delta_R&=\int_u^a\alpha_G\frac{dr}{r}=\log G(u)-\log G(a),\qquad
 \delta=\delta_L+\delta_R
 \end{aligned}
$$

と測る。図の右はこの二つの非負量を示す。[三点の判定](global/amplitude.md) から

$$
 \boxed{\delta\le6\cdot10^{-6},\ G\ne F_{\ast}
 \quad\Longrightarrow\quad H[G]>0\ \text{かつ}\ G\ \text{は一階停留点ではない。}}
$$

この結果は有界形も無限回切り替わる形も含む。左端と右端の指数差には制限を置かない。重みを付けない全区間の距離 $\int_0^1|\alpha_G-\alpha_{\ast}|\,dr$ なら、 $9.1552734375\cdot10^{-11}$ 以下が十分条件になる。

- [左端の純べき区間](stationary/extend.md) と [右端の一定区間](stationary/tail.md) により、別の同率または逆転があるかを判定するには、指数を $(0,R)$ で $b$、 $(a,1)$ で $0$ とした形だけを調べればよい。
- [振幅の上限](global/amplitude.md) により、有界な一階停留点は $\sup G\le11.5$ に限られる。[一定形の孤立](stationary/isolation.md) により全ての非定数停留点で $\|G^2-1\|_2>0.0015$ となる。
- 別の同率または逆転があると仮定すれば、候補のほかに [二つ以上の非定数停留点](global/amplitude.md) が必要になる。一つは $H\le0$ の別の大域最小点。もう一つは [山越えの議論](global/README.md) で得る $H[V]\ge2.16\cdot10^{-12}$ の停留点である。どちらも原点で発散し、 $\delta>6\cdot10^{-6}$ を満たす。

残る課題は中間区間の離れた停留点を排除するか、実際に $H\le0$ の別の形を構成することである。別の $H=0$ の形が存在するだけなら一意性が崩れる。厳密な逆転 $H<0$ があれば $b_{\rm sup}<b_{\ast}$ が従う。

## 4　証明の再検算

解析的不等式と整数・有理数演算、Arb の区間演算を組み合わせた計算機援用証明である。証明支援系での形式検証は行っていない。プロジェクト直下で Python、NumPy、python-flint を使用する。HTML の再作成だけは Pandoc も必要となる。

~~~sh
python -B generalN/ratio_peak/check.py
python -B generalN/ratio_peak/check.py --list
python -B generalN/ratio_peak/check.py --group global --group stationary
python -B generalN/ratio_crest/check.py --group cap --group constants --group finite
python -B generalN/ratio_peak/build.py
~~~

[一括検査](check.py) は前巻の解析補題と格子の証明を利用する。新しい正値証明では [21部の重み](positive/replay.txt) から全19,887領域を再検査した。空領域は33、四点を使った領域は18,560。[行の末尾和](positive/rows.txt) は887,172件を別計算で照合した。最小の条件付き下界の切り下げ値は $0.00100005$ である。これは $H\le0.001$ の仮定に矛盾を出すための値で、無条件に主張する下界は $0.001$ である。

[感度表](global/recompute.py) は8,187セルを再計算して全項を照合する。[感度と振幅の検査結果](global/results.txt) と [有限サイズ・転送に使った前巻の再検査](transfer.txt) も収録した。上界では今回追加した四つの求積を実行し、主試行値などは前巻の保存和を使用した。一括検査は保存済みの和から残差・曲率・符号を確認する。新しい四つの和を作り直す手順は [上界の章](upper/README.md) §3 にある。
