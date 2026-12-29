# 追加分割で一般結合の下界を上げる

[English](extension.en.md) · **日本語**

[主証明](README.md) の重みと [追加の重み](supplement.csv.gz) を併用すると、$b_0=37/162$ の全許容連続形で

$$
 H[F]>\frac{103}{81000}
$$

となる。これに指数微分と有限サイズへの転送を使うと

$$
 \boxed{b_{\rm sup}=b_\infty>
 \frac{37}{162}+\frac{103/81000}{245.507}
 =\frac{9083965}{39772134}>0.22840024123422695}.
$$

また $0\le b\le0.2284$、$n=N-1\ge2$ で主証明の隣接比制約を満たす全ての正の列に対して

$$
 H_n>0.00005922,\qquad c_N[f]>0.00003495\,n/f(n)
$$

を得る。振幅の上限、切替の個数や位置には制約を置かない。$b=0.229$ の一般結合についてはこの結論は及ばない。

## 1　追加の分割

主証明で $h_0=1/1000$ を使って計算した条件付き下界を $S_{\rm box}$ と書く。[主検査](verify.py) が受理した18,951葉から、空の31葉と $\lfloor10^8 S_{\rm box}\rfloor\ge150000$ の17,873葉を残す。残り1,047葉を [補足検査](extend.py) でさらに分割する。分割規則は主証明と同じである。第4点を既に選んでいる場合にはこれを保ち、未選択なら必要になったときに決める。全ての分割点を左右両方に含める。

補足検査は対象の親に対応する子だけを順番に読み、[同じ形式のファイル](supplement.csv.gz) の座標、双対重みと下向きの評価を検査する。追加の2,095葉には空の葉はなく、条件付き下界の $10^8$ 倍の床の最小値は151,086である。主証明から残した葉も含め、最終的な19,999葉のうち空でない全ての葉で

$$
 S_{\rm box}\ge h_1,\qquad h_1=0.0015
$$

が成立する。主証明と同じく、計算そのものは $h_0=1/1000$ のまま行う。

## 2　条件付きの余裕を使う

$H\le h_0+\varepsilon$ を仮定する。$h_0$ の使い方が変わるのは [主証明 §5](README.md) の分散と行の補正の箇所だけである。各葉で

$$
 P=\frac{\operatorname{Var}(k)}{\rho},\quad
 D_1\le B_0+\int Vk-h_0,\quad P_0=\frac{\max(0,D_1)}c
$$

とする。既に $H\ge B_0+\int Vk-cP$ なので $P_0\le P+\varepsilon/c$ が成立する。$A_0\ge1,\ \bar c\le c,\ \Psi\ge0,\ \rho-A_0\ge d_0$ であり、行の表を使うときは $\gamma A_0\le\bar c$ も成り立つ。表を使わない場合は $d_0=\Psi=0$ とする。そこで

$$
 K=\frac{\bar c}{A_0}(\rho-A_0-d_0)+\Psi\ge0
$$

とすると、$c_*\le\bar c+\gamma d_0-\Psi$ と $\int(k-A_0)^2\ge \rho P$ より

$$
 \begin{aligned}
 c_*P
 &\le \frac{\bar c}{A_0}\int(k-A_0)^2-KP\\
 &\le \frac{\bar c}{A_0}\int(k-A_0)^2
     -g(\rho-A_0-d_0)-P_0\Psi+\frac Kc\varepsilon .
 \end{aligned}
$$

最後に $0\le g\le\bar c P_0/A_0$ を使った。$c\ge0.52$ と [行の補正](rows.md) の重み $0\le\phi\le0.7\cdot12/32<c$ より

$$
 \frac{\Psi}{c}
 \le\int_0^1(x^{-s}-k(x))\,dx=\frac1a-\rho,\qquad
 \frac Kc\le \rho-1+\frac1a-\rho=\frac1a-1 .
$$

従って元の積分と全ての重みをそのまま使い

$$
 H\ge S_{\rm box}-(1/a-1)\varepsilon .
$$

$0\le\varepsilon<a(h_1-h_0)$ なら右辺は $h_0+\varepsilon$ を厳密に超える。等号の場合には次節の検査を用いる。

## 3　境界での厳密性

[併合した領域の検査](check_extension.py) は全21部の葉を追加の子に置き換え、全被覆と床を確認する。追加分の最小の床は151,086である。残した17,873葉には床が150,000の行はなく、最小値は150,065である。従って $\varepsilon=a(h_1-h_0)$ でも $H>h_0+\varepsilon$ が導かれ、仮定に矛盾する。

この確認に依存せず、$H\ge h_0+a(h_1-h_0)=103/81000$ だけでも以下の臨界指数と全サイズの厳密な結論には十分である。補足検査の整数比較では少し緩い係数 $K/c<1$ による $H>1/800$ も確認する。

## 4　指数方向の転送

[主証明 §7](README.md) と同じ評価を $b_0\le b\le0.22840025$ でやり直す。[有理数検査](slope.py) の --extend は $L'<245.507$ と、上の $h_0+a(h_1-h_0)$ の計算を確認する。従って許容対数形を固定して

$$
 H[\exp(b\ell)]\ge
 \frac{103}{81000}-L'(b-b_0) .
$$

$b=b_0+(103/81000)/245.507$ で右辺は厳密に正なので、[連続最小値の連続性](../../ratio_wave/global.md) と [有限側の一致](../../ratio_crest/upper/cutoff.md) により冒頭の臨界指数の不等式を得る。

$b=0.2284$ では $b-b_0=1/202500$。振幅比180以上の格子なら $H_n>H[F]$、180以下なら [全サイズの下界](../../ratio_crest/cap/README.md) $H_n>1/1000$ を使う。従って全ての格子に対し

$$
 H_n>\frac{103}{81000}-\frac{245.507}{202500}>0.00005922 .
$$

最初の右辺と $\rho_n\le1/(1-2b)$ から $c_N[f]$ の主張が従う。小さい指数については包含を用いる。

## 5　追試

[主証明の追試](README.md) を先に行う。続けて以下を実行する。

~~~sh
python -B generalN/ratio_swell/lower/extend.py
python -B generalN/ratio_swell/lower/check_extension.py
python -B generalN/ratio_swell/lower/slope.py --extend
~~~

[追加分割と指数の検査記録](extension.txt)
