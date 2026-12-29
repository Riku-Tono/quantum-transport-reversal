# 臨界候補での短距離の二点判定

[English](README.en.md) · **日本語**

[整数証明書の検査](verify.py) ・ [被覆の別検査](check.py) ・ [行の参照定数](rowref.py) ・ [三角形の検査](triangle.py)

$b=b_*,\ \delta=1/1024,\ T=1/4,\ Y=17/32$ とする。$F(1)=1$、$0<x\le y\le1$ で $1\le F(x)/F(y)\le(y/x)^b$ を満たす全ての形に対し、$Z(x)=x^{2b}F(x)^2$ とおく。振幅比、停留性、原点近くでの純べきなどの条件は課さない。
$$
 \boxed{\quad H[F]\le 10^{-4}\quad\Longrightarrow\quad
 Z(\delta)>.561,\qquad
 Z(\delta)\le .66\ \Longrightarrow\ Z(T)-Z(\delta)<.114 .\quad}
$$
二つ目の含意も $H[F]\le10^{-4}$ の下で使う。$Z(\delta)>.66$ の形には上昇幅の条件を主張しない。

## 1　わずかに広い許容集合を検査する

$\beta=203/884=0.229638009\ldots>b_*$ とし、以後の計算では $s=2\beta,\ a=1-s,\ q=1-\beta,\ Z'(x)=x^sF(x)^2$ とする。ここで $Z'$ は新しい指数での値を表す。許容集合の包含により、同じ形で $Z'$ も非減少である。次の二つの領域で $H[F]>10^{-4}$ を示す。
$$
 \begin{array}{ll}
 \mathrm{I}& Z'(\delta)\le .561,\\
 \mathrm{II}&.561\le Z'(\delta)\le .66,\qquad Z'(T)-Z'(\delta)\ge .114 .
 \end{array}
$$
これで冒頭の主張が従う。実際 $Z'(\delta)\le Z(\delta)$、$x=4^{-2(\beta-b_*)}$ とすれば $Z'(T)=xZ(T)$、$Z'(\delta)=x^5 Z(\delta)$ である。[臨界候補の包囲](../../ratio_tide/upper/README.md) から $2(\beta-b_*)<10^{-5}$、従って $x>.99$。領域 I を除いた後は
$$
 Z'(T)-Z'(\delta)-Z(T)+Z(\delta)
 =(1-x)\{(1+x+\cdots+x^4)Z(\delta)-Z(T)\}\ge0
$$
である。最後は $5\cdot.99^4\cdot.561>1$ と $Z(T)\le1$ による。

## 2　行と三角形の再計算

[末尾積分の証明](../../ratio_tide/positive/rows.md) の $N_0,D_0$ に対し、同章 §5 の重み付き二乗和を指数 $\beta$ で計算した。位置 $Y$ の上端 $u$ を千分単位とし、$1000u=749,\ldots,1000$ を検査する。$K=8192$、$p_0=950,1000,1025$ を使い、$3/(2q)=2652/(2\cdot681)$ である。$N_0(z)\le c_{\rm ref}D_0(z)$ を保証する [43組の上端と係数](rowref.txt) を得た。$c_{\rm ref}$ の範囲は $[.559,.601]$ である。

三因子の割線による同章 §§1–4 の比較では、下端 $\ell\le Z'(\delta)$ の条件を $.50$ から使った。[係数表](coefficients.csv) には
$$
 1000u=750,760,\ldots,1000,\quad
 1000\ell=500,525,\ldots,850,\quad
 100\le1000(u-\ell)\le400
$$
の272組がある。上端が小さい組を新たに加えても $Y^s\le u$、割線の比の下界は $(0,1]$ に入る。$\Psi$ の上界には $.091(u-\ell)<.04$ が使える。各行で $C-(\theta+.091)(u-\ell)\ge.52$ を検査した。$z\le\delta$ での延長は $F(\delta)^2\ge .5\delta^{-s}>9$ による。$z\ge3/4$ は $(1/4)^q/[q(1+q)]<.26$ を使う。残りの始点に関しては同章の分割と符号付き前方和をそのまま用いる。

[再検査](triangle.txt) は係数を固定し4096セルで [両端の余裕](suffix.npz) を再計算する。これに加えて [別の計算](check_triangle.py) では、全端点の冪、1,044行での直接積分和、35,496組の勾配を照合した。全272組の各区間の両端を含め、843,744件の末尾と1,687,488件の保存値を Python 整数の漸化式でも検査した。$4096^s<46$、$1000(u-\ell)\le400$ なので、主計算には同章 §6 の整数範囲が使える。

## 3　四点の双対不等式

[四点での連続切断](../../ratio_swell/lower/README.md) §§1–6 の証明を使う。対象は $(\delta,Y,T,D)$ の四点での $Z'$ の閉区間である。主検査は同章の inner, margin, extra, bonus, cutx, boostx, tangent, shift の各モジュールを直接使用する。指数は全ての準備段階で新しい有理数に固定した。参照定数と行の係数は §2 の表を使う。

各領域で $H\le 10^{-4}$ を仮定する。切断下界と非負の整数重みから得る一次項を $\int Vk$、定数を $B_0$ とすると、$k=F^2,\ \rho=\int k$ に対し、同章 §5 の $D_1$ には $B_0+\int Vk-10^{-4}$ の下界が使える。$c_*\le c$ を行の係数の上界として $\operatorname{Var}(k)/\rho\ge\max(0,D_1)/c$ を代入する。あとは最終費用の凸性と $Z'$ の非減少性から得た一回の切替による積分である。振幅の上限を設けず、$x<2^{-20}$ の費用は冪の原始関数で積分する。

**指数と最初のセルに関する変更。** [最初のセルの評価](../../ratio_swell/lower/first.md) §§1–4 を用いる。[今回の計算](refine.py) では $\ell_1\ge.50$ から $Z'(2^{-20})$ による二分岐を使う。これに必要な [短距離の符号](../../ratio_peak/positive/short.md) §3 はもともと $\ell_1\ge.30$ で成立する。実際
$$
 .5\sqrt{.3}\,\delta^{-\beta}>1.3>\frac{2}{2-s},\qquad
 .227\cdot.5\sqrt{.3}\cdot16>.75 .
$$
従って採用距離より短いところで二次項を捨てる操作が有効である。距離が $\delta$ を超える帯と左右の判定には [窓の再検査](check.py) を使う。

最小の距離帯に対する接線は $K_c=3400$ に変更した。$0\le Y_j\le600$ なら $2Y_j(3400-Y_j)/3400<1000$ だから同じ整数の範囲を使える。もう一つの接線は95のままである。凸性には $1/(2-s)<.65$、中点評価には $\beta/[2(2-\beta)]<27/400$、$2(1-\beta)/(2-\beta)>.86$ を用いる。距離帯で $k\le600$、線形係数の上界270も成り立つ。これらの定数、主要な積算の上限、切断の全座標範囲を整数または分数で検査する。

**被覆。** 領域 I と II はそれぞれ [第0部からの重み](parts/witness_00.csv.gz)、[上昇条件の重み](gap/witness_00.csv.gz) を持つ。$1000 Z'(Y)$ を同章 §6 と同じ21区間で覆う。領域 II では $1000 Z'(\delta)$ を $[561,660]$ に制限し、$1000 Z'(T)$ の下端を $1000Z'(\delta)$ の下端に114を加えた値以上に上げる。逆に $1000 Z'(\delta)$ の上端を $1000 Z'(T)$ の上端から114を引いた値以下に下げる。条件を満たす点は残る。四番目の位置、分割する軸、閉区間の共有端点、双対重みの尺度は同章 §6 の通りである。

各領域の保存重みでの結果と [別の被覆検査](check.txt) をまとめる。第4点列は実際にその点で分割した葉の数である。

|領域|全葉|空の葉|第4点|条件付き下界の $10^8$ 倍の床の最小|
|---|---:|---:|---:|---:|
|[I](verify.txt)|640|28|83|11240|
|[II](gap.txt)|1014|1|805|11249|

空の葉では振幅の上端と下端が矛盾した。ほかの全葉では下界が $10^{-4}$ を超え、仮定と矛盾する。

## 4　再現

リポジトリ直下から Python と NumPy で実行する。重みの生成では候補の選択に浮動小数の連立一次方程式を使う。以下の検査は保存した整数に対して各切断の不等式を調べる。非整数冪と平方根の候補は整数の累乗比較で確定する。

~~~powershell
python -B generalN/ratio_current/short/rowref.py
python -B generalN/ratio_current/short/triangle.py
python -B generalN/ratio_current/short/check_triangle.py
python -B generalN/ratio_current/short/verify.py
python -B generalN/ratio_current/short/verify.py --gap
python -B generalN/ratio_current/short/check.py
~~~

重みを再生成するときは verify.py の二行に --generate を付ける。三角形の表を初めから生成する場合は triangle.py --generate、続いて triangle.py --record の順に実行する。
