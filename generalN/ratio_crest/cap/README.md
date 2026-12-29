# 振幅比が180以下なら指数 0.230 でも全サイズ正

[English](README.en.md) · **日本語**

**定理。** $0\le b\le23/100$、 $n=N-1\ge2$ とする。正の列 $f$ が隣接比制約を満たし、さらに $\tau=f(1)/f(n)\le180$ なら

$$
 H_n=\frac{\rho^2 f(n)c_{n+1}[f]}{2n}>\frac1{1000},\qquad
 \rho=\frac1n\sum_{j=1}^n(f(j)/f(n))^2 .
$$

これは全ての格子サイズに共通の定数である。標本化による極限を取ると、 $F(1)=1,\ F(0+)\le180$ の許容連続形にも $H[F]\ge1/1000$ が従う。

## 1　指数を上げたときの定数

許容集合の包含により $b=23/100$ だけを調べる。 $n\le2^{24}$ は [有限サイズの証明](../../ratio_break/finite/README.md) と [再検査](../positive/finite.txt) を使う。残りは [制限なしの証明](../positive/README.md) §§1–5 の変更点を記す。

$s=0.46,\ \alpha=0.54,\ r=0.08,\ h_0=2^{-24},\ L=1024,\ \delta=1/L$ とする。[主検査](verify.py) で $\mu$ を $h_0^\alpha$ より厳密に大きい最小の $10^{-9}$ の倍数として

$$
 \mu<1/7000,\quad \mu+2/30000<0.0002,\quad
 \frac{2^b s}{(1-b)^2\alpha\sqrt r}<7,\quad
 7\mu+\frac{2\mu+2h_0}{(1-b)^2}<e_0=\frac1{700}
$$

を検査した。[従来の振幅比の証明](../../ratio_wave/cap/README.md) のノルム評価が使え、今回の正の三項の共通倍率は $0.9998-Lh_0$ を保てる。補間と [移動平均](shift.py) の条件も再検査した。移動平均の上界を格納する際の検査範囲は $6$ 倍までとした。

[指数 0.230 の行補題](../caprow/README.md) の参照定数と三角形の表を使う。 $2-3b=1.31$ なので [二次形式の余りと接線](../positive/README.md) はそのまま使える。 $1/2\le c_0\le0.62$、 $D_i\le2(1/2)^\alpha/\alpha<64/25$ より、切断核の余りの倍率は $25/64$ とする。 $Y^{-b}<1.2$ なので反射積の下界も同じである。

## 2　最初のセルで使う振幅の上限

$\xi=2^{-20}$ とし、 $Z(\delta)\le u_1$ とする。 $0<x\le\xi$ では

$$
 k_h(x)\le U(x)=\min(180^2,u_1x^{-s}),\qquad
 x_0=(u_1/180^2)^{1/s}<\xi .
$$

右端標本が $\delta$ より左にあり、 $Z$ が非減少であるためである。 $x_0<\xi$ は $u_1\le1,\ \xi^{-s}<600$ より従う。二つの区間に分けて積分すれば

$$
 J_t=\int_0^\xi U(x)^t dx
 =u_1^t\frac{\xi^{1-st}-st x_0^{1-st}}{1-st},
 \qquad t\in\{1/2,1,3/2,2\}.
$$

[前巻 §7](../../ratio_surf/positive/README.md) の記号で、短距離の補正を使うときの被積分関数は

$$
 \Phi(v)=v(ev-\kappa\sqrt v-m)+\kappa K\sqrt v+d .
$$

$2e>\kappa/2,\ e>0,\ m\ge0$ と $eU(\xi)\ge\kappa\sqrt{U(\xi)}+m$ を検査する。括弧内の凸関数は $v=0$ で非正、 $v=U(\xi)$ で非負だから、 $[0,U(x)]$ 上の最大値は $U(x)$ で取り非負である。従って最初の積分の上界には

$$
 eJ_2-\kappa J_{3/2}-mJ_1+
 \kappa K\sqrt{u_1}\frac{\xi^{1-b}}{1-b}+d\xi
$$

を使える。平方根の正の項だけは元の冪の上界に戻した。[計算](refine.py) は冪の差を各項の符号に従って外向きに丸める。

補正を使わないときは $e=\bar c/A,\ m=2\bar c+V'(0+)+g,\ \kappa=0,\ d=(\bar c+g)A$ とした二次式に戻る。 $m\ge0$ で、 $eU(\xi)\ge m$ なら $eJ_2-mJ_1+d\xi$ を使い、それを確認できない場合は $-mJ_1$ を落とせる。残りの積分では振幅比の上限を使わない。

## 3　検査範囲と結果

$w\le25,\ f'\le5,\ |V|\le2000$。切断核の和は $2L\cdot4000\cdot25\cdot(10^5)^2<2^{63}$ 以下である。短距離の各帯では距離の負冪の上界を $165$ まで、有限メッシュの $k_h$ の上界を $600$ まで許す。二次項の分子は $620(600\cdot10^5)^2<2^{63}$ 以下。その他は [制限なしの範囲検査](../positive/README.md) と同じである。

[双対重み](witness.csv) は閉領域215個で順序付き最小区画500,500個を覆う。空の9領域を除き、200領域で最初のセルの補正を使った。 $H_n\le1/1000$ と仮定して求めた下界は全て $0.00121978$ より大きく矛盾する。[検算](crosscheck.py) および [短距離の検算](check_bonus.py) を含めた [検査記録](results.txt) を残した。[行の検査](../caprow/README.md) の後に次を実行する。

~~~sh
python -B generalN/ratio_crest/cap/verify.py
python -B generalN/ratio_crest/cap/crosscheck.py
python -B generalN/ratio_crest/cap/check_bonus.py
~~~
