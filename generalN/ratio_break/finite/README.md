# 有限サイズでの正値性　$b=0.230$ で $n\le 2^{24}$

[English](README.en.md) · **日本語**

**定理。** $n=N-1$ とする。$0\le b\le 23/100$、$2\le n\le 2^{24}$ とし、各 $1\le j<n$ で
$(j/(j+1))^b\le f_{j+1}/f_j\le1$ を満たす任意の正の列を取る。$a_j=f_j/f_n$、$k_j=a_j^2$、$\rho=n^{-1}\sum k_j$ と置くと

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},\qquad
 c_N[f]>\frac{(1-2b)^2}{500}\frac n{f_n}.
$$

後半は $\rho\le\int_0^1 x^{-2b}\,dx$ より従う。したがって $b\le0.230$ で負の反例があれば、必ず $N\ge16\,777\,218$ である。$b=0.230$ の**全サイズ**正値性はこの定理からは従わない。

包摂関係から以下では最大の指数 $b=23/100$ を使う。$n\le2^{15}$ は [既存の有限サイズ証明](../../ratio_threshold/finite/README.md) がこの指数を既に覆う。新しい二範囲は次のとおりである。

| 証明書 | $n_0\le n\le n_1$ | 領域数 | 空 | 条件付き下界の最小値を下に丸めた値 |
|---|---:|---:|---:|---:|
| [A](witness230a.csv) | $2^{15}$ から $2^{20}$ | 100 | 3 | 0.001542 |
| [B](witness230b.csv) | $2^{20}$ から $2^{24}$ | 342 | 4 | 0.001026 |

最終列は $H\le 0.001$ と仮定して得る下界である。非空領域全てで仮定と矛盾するので、結論として $H>0.001$ が残る。

## 1　有限格子の二つの改善

[前回の大サイズ証明](../../ratio_next/large/README.md) と同じ切断和と分散を使う。今回は $h=1/n$ に正の下限 $d=1/n_1$ がある。$s=2b=23/50,\ \alpha=1-s=27/50,\ r=1-2s=2/25,\ t=1-b$ とする。

第一に、切断は $x=ih$、$1\le i<n$ なので $x\ge d$。従って [切断和補題 (2b)](../../ratio_threshold/alternative/README.md) の損失は

$$
 \frac{A_i}x\le\frac{I_1(x)}x=\frac{s^2}{\alpha r}(1-x^r)
 \le\frac{s^2}{\alpha r}(1-d^r).
 \tag{1}
$$

上限 $Z(Y)\le u$ がある場合は $I_1$ を $u I_1+(1-u)(I_1-I_Y)$ で置き換える。ここで $Z(x)=x^s a(x)^2$、$a$ は両対数で線形補間し、最初の格子点より左では一定とする。$A_i$ の補題が使う条件は $0<s<1/2$ と $h^s\le Z(h)\le u$ であり、どちらも満たされる。$x\le Y$ なら $(I_1-I_Y)/x$ は定数なので、最初の粗セルで $I_1(x)/x$ を (1) の右端に制限できる。最初の節点 $0$ での損失はゼロである。$0<x<d$ に切断は存在せず、最初のセルの一次補間でも (1) が使える。後のセルでは各左端で比を抑える従来の方法を使う。

第二に、$X=h\lceil x/h\rceil$、$k_h(x)=a(X)^2$ と置く。$\eta=2^{-20}$、$Y_1=1/1024$ とし $Z(Y_1)\le u_1$ とする。$0<x\le\eta$ で $X\le Y_1$ かつ $X\ge\max(x,d)$ なので
$$
 k_h(x)\le u_1\max(x,d)^{-s}.
$$
両範囲とも $d\le\eta$ である。これから
$$
 \int_0^\eta k_h^2\,dx
 \le u_1^2\left(d^r+\frac{\eta^r-d^r}{r}\right)
 =u_1^2 T,\qquad
 T=\frac{\eta^r-(1-r)d^r}{r}.
 \tag{2}
$$
上限 $n_1$ を使わない評価に比べ、右辺は $u_1^2 (1-r)d^r/r$ だけ小さい。$r=0.08$ と小さいため、格子が細かくてもこの差は大きい。

## 2　既存の切断不等式への接続

[反射恒等式と切断和](../../ratio_threshold/large/README.md) §1、[行補題](../../ratio_threshold/finite/row.md) の $b=0.230,\ n\ge8192$ の行を使う。$LF=k-\rho$ の平均ゼロ解について $\nu_i=F_i-F_{i+1}\ge0$、$c=613/1000$、$\mu=h(k_1-1)$、$\lambda=\rho/(\rho+\mu)$ として
$$
 H\ge\lambda B-e_0-\frac{c\,\operatorname{Var}(k)}{\rho}
 +\sum_i\nu_i(2J_i+\lambda J_i^r+\lambda T_i-c A_i).
 \tag{3}
$$
記号 $B,J_i,J_i^r,T_i$ は同 §1 のとおり。$T_i$ は入口からの寄与で、(2) の $T$ とは別の量である。以前の指数に依存する定数を以下で入れ替える。$m=1024,\ \delta=1/m,\ h_0=1/n_0$ とする。

| 範囲 | $\mu$ 上界 $\epsilon$ | 振幅誤差 $\gamma$ | 補間誤差 $\xi$ | $e_0$ |
|---|---:|---:|---:|---:|
| A | $1/250$ | $1/125$ | $1/1000$ | $1/25$ |
| B | $1/1000$ | $1/2000$ | $1/10000$ | $1/125$ |

[検査器](verify.py) は次の全てを整数の冪の大小と有理数で調べる。

$$
 \begin{aligned}
 &\mu\le h_0^\alpha<\epsilon,\qquad
 \frac{2^b s}{t^2\alpha\sqrt r}<7,\qquad s\,2^{1+s}<2,\qquad bmh_0\le\gamma,\\
 &7h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0,\\
 &\max\left\{\frac{h_0^{1+\alpha}}{2\alpha\delta(1-\delta)},
 \frac{s h_0^2}{2(\delta/2-h_0)^{1+s}},
 \frac{s h_0^2}{4\delta(1/4-h_0)^{1+s}}\right\}<\xi .
 \end{aligned}
$$

第1行と第2行で (3) のずれの二項を抑える。第3行は [切断和補題 §2.2](../../ratio_threshold/alternative/README.md) による第二引数の補間であり、$h_0<\delta/2$ で分母が正になる。$y$ は全て $[\delta,1-\delta]$ 内の粗格子点である。以上で当該補題の末尾の数値定数への依存を除いた。

$Y_2=3/8$ として $\ell_j\le Z(Y_j)\le u_j$ で領域を分ける。[前回の大サイズ証明](../../ratio_next/large/README.md) §§2–3 の振幅の包囲、21距離帯による切断和の補正、非負重み $v_y$ の検査を使う。変更点は次のとおり。

- 粗セル右端の振幅下界を $f'_j$ とする。格子点への移動を含む振幅下界には $(1-\gamma)f'_j$ を、$k_h$ の下界には $\max(1,(1-2\gamma)(f'_j)^2)$ を使う。
- $B$ の正の和には $1-2\gamma-\epsilon$ を掛け、従来どおり最後の欠けた項の補正 $h_0(f'_1)^2/2$ を引いて $B_-\le\lambda B$ とする。$J_i,J_i^r,T_i$ の正の和の共通倍率は $1-2\gamma-\epsilon-mh_0$ とする。これらは二本の振幅と $\lambda$、必要なら距離因子にも相対損失を見込んだ値である。
- $A_i$ には (1) を使い、純べきの切断和の上界には $1+\xi$ を掛ける。21距離帯の減算は前回同様、$u_2$ と各距離帯の右端から作る。冪は全て今回の $b$ で再計算する。

これにより、(3) の最後の和が $\int_0^1 V(x) k_h(x)\,dx$ 以上となるよう、各領域の非負重みを再検査する。ここで $V(x)=\sum_y v_y(\mathbf1_{x\le y}-y)$ は下向きに丸めてよい。実際、格子ラプラシアンの最初の $ny$ 行の和を必要に応じて線形補間すると、$\sum_i\nu_i M_h(ih,y)=\int_0^y(k_h-\rho)$ となる。各切断を横切る重み $M_h$ の上界に $v_y$ を掛けた和を (3) の括弧の下界と比較すれば、$\nu_i\ge0$ から主張が従う。

## 3　条件付き下界と検証

$\tau=1/1000$、$A$ を $\rho$ の正の下界、$D$ を $B_--e_0-\tau+\int V k_h$ の下界とする。$H\le\tau$ を仮定すれば $c\operatorname{Var}(k)/\rho\ge\max(0,D)$ である。$0\le g\le\max(0,D)/A$ として
$$
 \frac{c\operatorname{Var}(k)}\rho
 =\frac{c\operatorname{Var}(k)}A-\frac{\rho-A}{A}\frac{c\operatorname{Var}(k)}\rho
 \le\int_0^1\frac cA(k_h-A)^2\,dx-g(\rho-A).
$$
従って条件付きで
$$
 H\ge B_--e_0-\int_0^1\Phi_x(k_h)\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g(w-A).
$$
$[\eta,1]$ は20の二進区間をそれぞれ2048等分し、$\Phi_x$ の凸性から $k_h$ の両端で比較する。$(0,\eta]$ では $V\ge0$ を検査し、$D$ への寄与にはゼロを用いる。$\Phi_x$ の一次係数が非正なので (2) によって
$$
 \int_0^\eta \Phi_x(k_h)\,dx\le\frac cA u_1^2 T+(c+g)A\eta.
$$

整数の倍率は前回と同じである。特に $[\eta,1]$ で $k_h$ の上界を $600$ 未満と検査する。$S=10^5$、$|V|\le2000,\ g\le5,\ 1\le A\le2$ より、二次項分子 $613(600S)^2$ と一次項積 $2000\cdot600S^2$ はともに $2^{63}$ 未満である。2048項の和は帯の合算前に最大絶対値との積で検査する。畳み込みは $F=1280,\ f'_j\le5,\ jf'_j\le m,\ \sum f'_j\le1.3m$ の [従来の範囲確認](../../ratio_threshold/large/README.md) §6 を使う。端の冪、$T$、各帯の合成、最終比較は任意精度整数と有理数で行う。

[検算](crosscheck.py) では振幅と切断の下界を主検査と共有し、(1) と (2) の冪の二分法、距離分布を用いた帯積分、Python 整数での重みの積和、二進共通分母での最終比較を追加で行った。各証明書について $0\le Z(Y_1)\le Z(Y_2)\le1$ を覆う 500,500 個の単位区画と、距離帯の 1,568,259 成分を照合した。

Python 3.10 以降と NumPy でリポジトリ直下から次を実行する。[主検証の出力](results.txt) と [検算の出力](crosscheck.txt) を添付した。証明書の再生成時だけ verify.py に --generate を付ける。浮動小数点の連立方程式は候補の生成に限り、証明書の合否には使わない。

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_break/finite/verify.py
python -B generalN/ratio_break/finite/crosscheck.py
~~~
