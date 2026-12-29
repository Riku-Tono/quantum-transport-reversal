# 有限範囲の拡張　中央で一度切る評価

[English](README.en.md) · **日本語**

$n=N-1,\ h=1/n$ と置く。正の列 $f$ が $(j/(j+1))^b\le f_{j+1}/f_j\le1$ を満たすとき、以下の各範囲で

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},\qquad
 a_j=f_j/f_n,\quad k_j=a_j^2,\quad \rho=h\sum_{j=1}^n k_j .
$$

|許容指数の上限|この章で検査する $n$|$10^6 H$ の保証下界|最小下界の $z$ 区間の左端|
|---|---:|---:|---:|
|0.225|131072 から 524288|16442|435/512|
|0.223|524288 から 1048576|31985|435/512|
|0.222|1048576 から 2097152|21360|440/512|

[前回の有限範囲の定理](../../ratio_threshold/finite/README.md) は $b=0.225$ で $2\le n\le131072$ を覆う。許容列の包含関係から、$b=0.222$ なら $2\le n\le2^{21}$、$b=0.223$ なら $2\le n\le2^{20}$、$b=0.225$ なら $2\le n\le2^{19}$ で成立する。この章だけでは各上端を超えるサイズを扱わない。

## 1　正の二項を取り出す

記号は [元の隣接比の証明](../../general_coupling/ratio/README.md) §§1–4 と [前回の大サイズの証明](../../ratio_threshold/large/README.md) §1 に従う。$s=2b,\ \alpha=1-s,\ t=1-b$ とする。平均ゼロ解 $LF=k-\rho$ の隣接差は $\nu_i=F_i-F_{i+1}\ge0$ である。反射の公式の $D=(L+\mathcal P)^{-1}$、$v_p=k_{n-p}-k_{n+1-p}$（$p<n$）、$v_n=0$、$\mu=h(k_1-1)$、$\lambda=\rho/(\rho+\mu)$ を使う。$J_{pq},G_d,Q,\mathcal E,B$ は上記の証明と同じである。

前回の有限範囲では正の寄与を二つ落としていた。これらを残し、反射補正を明示的に評価すると

$$
 \begin{aligned}
 H\ge {}& B-Q(F,F)+2\mathcal E(F)
     +\lambda\sum_{i=1}^{n-1}\nu_i (J_i^r+T_i)
     -(1/t+C)\mu-\frac{2\mu+2h}{t^2},\\
 J_i^r={}&h^2\sum_{p\le i<q}J_{n+1-q,n+1-p},\qquad
 T_i=h\sum_{p\le i}a_{n-p}G_{n-p}(p-1),\\
 C={}&2\sqrt{\frac1{1-4b}-\frac1{\alpha^2}}.
 \end{aligned}
 \tag{1}
$$

実際、$U=\lambda(ne_n+\mathcal RF+Dv)$ を定数差を無視して代入する。
$\lambda B\ge B-\mu/t$、$Q(F,\mathcal RF)=0$、$Q(F,Dv)\ge-C\mu$ は既存の評価であり、$2^b/t^2<2$ を検査する。
$-\mathcal E(\mathcal RF)$ と $Q(F,ne_n)$ がそれぞれ $J_i^r,T_i$ の寄与になる。

残りは $\mathcal E(Dv)\le\langle Da,v\rangle/t$ を使う。これは $D$ が対称非負、$v\ge0$、$dh\,a_d\le1$、$h\sum a_q\le1/t$ から従う。$Da$ は非増加である。実際 $L(Da)=a-\overline a$ に隣接差の最小値原理を使えばよい。$Da$ の平均は $1/t$ 以下なので、$p\ge n/2$ で $(Da)_p\le2/t$。$p<n/2$ では隣接比の条件から $v_p\le s2^{1+s}h<2h$。$v$ の平均は $\mu$ だから $\mathcal E(Dv)\le(2\mu+2h)/t^2$ となる。

$x=ih$ とすると、$a_d\ge1$ から

$$
 J_i^r\ge h^3\sum_{p\le i<q}(q-p)=\frac{x(1-x)}2,\qquad
 T_i\ge h^3\sum_{p\le i}\sum_{j=1}^{p-1}(2j+n-p)=\frac{x(x-h)}2.
$$

従って二つの寄与を足した重みは $x(1-h)/2$ 以上である。

## 2　中央の切断と比較する

$k=\lfloor n/2\rfloor$ をこの節の切断位置とし、$y=kh$ とする。添字付きの $k_j$ は引き続き規格化した振幅の二乗を表す。
$LF=k_\bullet-\rho$ の最初の $k$ 行を足し合わせると、内部で相殺する項を除いて

$$
 P_h(y)=h\sum_{p\le k}(k_p-\rho)
 =\sum_i\nu_i M_h(ih,y),\qquad
 M_h(ih,y)=h^2\sum_{p\le\min(i,k),\,q>\max(i,k)}k_{q-p}.
$$

この等式は差 $F_p-F_q=\sum_{p\le i<q}\nu_i$ を代入して得られる。実際の格子点 $y$ を使うため、補間誤差は生じない。$k_{q-p}\le((q-p)h)^{-s}$ と凸性から、各格子セル対の平均距離での純べきの値はそのセル対上の純べきの平均値以下である。よって

$$
 M_h(x,y)\le M_*(x,y)=\int_0^{\min(x,y)}\int_{\max(x,y)}^1
 (v-u)^{-s}\,dv\,du .
$$

$x\le y$ では $M_*(x,y)$ は $x$ の凸関数で $x=0$ で消える。$x\ge y$ では非増加なので、どちらでも $M_*(x,y)\le x M_*(y,y)/y$ が成り立つ。
$n_0\le n\le n_1,\ h_0=1/n_0,\ y_0=1/2-h_0$ とすると、$y_0\le y\le1/2$ より

$$
 \frac{M_*(y,y)}y
 =\frac{1-y^{1+\alpha}-(1-y)^{1+\alpha}}{\alpha(1+\alpha)y}
 \le M_0=\frac{1-2^{-\alpha}}{\alpha(1+\alpha)y_0}.
$$

ここで $\mu\le\mu_0=(n_0^s-1)/n_0$ を用いる。右辺の単調性は $\alpha n_0^s>1$ で確認する。$\lambda\ge1-\mu_0$ と $(1-\mu_0)(1-h_0)\ge 2(33/50)M_0$ から

$$
 \lambda\sum_i\nu_i(J_i^r+T_i)\ \ge\ \frac{33}{50}\,P_h(y).
 \tag{2}
$$

## 3　振幅の一つの値から切断和を評価する

前回の有限範囲で用いた切断点 $d=\lceil n/128\rceil$ における $z=(dh)^b a_d$ を使う。$\kappa=1/128+h_0$ と置けば

$$
 k_p\ge z^2\max(ph,\kappa)^{-s}.
$$

$p<d$ なら $a_p\ge a_d$、$p\ge d$ なら $(ph)^b a_p\ge z$ から従う。$y_0>\kappa$ なので単調関数の右端和から

$$
 \begin{aligned}
 h\sum_{p\le k} k_p
 &\ge z^2\left(\int_0^{y_0}\max(x,\kappa)^{-s}dx-h_0\kappa^{-s}\right)
 =z^2\left(\frac{y_0^\alpha-s\kappa^\alpha}{\alpha}-h_0\kappa^{-s}\right),\\
 h\sum_{p>k} k_p
 &\le \int_{y_0}^1 x^{-s}dx=\frac{1-y_0^\alpha}{\alpha}.
 \end{aligned}
$$

この前半と後半の和に $1-y,-y$ を掛けて加えれば $P_h(y)$ になる。非増加性から $P_h(y)\ge0$ でもある。結局、

$$
 P_h(y)\ge [p_* z^2-q_*]_+,\qquad
 p_*=\frac{y_0^\alpha-s\kappa^\alpha-\alpha h_0\kappa^{-s}}{2\alpha},
 \qquad q_*=\frac{1-y_0^\alpha}{2\alpha}.
$$

## 4　有理数による判定

[既存の行補題](../../ratio_threshold/finite/row.md) の $b\le0.225,\ c=0.610$ と [前回の有限証明](../../ratio_threshold/finite/README.md) §§1,3 の平方完成および式 (4) を使う。式 (1) で $B-Q(F,F)+2\mathcal E(F)$ への手順は同じである。$z\in[z_-,z_+]$ ごとに前回の式 (4) の下界へ

$$
 \frac{33}{50}[p_*z_-^2-q_*]_+-\frac{2\mu_0+2h_0}{t^2}
$$

を追加すればよい。$p_*>0$ を検査している。$y=q/n$ の分割数は 1024、$z$ の分割数は 512、平方完成の定数は $\ell=49/50$。$y$ はここでは前回の式 (4) の和の変数を表す。
$M_0,q_*,\mu_0$ は上向き、$p_*$ は下向きに丸める。各有理冪の床は倍率 $10^9$ の整数比較で確定する。[検査コード](check.py) は前回の積分評価用関数を読み込む。[実行記録](results.txt) は先頭の表に対応する。

リポジトリのルートで次を実行する。最初の二本は既存の行補題と有限範囲の再検査である。いずれも Python 3.10 以降の標準ライブラリを使う。

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_next/finite/check.py
~~~
