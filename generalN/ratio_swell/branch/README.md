# 折れ点だけを動かす停留条件を幅 0.079 で排除する

[English](README.en.md) · **日本語**

$b=b_*$ とし、$F_u(x)=(u/\min(x,u))^b,\ h(u)=H[F_u]$ とする。$u_*$ は [一折れ点での臨界位置](../../ratio_tide/upper/README.md) である。

$$
 \boxed{\frac{h'(u)}{u-u_*}>0.17,\qquad
 0.626697\le u\le0.705697,\quad u\ne u_*.}
$$

従ってこの区間の一折れ点が一般形の停留条件を満たすなら $u=u_*$ である。折れ点の左右で必要な感度の符号とその連続性から $S_F(u)=0$、一方で $u h'(u)=b S_F(u)$ となるためである。前巻の [局所微分の保証幅](../../ratio_tide/upper/wide.md) は 0.03。位置を動かす微分の符号を区間外まで保証する主張ではない。候補での大域最小性自体は [全位置の証明](../../ratio_tide/global/README.md) で既に一折れ点族について確定している。

## 計算

前巻の [複素補間](../../ratio_tide/global/README.md) §2 を使う。$v=0.666197,\ l=0.0395,\ t=(u-v)/l,\ t_*=(u_*-v)/l$ とし、$g(t)=h(u)/(u-u_*)^2$ の16点補間多項式を $p$、節点多項式を $\omega$ とする。$\omega$ の根は正負対であり、丸め前のチェビシェフ節点に一致するという仮定は使わない。$R=0.08/l$、$M_0=3000/0.079^2$ とする。$|t|\le s<R$ では Cauchy の積分公式から
$$
 g=p+\omega f,\qquad
 |f|\le K_s=\frac{M_0R}{(R-s)\prod_{t_i<0}(R^2-t_i^2)},\qquad
 |f'|\le\frac{K_s}{R-s}.
$$
ここでは微分を絶対値だけで評価すると端に近い場所で大きな損失が出る。そこで
$$
 \frac{h'(u)}{u-u_*}=2g+(t-t_*)g'
$$
の多項式部分を節点ごとにまとめる。$p=0.36+\sum_i w_i P_i$、$P_i(t)=\prod_{j\ne i}(t-t_j)$ として
$$
 0.72+\sum_i w_i(2P_i+(t-t_*)P_i')
 -K_s\left[2|\omega|+|t-t_*|\left(|\omega'|+\frac{|\omega|}{R-s}\right)\right]
$$
を下界とする。積と導関数の組は、新しい因子 $x=t-t_j$ ごとに $(p_0,d_0)\mapsto(xp_0,p_0+xd_0)$ で計算する。

[検査](verify.py) は [保存済み有限和](../../ratio_tide/global/sums.txt) の中央の16行に、[元の試行関数](../../ratio_tide/global/trials.txt) の次数・求積条件を読み込んで前巻の誤差を付ける。$[-1,0],[0,1]$ から開始し、下界が不足する区間を二等分する。$s$ には計算区間を包む球の絶対値の上端を使う。全175区間で下界は $0.17072$ を超えた。[出力](results.txt)

~~~sh
python -B generalN/ratio_swell/branch/verify.py
~~~
