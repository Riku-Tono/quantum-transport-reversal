# 指数 0.229 での余裕を左端の積分から取り出す

[English](gap.en.md) · **日本語**

$t=0.002$ に対しては [左右を分けた判定](../short/sides.md) でさらに広い範囲を保証する。

[一折れ点の近傍での一次評価](../short/near.md) ・ [原点での微分](prefix.md) ・ [計算](verify.py) ・ [出力](results.txt)

この章では [一次評価](../short/near.md) に合わせて $b=0.229,\ \beta=b_*,\ u=u_*,\ a=0.998$ とする。任意の $0\le\alpha\le b$ に対して
$$
 d_c(t)=\int_t^a|\alpha-c\mathbf1_{r<u}|\frac{dr}r
 = c\log(u/t)-\log F(t)+2\log F(u)-\log F(a)
 \quad(c=b,\beta).
$$
$F(1)=1$ とする。

**結果。** 次のいずれか一行の $d_b$ の条件を満たせば $H[F]>0.0005$。同じ行の $d_\beta$ の条件だけでもよい。$d_b$ の欄は少し小さく丸めている。各行で左端より短い側、$a$ より長い側の指数には $0\le\alpha\le b$ 以外の制限はなく、[本文](README.md) の五段階条件も不要である。

|左端 $t$|$d_b(t)$ 上限|$d_\beta(t)$ 上限|$H[F]$ の下界|感度積分の下界 $J_t$|
|---|---:|---:|---:|---:|
|$2^{-16}$|0.0114|0.0182|0.000820|44|
|$2^{-12}$|0.0127|0.0178|0.000646|34|
|0.002|0.0131|0.0168|0.000665|23|

さらにどの行でも $d_\beta(t)\le0.015$ なら $H[F]>0.009$、$d_\beta(t)\le0.010$ なら $H[F]>0.028$。これらは連続量の下界である。有限サイズでは [両対数補間と先頭の純べき延長](../../ratio_crest/upper/cutoff.md) で得た形に表の条件を課す。振幅比が180以上なら同章 (3) で $H_h>H[F]$、180以下なら [振幅比を制限した定理](../../ratio_crest/cap/README.md) であり、いずれも $H_h>0.0005$。

## 1　左端を置換する途中の感度

まず [右端の置換](../../ratio_peak/stationary/tail.md) で $[a,1]$ を定数にして末端を1に戻す。$d_b,d_\beta$ は保存され、置換後の $H$ の正の下界は元の $H$ にも使える。以下、この置換を行った形を改めて $F$ とする。

$\Delta=\beta-b>0$ と置く。$d_\beta(t)=d_b(t)+\Delta\log(u/t)$ なので、表の第2列から第3列が従う。以下 $d_\beta(t)\le d\le0.020$ とする。$(0,r)$ の指数だけを $\beta$ に戻した形を $F_r$、$0<r\le t$ とする。$M=F(r)=F_r(r)$ とおくと
$$
 M\ge F(t)\ge m_t(d):=e^{-d}(u/t)^\beta>3.72,\qquad
 A=\int F_r^2\le e^{0.04}\left(1+\frac{2\beta u}{1-2\beta}\right)<1.64 .
$$
[原点の変分の計算](prefix.md) §§2–3 を $k=A-1\le0.64$ に拡げる。$2p_3+1.01kp_1<1$ はそのまま成立する。直接項の $2.35$ だけを $2.5$ に上げる。$X=1/M\le1/3.72$ でも $I$ の係数は負、$k$ に関して上界は非減少である。そこで
$$
 \begin{gathered}
 k_+=0.64,\qquad D=1+k_++0.065,\qquad I_+=0.5+0.525 k_+,\\
 c_4=\frac{4(I_+-0.044)}{D^2}\left(\frac1{0.0816}-\frac1{0.54}\right),\qquad
 c_3=-\frac{6\cdot0.65}{0.31},\\
 c_2=-\frac{4I_++4.72[0.065+k_+(1-1/D)]}{0.54},\qquad
 c_1=-\frac{2.5}{0.77}.
 \end{gathered}
$$
ここで $I_+$ は $I$ の下界 $0.5+0.525k$ に $k=k_+$ を代入した値。これにより
$$
 -S_{F_r}(r)/r\ge G(r,M):=\sum_{j=1}^4 c_j M^j-139\sqrt r M^4,\qquad
 G(r,M)>M^4
$$
を得る。最後は $r=0.002,\ M=3.72$ で比を下から評価した。

## 2　指数を戻す量の積分

[左から順に置換する式](../../ratio_peak/stationary/README.md) より
$$
 H[F]-H[F_t]\ge\int_0^t(\beta-\alpha(r))G(r,F(r))\,dr .
$$
$\beta-\alpha$ だけを $\Delta$ に下げると、左端で $F$ が小さい場合に評価が弱まる。そこで
$$
 V(r,M)=\Delta\left[\sum_{j=1}^4\frac{c_j M^j}{1-jb}
 -\frac{139\sqrt r M^4}{1.5-4b}\right]
$$
を用意する。$G$ の正の項は $c_4 M^4$ のみである。$MV_M$ を計算すると各項に $\Delta j/(1-jb)$、最後には $4\Delta/(1.5-4b)$ が掛かる。正の項の倍率が最大で、全ての倍率が正だから
$$
 0< M V_M(r,M)\le \frac{4\Delta c_4}{1-4b}M^4<0.35M^4<G(r,M).
$$
$F'(r)=-\alpha(r)F(r)/r$ より
$$
 \frac{d}{dr}\big[rV(r,F(r))\big]
 =\Delta G(r,F(r))+(b-\alpha(r))F(r)V_M(r,F(r))
 \le(\beta-\alpha(r))G(r,F(r)).
$$
$rF(r)^4\le r^{1-4b}\to0$ なので、積分すると
$$
 \boxed{\displaystyle H[F]-H[F_t]\ge tV(t,F(t))\ge tV(t,m_t(d)).}
$$
この積分比較では $(0,t)$ の指数が $b$ で一定のとき、固定した $F(t)$ に対する $G$ の重み付き積分が最小となる。

## 3　中央の残差と合算する

$F_t$ は左で $\beta$ に戻り、右も一定である。[一次評価](../short/near.md) §§2–3 と同じ規格化を施した形を $\widetilde G$ と書く。そこでの $J_t$ を使うと
$$
 H[\widetilde G]\ge h=\Delta J_t-145d^2,\qquad
 H[F_t]=e^{3n/2}H[\widetilde G],\qquad |n|\le d .
$$
中央側の下界は負でもよい。従って
$$
 H[F]\ge t V(t,m_t(d))+\min(e^{-1.5d}h,e^{1.5d}h).
$$
[検算](verify.py) の gap 関数で各行の $d$ に第3列、$0.015,\ 0.010$ を順に代入した。感度積分 $J_t$ と残差係数145の検算には [一次評価のコード](../short/near.py) を使う。第3列を代入した場合、三行とも $h<0$ になるので、倍率には $e^{1.5d}$ を用いる。
