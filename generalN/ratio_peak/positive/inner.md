# 距離 1/4 での振幅と、切断の誤差

[English](inner.en.md) · **日本語**

[主証明](README.md) と [実装](inner.py) の補足。ここは連続極限で計算する。 $k=F^2,\ s=2b,\ a=1-s,\ r=1-2s,\ \rho=\int k$、 $Z(x)=x^s k(x)$ とする。 $T=1/4,\ d=1/2,\ Y=17/32$ とし

$$
 \ell\le Z(T)\le m,\qquad Z(Y)\le u,\qquad m\le u .
$$

$\ell,m,u$ はコードでは千倍の整数。 $k(x)\ge\ell\max(x,T)^{-s}$ と $k(x)\le m\min(x,T)^{-s}$ を振幅と積分の上下界に加える。

**切断核。** 二つの切断 $x,y$ をまたぐ長方形で $k(q-p)$ を積分する $M(x,y)$ の上界では、距離 $0<q-p<T$ の係数を $u$ から $m$ に下げる。 $w=\min(x,y), l=\max(x,y)$ として、引く量は

$$
 (u-m)(J(1)-J(1-w)-J(l)+J(l-w)),\quad
 J(x)=z^a\left(\frac{x}{a}-\frac{z}{1+a}\right),\quad z=\min(x,T).
$$

$J$ は $x^{-s}\mathbf1_{x<T}$ の二重原始関数である。補間対象は $x^{-s},m\min(x,T)^{-s},u\min(x,Y)^{-s}$ と長距離の同種の上界の最小値による核である。これは距離について非増加で、固定した $y$ に対する切断積分は $x<y$ と $x>y$ でそれぞれ凸だから節点を結ぶ弦が上界となる。節点での積分を評価するときだけ、距離帯ごとの係数に切り上げる。核の差を後で回収するときは、 $T$ を過ぎた側でも $m T^{-s}$ で抑えた最小値を使う。

## 1　切断誤差の積分

[切断の恒等式](../../ratio_threshold/alternative/README.md) の連続版で、 $t$ を二つ目の切断、 $\eta=-dk(t)$ とする。原点を除く各閉区間で絶対連続で $0\le\eta\le Z(t)s t^{-1-s}dt$。評価する量は

$$
 A(x)=\int_0^1 K_x(t)\eta,\quad
 K_x(t)=w(1-l)-M(x,t)/\rho
 =\int_0^w [C(l-p)+D(p)-l]\,dp,
$$

ここで $w=\min(x,t),l=\max(x,t), C(q)=\int_0^q k/\rho,\ D(p)=1-C(1-p)$。これは切断をまたぐ積分の順序交換で得る。原点でも $M=O(w)$、 $k\le t^{-s}$ なので収束する。以下では $x\le d$ に限り強化する。

[移動平均の不等式](../../ratio_wave/positive/shift.md) §§1–3 から $C(q)\le q^a$、 $q\le d$ で $C(q)\le\lambda q^a$、 $w\le d$ で $\int_0^w D\le\beta w^2/2$。 $A_0$ をセルごとの振幅下界の二乗積分として

$$
 \lambda=\max(0.95,u/(a+s u^{1/s})),\quad
 \beta=\min(1,\max(0.65,10/(9A_0))),\quad
 \mu=\min(\lambda,\max(0.8,m/(a A_0))).
$$

各上界は上に丸める。さらに $q\le T$ なら $C(q)\le\mu q^a$ である。実際 $k(t)\le m t^{-s}$ を積分すればよい。

$t\le d$ では $K_x(t)$ を

$$
 K^\lambda=w(\lambda l^a-l)-\frac{w^2}{2}(\lambda a l^{-s}-\beta)
            -\frac{\lambda a s}{6} w^3 l^{-1-s}
$$

で抑える。 $x,t\le T$ では $\lambda$ を $\mu$ に替えても成立する。これは $(l-p)^a$ の二次までの上界による。この式は非負である。 $w$ で割ると $w$ について凹で、 $w=0$ は明らか、 $w=l$ では
$\lambda l^a/(1+a)-(1-\beta/2)l$ 以上である。最後は真の冪積分を下界とした。 $l\le d$ で $\lambda\ge0.95$、 $l\le T$ で $\mu\ge0.8$ を使い検査した。

$t>d$ では $C(l-p)+D(p)$ が $p$ の非増加関数であることを使う。従って $K_x(t)/x\le t^a-t$。この関数は $t\ge Y$ で非増加である。任意の $z\ge Y$ で

$$
 \int_Y^z\eta=k(Y)-k(z)\le uY^{-s}-\max(1,uz^{-s})
$$

が成立する。実際 $k(z)\ge\max(1,Z(Y)z^{-s})$ を使った右辺が $Z(Y)$ について非減少である。よって $t\ge Y$ の寄与には、 $v=u^{1/s}$ として

$$
 \tau=u s\left(\frac{v^r-Y^r}r-\frac{v^a-Y^a}a\right)
$$

を使える。 $u<Y^s$ の領域には許容形がない。

## 2　区間ごとの積分

$0<x\le H$ のとき

$$
 \begin{aligned}
 X_H&=s\left(x^r/a+(H^r-x^r)/r\right),\\
 W_H&=c_0 x^r-(a/4)H^{-2s}x-\frac{a s^2}{6(1+2s)}H^{-1-2s}x^2,\\
 c_0&=\frac a2\left(\frac{s}{2-s}+\frac12\right)
    +\frac{a s^2}6\left(\frac1{3-s}+\frac1{1+2s}\right),\\
 Z_H^0&=x^a/(2-s)-H^{-s}x/2,\qquad
 J_H^\lambda=\lambda(X_H-W_H)+\beta Z_H^0-sH^a/a .
 \end{aligned}
$$

直接積分により $J_H^\lambda=\int_0^H K^\lambda s t^{-1-s}dt/x$。まず $t<Y$ 全域で $Z(t)\le u$ を使った上界は

$$
 D_0(x)=u\left\{\frac{s^2}{ar}(1-x^r)-s\left(\frac{1-Y^r}{r}-\frac{1-Y^a}{a}\right)
 -(1-\lambda)X_d-\lambda W_d+\beta Z_d^0\right\}+\tau .
$$

$x$ に依存する項は前掲の移動平均の式 (6) と同じで、 $D_0$ は非増加。 $x<\delta=1/1024$ での増分も同じ上界 $u(s^2/(ar)+6/25)(\delta^r-x^r)$ が使える。これらの定数の仮定は [shift.py](shift.py) が検査する。

ここから $(u-m)\int_0^T K^\lambda s t^{-1-s}dt/x$ を引く。 $x\le T$ ならこの積分は $J_T^\lambda$ であり、さらに $m(\lambda-\mu)(X_T-W_T)$ を引ける。 $x>T$ にまたがっていても $0<e\le\min(x,T)$ で、積分の下界として

$$
 \frac{s e^a}a(0.95 x^{-s}-1)
 -\frac{a s e^{2-s}x^{-1-s}}{2(2-s)}
 +\frac{0.65s e^{2-s}}{2(2-s)x}
 -\frac{a s^2 e^{3-s}x^{-2-s}}{6(3-s)}
$$

を使える。これは $t\le e$ の部分だけを使い、負の項の $\lambda$ を $1$ にした式である。

## 3　端数と領域

節点 $j/L$ で $L=1024$ とし、 $x_-=(j-1)/L,x_+=(j+1)/L$ とする。 $D_0$ は $x_-$ で上から評価する。引く量は $[x_-,x_+]$ で下から評価する。 $j=2$ の控除だけは左端をゼロとし、 $j=1$ の値に $j=2$ の比を共用する。 $x<\delta$ の増分は主証明の定数項で負担する。early は $X_T-W_T$、earlyz は $Z_T^0$ の下界で、各冪には符号に従って端点を使い、 $x_+>T$ なら使わない。late は上の最後の式に $e=\min(x_-,T)$ を使った下界である。 $\mu$ を使う追加控除に $(1-j/256)_+^2$ を掛け、改良前の上界からの改善幅には $j\le512$ で $1-(j/512)^3$ を掛ける。係数はともに 0 から 1 の間で、境界の節点では改良が消える。

積分・行列の尺度は $10^9$、 $\lambda,\mu,\beta$ は $10^6$、冪は原則 $10^{14}$。二重原始関数は正の係数が $2$ 以下で、 $10^9$ 倍した整数への切り捨て誤差を含め、四項を組み合わせた後に 4 を引けば下界になる。配列の絶対値は $7\cdot10^9$ 未満であることを検査する。倍率の積を作るとき、三項和は $21\cdot10^{15}$ 以下で、ramp の二乗は尺度を一度戻した後に掛ける。残りの積も符号付き64ビットの範囲内である。
