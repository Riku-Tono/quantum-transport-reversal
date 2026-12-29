# 折れ点に関する一階微分の区間証明

[English](certificate.en.md) · **日本語**

[本文](README.md) で定めた $b=b_0=0.229634852896$ の三点に対する一階微分を、連続方程式の残差と求積誤差込みで判定する。

## 1　実行

Python と python-flint を使用する。リポジトリ直下から

~~~sh
python -B generalN/ratio_break/variation/verify.py a
python -B generalN/ratio_break/variation/verify.py b
python -B generalN/ratio_break/variation/verify.py c
~~~

引数 a, b, c はそれぞれ $u=0.66619,\,0.66620,\,2/3$。これで [三角形の分割と試行関数](kernel.py)、[有限和の包含](shape.py)、[誤差と符号](verify.py) をすべて計算する。[a の有限和](sums_a.txt)・[b の有限和](sums_b.txt)・[c の有限和](sums_c.txt) を出発点にして誤差を再計算するには、引数の後に --saved を加える。[実行結果](verification.txt) を参照。[候補生成](trial.py) では NumPy を使うが、判定には整数表だけを用いる。

## 2　微分方程式と残差

$s=2b,\ a=1-s,\ q=1-b,\ d=|x-y|,\ P=F^2,\ k=P(d)$ とし、$\rho=-\dot A/A$。$z,\dot z$ の試行関数を $v,w$ として

$$
 V=Lv-P+A,\qquad D=Lw+\dot L v-\dot P+\dot A .
$$

$\|V\|_2\le\epsilon,\ \|D\|_2\le\eta$ とする。定数を引いて両試行関数の平均をゼロとする。$\|v-z\|_L\le\epsilon$ かつ $0\le\dot L\le2L$ なので、$L(w-\dot z)=D-\dot L(v-z)$ から $\|w-\dot z\|_L\le g=\eta+2\epsilon$。端点での誤差上界 $e_1,g_1$ は

$$
 e_1=\frac{|V(1)|+\sqrt{M_4}\epsilon}{A},\qquad
 g_1=\frac{|D(1)|+\sqrt{M_4}(g+2\epsilon)+\dot A e_1}{A}.
$$

$Z=\sqrt{M_4-A^2},\ Z_t=2C^2\sqrt{1-u}+2Z$ は $z,\dot z$ のエネルギーノルムの上界である。$H$ の微分に $v,w$ を代入したものを $H_t[v,w]$ とすると

$$
 |\dot H-H_t[v,w]|\le\frac{C^3}{q}
 \left\{\frac{g_1+3e_1}{q}+\frac{4(g+3\epsilon)}{\sqrt a}
 +3\epsilon(2Z+\epsilon)+2[g(Z+\epsilon)+Z_t\epsilon]\right\}.
 \tag{1}
$$

[基本の残差評価](../../general_coupling/extremal/README.md) §3 の各重みを微分した倍率は高々3である。最後の項は $Q(w,v)-Q(\dot z,z)=Q(w-\dot z,v)+Q(\dot z,v-z)$ から出る。

## 3　積分と試行関数

$G,W,T,I,J$ の定義と $G$ の原始関数には [前巻の積分表示](../../ratio_next/upper/README.md) §2 を用いる。$d$ の値にかかわらず $p+d>u$ では

$$
 \dot G(d,p)=G(d,p)-\frac{[u(u-d)_+]^q}{q}
      +\mathbf 1_{p>u}\,C^2\{p(p+d)-u(u+d)\}.
$$

$p+d\le u$ なら $\dot G=0$。実際、積分の二つの $F$ のうち、長い引数から順に $u$ を越えたものを一つずつ数えている。$\dot W,\dot T,\dot J$ ではその外の因子も微分する。

$U_R(v)(x)=\int R(x,y)(v(x)-v(y))\,dy$ と書くと、二次形式の全微分には

$$
 \int [2w\,U_W(v)+v\,U_{\dot W}(v)]
$$

を使う。核の対称性により両方の $U$ に同じ $v$ を使える。内部の一次項は $\int FJ(2v-v(1-x))$ の積の微分である。

$[0,1-u],[1-u,u],[u,1]$ の各区間で、左から右の局所座標を $\tau\in[0,1]$ とする。試行関数には

$$
 p(\tau)+\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
 [\tau^\lambda p_\lambda(\tau)+(1-\tau)^\lambda r_\lambda(1-\tau)]
$$

を使い、最初の区間だけ $v$ に $x^{-s}/A$、$w$ に $\rho x^{-s}/A$ を加える。[a](a.json)・[b](b.json)・[c](c.json) の二表は順に $v,w$ で、それぞれ三つの区間に一行ずつある。各行は $p$ の10個、次いで $p_\lambda$ の4組、$r_\lambda$ の4組を各4個、いずれも低次から列挙した係数の $10^{15}$ 倍である。係数の絶対値の行和は11未満。$v(1),w(1)$ は左極限を使う。

$y$ の局所座標を $\tau+(1-\tau)l$ または $\tau(1-l)$ とし、$l\in(0,1)$ とする。各組の $x=y$ や $d=u$ は積分領域をこの二つに分けておけば内部を通らない。コードでは前者と全体の同時反射を使い、後者の値を得ている。反射で $W,\dot W$ と $y-x$ の符号が変わる。$\dot m(x)=\int\dot k(x,y)dy$ は各区間で $\dot A(1-\tau),0,\dot A\tau$ である。

## 4　求積誤差

[前巻の無限台形則の証明](../../ratio_next/upper/README.md) §4 に従って局所座標を $\sigma(z)=e^z/(1+e^z)$ とする。外側は刻み $0.165$ で添字 $-640,\ldots,640$、内側は $0.28$ で $-265,\ldots,265$。境界線 $|\Im z|=2.4$ の絶対積分を $M$、実軸の変換前に $B\min(\tau,1-\tau)^{-\gamma}$ で抑えたとき、刻み $h$、最大添字 $n$ の誤差は

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+\frac{4B e^{-(1-\gamma)nh}}{1-\gamma}.
$$

使用した上界は次の通り。内側の行で $J,\dot J$ 以外は $x^{-s}$ を別に掛ける。

| 求積対象 | $M$ | $B$ | $\gamma$ | 誤差上界 |
|---|---:|---:|---:|---:|
| 内側各行 | $10^{11}$ | $10^4$ | $s$ | $2\cdot10^{-12}$ |
| 外側 $V^2,D^2$ | $10^{18}$ | $10^{16}$ | 0 | $10^{-20}$ |
| 外側 $H_t[v,w]$ 補正後 | $10^{18}$ | $10^5$ | $3b$ | $10^{-8}$ |
| 外側 $\dot I+2\rho I$ | $10^{18}$ | $10^5$ | $b$ | $10^{-20}$ |

### 4.1　帯上の評価

一変数だけを複素化し、以下の右辺の $x,y,d$ は実軸に戻した値とする。すべての実数冪の底は局所座標とその補数の非負係数の一次結合になる。恒等的にゼロの寄与は除く。前巻と同じく底の絶対値の比は $1/3$ 以上3以下、$\sigma'$ の絶対値の比は高々9。従って

$$
 |F(x)|\le2x^{-b},\quad |k|\le2d^{-s},\quad
 |v(x)|,\ |w(x)|\le220000 x^{-s}.
$$

最後は $11\cdot3^9+2<220000$ から出る。$|G|\le40$ は前巻と同じで、§3 の式から $|\dot G|\le80$。ゆえに $|W|\le160d^{-b},\ |\dot W|\le500d^{-b}$、$|T|\le80(1-x)^{-b},\ |\dot T|\le240(1-x)^{-b}$。

$\int d^{-s}\le4,\ \int d^{-s}y^{-s}\le19,\ \int d^{-b}y^{-s}\le8$ を使う。内側の幅が実軸上の3倍以下であることも含め、$\sigma'$ の倍率9を入れる前に

$$
\begin{aligned}
 \int |k v|,\ \int |k w+\dot k v|
   &\le3\cdot 2\cdot3\cdot220000\cdot19<8\cdot10^7,\\
 |J|,\ |\dot J|&\le 3\cdot2\cdot3\cdot 2^2/q<100,\\
 |U_W(v)|,\ |U_{\dot W}(v)|&\le3\cdot500\cdot220000(4+8)x^{-s}
       <4\cdot10^9x^{-s}.
\end{aligned}
$$

これらは領域ごとの絶対積分の和を抑え、境界積分の内側の定数を与える。最初の行には端点 $x=1$ も含む。

外側の残差では、$m=\int k$ として $|m|\le24,\ |\dot m|\le3$。最初の区間で

$$
 m-A=x^a/a-C^2x,\qquad \dot m-\dot A=-2C^2 x .
$$

$V$ で特異項に掛かるのは $m-A$、$D$ では $\rho(m-A)+(\dot m-\dot A)$ になるので、$a>s$ により両方とも有界になる。$|m-A|\le11x^a$、他の区間では $x>0.33$ を用いれば $|V|,|D|\le10^8$。微分した二次項は $3\cdot220000\cdot4\cdot10^9 x^{-2s}$ 以下で $\int x^{-2s}<13$。補正項と他の各項は絶対積分がそれぞれ $10^{11}$ 以下である。例えば一次項には $\int x^{-s}(1-x)^{-s}\le13$ を使える。倍率9を入れても外側の表の定数で足りる。帯の各点でも指数 $2s<1$ で抑えられるため、変換の微分係数込みで指数減衰する。

### 4.2　実軸の尾と特異項の補正

実軸では $|v|,|w|\le12x^{-s},\ |W|\le2d^{-b},\ |\dot W|\le6d^{-b}$。内側の各領域で幅を $\Delta$、$\mu=\min(l,1-l)$ とすると、$y,d\ge\Delta\mu$、$\max(y,d)\ge x/2$。従って $\Delta d^{-s}y^{-s}\le3 x^{-s}\mu^{-s}$ が使える。6領域の合計でも $k w+\dot k v$ の積分は変換前の幅込みで $6\cdot2\cdot36\cdot3\, x^{-s}\mu^{-s}$ 以下、$U_{\dot W}(v)$ でも $6\cdot6\cdot12\cdot4\,x^{-s}\mu^{-s}$ 以下。$\dot J$ の被積分関数には $4y^{-s}$ が使える。

$M_R(x)=\int R(x,y)dy$ と置くと $M_W(0)=I,\ M_{\dot W}(0)=\dot I$。前巻 §4.3 の $d$ 積分による評価と、その積に高々3を掛けた評価で

$$
 |M_W(x)-I|\le20x^q,\qquad |M_{\dot W}(x)-\dot I|\le60x^q .
$$

後者でも積分区間の差と両端の短い区間だけを抑えればよい。$d$ を固定すると $G(d,p)-G(d,p')$ は向き付きの同じ積分のままであり、微分しても絶対値は元の2倍以内だからである。従って $2w\,U_W(v)+v\,U_{\dot W}(v)$ から

$$
 (\dot I+2\rho I)x^{-2s}/A^2
$$

を引いて外側の積分を行い、真の積分値 $(\dot I+2\rho I)/[(1-2s)A^2]$ を戻す。実際

$$
 |v^2-x^{-2s}/A^2|,\ |vw-\rho x^{-2s}/A^2|\le150x^{-s}
$$

であり、$|M_W|,|M_{\dot W}|$ は $6,18$ 以下、$\int|W v(y)|,\int|\dot W v(y)|$ は $192,576$ 以下である。補正後の二次項は

$$
 [2(150\cdot6+20+12\cdot192)+150\cdot18+60+12\cdot576]x^{-s}.
$$

これは絶対値の上界である。他の項は合計 $2000\min(x,1-x)^{-3b}$ 以下。区間幅が $0.33$ より大きいので表の $10^5$ が使える。$\dot I+2\rho I$ の積分には $|\dot T+2\rho T|\le10(1-x)^{-b}$ を使う。

### 4.3　誤差の合成

外側の正の求積和を $S$ とすると、前巻 §4.4 と同様の指数関数の右端和で

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]\le (2/0.33)^{2s}
       (0.165+1+1/(1-2s))<100.
$$

内側誤差の係数を $\delta=2\cdot10^{-12}$ とする。$V,D$ それぞれについて、内側近似を $\widehat V$ などと書けば

$$
 \|V\|_2\le\sqrt{(\sqrt{S[\widehat V^2]}+10\delta)^2+10^{-20}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta .
$$

$H_t[v,w]$ の内側置換による誤差は二次項で $36\cdot100\delta$ 以下、一次項で $1.1\cdot3\cdot36\cdot100\delta$ 以下。反射した積には $x^{-b}(1-x)^{-s}\le(x^{-2s}+(1-x)^{-2s})/2$ を使った。補正係数の誤差は $113\cdot10^{-20}$ 以下。外側の $10^{-8}$ まで含めて $5\cdot10^{-8}$ 未満になる。この誤差と (1) の半径を加えた後に $-b/u$ を掛けて $H_u$ を判定する。
