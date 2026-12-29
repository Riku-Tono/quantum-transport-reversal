# 随伴補正の誤差を証明する

[English](derivation.en.md) · **日本語**

[結果と再現方法](README.md) ・ [主求積](quad.py) ・ [随伴残差](adjoint.py) ・ [球演算による判定](verify.py) ・ [割線による精密化](refine.py)

## 1　端点の補正と残差の一次項

[前巻の連続量と随伴式](../../ratio_wave/variation/README.md) §2 を用いる。この章では

$$
 u=0.66619729175,\quad b_0=0.22963485289499074,\quad
 b_1=b_0+5\cdot10^{-11},\quad b_0\le b\le b_1.
$$

$F(x)=\min(x,u)^{-b},\ s=2b,\ a=1-s,\ q=1-b,\ C=u^{-b},\ P=F^2,\ A=\int P,\ M_4=\int P^2$ とする。積分範囲は $[0,1]$、 $Rz(x)=z(1-x)$、 $d=|x-y|$、 $Lz=\int P(d)(z(x)-z(y))\,dy$ とする。 $Lz=P-A$ の平均ゼロ解を $z$ とし、端点 $z(1)$ は $x=1$ の方程式で定める。前巻と同じく

$$
\begin{aligned}
 G(d,p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\quad
 T(x)=F(1-x)G(1-x,x),\quad I=\int T,\\
 e(x)&=F(x)\int(y-x)F(d)F(y)\,dy,\\
 W(x,y)&=F(d)\{G(d,1-\max(x,y))-G(d,\min(x,y))\},\\
 Uv(x)&=\int W(x,y)(v(x)-v(y))\,dy,\\
 H[v]&=\frac C2\int F(x)F(1-x)\,dx+\int T(v-v(1))
       +\langle e,2v-Rv\rangle-\langle v,Uv\rangle .
\end{aligned}
$$

$H=H[z]$ の符号を求める。以下の内積は実 $L^2$ 内積である。

試行解 $v$ の残差を $D=Lv-P+A$ とする。[前巻の端点補正](../../ratio_wave/upper/README.md) と同じく、内部を固定したまま $v(1)$ を $v(1)-D(1)/A$ に置き換える。補正後を $v_{\ast}$ とし、さらに定数を引いて平均をゼロにする。これらの操作で内部の残差は不変で、端点残差はゼロになり、

$$
 H[v_{\ast}]=H[v]+\frac{I D(1)}{A}.
$$

$w=v_{\ast}-z$ とすれば $Lw=D,\ w(1)=\langle RP,w\rangle/A$。 $L\ge C^2$ が平均ゼロ空間で成立するから $\|w\|_2\le\|D\|_2/C^2$ である。

任意の随伴試行関数 $\lambda$ に対して

$$
 \mathcal R=L\lambda-\{T+2e-Re-2Uv-(I/A)RP\}
$$

とおく。 $H[v_{\ast}-w]$ を展開して $L$ の自己共役性を使うと

$$
 H=H[v]+\frac{I D(1)}A-\langle\lambda,D\rangle
   +\langle \mathcal R,w\rangle-\langle w,Uw\rangle .
$$

この等式に $\int\lambda=0$ は不要である。前巻と同じく $|W|\le(C/q)P(d)$、また $\langle w,Lw\rangle\le\|D\|_2^2/C^2$ である。従って $\epsilon\ge\|D\|_2,\ \eta\ge\|\mathcal R\|_2$ に対し

$$
 \boxed{\left|H-\left(H[v]+\frac{I D(1)}A-\langle\lambda,D\rangle\right)\right|
 \le\frac{\epsilon}{C^2}\left(\eta+\frac Cq\epsilon\right)} .
 \tag{1}
$$

これにより試行解の残差のうち一次の寄与を符号ごと計算できる。残った誤差は二種類の残差の積と主残差の二乗で抑えられる。

## 2　試行関数と主求積

三分割の区間の幅は $1-u,2u-1,1-u$、各区間の局所座標を $t\in[0,1]$ とする。
[前巻の試行解](../../ratio_wave/upper/README.md) §2 の形式で [整数係数](trial.json) を $10^{18}$ で割る。各行の絶対値和は10未満。 $v$ は $b$ に合わせて冪と特異項を変え、整数は共通とする。内側の三角分割、右半分と反射による積分、原始関数 $G$ の三式も前巻と同じである。

$\lambda$ のみ以下の式で全ての指数を $b=b_0$ に固定する。 $I_0=1.09895134,\ J_0=C^2((1-u^2)/2+u^2/(2-s))$ として

$$
 \lambda(x)=p_i(t)+
  \sum_{\nu\in\Lambda}\left[t^\nu p_{i,\nu}(t)+(1-t)^\nu r_{i,\nu}(1-t)\right]
 +\begin{cases}
  2J_0x^{-b}/A-2I_0 x^{-s}/A^2,&i=0,\\
  0,&i=1,\\
  J_0(1-x)^{-b}/A-I_0(1-x)^{-s}/A^2,&i=2,
 \end{cases}
$$



$$
 \Lambda=(a,2a-1,3a-1,4a-1,1-b,1-3b,2-5b).
$$

[随伴係数](adj.json) の各行は $10^{16}$ で割り、先頭13個が $p_i$、次の7組各6個が $p_{i,\nu}$、末尾7組各6個が $r_{i,\nu}$ の昇冪係数である。各行の絶対値和は23未満。 $I_0$ は試行関数を指定する有理数で、真の $I$ との差は後で明示的に評価する。


### 2.1　主求積の誤差

ロジスティック変換 $t=\sigma(z)=e^z/(1+e^z)$ における帯 $|\Im z|\le2.4$ の境界の絶対積分を $M$、実軸上で変換前の絶対値を $B\min(t,1-t)^{-\gamma}$ 以下とする。[前巻 §2](../../ratio_wave/upper/README.md) と同じ無限台形則で、刻み $h$、添字 $-n,\ldots,n$ の誤差は

$$
 \frac{2M}{\exp(4.8\pi/h)-1}
 +\frac{4B e^{-(1-\gamma)nh}}{1-\gamma}.
$$

前巻の主項 $vU v-I x^{-2s}/A^2$ の補正と厳密なモーメントを使う。 $b_0$ の求積では内側 $(h,n)=(0.172,700)$、外側 $(0.140,1390)$ とする。 $b_1$ では内側 $(0.200,540)$、外側 $(0.159,1050)$ を使う。

|対象|$M$|$B$|$\gamma$|$b_0$ の誤差上界|$b_1$ の誤差上界|
|---|---:|---:|---:|---:|---:|
|内側|$3\cdot10^{12}$|4000|$s$|$1.8\cdot10^{-24}$|$1.3\cdot10^{-20}$|
|外側 $D^2$|$2\cdot10^{21}$|$5\cdot10^{19}$|0|$6.7\cdot10^{-26}$|$2.6\cdot10^{-20}$|
|外側 $H[v]$|$2\cdot10^{21}$|20000|$3b$|$1.7\cdot10^{-21}$|$9\cdot10^{-18}$|
|外側 $I$|$2\cdot10^{21}$|8|$b$|$6.7\cdot10^{-26}$|$2.6\cdot10^{-20}$|
|外側 $\lambda D$|$10^{20}$|50000|$s$|$4\cdot10^{-27}$|$1.4\cdot10^{-21}$|

最終行の追加分を示す。 $\theta=\min(x,1-x)$ とする。複素帯の上界は実部に対応する実座標で書く。 $|\lambda|\le1.3\cdot10^7\theta^{-s}$ は $23\cdot3^{12}+20<1.3\cdot10^7$ による。前巻の $|D|\le7\cdot10^9$ と $\int\theta^{-s}<4$ より、ロジスティック微分の倍率9を含め $M=10^{20}$ で足りる。実軸では $|\lambda|\le26\theta^{-s}$。 $m(x)=\int P(d)\,dy$ とすると $m\le4$ で、最初の区間では $m-A=x^a/a-C^2x$。他の区間では $x>0.33$ なので $|mv-P|<50$。 $\left|\int P(d)v(y)dy\right|\le 2\cdot11\cdot19$ から $|D|<750$。 $\theta\ge0.33\min(t,1-t)$ を使うと $B=50000$ が使える。

内側の誤差上界を $\delta$ とすると、 $\int P(d)v(y)\,dy$ と $Uv$ は $\delta x^{-s}$ 以下、 $e/F$ と端点 $D(1)$ は $\delta$ 以下の誤差になる。外側の正の求積和を $S$ とすれば $S[\theta^{-2s}]\le S[x^{-2s}]+S[(1-x)^{-2s}]<200$ である。従って $\lambda D$ の内側の誤差は $26\cdot200\delta$ 以下、 $H[v]$ は前巻と同じく $100(11+33C)\delta$ と $I$ の誤差の113倍を足せばよい。表の外側誤差も含め、 $H[v]-\langle\lambda,D\rangle$ の合計求積誤差は $b_0$ で $2.1\cdot10^{-20}$ 以下、 $b_1$ で $1.45\cdot10^{-16}$ 以下となる。端点補正は $I,D(1)$ の誤差をそれぞれ球に足して別に計算する。
内側を近似した残差を $\widehat D$ とし $D^2$ の外側の誤差を $E_D$ とすれば

$$
 \epsilon=\sqrt{(\sqrt{S[\widehat D^2]}+10\delta)^2+E_D}
$$

が有効である。


## 3　随伴残差の積分

この節では $b=b_0$ である。 $x=0,1$ に近い場所で特異項の係数を揃えるため

$$
 R_0=L\lambda-T-2e+Re+2Uv+\frac{I_0}A RP
       -\frac{2(I-I_0)}A x^{-s}
$$

を積分する。すると

$$
 \eta=\|R_0\|_2+\frac{|I-I_0|}A
       \left(\sqrt{M_4}+\frac2{\sqrt{1-2s}}\right)
$$

で十分となる。[別の求積](adjoint.py)では $I$ は主求積の外側の和に半径 $10^{-24}$ を加えた球で計算する。主求積と同じく $J=e/F$、 $Uv$ を求め、 $\int P(d)v(y)\,dy$ の代わりに $\int P(d)\lambda(y)\,dy$ を計算する。

**複素帯。** 前巻で用いた
$\int d^{-s}y^{-s}\,dy\le19$ とその反射、
$|P(d)|\le2d^{-s}$ と内側変数の幅の倍率3により、 $K\lambda=\int P(d)\lambda(y)\,dy$ は
$3\cdot2\cdot1.3\cdot10^7\cdot38<3\cdot10^9$ で抑えられる。ロジスティック微分の倍率9を含め、内側には $M=3\cdot10^{12}$ が使える。外側を複素化するとき $|m|\le24,\ |Uv|\le2.8\cdot10^{11}x^{-s}$ で、他の項は $|T|\le80(1-x)^{-b},\ |e|\le100x^{-b}$ 等より小さい。従って $|R_0|\le10^{12}\theta^{-s}$。二乗の境界積分には $9\cdot10^{24}\int\theta^{-2s}<3\cdot10^{26}$ が使える。正則性と帯内部での優関数の議論は [前々巻の求積](../../ratio_break/upper/README.md) §3 と同じで、 $\lambda(y)$ の右端の冪には $y$ を $1-y$ に反射した評価を使う。

**実軸上の内側の尾。** $\ell$ は六つの小区間のうち一つの積分幅、 $\mu=\min(\xi,1-\xi)$ はその局所座標で測った端までの距離とする。 $d,y,1-y\ge\ell\mu$、 $\max(d,y)\ge x/2$、 $\max(d,1-y)\ge(1-x)/2$ なので

$$
 \ell d^{-s}\min(y,1-y)^{-s}
 \le 2^s\ell\theta^{-s}(d^{-s}+y^{-s}+(1-y)^{-s})
 \le6\theta^{-s}\mu^{-s}.
$$

内積分全体に共通して $B=20000$、 $\gamma=s$ でよい。ここで $K\lambda,Uv$ は誤差に $\theta^{-s}$ を掛け、 $J$ 自体はこの倍率が要らない。

**実軸上の外側の尾。** 試行関数の定義と $|m-A|\le3\theta^a$ より

$$
 \left|\lambda+\frac{I_0}{A^2}\big(2x^{-s}+(1-x)^{-s}\big)\right|
 \le35\theta^{-b},\qquad
 \left|L\lambda+\frac{I_0}A\big(2x^{-s}+(1-x)^{-s}\big)\right|
 \le2300\theta^{-b}.
$$

第2式では $|K\lambda|\le 2\cdot26\cdot38$、 $m\le4$、 $a>s$ を使った。 $w_0(x)=\int W(x,y)\,dy$ に対する前巻の
$|w_0(x)-I|\le20x^q,\ |w_0|\le6,\ |\int W(x,y)v(y)\,dy|\le176$
と $|v-x^{-s}/A|\le12$ から

$$
 \left|Uv-\frac I A x^{-s}\right|\le260 .
$$

$|T|\le2\theta^{-b},\ |e|,|Re|\le3\theta^{-b}$、
$|RP-(1-x)^{-s}|\le1$ を使い、 $R_0$ では $x^{-s},(1-x)^{-s}$ の係数が消える。よって $|R_0|\le4000\theta^{-b}$。二乗の外側に $B=10^8,\ \gamma=s$ が使える。

内側 $(h,n)=(0.248,240)$ で $\delta_0=1.7\cdot10^{-9}$、外側 $(0.163,635)$ で二乗の積分誤差 $4.1\cdot10^{-14}$ が使える。 $S[\theta^{-2s}]<200$ と $|F|\le C\theta^{-s}$ から安全な上限は

$$
 \|R_0\|_2\le
 \sqrt{\left(\sqrt{S[\widehat R_0^2]}+15(1+3C+2)\delta_0\right)^2+
       4.1\cdot10^{-14}}.
$$

## 4　第二の指数への移動

[第二の計算](shifted.py) で $b=b_1$ へ移す。 $\lambda$ は固定したまま、試行解 $v$ の指数と連続量の係数は更新する。このため主求積を再度実行し、随伴残差の上界には以下の摂動評価を使う。 $v_0,v_1$ は平均ゼロに移した試行解の内部、 $\epsilon_0,\epsilon_1$ は主残差の上界とする。

$$
 \boxed{\eta_1=\eta_0+20000(b_1-b_0)+16(\epsilon_0+\epsilon_1).}
 \tag{2}
$$

以下、プライムは $b$ 微分、作用素ノルムは $L^2$ 上とする。 $h(x)=-\log\min(x,u)\le-\log x+1/2$ なので $F'=hF,\ P'=2hP$。 $0.54<a,\ 0.77<q,\ 0.08<1-2s$ と $\int_0^1x^{v-1}(-\log x)^j dx=j!/v^{j+1}$ から

$$
 \|F'\|_2<5,\quad\|P'\|_2<156,\quad
 |A'|\le2C^2(1/a^2+1/(2a))<11,\quad
 \|L'\|\le8C^2(1/a^2+1/(2a))<43.
$$

最後は差の作用素のノルムが対称核の絶対行積分の最大の2倍以下であることを使った。 $\|z\|_2\le\|P\|_2<4$、 $\|z'\|_2\le156+43\cdot4<330$。従って

$$
 \|v_1-v_0\|_2\le\epsilon_0+\epsilon_1+330(b_1-b_0).
$$

$|G|\le C^2/q<2$ で、 $2t+d\le2(t+d)$ を使うと $|G'|\le4C^2(1/q^2+1/(2q))<12$。よって $\|T'\|_2<27,\ |I'|<27$。さらに $|I|\le\|T\|_2\le C^2\sqrt A/q<2.3$。ここで実際には $A=C^2(1-u+u/a)<1.91$ である。これを用いて

$$
 \|((I/A)RP)'\|_2\le4\left(\frac{27}{1.8}+\frac{2.3\cdot11}{1.8^2}\right)+\frac{2.3}{1.8}\,156<300 .
$$

$|U|$ のノルムには $\int d^{-b}dy\le2^b/q$ を使い、 $2 C^3 2^b/q^2<8$。微分には $|W'|\le2F'(d)+12F(d)$ より $\|U'\|\le4(2\cdot5+12 C/q)<110$。 $|J|\le C^2/q<2$ で、 $dF'(d)\le C$ は $d^q(-\log d+1/2)\le1$ による。従って $|J'|\le C(5+C/q)<8,\ \|e'\|_2<22$。

$\|\lambda\|_2\le26\sqrt{2/(1-2s)}<130$ なので、随伴残差の差は

$$
 (43\cdot130+27+3\cdot22+2\cdot110\cdot4+2\cdot8\cdot330+300)(b_1-b_0)
 +(2\cdot110(b_1-b_0))\epsilon_0+16(\epsilon_0+\epsilon_1)
$$

以下となる。第2項は $U$ の差を $v_0$ に作用させるときの余分な項である。 $\epsilon_0<1$ なので (2) が得られる。これらの微分は共通なべき・対数の可積分上界と平均ゼロ上の逆作用素の有界性により正当化できる。
