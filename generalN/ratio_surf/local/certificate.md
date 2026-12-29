# 高さの二階変分を試行解三本で囲む

[English](certificate.en.md) · **日本語**

[位置微分の式](README.md) (3) に使う $H_{tt}$ を求める。ここでは $F=\min(x,u)^{-b}$ の一定部分だけに $e^t$ を掛ける。 $t=0$ において、点の代わりに次の閉長方形全体を一回の球演算で覆う。

$$
 |b-0.229634852895|\le10^{-12},\qquad
 |u-0.66619729175|\le2.5\cdot10^{-10}.
$$

**結論。** この全域で $\ddot H-2\dot H<-0.4$。従って $(b_{\ast},u_{\ast})$ で $\dot H=0$ により $\ddot H<-0.4$ となる。

[試行関数と三角形](kernel.py) ・ [有限和の計算](shape.py) ・ [有限和の包含](sums.txt) ・ [誤差検査](verify.py) ・ [結果](results.txt)

## 1　変分と試行解

$s=2b,\ a=1-s,\ q=1-b,\ C=u^{-b}$、 $P=F^2,\ A=\int P,\ M_4=\int P^2$ とする。前節の $\alpha$ はここでは用いない。[前々巻の一階変分](../../ratio_break/variation/certificate.md) と同じく、 $\dot P=2P\mathbf1_{x>u},\ \dot A=2C^2(1-u),\ \rho=-\dot A/A$ とする。各量に対し $\widetilde X=\ddot X-2\dot X$ と書く。 $\widetilde P=\widetilde A=\widetilde L=0$ を利用するのが簡約の要点である。

$$
 Lz=P-A,\qquad
 L\dot z+\dot L z=\dot P-\dot A,\qquad
 L\widetilde z+2\dot L\dot z=0 .
$$

順に $v,w,o$ を代入した残差を $V,D,O$ とする。各試行解は $[0,1-u],[1-u,u],[u,1]$ の局所座標 $\tau$ について

$$
 p(\tau)+\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
 [\tau^\lambda p_\lambda(\tau)+(1-\tau)^\lambda r_\lambda(1-\tau)]
$$

の形で、 $p$ の次数は10以下、他の多項式は次数4以下である。第一区間だけ、これに $x^{-s}/A$ の $1,\rho,2\rho^2$ 倍を順に加える。 $|\rho|,|2\rho^2|<1$ である。[前巻の右側の二表](../../ratio_wave/variation/right.json) に [三本目](trial.json) を加えた。各行は $p,p_\lambda,r_\lambda$ の順で低次から並べた係数の $10^{15}$ 倍であり、倍率を戻した絶対値の行和が30未満であることを確認する。端点は最後の区間での左極限を使う。

$\|V\|_2\le e,\ \|D\|_2\le d_0,\ \|O\|_2\le o_0$ とする。定数シフトで各試行解を平均ゼロにできる。 $L\ge1,\ 0\le\dot L\le2L$ を平均ゼロ上で使い、エネルギーノルムでの誤差上界は順に

$$
 e,\qquad g=d_0+2e,\qquad j=o_0+4g .
$$

端点では [前々巻の (1)](../../ratio_break/variation/certificate.md) の導出と同じく

$$
 e_1=\frac{|V(1)|+\sqrt{M_4}e}{A},\quad
 g_1=\frac{|D(1)|+\sqrt{M_4}(g+2e)+\dot A e_1}{A},\quad
 j_1=\frac{|O(1)|+\sqrt{M_4}(j+4g)+2\dot A g_1}{A}
$$

である。真の解のエネルギーノルムは順に $Z=\sqrt{M_4-A^2},\ Z_d=2C^2\sqrt{1-u}+2Z,\ Z_o=4Z_d$ 以下となる。

## 2　三つの引数に掛かる倍率

各三重積で $u$ より大きな引数の個数を $l$ とすると、微分の倍率は $l$、チルダを付けた倍率は $l(l-2)$、両方とも絶対値が3以下である。 $B,T,E$ では直接数える。例えば $\widetilde B$ の倍率は $1-u<x<u$ で $-1$、他ではゼロとなる。 $W,T$ に含まれる

$$
 G(d,p)=\int_0^p(2t+d)F(t)F(t+d)\,dt
$$

の二つの引数で個数が $0,1,2$ の寄与を $G_0,G_1,G_2$ とする。 $p+d\le u$ なら全て $G_0$ で、それ以外の場合

$$
 G_0=[u(u-d)_+]^q/q,\qquad
 G_2=C^2[p(p+d)-u(u+d)]_+,\qquad
 \dot G=G-G_0+G_2,\qquad \widetilde G=G_0-G+G_2 .
$$

さらに外側の $F(d)$ を掛けるときは $d>u$ ならチルダの括弧に $2\dot G-G$ を足す。原始関数と三角形の分割は [前々巻 §3](../../ratio_break/variation/certificate.md) と同じである。

線形項を $\mathcal L(z)$、二次項を $Q_W(z,z)$ として $H=B+\mathcal L(z)-Q_W(z,z)$ と書く。 $U_W(z)(x)=\int W(x,y)(z(x)-z(y))\,dy$ である。試行解での値は

$$
\begin{aligned}
 \widetilde H[v,w,o]={}&\widetilde B+\widetilde{\mathcal L}(v)
  +2\dot{\mathcal L}(w)+\mathcal L(o)\\
 &-\int\{v U_{\widetilde W}(v)+4w U_{\dot W}(v)
          +2wU_W(w)+2oU_W(v)\}.
\end{aligned}
$$

ここで $\dot{\mathcal L},\widetilde{\mathcal L}$ は重みだけに作用する。各重みおよびその微分の上界を使って、真値との差は次の量以下になる。

$$
\begin{aligned}
 \frac{C^3}q\Big\{&
 (j_1+6g_1+3e_1)/q+4(j+6g+3e)/\sqrt a\\
 &+3e(2Z+e)+12[g(Z+e)+Z_de]\\
 &+2g(2Z_d+g)+2[j(Z+e)+Z_oe]\Big\}.
\end{aligned}
\tag{1}
$$

一次項は端点・内部に分けた [基本評価](../../general_coupling/extremal/README.md) を使う。二次項の各差には $|W|\le(C^3/q)|x-y|^{-2b}$ を実際の核と比較した $|W|\le(C^3/q)P(|x-y|)$ で抑え、対応するエネルギーの Cauchy–Schwarz を使う。両重みの微分には最大3倍の余裕を取ればよい。

## 3　求積誤差の上界

[前々巻 §4](../../ratio_break/variation/certificate.md) と同じく、 $x$ の局所座標 $\tau$ と、各区間の $y$ の局所座標 $\tau+(1-\tau)l,\ \tau(1-l)$ の $l$ にそれぞれロジスティック変換を使う。外側は $(n,h)=(400,0.21)$、内側は $(225,0.28)$、添字は $-n,\dots,n$ とする。境界線 $|\Im z|=2.4$ での変換後の絶対積分を $M$ 以下、実軸で変換前の関数を $B_{\ast}\min(\tau,1-\tau)^{-\gamma}$ 以下とすると誤差は

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+
 \frac{4B_{\ast} e^{-(1-\gamma)nh}}{1-\gamma}
$$

以下となる。内側の行は $J,\dot J,\widetilde J$ 以外に $x^{-s}$ を別に掛ける。 $J$ は $E$ の行積分から $F(x)$ を外したものとし、ここだけその微分倍率の個数には $F(x)$ も含める。

| 対象 | $M$ | $B_{\ast}$ | $\gamma$ | 誤差上界 |
|---|---:|---:|---:|---:|
| 内側の各行 | $10^{14}$ | $10^5$ | $s$ | $4\cdot10^{-9}$ |
| 外側 $V^2,D^2,O^2$ | $10^{23}$ | $10^{19}$ | $0$ | $2\cdot10^{-8}$ |
| 外側 $\widetilde H$ の試行値、補正後 | $10^{23}$ | $10^7$ | $3b$ | $0.002$ |
| 外側の補正係数 | $10^{23}$ | $10^5$ | $b$ | $2\cdot10^{-8}$ |

### 3.1　複素帯

一変数だけを複素化し、上界の $x,y,d$ は実軸上の値とする。前々巻と同じく、冪の各底の絶対値の比は $1/3$ 以上3以下、ロジスティック微分の倍率は9以下である。 $30\cdot3^{10}+2<1.8\cdot10^6$ より

$$
 |v|,|w|,|o|\le1.8\cdot10^6 x^{-s},\quad
 |F(x)|\le2x^{-b},\quad |k|\le2d^{-s}.
$$

$|G|\le40$ は [以前の原始関数の評価](../../ratio_next/upper/README.md) による。 $|G_0|\le4$ は $|u-d|\le3u$、 $|G_2|\le20$ は $|p|,|p+d|,|d|\le3$ より従う。従って $|\dot G|,|\widetilde G|\le80$。外側の $F(d)$ の微分も含め、 $W,\dot W,\widetilde W$ はすべて絶対値で $2000d^{-b}$、 $T,\dot T,\widetilde T$ は $1000(1-x)^{-b}$ 以下となる。

$\int d^{-s}\le4,\ \int d^{-s}y^{-s}\le19,\ \int d^{-b}y^{-s}\le8$ を使う。内側の幅の倍率3を含め、変換の微分係数の倍率9を入れる前の各行の絶対積分は次の量以下である。

$$
 \begin{aligned}
 \int|k o+2\dot k w|&\le 3\cdot2\cdot5\cdot1.8\cdot10^6\cdot19<1.1\cdot10^9,\\
 |\widetilde J|&\le3\cdot3\cdot3\cdot 2^2/q<200,\\
 |U_{\widetilde W}(v)|&\le3\cdot2000\cdot1.8\cdot10^6(4+8)x^{-s}
                  <1.3\cdot10^{11}x^{-s}.
 \end{aligned}
$$

同じ型の他の行にもこの上界を使える。外側の残差では、 $m=\int k$ として $|m|\le24,\ |\dot m|\le3$。第一区間で $m-A=x^a/a-C^2x,\ \dot m-\dot A=-2C^2x$ となる。 $O$ で $x^{-s}/A$ に掛かる係数は $2\rho^2(m-A)+2\rho(\dot m-\dot A)$ であり $a>s$ により有界である。 $V,D$ でも同じ相殺がある。他の区間の $x>0.33$ と合わせ、三残差の絶対値は $2\cdot10^9$ 以下。二次項は外側積分で $9\cdot1.8\cdot10^6\cdot1.3\cdot10^{11}\cdot13$ 以下、他の各項は補正も含め $10^{15}$ 以下である。ここでは $\int x^{-2s}<13$ と反射した冪に対する Cauchy–Schwarz を使った。変換の倍率9を入れても表の $M$ で十分である。

### 3.2　実軸での尾と補正

実軸では $v,w,o$ は絶対値で $32x^{-s}$ 以下、 $W,\dot W,\widetilde W$ は $6d^{-b}$ 以下である。内側の各領域の幅を $\Delta$、 $\mu=\min(l,1-l)$ と置くと、 $y,d\ge\Delta\mu,\ \max(y,d)\ge x/2$ なので $\Delta d^{-s}y^{-s}\le3 x^{-s}\mu^{-s}$。6領域の合計で $ko+2\dot k w$ の係数は $6\cdot2\cdot5\cdot32\cdot3$ 以下、 $U_{\widetilde W}(v)$ では $6\cdot6\cdot32\cdot4$ 以下である。 $J$ の各行では幅を掛ける前に $5 y^{-s}$ 以下である。従って表の内側の定数を使える。実軸での三残差も特異項の相殺を使うと絶対値 $10^5$ 未満である。

$M_R(x)=\int R(x,y)\,dy$ とする。 $M_W(0)=I_T=\int T$ およびその微分を用いる。[前々巻 §4.2](../../ratio_break/variation/certificate.md) と同じ $d$ の積分区間の差による評価は $\widetilde W$ にも使える。実際 $d$ 固定でチルダの倍率は $2t+d$ に付随する三つの引数 $t,t+d,d$ で決まり、積分区間の端に依存せず絶対値3以下である。従って $R=W,\dot W,\widetilde W$ のいずれでも

$$
 |M_R(x)-M_R(0)|\le60x^q,\qquad |M_R|\le18,\qquad
 \int |R(x,y)v(y)|\,dy\le1536 .
$$

最後は $w,o$ にも適用できる。式中の二次項から

$$
 (\widetilde I_T+4\rho\dot I_T+6\rho^2 I_T)\,x^{-2s}/A^2
$$

を引いて外側を積分し、厳密なモーメント $1/(1-2s)$ で戻す。実際 $v,w,o$ の二つの積と両者の特異部の積との差は $1100x^{-s}$ 以下である。これは第一区間では $30^2+2\cdot30$、他の区間では $x^{-s}<2$ と特異部なしの試行関数から従う。従って補正後の二次項の絶対値は

$$
 9(1100\cdot18+60+32\cdot1536)x^{-s}
$$

以下である。残りの項は合計 $10^5\min(x,1-x)^{-3b}$ 以下となる。例えば $E$ の各行で $|FJ|\le 2F$、微分込みなら $6F$、 $|2v-Rv|\le96\min(x,1-x)^{-s}$ を使える。各区間の幅が $0.33$ より大きいので表の定数が使える。補正係数の被積分関数の絶対値は $50(1-x)^{-b}$ 以下である。

### 3.3　誤差を合わせる

外側の正の求積和を $S$ として

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]\le(2/0.33)^{2s}(0.21+1+1/(1-2s))<100 .
$$

これは前々巻 §4.3 の指数和による。従って $\delta=4\cdot10^{-9}$ として

$$
 e=\sqrt{(\sqrt{|S[\widehat V^2]|}+10\delta)^2+2\cdot10^{-8}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta
$$

が使える。 $D,O$ も同様で、ハットは内側の近似を示す。二次項での内側の置換誤差は $9\cdot32\cdot100\delta$ 以下。一次項は $1.1\cdot4\cdot3\cdot32\cdot100\delta$ 以下である。ここでは $x^{-b}(1-x)^{-s}\le(x^{-2s}+(1-x)^{-2s})/2$ を用いた。補正係数の誤差は $113\cdot2\cdot10^{-8}$ 以下。外側の $0.002$ を足した総求積誤差は $0.003$ 未満となる。

## 4　検査と再現

[検査結果](results.txt) では有限和が $-0.743804\pm3.55\cdot10^{-7}$ に入り、(1) は $0.189124$ 未満となった。上記の総求積誤差を含めて

$$
 -0.935929 < \ddot H-2\dot H < -0.551679 .
$$

[別計算](check.py) は長方形の中心点で、反射を使わず両側の三角形を直接加算し、 $G$ も三部分の積分和から計算する。小さな格子で330個の和が反射を使った包含と整合した。これは添字・微分倍率を調べる補助検査である。

リポジトリのルートで Python 3.10 以降と python-flint 0.9.0 を使う。保存された球を用いるには次の2本を実行する。

~~~sh
python -B generalN/ratio_surf/local/verify.py --saved
python -B generalN/ratio_surf/local/check.py
~~~

最初のコマンドで --saved を外すと二重求積を再計算する。--save を指定すると [有限和](sums.txt) も更新する。[試行解の候補生成](trial.py) は NumPy を用いる。証明は保存した整数表を固定しており、候補生成の浮動小数点計算の精度に依存しない。
