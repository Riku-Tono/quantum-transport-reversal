# 中距離の単調性と長距離の質量を使った行の末尾和

[English](README.en.md) · **日本語**

$b=227/1000=0.227$ または $b=47/207$ とし、 $s=2b,\ t=1-b,\ n\ge2^{24},\ h=1/n$ とする。 $a_d=f(d)/f(n)$ を $x=d/n$ で両対数線形補間し、 $0<x<h$ では一定として $a(x)$ を作る。
$k=a^2,\ k_d=a_d^2,\ Z(x)=x^s k(x)$ と置く。 $a$ は非増加、 $Z$ は非減少、 $a(1)=1$ である。

$\delta=1/1024,\ Y=17/32,\ X=5/32,\ \gamma=8/25$ とし、
$\ell\le Z(\delta),\ Z(Y)\le u$ を仮定する。 $u,\ell$ はそれぞれの指数の検査表の上端と下端である。

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\qquad
 L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\qquad
 \phi(x)=\tfrac7{10}(x-X)_+\mathbf1_{x<Y},\qquad
 \Psi=\int_X^Y\phi(U-k).
 \end{aligned}
$$

どちらの積分も非負である。 $\Delta$ には実際の $Z(Y)$ を、 $\Psi$ には検査表の $u$ を用いる。 $U$ と比べて中距離で振幅が下がると、三つの振幅の積で表した行の正項も減少する。[前巻](../../ratio_surf/positive/triangle.md) の各点での評価を改め、短い側の増分の符号を保ったまままとめる。

**末尾和の補題。** [227/1000 の表](coefficients.csv) または [47/207 の表](coefficients_plus.csv) の各行 $(1000u,1000\ell,10^6 C)$ に対し $c_\triangle=C+\gamma\Delta-\Psi$ と置く。 **各行 $1\le p<n$ について、全ての始点 $1\le D\le n-p$** で

$$
 \boxed{\displaystyle
 \sum_{d=D}^{n-p} W_{p,p+d}\ \le\ c_\triangle\sum_{d=D}^{n-p}k_d .}
$$

例えば $b=0.227,\ \ell=0.750,\ u=0.900$ の行は $C=0.571769$。非負の非減少列を各項に掛けた不等式も、末尾の指示関数の非負線形結合により従う。非増加ベクトル $v$ に対し $(v_p-v_{p+d})^2$ を掛けて全行を足すと
$Q(v,v)\le c_\triangle\langle v,L_h v\rangle$
を得る。 $L_h$ は格子ラプラシアンである。

## 1　有限和から三角形の積分への移行

検査表の全行で $0.54\le C\le0.76$ かつ

$$
 \Psi\le(u-\ell)\int_X^Y\phi(x)x^{-s}dx\le0.091(u-\ell)<0.04,\qquad
 \Delta\le(1-Y)(Y^{-s}-1).
$$

最初の積分は冪の原始関数と整数冪の比較で検査する。従って $1/2<c_\triangle<1$。以下の端の処理と離散化誤差にはこの範囲だけが必要である。

[行の定義と (2)](../../general_coupling/ratio/README.md) により $m=n-p+1$ として

$$
 \begin{aligned}
 W_{p,p+d}&=a_d[G_d(m-1-d)-G_d(p-1)],\\
 G_d(M)&=h^2\sum_{j=1}^M(2j+d)a_j a_{j+d},\\
 W_{p,p+d}/k_d&\le(m/n)^{2t}(1-d/m)^t/(t a_d).
 \end{aligned}
$$

$m<n/2$ または $d/m\ge3/4$ なら上の比は $1/2$ 未満となる。 $m\ge n/2$ で $(d-1)/m<\delta$ のときにも

$$
 a_d^2\ge k(\delta+2^{-23})\ge 0.6(\delta+2^{-23})^{-s}>4/t^2 .
$$

従って先頭のこうした項を個別に処理すれば、 $z=(D-1)/m\in[\delta,3/4]$ だけが残る。ここから $m\ge2^{23}$ とする。

$$
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\qquad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

$W$ の第2項を捨てる。 $Z$ の単調性により $a_d\le(m/n)^{-b}a(d/m)$、他の二因子にも同様に適用できる。和を $m$ で割り、右上が $(d/m,j/m)$ の幅 $1/m$ の正方形に各項を対応させる。これらは積分三角形に含まれ、共通倍率は $(m/n)^{2-3b}\le1$。振幅は右上で最小、距離因子と $x+2y$ の差は $3/m$ 以下である。積を $x^{-s}y^{-b}$ で抑えると

$$
 \frac1m\sum_{d=D}^{m-1}W_{p,p+d}
 \le\mathcal N(z)+\frac{3}{m(1-s)t}<\mathcal N(z)+8/m .
$$

他方 $k_d\ge k(d/m)$ で、左端和の先頭を引けば

$$
 \frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-k(z)/m>\mathcal D(z)-24/m .
$$

$32/2^{23}<4\cdot10^{-6}$ なので次の連続不等式で十分となる。

$$
 \mathcal N(z)-(C+\gamma\Delta-\Psi)\mathcal D(z)<-4\cdot10^{-6}.
 \tag{1}
$$

### 1.1　行の位置による倍率を残す補題

$W^+_{p,d}=a_dG_d(m-1-d)$、 $r=m/n$ と書く。ここで $W^+$ は $W$ の第一項を指す。 $W=W^+-a_dG_d(p-1)$ の第二項は別に利用できる。上の仮定の下で、全ての $1\le D\le m-1$ について

$$
 \boxed{\displaystyle
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le \begin{cases}
 r^{2-3b}\,c_\triangle\displaystyle\sum_{d=D}^{m-1}k_d,
       &r\ge1/2,\\
 r^{2-3b}\,(c_\triangle+0.00015)\displaystyle\sum_{d=D}^{m-1}k_d,
       &1/16\le r<1/2,\\
 0.020\displaystyle\sum_{d=D}^{m-1}k_d,
       &r<1/16 .
 \end{cases}}
 \tag{1a}
$$

従って中央の式は $r\ge1/16$ 全体で使える。右辺の係数が $D$ に依存しないので、非負の非減少列を両辺の各項に掛けることもできる。

**証明。** $G_d$ の上界から

$$
 \frac{W^+_{p,d}}{k_d}\le r^{2t}\frac{(1-d/m)^t}{t a_d}.
$$

$r<1/16$ のとき $a_d\ge1,\ t\ge17/22$ より $16^{-17/11}(22/17)<0.020$ が使える。最後の不等式は $1100^{11}<17^{11}16^{17}$ と同値である。

以下 $r\ge1/16$ なら $m\ge2^{20}$ である。 $2t\ge2-3b$ より $r^{2t}\le r^{2-3b}$。 $d/m\ge3/4$ では $(1-d/m)^t/t<1/2$ である。 $(d-1)/m<\delta$ なら $d/n\le d/m\le\delta+2^{-20}<2^{-9}$ なので、 $s>4/9$ と $Z(\delta)\ge0.6$ より $a_d^2\ge k(\delta+2^{-20})>0.6\cdot16>4/t^2$ が成立する。いずれの場合も $W^+_{p,d}/k_d\le r^{2-3b}/2$。従って先頭の短距離を個別に取り除いた後の $z=(D-1)/m\in[\delta,3/4]$ だけが残る。

三角形への変換で $r^{2-3b}$ を残すと、§1 の証明は

$$
 \frac1m\sum_{d=D}^{m-1} W^+_{p,d}
 \le r^{2-3b}\{\mathcal N(z)+8/m\},\qquad
 K_m=\frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-24/m
$$

を与える。(1) と $c_\triangle<1$ により $\mathcal N(z)+8/m\le c_\triangle K_m+32/m-4\cdot10^{-6}$。 $r\ge1/2$ なら $m\ge2^{23}$ で最後の二項の和は負である。それ以外でも $\mathcal D(z)\ge 1-z\ge1/4$ だから

$$
 \frac{32}{mK_m}\le\frac{32}{2^{20}/4-24}<0.000123<0.00015 .
$$

これで (1a) が従う。

**参照定数との併用。** [重み付き三角形和](../../ratio_next/row/README.md) §§1–2 の $Y$ を $17/32$ とし、[今回の参照表](../positive/rowref.py) を用いる。倍率 $1000c$ は [以前の表](../../ratio_break/large/rows.py) に $1000u=785,800,860,880$ の四行で $2$、残りの行で $1$ を足した。参照表の $u$ は現在の区画の $Z(Y)$ の上界を満たす欄から選ぶ。 $r\ge1/16$ のとき $m\ge2^{20}>16384$ なので、同証明の二次式への置換と $z_d^2$ の単調性による末尾和比較をそのまま適用できる。第一項 $W^+$ に対する計算で、同証明 §2 の倍率 $r^{2-b}$ を最後まで残すと、参照定数 $c$ について

$$
 \sum_{d=D}^{m-1}W^+_{p,d}\le r^{2-b}c\sum_{d=D}^{m-1}k_d.
$$

従って (1a) の $r\ge1/16$ の二つの場合に、 $r^{2-b}\le r^{2-3b}$ を使い $c_\triangle$ を $\min(c,c_\triangle)$ で置き換えることもできる。三角形の検査表を使わない区画でも $c$ による評価は成立する。[参照表の検査記録1](../positive/rows.txt) ・ [参照表の検査記録2](../positive/rows_plus.txt)

## 2　短い側の積分を残す

ここから $z\in[\delta,3/4]$ とする。 $F=\sqrt U$、 $L_-=\max(1,\ell x^{-s})$、 $L_+=\max(1,u x^{-s})$ と書く。 $x\ge\delta$ で $L_-\le k\le U$、 $x\ge Y$ でさらに $L\le L_+\le U$ である。

三つの引数 $v=x,y,w=x+y$ について $q_v=k(v)/U(v)$ とし、 $v<\delta$ のときだけ $q_v=1$ に置き換える。 $v\in[\delta,Y)$ なら $q_v\ge\ell/u$、 $v\in[Y,1]$ なら $q_v\ge\max(\ell,1/U(v))$。これらの下界を $q_0(v)$ とする。算術平均と幾何平均を比較し、凸関数 $q^{3/2}$ の $[q_0(v),1]$ 上の割線を **引数ごとに** 取ると

$$
 \begin{aligned}
 \frac{a(x)a(y)a(w)}{F(x)F(y)F(w)}
 &\le \frac{q_x^{3/2}+q_y^{3/2}+q_w^{3/2}}3
 \le 1-\sum_{v=x,y,w}\lambda(v)(1-q_v),\\
 \lambda(v)&=\frac13\left(\sqrt{q_0(v)}+\frac1{1+\sqrt{q_0(v)}}\right).
 \end{aligned}
$$

$v<\delta$ では $\lambda(v)=0$ とする。 $\lambda$ は $q_0$ の増加関数である。

$$
 \begin{aligned}
 D_1(x)&=\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy,\\
 D_2(x)&=\int_z^{1-x}(2x+y)F(y)F(x+y)\,dy,\\
 D_3(x)&=\int_z^x(2x-y)F(y)F(x-y)\,dy,\\
 G(x)&=F(x)D_1(x),\\
 p_0(x)&=\lambda(x)D_2(x)/F(x),\qquad
 p_1(x)=\lambda(x)(D_1(x)+D_2(x)+D_3(x))/F(x).
 \end{aligned}
$$

空区間の積分はゼロとする。 $x,y,w$ の三つの寄与を同じ変数で書けば

$$
 \mathcal N(z)\le
 \int_z^1\{G-p_1(U-k)\}\,dx-\int_\delta^z p_0(U-k)\,dx .
 \tag{2}
$$

最後の項が重要である。外積分の変数の下端は $z$ だが、内積分の変数は $z$ より小さいことがある。

## 3　長距離の補正と分母の下界

$\mathcal D(z)\le M^+$ を取る。 $z\le Y$ のときは

$$
 \begin{aligned}
 M&\le\int_z^Y U+\int_Y^1 L_+,\qquad
 \Delta_+=\int_Y^1(k-L_+)_+\le\Delta,\\
 \eta&\ge \gamma\int_Y^1(U-L_+),\qquad g=\gamma M\ge0 .
 \end{aligned}
$$

$\mathcal D(z)$ は $M$ より小さくなりうるが、引く項を残せば

$$
 -\gamma\Delta\mathcal D(z)
 \le -g\Delta_++\eta\left(\int_z^Y(U-k)+\int_Y^1(L_+-k)_+\right).
 \tag{3}
$$

実際 $\mathcal D(z)$ は $M$ から括弧内を引いた値以上であり、 $\gamma\Delta_+\le\eta$ を使える。

$z$ が $Y$ を越えうる区間で検査するときには、 $0\le M\le\int_z^1 L_-$、 $\eta=0$ とする。この場合は $-\gamma\Delta\mathcal D(z)\le-g\int_{\max(Y,z)}^1(k-L_+)_+$ を使う。これは区間内に $z<Y$ が含まれても有効である。

$x\ge\max(Y,z)$ で $v=C-p_1(x)$ と置く。 $G-CU$ 以外の寄与は

$$
 v(U-k)-g(k-L_+)_++\eta(L_+-k)_+
$$

で上から抑えられる。 $k$ に関して区分線形なので、上界 $E(x)$ として

$$
 \max\left\{
 \begin{aligned}
 &-g(U-L_+),\\
 &v(U-L_+),\\
 &v(U-L_-)+\eta(L_+-L_-)
 \end{aligned}\right\}
$$

が使える。 $\eta=0$ のときは $v\ge0$ なら $v(U-L_-)$、 $v<0$ なら $\max(v,-g)(U-L_+)$ でよい。 $Y<x<z$ の負の寄与は捨てる。

## 4　中距離で符号付きの積分を比較する

$[\delta,Y]$ 上で $U-k=x^{-s}(u-Z(x))$ となる。 $0\le u-Z\le u-\ell$ であり、 $u-Z$ は非増加である。従って

$$
 \begin{aligned}
 P_z(x)&=x^{-s}
 \begin{cases}
 M^+\phi(x)-p_0(x),&x<z,\\
 M^+\phi(x)+C-p_1(x)+\eta,&x\ge z
 \end{cases}\\
 \int_\delta^Y P_z(x)(u-Z(x))\,dx
 &\le (u-\ell)\max_{\delta\le v\le Y}\int_\delta^v P_z(x)\,dx .
 \end{aligned}
$$

二式目は非負の非増加関数を上側の水準集合の指示関数に分解すると得られる。これで $p_1<C$ となる部分の損失を、より短い部分の利得と比較できる。(2)、(3) と $\Psi\mathcal D(z)\le M^+\Psi$ をまとめ、次の不等式を確認すれば (1) が従う。

$$
 \boxed{\int_z^1(G-CU)+\int_{\max(z,Y)}^1 E
 +(u-\ell)\max_{\delta\le v\le Y}\int_\delta^v P_z<-4\cdot10^{-6}.}
 \tag{4}
$$

これは補助的な積分の上界の取り方である。最悪の結合自体の折れ点数には仮定を置いていない。


## 5　整数演算で全始点を確認する

[検査](triangle.py) でこの節だけ $N=4096$ を分割数とする。セル $i$ を $[i/N,(i+1)/N]$、始点の区間を $L_0/N\le z\le H_0/N$ と書く。区間は [前巻の §3](../../ratio_surf/positive/triangle.md) と同じ34個で $[\delta,3/4]$ を覆う。前巻の端点とセル平均の包囲により、 $G$ の各セルの平均の上界 $I_i$ と、 $D_j$ の各セルでの点ごとの下界を得る。前巻と同じく $I_i$ はセル右側の任意の部分区間上の平均にも使える。

- $p_1$ の下界は $D_1+D_2+D_3$ の三和を使う。 $p_0$ の下界は同じ計算の $D_2$ のみを使う。どちらも $F$ の左端上界で割り、 $\lambda$ の下界を掛ける。 $q_0$ の下界の平方根は二乗が元の数以下になることを整数で検査する。
- $M^+$ には $L_0$ からの $U$ の左端上界の和を $N$ で割った値を使う。 $H_0\le NY$ なら、 $M$ には $H_0$ から $NY$ までの $U$ と $NY$ から最後までの $L_+$ の右端下界による積分を使う。 $\eta$ には $U$ の左端上界と $L_+$ の右端下界を使う。 $H_0>NY$ なら $M$ は $H_0$ から最後までの $L_-$ の右端下界による積分を使い、 $\eta=0$ とする。
- $E$ の計算では $g$ は下に、 $v$ は上に丸め、正数倍の差にはその上界、負数倍の差にはその非負の下界を掛ける。これで §3 の三項の最大を上から抑える。 $G-CU$ には $I_i$ と $U$ の右端下界を使う。
- $P_z$ は $x<z$ 側の上界 $a_i$ と $x\ge z$ 側の上界 $b_i$ を作る。 $\phi$ は $Y$ より前の各セル内の最大値を使う。括弧内を上に丸めた後に、その符号に応じて $x^{-s}$ の左端上界または右端下界を掛ける。

$j=Nz$ が整数であれば、 $d=N\delta,\ q=\min(j,NY)$ として、 $A_k=\sum_{i=d}^{k-1}a_i,\ B_k=\sum_{i=d}^{k-1}b_i$ を使う。すると (4) の最後の最大値を $N$ 倍したものは

$$
 \max\left\{ \max_{d\le k\le q}A_k,\quad
 A_q+\max_{q\le k\le NY}B_k-B_q\right\}
$$

以下になる。 $L_0\le j\le H_0$ の全ての整数で (4) を検査する。

$z,v$ がともに格子点でないときもこの検査でよい。実際、両変数の属するセルを固定する。同じセルにあれば $z\le v$ と $v\le z$ で二つの三角形に分ける。各領域内でセルごとの定数上界の積分は $z,v$ のアフィン関数だから、格子点からなる頂点で最大になる。 $G$ だけは点ごとの上界を使わないが、積分の下端だけが動き、そのセルでの右側部分の平均には同じ $I_i$ が有効である。

**整数範囲。** $F$ の倍率 $D=50000$ と、(4) の各因子の倍率 $S=10^6$ は前巻と同じである。原始関数、振幅の上下界、各三角積分の和も同じ計算で、Cauchy–Schwarz により $20N^2D^2<2^{63}$ の範囲内にある。 $a_i,b_i$ の尺度は $S^2$ であり、 $x^{-s}$ には $44S$、その係数には絶対値で $20S$ を上限として使う。三つの部分和を組み合わせるときも $3\cdot2176\cdot44\cdot20S^2<2^{63}$。接続後の最大値には非負側の係数上界 $2S$ と $\int_0^1 x^{-s}<2$ に対応する上限 $4NS^2$ を検査し、 $1000(u-\ell)\le400$ を掛けても $2^{63}$ 未満である。長距離では $I_i<200$、 $U_i<44$、 $\eta<0.1$、 $|v|\le 11$、 $g<1$ なので、各項の合計は十分に広く取って $1200 S^2$ 以下である。従って最終和にも $(1200+4)NS^2<2^{63}$ が使える。

**検算。** [別計算](check_triangle.py) は整数冪の比較と二分法で端点と原始関数の丸めを検査する。全49個の上端に対し、選んだセルでの $I_i$ と二つの係数を畳み込みなしに照合する。さらに全286行と全始点について、桁数制限のない整数で右から左への漸化式を使って (4) を検査する。検査表と積分用配列は主検査と共有する。

~~~sh
python -B generalN/ratio_crest/positive/rowref.py
python -B generalN/ratio_crest/row/triangle.py
python -B generalN/ratio_crest/row/check_triangle.py
python -B generalN/ratio_crest/positive/rowref.py --plus
python -B generalN/ratio_crest/row/triangle.py --plus
python -B generalN/ratio_crest/row/check_triangle.py --plus
~~~

[227/1000 の検証記録](results.txt) ・ [47/207 の検証記録](results_plus.txt)。検査表を再生成するときだけ triangle.py に --generate を追加する。
