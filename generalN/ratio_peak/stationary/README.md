# 一折れ点の競合相手に必要な、原点側の長さ

[English](README.en.md) · **日本語**

原点側の指数を上限に戻す操作を、原点から順に行う。これなら**その先にどんな形が続いても**、一定の長さまで必ず目的関数を下げられる。従って一折れ点に勝つ形、または同率の別の形があると仮定したとき、比較に必要な正の高さの停留点は、原点から決まった長さまで厳密に純べきとなるものを選べる。有界な停留点や原点に切替が集積する停留点を調べる必要はない。

[定数形の孤立](isolation.md) では有界形も含め、全非定数停留点が $\|F^2-1\|_2>0.0015$ を満たすことを示す。

[右端の定数区間](tail.md) では $H\ge0$ の全停留点が $0.998$ から右で定数であることを示す。

[右端の補題を使った強化](extend.md) で下表の $R$ を、上から順に $2^{-18},9/2^{20},2^{-16}$ に延長できる。以下では先に基本の評価を証明する。

## 1　定理と帰結

[連続問題の定義](../../ratio_wave/variation/README.md) と [感度密度](../../ratio_crest/sensitivity/README.md) を使う。
$F(1)=1,\ \log F(x)=\int_x^1\alpha(y)dy/y,\ 0\le\alpha\le b$ とする。
$S_F(r)=DH_F[\mathbf 1_{x<r}]=\int_0^r D_F(x)dx$ は対数振幅についての微分である。

|指数 $b$ の範囲|保証する長さ $R$|[検算](results.txt) による式 (1) の係数の下界|
|---|---|---|
|$[0.227,0.230]$|$2^{-26}$|$1.06$|
|$[0.228,0.230]$|$2^{-24}$|$1.36$|
|$[0.2296,0.230]$|$2^{-22}$|$1.48$|

**定理。** 表の範囲で、ある $0<r\le R$ について $\alpha=b$ が $(0,r)$ のほとんど至る所で成り立つとする。このとき $M=F(r)$ として

$$
 \boxed{S_F(r)<-\frac I{A^2}\,r M^4.} \tag{1}
$$

表の第三列は右辺の $1$ を置き換えられる値である。 $A=\int F^2,\ I=\int T$ はその形での値である。 $M=1$ も含み、 $F$ の $r$ より外側の局所指数に追加条件はない。

**指数を戻す向き。** 任意の許容形 $G$ の指数を $\alpha_G$ とし、原点から $r$ までの指数だけを $b$ にした形を $G_r$ とする。 $G_r(r)=G(r)$ である。 $0<r\le R$ のほとんど至る所で

$$
 \frac{d}{dr}H[G_r]=\frac{b-\alpha_G(r)}r\,S_{G_r}(r).
$$

実際、原点から離れた閉区間上では $r$ を変えたときの対数振幅差は一様に Lipschitz であり、指数の線形補間による $H$ の差は、二つの切替位置の間で $(b-\alpha_G)S/x$ を補間パラメータと位置について積分したものとなる。[感度の同時連続性](../../ratio_surf/local/README.md) を合わせれば、 $H[G_r]$ はこの閉区間で絶対連続で上式が従う。 $r\downarrow0$ で $G_r$ は局所一様に $G$ に収束する。[連続性](../../ratio_wave/global.md) と $I/A^2\ge(1/2)(0.54)^2>1/7$ により

$$
 \boxed{H[G]-H[G_R]\ \ge\ \frac17\int_0^R(b-\alpha_G(r))\,G(r)^4\,dr.} \tag{2}
$$

従って大域最小点は $(0,R)$ で純べきである。局所一様収束での局所最小点も同じである。実際、最初の純べき区間の最大の長さを $s$ とし、区間がないときは $s=0$ とする。 $s<R$ なら $r\downarrow s,\ r>s$ で $G_r\to G$、しかも $H[G_r]<H[G_s]=H[G]$ となる。

**一階停留点。** 以下の停留条件はほとんど至る所で

$$
 \alpha_F=b\ \text{on }\{S_F<0\},\qquad
 \alpha_F=0\ \text{on }\{S_F>0\}
 \tag{3}
$$

が成立することをいう。純べき区間が少しでもあれば、その長さは必ず $R$ を超える。そうでなければ最大の長さ $s\in(0,R]$ で (1) が $S_F(s)<0$ を与え、連続性と (3) により区間を右へ延ばせる。[原点の漸近式](../../ratio_wave/global.md) §2 により、原点で発散する全ての停留点はこの場合に入る。同節の式 (4) は $H$ の値を使わない。

**正の高さの別解を選ぶ。** $b=b_{\ast}=\beta(u_{\ast})$ で、 $F_{\ast}$ と異なる $H[G]\le0$ の許容形があったとする。 $R=2^{-22}$ とすると (2) により $H[G_R]\le0$ で、もし $G_R=F_{\ast}$ なら (2) の右辺が正となり矛盾する。両端 $F_{\ast},G_R$ を結ぶ連続路を、最初の $(0,R)$ の指数が $b$ に固定された閉凸集合（対数振幅で考える）に限る。[前巻の山越えの証明](../../ratio_crest/global.md) §3 をそのままこの集合で行うと、正の高さの形 $V$ で $(R,1)$ の停留条件を満たすものが存在する。高さの下界は前巻と同じく $\frac12(2^{-38}\cdot10^{-19})^2$ で足りる。 $0<r\le R$ の全てで (1) が成立するため、この $V$ は**制約を外した問題でも停留点**である。 $S_V(1-)=3H[V]+2I/A-B>0$ なので右端は定数になる。

従ってこの正の停留点を探す際は、 $V(2^{-22})$ に下限を課す必要はなく、 $V(x)=V(2^{-22})(2^{-22}/x)^b$ が $0<x\le2^{-22}$ で成立する場合だけが残る。 $H[V]$ が正なので候補自身とは異なる。有界な停留点の存在自体を否定するものではない。

## 2　主解の行の比較

以下で (1) を証明する。 $0<x\le r\le R=\varepsilon^2,\ \varepsilon\le 2^{-11}$ とし、

$$
 P=F^2,\quad q_j=(1-0.230j)^{-1},\quad p=\int_0^rP,\quad
 J=\int_0^1 yP(y)dy,\quad B=\tfrac12\int F(y)F(1-y)dy .
$$

$\sqrt r M^2\le1,\ \int_0^r F^j=rM^j/(1-jb)$ より $p\le q_2 rM^2\le2\varepsilon$。 $1/2\le J\le B\le I\le2,\ B\le A/2<1$ が使える。 $J\le B$ は $y<1/2$ で
$(F(y)-F(1-y))(yF(y)-(1-y)F(1-y))\le0$
を積分すればよく、 $B\le I$ は [前巻以前の評価](../../ratio_wave/global.md) §2 による。

[主方程式と随伴方程式](../../ratio_wave/variation/README.md) の平均ゼロ解を $z,\lambda$ とする。[前巻の行評価](../../ratio_crest/sensitivity/rate.md) §1 より

$$
 \|P\|_2,\|z\|_2\le3.54,\quad \|\lambda\|_2\le48,\quad
 Z(x)=z(x)-z(1)\ge0
$$

で $z$ は非増加である。 $Lz(1)=1-A$ の行で核を $1$ に下げると $1-A\le z(1)\le0$ となるので $\|Z\|_2\le5$。 $K_x(y)=P(|x-y|),\ m(x)=\int K_x$ と置く。 $A\le m(x)=m(1-x)\le A+p$ である。

$$
 \|K_x-K_0\|_2=\|K_{1-x}-K_1\|_2\le6.13\sqrt r M^2,\qquad
 \|K_x-K_r\|_2\le7.08\sqrt r M^2.
$$

実際、第一式では $(0,x)$ 上で二乗和、 $(x,1)$ 上で二乗の差で抑え、合わせて二乗積分は $3\int_0^r P^2$ 以下。第二式では $(0,r)$ 上で二乗和の積分が $3\int_0^r P^2$ 以下、 $(r,1)$ 上で二乗の差の積分が $\int_0^r P^2$ 以下である。

これから

$$
 \begin{aligned}
 Z(r)&\le M^2-1+18\varepsilon M^2,\qquad Z(1-x)\le25\varepsilon M^2,\\
 \left|z(x)-z(r)-\frac{P(x)-M^2}{m(x)}\right|
 &\le34\varepsilon M^2,\qquad
 Z(x)\le M^2-1+\frac{P(x)-M^2}A+52\varepsilon M^2 .
 \end{aligned} \tag{4}
$$

最初の不等式には $L_{P-1}z(1)\le0$ と
$-L_{P-1}z(r)\le\int_0^rK_r Z\le3.54\sqrt r M^2\cdot5$
を使った。ここで $L_{P-1}$ は距離核 $P-1$ によるラプラシアンである。第二式は $1-x$ と $1$ の行の差で、 $P(1-x)-1\le x$、 $p|z(1)|\le2\varepsilon$ を使う。第三式は $x$ と $r$ の行の差で、 $p|z(r)|\le8\sqrt r M^2$ が $\sqrt r |z(r)|\le4$ から従う。最後は前三式でよい。従って

$$
 \|\Delta_x z\|_{L^2(0,1-x)}
 \le\|Z\|_{L^2(0,r)}\le4\sqrt r M^2,\qquad
 \left|\int_0^{1-x}\Delta_x z\,\Delta_x\lambda\right|
 \le400\varepsilon M^2 .
 \tag{5}
$$

ここで $\Delta_x z(y)=z(y)-z(y+x)$。非負の $Z$ の差の二乗を二乗の差で抑えた。

## 3　随伴解を上から抑える

$L_W=U_W$ と書く。 $W(x,y)$ は $x+y\le1$ で非負、 $|W(x,y)|\le1.3 F(|x-y|)$ である。[行和の評価](../../ratio_crest/upper/transfer.md) §3 により $\int W(x,y)dy\ge I-20\varepsilon$。 $y<r$ の部分の絶対行和は $1.3\cdot2q_1 rM\le4\varepsilon$、 $Z(y)$ を掛けた絶対積分は $1.3\sqrt{2p}\cdot5\le13\varepsilon M^2$。 $y\ge r$ では
$z(x)-z(y)=z(x)-z(r)+Z(r)-Z(y)$
とする。最後の差で負の寄与が生じるのは $y>1-x$ だけで、そこでは $|W|\le2$、 $0\le Z(r)-Z(y)\le2M^2$ である。よって (4) から

$$
 \begin{aligned}
 L_W z(x)&\ge\frac{I-24\varepsilon}{A+p}(P(x)-M^2)-85\varepsilon M^2\\
 &\ge(1-50\varepsilon)\frac IA(P(x)-M^2)-85\varepsilon M^2 .
 \end{aligned} \tag{6}
$$

ここで $85=2\cdot34+13+4$、 $I\ge1/2$ を用いた。

次に $Q=\langle z,L_W z\rangle$ として、随伴方程式を主解で積分する。反射を $\mathcal R$ と書く。

$$
 \langle P,\lambda\rangle=\langle T,z\rangle+
 \langle e,2z-\mathcal Rz\rangle-2Q-\frac IA\langle\mathcal RP,z\rangle .
$$

各項を次のように抑える。

* $T(x)=F(1-x)G(1-x,x)$ は非減少である。実際 $d=1-x$ とし、 $G(d,1-d)$ の $d$ 微分はほとんど至る所で $\int_0^x F^2-(1+x)F(x)$ 以下である。積分中の $F(t+d)$ の微分は非正で、 $d$ が原点から離れれば局所絶対連続性と積分は両立する。 $\int_0^x F^2\le q_2 x F(x)^2$ と $xF(x)\le x^{0.77}\le(1+x)/2$ からこの微分は非正となる。従って $\langle T,z\rangle\le0$。また $\langle\mathcal RP,z\rangle=\langle\mathcal RP-1,z\rangle\ge-(A-1)^2$。
* $\langle e,2z-\mathcal Rz\rangle$ は $0<u<v<1$ 上で $E(u,v)=(v-u)F(v-u)F(u)F(v)$ に $2(Z(u)-Z(v))+Z(1-v)-Z(1-u)$ を掛けた積分である。 $\int_{u<v} E=I/3$ は $u$ と $v-u$ の交換による。従って上界に $IZ(r)$ を使い、 $u<r$ での $2Z(u)$ および $v>1-r$ での $Z(1-v)$ の積分を足せばよい。固定 $u$ での $E$ の行積分は $F(u)J$ 以下、固定 $v>1-r$ での列積分は $2q_1$ 以下なので、追加項は $(2\sqrt p+2q_1\sqrt r)\cdot5\le28\varepsilon M^2$ である。
* $W(1-v,1-u)=-W(u,v)$ なので $-Q$ は反射した解 $-\mathcal Rz$ での二次形式である。この解も非増加なので [行の末尾和の係数](../../ratio_crest/caprow/README.md) §1 を使って $-Q\le0.605\langle z,Lz\rangle$ が成立する。実際、右端標本の行で $W$ の第二項を捨てた後、距離について非減少な重み $(\Delta_d(-\mathcal Rz))^2$ を掛ける。[前巻の連続移行](../../ratio_crest/sensitivity/lower.md) §1 と同様、反射した格子解は $L^2$ で反射した連続解に収束し、作用素も収束する。さらに $L\ge1$ より

$$
 \langle z,Lz\rangle\le\int(P-A)^2
 =(A-1)(M^2-A)+\int(P-1)(P-M^2)
 \le (A-1)(M^2-1)+12.5\varepsilon M^2 .
$$

最後は $y\ge r$ で最後の積が非正、残りの積分は $\int_0^rP^2\le q_4\varepsilon M^2$ による。

$T(x)\le2\varepsilon,\ e(x)\le F(x)J,\ -e(1-x)\le(1+\varepsilon)B$ も使う。最後二つは $yF(y)$ の単調性から、 $-e(1-x)$ では $(1-y)F(1-y)$ に上げて積分し、 $\int(1-y)F(1-y)F(y)dy=B$ とする。これらを

$$
 m(x)\lambda(x)=T(x)+2e(x)-e(1-x)-2L_Wz(x)
              -(I/A)P(1-x)+\langle K_x,\lambda\rangle
$$

に代入する。 $\langle K_x-P,\lambda\rangle$ の絶対値は $7\cdot48\varepsilon M^2$ 以下。 $B-I/A+I(A-1)^2/A\le I(A-1)$ と $A\le m(x)\le A+2\varepsilon$ より

$$
 \boxed{\begin{aligned}
 \lambda(x)\le{}&
 -\frac{2I}{A^2}(1-52\varepsilon)(P(x)-M^2)\\
 &+\frac1A\left[2JF(x)+I(A-1)+
 (I+1.21(A-1))(M^2-1)+600\varepsilon M^2\right].
 \end{aligned}} \tag{7}
$$

負の主項の係数には (6) の $1-50\varepsilon$ に加えて $A/m(x)\ge1-2\varepsilon$ を使う。誤差の係数は
$2+1+2\cdot85+2\cdot18+28+1.21\cdot12.5+7\cdot48<600$
である。

## 4　直接変分の三方向

[密度公式](../../ratio_crest/sensitivity/README.md) (2) で、最初の項 $F(x)F(1-x)$ と三方向の $J(d,t)$ の積分の和を $D_{\rm dir}(x)$ とする。この節では積分の中の記号を $\mathcal J(d,t)$ とし、モーメント $J$ と区別する。 $w=d+t$、 $Y=2Z-\mathcal R Z$ と置く。

$$
 \begin{aligned}
 R_0(d,t)&=\int_0^{1-w}(\Delta_d z)^2-\int_t^{1-d}(\Delta_d z)^2,\\
 \mathcal J(d,t)&=F(d)F(t)F(w)\left[(2t+d)\{Z(1-d)-R_0(d,t)\}
                    +d\{Y(t)-Y(w)\}\right].
 \end{aligned}
$$

以下の上界を使う。

$$
 \frac{D_{\rm dir}(x)}{F(x)}
 \le 1+J\left(4(M^2-1)+2\frac{P(x)-M^2}A\right)
              +400\varepsilon M^2 . \tag{8}
$$

**$d=x$ と $w=x$。** どちらも $d\le r$ なので、(4)、(5) より $Z(1-d)+|R_0(d,t)|\le(25+16)\varepsilon M^2$。 $F(x)$ を外に出すと他の振幅二因子の積は $L^1$ ノルムが $A$ 以下、 $L^2$ ノルムが $3.54$ 以下である。また
$Y(t)-Y(w)\le2Z(t)+Z(1-w)$。
$d=x$ では右辺の $L^2$ ノルムは $15$ 以下なので、二つの項を合わせた上界は $2A(25+16)\varepsilon M^2+60r<153\varepsilon M^2$。 $w=x$ では $Z(1-w)$ は変数ではなく、 $Z(1-x)\le25\varepsilon M^2$ である。従って $2xA(25+16)\varepsilon M^2+ 40x +25xA\varepsilon M^2<\varepsilon M^2$ で足りる。

**$t=x$。** $F(x)$ を外に出し、 $R_0$ については

$$
 -R_0(d,x)\le\int_{1-d-x}^{1-d} Z(y)^2dy,\qquad
 (2x+d)F(d)F(d+x)\le 2F(d)
$$

を使う。 $d\le1/2$ なら $y\ge1/2-r$ で $Z(y)\le10$。 $d\ge1/2$ なら $F(d)\le1.2$ で、積分順を替えると $d$ 積分の長さは高々 $x$ なので、合わせて $(200q_1+2.4\cdot25)x<400r$ である。

$Z(1-d)$ と $Z(1-w)$ は引数が $r$ 以上なら $Z(r)$ で上から抑えられる。残りの部分は $d>1-2r$ なので、重み $2F(d)$ を使って二つ合わせて $2\cdot2.4\cdot5\sqrt r\le24\varepsilon$ を加える。 $2Z(x)$ には (4) を使い、

$$
 \int_0^{1-x}(2x+d)F(d)F(d+x)\,dd\le J+2xA,\qquad
 \int_0^{1-x}d F(d)F(d+x)\,dd\le J
$$

を適用する。従って (8) の $J$ の項を除く上界は $(400\varepsilon+24+2\cdot18+2\cdot52+4A\varepsilon)\varepsilon M^2<166\varepsilon M^2$ である。 $F(1-x)\le1+\varepsilon$ と全方向の上界を足せば (8) を得る。

## 5　残る一変数の包囲

$Z(1-x)\ge0$ により密度公式から

$$
 D_F(x)\le D_{\rm dir}(x)+
 2P(x)\left(\lambda(x)+I/A+400\varepsilon M^2\right)
$$

となる。ここに (7)、(8) を入れる。 $t=1/M,\ v=1/I$ とし、 $\int_0^r F^j=r M^j/(1-jb)$ を使うと

$$
 \begin{aligned}
 \frac{A^2 S_F(r)}{I r M^4}
 &\le-4(1-52\varepsilon)\left(\frac1{1-4b}-q_2\right)+U(t,A,v),\\
 U(t,A,v)
 &=6q_3 A t\\
 &\quad+2q_2 A\left[A t^2+(1+1.21v(A-1))(1-t^2)\right]\\
 &\quad+q_1 A^2 t\left[v t^2+2(2(1-t^2)-1/A)_+\right]\\
 &\quad+\varepsilon v\left[400q_1 A^2 t+2q_2 A(600+400A)\right].
 \end{aligned} \tag{9}
$$

ここで $(x)_+=\max(0,x)$。三次の項は $2JF^3/A$ と $4JF^3/A$ を足して $J/I\le1$ とした。一次の項では $J$ を掛けた部分が負のときは捨て、それ以外で同じく $J/I\le1$ とした。

$y\ge r$ では $F(y)\le\min(M,y^{-0.230})$。この上界の二乗を全区間で積分してから $p$ を加えると

$$
 A\le1+\frac{23}{27}(1-t^{54/23})+2\varepsilon
 \le a(t)=1+0.852(1-t^{12/5})+2\varepsilon .
$$

また $I\ge B\ge1/2+\int(F-1)\ge1/2+(A-1-p)/(M+1)$ より

$$
 v\le V(t,A)=
 \frac1{(1-2\varepsilon)(1/2+(A-1)t/(1+t))}.
$$

$0\le t\le1$ で $A V(t,A)$ は $A$ について非減少である。 $U$ の中で $v$ の掛かる項には必ず $A$ も掛かり、従って $U(t,A,v)\le U(t,a(t),V(t,a(t)))$ となる。

[有理数検算](check.py) は $t=u^5$ として $u\in[0,1]$ を 4096 等分する。各閉区間で $a(t)$ を左端の値に上げ、 $A$ にその値を入れてから $V$ の $t$ には左端を使う。 $1-t^2$ にも左端、非負の因子 $t,t^2$ には右端を入れる。全ての区間で (9) の右辺が $-1$ より小さい。計算は Python 標準ライブラリだけで済み、保存済み求積値を読み込まない。解析部分では上で明記した既存の行評価などを用いる。

~~~sh
python -B generalN/ratio_peak/stationary/check.py
~~~
