# 原点の純べき区間をさらに延ばす

[English](extend.en.md) · **日本語**

[原点の定理](README.md) と [右端の補題](tail.md) を合わせると、原点の定理 (1) の保証範囲を次のように拡張できる。以下で使う右端の補題は、原点の定理の結論を使わずに成立する。 $T$ の単調性など、一般形での途中の評価だけが必要である。

|指数 $b$|長さ $R$|係数 $c$|
|---|---|---|
|$[0.227,0.230]$|$2^{-18}$|$1.63$|
|$[0.228,0.230]$|$9/2^{20}$|$1.15$|
|$[0.2296,0.230]$|$2^{-16}$|$2.17$|

$\alpha=b$ が $(0,r)$ でほとんど至る所成り立ち、 $0<r\le R$ なら、 $(r,1)$ でどんな許容指数を選んでも

$$
 S_F(r)<-c\,\frac{I}{A^2}\,rF(r)^4 .
$$

従って [原点の定理 §1](README.md) で $R$ を上表の値に置き換えられる。特に $b=b_{\ast}$ で競合相手の存在を示すのに必要な正の高さの別の停留点は、 $(0,2^{-16})$ で指数が $b_{\ast}$、 $(0.998,1)$ で $0$ となる形の中から選べる。

## 1　積分と各行の定数

式番号と記号は [原点の証明](README.md) に合わせ、 $r\le\varepsilon^2=R,\ \varepsilon\le1/256$ とする。 $M=F(r),\ q_j=1/(1-0.230j),\ J=\int yP(y)dy$ である。 $[0,r]$ における $P$ の積分を $p$ とする。[右端の証明](tail.md) §§1–2 とそこで用いた [積分評価](../slope/README.md) §3 により

$$
 \|z\|_2\le2.332,\quad \|Z\|_2\le2.5,\quad \|\lambda\|_2\le8.04,\quad
 I<1.122,\qquad J\le1/1.54<0.65.
$$

**主解。** (4) の四つの誤差係数 $18,25,34,52$ を順に $9,16,21,30$ にできる。実際 $3.54\|Z\|_2<9$。また $m(1-x)Z(1-x)=P(1-x)-1+\langle K_{1-x}-K_1,Z\rangle$ より $\varepsilon+6.13\|Z\|_2<16$ となる。第三の評価は $\sqrt r|z(r)|\le2.332$ から $(7.08+q_2)2.332<21$、最後は $9+21$ である。従って $\|Z\|_{L^2(0,r)}\le3.66\sqrt r M^2$ で、(5) の $400$ は $2\cdot3.66\cdot8.04<59$ に下がる。

**随伴解。** $r^{0.77}\le\varepsilon/16$ から、(6) の第一行の $I-24\varepsilon$ は $I-24\varepsilon/16$ にできる。 $y<r$ の行の絶対積分は $2\cdot1.3q_1 r^{0.77}$ で抑える。残る誤差係数は

$$
 21\cdot1.122+1.3\sqrt{2q_2}\cdot2.5+4\varepsilon<30
$$

なので (6) の第二行で $1-50\varepsilon$ は $(1-3\varepsilon)(1-2\varepsilon)\ge1-5\varepsilon$、 $85$ は $30$ に置き換えられる。

$\langle e,2z-\mathcal Rz\rangle$ の $I(M^2-1)$ 以外の誤差係数は

$$
 9\cdot1.122+2\cdot0.65\cdot1.4\cdot2.5+1.01\cdot1.3\cdot2.5<18
$$

である。ここでは固定 $v>1-r$ の列積分で $F(v)\le1.01$ を使った。 $T(x)\le1.01\cdot1.3 r^{0.77}\le0.1\varepsilon$、 $F(1-x)\le1+\varepsilon^2$。従って (7) で $1-52\varepsilon$ は $(1-5\varepsilon)(1-2\varepsilon)\ge1-7\varepsilon$、 $600$ は

$$
 0.1+\varepsilon+2\cdot30+18+1.21\cdot12.5+6.13\cdot8.04<143
$$

により $143$ にできる。

**三方向。** (8) の誤差を $\varepsilon M^2$ 単位で抑える。
$d=x$ の係数は $2q_2(16+3.66^2)+30\varepsilon<110$。
$w=x$ は $2q_2(16+3.66^2)\varepsilon^2+20\varepsilon+16q_2\varepsilon^2<1$。 $t=x$ で $-R_0$ に掛かる積分は $Z(y)\le5$（$y\ge1/2-r$）と $\|Z\|_2\le2.5$ から $(50q_1+2.4\cdot2.5^2)x<80x$ で抑えられる。残りも合わせると

$$
 80\varepsilon+2\cdot2.4\cdot2.5+0.65(2\cdot9+2\cdot30)+4q_2\varepsilon<64 .
$$

従って (8) の $400$ は $\varepsilon+110+1+64<176$ より $176$ にできる。

## 2　積分比と一変数検査

ここから $t=1/M$ とする。[右端の証明](tail.md) (2) から

$$
 I\ge B+\tfrac12\int(F-1)\ge\tfrac12+\tfrac32\int(F-1).
$$

$\xi(t)=\min(t/(1+t),1/3)$ と置く。原点の証明 §5 と同じく $\int(F-1)\ge(A-1-p)/(M+1)$、さらに非負なので $\int(F-1)\ge(A-1-p)\xi(t)$。よって

$$
 v=1/I\le V(t,A)=\frac{1}{(1-2\varepsilon)(1/2+(3/2)(A-1)\xi(t))},\qquad
 J/I\le j(t,A)=\min(1,0.65 V(t,A)).
$$

$A V(t,A)$ と $A j(t,A)$ は $A$ について非減少である。実際、 $A V$ の微分の符号は $1/2-(3/2)\xi(t)\ge0$ と一致する。

(9) の右辺の上界は、以上の変更を合わせて

$$
 \begin{aligned}
 &-4(1-7\varepsilon)\left(\frac1{1-4b}-q_2\right)
 +6q_3 A t j\\
 &\quad+2q_2 A[A t^2+(1+1.21V(A-1))(1-t^2)]\\
 &\quad+q_1 A^2 t[V t^2+2j(2(1-t^2)-1/A)_+]\\
 &\quad+\varepsilon V[176 q_1 A^2t+2q_2 A(143+59A)].
 \end{aligned}
$$

ここでも $A$ を $1+0.852(1-t^{12/5})+2\varepsilon$ に上げてよい。 $t=u^5$ とした $u$ の4096等分で [原点の検算](check.py) と同じ方向に端点を取る。追加の $\xi(t)$ は左端の値を使う。[有理数による全区間検算](extend.py) と [出力](extend.txt) が各上界について $-c$ 未満を与える。

~~~sh
python -B generalN/ratio_peak/stationary/extend.py
~~~
