# 非定数停留点は一定形にどこまで近づけるか

[English](isolation.en.md) · **日本語**

[前巻の停留条件](../../ratio_crest/global.md) を用いる。 $0.227\le b\le0.230$ とし、末端で $F(1)=1$ に規格化する。 $0\le\alpha\le b$ で

$$
 \alpha=b\ \text{on }\{S_F<0\},\qquad
 \alpha=0\ \text{on }\{S_F>0\}
$$

をほとんど至る所で満たす非定数形は、必ず

$$
 \boxed{\|F^2-1\|_{L^2(0,1)}>0.0015}
 \tag{1}
$$

を満たす。これは $F(0+)$ が有限の場合にも、無限の場合にも使える。局所一様収束は $F^2$ の $L^2$ 収束を伴うので、一定形は停留点集合の中で孤立している。

## 1　一定形の近くでの一様な展開

$P=F^2,\ \delta=\|P-1\|_2\le0.0015$ と仮定する。 $F(x)$ の上限は仮定しない。[随伴方程式](../../ratio_wave/variation/README.md) と [感度密度](../../ratio_crest/sensitivity/README.md) を使って、以下の二式を示す。

$$
 \begin{aligned}
 |S_F(r)-(4r-2r^2)|&\le70\delta\quad (0<r<1),\\
 D_F(x)&=(1-2x)p(F(x))+2x(F(x)+P(x))+\mathcal E(x),\\
 p(X)&=3X^3+3X^2-2X^4,\qquad
 |\mathcal E(x)|\le120\delta F(x)^4\quad(0<x\le1/2).
 \end{aligned} \tag{2}
$$

**行と解。** $\|P\|_2,\|F\|_2,A\le1.002,\ \|F-1\|_2\le\delta/2$。 $K_x=P(|x-\cdot|),\ m(x)=\int K_x$ と置くと $\|K_x-1\|_2\le\sqrt2\delta$ なので $0\le m-1\le\sqrt2\delta$。平均ゼロ上の逆のノルムが $1$ 以下より $\|z\|_2\le\delta$、行の式から

$$
 |z(x)-(P(x)-1)|\le2.5\delta P(x),\qquad |z(1)|\le A-1\le\delta .
$$

実際 $m z=P-A+\langle K_x-1,z\rangle$ と [主解の単調性](README.md) §2 を使った。 $y\ge1/2$ では $P(y)-1\le\sqrt2\delta,\ |z(y)|\le4\delta$。

振幅二因子の積から $1$ を引いたものは、積分変数の傾きがどちらも $\pm1$ の区間では絶対積分が $1.001\delta$ 以下。従って $G(d,p)$ とその一定形での値 $p(p+d)$ の差は $2.01\delta$ 以下。二つの $G$ の差を取る場合も一つの積分区間なので同様である。 $e_0(x)=1/2-x$ と置く。この比較から

$$
 \begin{aligned}
 \|T-x\|_2,\ |I-1/2|&\le2.6\delta,\qquad |I/A-1/2|\le3.1\delta,\\
 |e/F-e_0|&\le1.22\delta,\qquad\|e-e_0\|_2\le1.5\delta,\\
 \sup_x\|W(x,y)-(1-x-y)\|_{L^2(dy)}&\le2.74\delta,\qquad\|L_W\|\le2.02 .
 \end{aligned}
$$

$e/F$ の中では距離因子の行の $L^2$ 差 $\sqrt2\delta/2$ と、残りの因子の $L^2$ 差 $\delta/2$ を使った。 $W$ では同じ行の差と $2.01\delta$ を用いた。

随伴方程式の一定形の解は $\lambda_0(x)=1-2x$。 $L=L_{P}$ とし、距離ラプラシアンの差は $\|L-L_1\|\le2\sqrt2\delta$ である。右辺の差と $(L-L_1)\lambda_0$ のノルムを足すと

$$
 \|\lambda-\lambda_0\|_2
 \le(2.6+3\cdot1.5+2\cdot2.02+3.61+2\sqrt{2/3})\delta
 <17\delta,\qquad\|\lambda\|_2\le0.61 .
$$

ここで $3.61\delta$ は $(I/A)P(1-x)-1/2$ の $L^2$ 上界である。

**感度。** $h=\mathbf1_{x<r}$ として [随伴微分式](../../ratio_wave/variation/README.md) (2) を使う。直接変分の差は $B,T,e,W$ の順に $1.01\delta,\, 6\delta,\, 10\delta,\,7\delta^2$ 以下である。実際、 $T$ は三倍した $T$ に対し $\|z-z(1)\|_2\le2\delta$、 $e$ は $3F(x)\int F(|x-y|)F(y)dy$ のノルムが $3.1$ 以下で $\|2z-\mathcal Rz\|_2\le3\delta$、 $W$ は絶対値の三倍の核が使える。ここで $\mathcal R$ は反射。残る三項の差は

$$
 \begin{array}{ll}
 2Ph\lambda & 2(17+0.61)\delta,\\
 \text{差の積の項}& 2\cdot 2.02\cdot0.61\delta,\\
 \text{端点の項}& 2(3.1+0.505(1+2\cdot1.002))\delta
 \end{array}
$$

以下。差の積の項は距離核 $Ph$ のラプラシアンのノルム $2.02$ 以下を使った。合わせて (2) の第一式となる。

**密度。** $0<x\le1/2$ とする。 $|T(x)-x|\le3\delta,\ |e(1-x)-e_0(1-x)|\le2\delta$ である。また

$$
 |L_W z(x)-(1/2-x)(P(x)-1)|\le 5.1\delta P(x).
$$

実際、行の式から $|z|\le P$ である。行和の差、 $z$ の差および積分項から $2.74+2.5/2+1.01=5$ が使える。 $|(I/A)P(1-x)-1/2|\le4\delta$ および $|\langle K_x,\lambda\rangle|\le\sqrt2\cdot0.61\delta$ だから、行の式で

$$
 \left|\lambda(x)-(1-2x)(F(x)+1-P(x))\right|\le 25\delta P(x)
$$

を得る。誤差係数の和は $3+2\cdot1.22+2+2\cdot5.1+4+\sqrt2\cdot0.61+\sqrt2<25$ である。最後は $m$ で割る際に $|F+1-P|\le P$ を使った。従って密度公式の $2P$ を掛ける部分は

$$
 2P(x)\big((1-2x)(F(x)+1-P(x))+1/2\big)
$$

との差が $2(25+3.1+0.505\cdot5+4\cdot0.61)\delta P(x)^2<67\delta P(x)^2$ である。

[直接変分の三方向](README.md) §4 の記号で $Y=2z-\mathcal Rz$ とする。固定された $F(x)$ を外に出し、残りの振幅二因子の積の $L^2$ ノルム $\le1.002$ を使う。 $2t+d$ の部分は $d$ が変動する二方向の各々で $2\cdot1.002\cdot(2+4\delta)\delta$ 以下である。実際、 $|R_0|\le4\delta^2$、 $z(1-d)-z(1)$ の $L^2$ ノルムは $2\delta$ 以下である。一方 $d=x$ の方向では $|z(1-x)-z(1)|\le5\delta$ なのでこの方向のみ括弧内の $2$ を $5$ に替える。 $d(Y(t)-Y(t+d))$ の部分で引数が変動する項は、三方向合わせて $4\cdot1.002\cdot3\delta$ 以下である。残る固定の $Y(x)$ の係数は

$$
 \int_0^{1-x}d F(d)F(d+x)\,dd-\int_0^x d F(d)F(x-d)\,dd
 =\frac{1-2x}2+\eta,\qquad|\eta|\le2.01\delta .
$$

$|Y(x)-2(P(x)-1)|\le9\delta P(x)$ だから、この積の誤差は $9\delta P(x)$ 以下である。 $F(1-x)-1\le\delta$ と合わせ、直接変分全体は

$$
 F(x)\{1+(1-2x)(P(x)-1)\}
$$

との差が $42\delta F(x)^4$ 以下である。これらを足すと (2) が従う。

## 2　停留条件との矛盾

(2) より $S_F(r)>0$ は $r\ge1/20$ で成立する。従って停留点ならこの範囲で $\alpha=0$。以下、非定数と仮定する。

**原点で発散する場合。** [原点の漸近式](../../ratio_wave/global.md) §2 より、原点からの純べき区間が存在する。その最大の長さを $s$ とすると $s\le1/20$。 $(0,s)$ では $F(x)=F(s)(s/x)^b$ である。(2) を積分して

$$
 \frac{S_F(s)}{s F(s)^4}
 \le \frac3{0.31}+\frac3{0.54}
    +0.1\left(\frac1{0.77}+\frac1{0.54}\right)
    -\frac{1.8-0.18}{1-4\cdot0.227}<0 .
$$

よって純べき区間を右に延ばせてしまう。

**原点で有界な場合。** $M=F(0+)$ とする。 $p(M)<-0.18M^4$ なら (2) で原点近くが $D_F<0$、従って $S_F<0$ となり、指数が $b$ に固定されて有界性に反する。従って

$$
 p(M)/M^4=3/M+3/M^2-2\ge-0.18,\qquad M<2.5.
$$

左辺の単調性から $p(F(x))\ge-0.18F(x)^4$ が全域で成立する。

$u=\sup\{x:F(x)>1\}$ とする。 $0<u\le1/20$ で $F(u)=1$。 $0<x<u$ では $F(x)^4\le\min(40,u/x)$ だから $\int_0^u F^4\le u(1+\log40)<5u$。さらに $u/2\le x\le u$ で $1\le F(x)\le 2^{0.23}<1.2$、従って $p(F(x))\ge4$。 (2) より

$$
 S_F(u)\ge 0.9\cdot4\cdot(u/2)-0.36\int_0^u F^4>0 .
$$

停留条件から $u$ の左でも指数がゼロとなり、 $u$ の定義に反する。これで (1) が示された。
