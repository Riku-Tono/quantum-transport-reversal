# 補題 A の拡張　臨界点を含む全有限鎖の正値性

[English](../../../generalN/beta_positivity/proof.md) · **日本語** · [数式付きの一冊版](proof.html) · [再検証の手順とコード](../../../generalN/beta_positivity/README.md) · [出発式と従来の数値計算](../claude_beta_star/report.md)

## 1　主張と端点の意味

[既報 §1](../claude_beta_star/report.md) の有限和で定義される
$c_N=c_N(\infty,\beta)$ を扱う。$n=N-1$ とする。
既報 §3.3 の積分方程式で定義される $K$ の、$[0,0.23]$ における唯一の零点を $\beta_*$ とする。
以下の結論は計算機援用証明である。

$$
 0.2298032773285294 < \beta_* < 0.2298032773285295 .
$$

$$
\boxed{
 0\le\beta\le\beta_*,\quad N\ge3
 \ \Longrightarrow\ c_N(\infty,\beta)>\frac{(N-1)^{5\beta}}{32}>0 .
}
$$

$\beta_*<\beta\le0.23$ なら、十分大きな全ての $N$ で $c_N<0$。
したがって負になる有限鎖の存在する $\beta\ge0$ の集合の下限は厳密に $\beta_*$ で、下限自身はその集合に属さない。
範囲外の $\beta>0.23$ での零点の有無は使わない。
有限の位相緩和率での流束の符号についても主張しない。

特に、**小数 $0.2298033$ を正確な入力とすると全 $N$ 正は偽**である。
§8 に具体的な反例を与える。一方、真の零点では

$$
 \frac{c_N}{n^{1+\beta_*}}\longrightarrow0,\qquad
 c_N\sim C_* n^{5\beta_*},\qquad C_*>0 .
$$

従って元の補題の正規化 $n^{1+\beta}$ では、一様定数 $1/770$ は端点まで保てない。
一方、$n^{5\beta}$ で割ると、端点を含む一様な正の下界が得られる。

### 証明の分担

|範囲|証明に用いるもの|
|---|---|
|$2\le n\le1024$|[隣接差の整数不等式](../../../generalN/beta_positivity/small/README.md)|
|$1024\le n\le 2^{34}$|[区分定数の上下解と区間評価](../../../generalN/beta_positivity/blocks/README.md)|
|$n\ge 2^{34}$|本稿 §§2–7 の一様誤差評価と [連続係数の証明](../../../generalN/beta_positivity/root/README.md)|

初めの二行は $0\le\beta\le0.23$ の実数全域を直接覆う。
三行目の要点は、格子と積分の差を取る前に、出口で特異になる項を二乗の形で取り出すことである。
この項の符号は右端和の単調性だけで決まり、最初の区間一つで十分な下界を得る。

## 2　変数と有限和の恒等変形

### 出発式

入口を $1$、出口を $N$ とする。$1\le i,j\le n$ について
$\tau_{ij}=|i-j|^{-\beta}$（$i\ne j$）、$b_i=(N-i)^{-\beta}$、
$R=\sum_i b_i^2$、$\pi_i=b_i^2/R$ とする。既報の有限和は

$$
\begin{aligned}
 (\Lambda g)_i&=\sum_{j\ne i}\tau_{ij}^2(g_i-g_j),&
 \Lambda u&=\mathbf e_1-\pi,\quad \Lambda v=\mathbf1-n\pi,\\
 W^{\rm orig}_{ij}
 &=\tau_{ij}\sum_{\ell\ne i,j}^{n}(2\ell-i-j)\tau_{i\ell}\tau_{\ell j},\\
 c_N&=2\sum_{i<j}W^{\rm orig}_{ij}(u_i-u_j)(v_i-v_j)\\
 &\quad+\frac2R\sum_{i<j}(j-i)\tau_{ij} b_i b_j
 \{v_i-v_j+n(u_i-u_j)\}.
\end{aligned}
$$

この式を出発点にする。全ての添字の範囲は $1,\ldots,n$ である。
$i<j$ のとき $i<\ell<j$ の項は $\ell\mapsto i+j-\ell$ で相殺する。
残った両側の和が以下の $G_D$ の差を与える。

### 出口から数えた座標

以下 $0\le b=\beta\le0.23$ とし、

$$
 s=2b,\quad a=1-s,\quad t=1-b,\quad h=1/n,\quad
 X=X(x)=h\lceil x/h\rceil,\quad Y=X(y).
$$

区間は $(0,1]$、積分は特記しない限りこの単位区間上とする。
出口から数えた番号 $p=N-i$ の値を $X=ph$ の区間に延長する。
$\mathcal Rg(x)=g(1-x)$ を反射とし、格子では $p\mapsto n+1-p$ とする。端の零測度集合ではこの規約を優先する。

$$
 f=x^{-s},\quad f_h=X^{-s},\quad A=\int f=1/a,\quad A_h=\int f_h,\qquad
 k=|x-y|^{-s},\quad k_h=(\max\{h,|X-Y|\})^{-s}.
$$

$L g=\int k(x,y)(g(x)-g(y))\,dy$、$L_h$ も同様とし、
$m=\int k(x,y)\,dy=A(x^a+(1-x)^a)$、$m_h=\int k_h(x,y)\,dy$ と書く。
定数の自由度を平均ゼロで固定し、

$$
 Lz=f-A,\qquad L_h z_h=f_h-A_h.
$$

$k,k_h\ge1$ より、どちらも平均ゼロの $L^2$ 空間上で自己共役、下界 $I$ を持つ。
実際に二次形式は $\frac12\iint k|g(x)-g(y)|^2$ である。
行積分が有界なので作用素も有界であり、解は一意に存在する。
$z(1)$ には $m z=f-A+\int k z$ が定める端点値を使う。$s<1/2$ よりこの行も $L^2$ に属する。

有限和の二解を $V_p=n^{1-s}v_{N-p},\ U_p=n^{2-s}u_{N-p}$ とおく。
$\mathbf e_n$ は最後の区間の指示関数である。既報の式から

$$
 L_h V=1-f_h/A_h,\qquad L_h U=n\mathbf e_n-f_h/A_h .
$$

ここで $b_h(p)=((n-p)h)^{-s}$（$p<n$）、$b_h(n)=1$ とする。
$L_h(n\mathbf e_n)=n A_h\mathbf e_n-b_h$ かつ $b_h$ は $f_h$ の並べ替えである。
$\eta=b_h-\mathcal R f_h$、$L_h d_h=\eta$（平均ゼロ解）とすれば、定数を除いて

$$
 A_h V=-z_h,\qquad
 A_h(U-V)=n\mathbf e_n+\mathcal R z_h+d_h. \tag{1}
$$

この $d_h$ は入口側で距離の添字が一つずれることで生じる。省略すると有限格子の恒等式にならない。

### 重みと汎関数

$d=|x-y|$、$D=|X-Y|$ として

$$
 W(x,y)=\frac{d^{-b}}t\left([(1-x)(1-y)]^t-(xy)^t\right),\quad
 E(x,y)=d^t(xy)^{-b},\quad T(x)=-W(x,1),\quad B=\int E(x,1)\,dx .
$$

ここで $T=x^t(1-x)^{-b}/t$、$B=\int x^{-b}(1-x)^t\,dx$。
$E_h=D^t(XY)^{-b}$。$X<Y$ のとき

$$
 G_D(M)=h\sum_{j=1}^{M/h}(2jh+D)[jh(jh+D)]^{-b},\qquad
 W_h=D^{-b}\{G_D(1-Y)-G_D(X-h)\}.
$$

$W_h$ は対称に延長し同じ格子点ではゼロ、$T_h=-W_h(\,\cdot\,,1)$、$B_h=\int E_h(x,1)\,dx$。
既報 §2 の閉じた形を使った。**ここでは出口側を正とするため、$W_h$ は既報の内部重みの符号を反転し $n^{2-3b}$ で割ったもの**である。

$$
\begin{aligned}
 Q(g,j)&=\tfrac12\iint W(x,y)(g(x)-g(y))(j(x)-j(y))\,dx\,dy,\\
 \mathcal E(g)&=\int_{x<y} E(x,y)(g(x)-g(y))\,dx\,dy,\qquad
 \mathcal T(g)=\int T(x)(g(x)-g(1))\,dx .
\end{aligned}
$$

添字 $h$ は格子重みでの同一の式を表す。
反射で $W_h,W$ は符号を変えるため、対称性から $Q_h(g,\mathcal R g)=Q(g,\mathcal Rg)=0$。
(1) を代入し、$n\mathbf e_n$ に掛かる項を別にまとめると

$$
\begin{aligned}
 H_h:=\frac{A_h^2 c_N}{2 n^{1+b}}
 &=B_h+\mathcal T_h(z_h)+\mathcal E_h(2z_h-\mathcal Rz_h)
   -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h),\\
 H:=\frac{A^2 K(b)}2
 &=B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)-Q(z,z).
\end{aligned} \tag{2}
$$

二行目は既報 §3.3 の $\varphi=-z/A$ を代入し、出口からの座標に直した形である。
ここまでは積分方程式を有限和の極限と仮定していない。

## 3　特異な差の分離

以下 $h\le 2^{-34}$。任意の $0\le u<1$ に対し右端和と積分の差は

$$
 0\le\int(x^{-u}-X^{-u})\le h^{1-u}/(1-u). \tag{3}
$$

実際 $X\le x+h$ として積分を平行移動すればよい。
$\delta=f-f_h\ge0$、$P=\delta/m$ とする。次を示す。

$$
 z=z_h+P+r,\qquad
 \|P\|_1\le h^a,\quad\|P\|_2\le4,\quad\|r\|_2\le40h^a. \tag{4}
$$

まず $1\le A<2$、$m\ge A$、$\|f\|_2=(1-2s)^{-1/2}<4$。
$z,z_h$ の $L^2$ ノルムはともに $4$ 以下である。
$k$ の各行の $L^2$ ノルムは $\sqrt{2/(1-2s)}\le5$、
$k_h$ では同じ区間の $h^{1-2s}$ を二乗ノルムに追加しても $6$ 以下。

同じ格子区間を除くと各行で $\int |k-k_h|\le 2Ah^a$。
実際、片側の距離 $jh$ の区間で、真の距離は $(j-1)h$ から $(j+1)h$ の間を長さ $h$ だけ動く。
差の絶対値の積分は $[(j-1)h,jh]$ と $[jh,(j+1)h]$ の $u^{-s}$ の積分の差以下である。
両区間を $jh$ で分けて足せばよく、和は望遠鏡状に消える。
同じ区間の寄与は $2^sAh^a$ 以下なので、これも入れると $\int|k-k_h|\le 8h^a$。
同じ区間で $z_h$ の差が消えることと対称核の行積分評価から

$$
 \|(L-L_h)z_h\|_2\le 4Ah^a\|z_h\|_2\le32h^a .
$$

$Lr=\int k(x,y)P(y)\,dy-(A-A_h)-(L-L_h)z_h$。
右辺の初めの二項を合わせると積分作用素の出力からその平均を引いたもので、ノルムは $5\|P\|_1$ 以下。
$r$ の平均の絶対値は $\int P$ なので、逆作用素の評価で (4) が従う。

さらに $L_h$ に平均への射影を加えた行列は $I$ と重み $k_h-1\ge0$ のラプラシアンの和である。
最小値原理から逆行列は非負で、対称かつ各行和が 1 である。従って $L^1,L^\infty$ で縮小し、

$$
 \|z_h\|_\infty\le h^{-s},\qquad
 |z_h(x)|\le28\quad(x\ge1/2),\qquad
 |z_h-f_h/m|\le34 . \tag{5}
$$

二つ目は $m_h z_h=f_h-A_h+\int k_h z_h$ に $m_h\ge1$ を用いた。
三つ目は $m z_h-f_h=(m-m_h)z_h-A_h+\int k_h z_h$ と
$8h^{a-s}+2+6\cdot4\le34$ から得る。

## 4　重みの評価

$\|M\|_{\rm row}=\sup_x\int |M(x,y)|\,dy$ と書く。
連続核では

$$
 \|W\|_{\rm row}\le 2^b/t^2<2,\qquad
 \sup_x\|W(x,\cdot)\|_2\le \sqrt{2^s A}/t<2.5 .
$$

これは $|W|\le d^{-b}/t$ と $\sup_x\int d^{-s}dy=2^s A$ による。
また $\|T\|_2\le\sqrt A/t<2$。
$\mathcal E,\mathcal E_h$ の係数関数の絶対値は $x^{-b}/t$ 以下で、その $L^2$ ノルムも 2 以下。
対称核の二次形式は対角乗算と積分作用素の差であり、

$$
 |Q(g,j)|\le 2\|W\|_{\rm row}\|g\|_2\|j\|_2
 \le4\|g\|_2\|j\|_2 . \tag{6}
$$

また、

$$
 \|W-W_h\|_{\rm row}\le25h^t,\quad
 \|T-T_h\|_1\le25h^t,\quad
 \iint|E-E_h|\le6h^t,\quad |B-B_h|\le3h^t. \tag{7}
$$

実際、$G_D$ の被加算関数は増加部分 $2u^t(u+D)^{-b}\le2$ と
減少部分 $D[u(u+D)]^{-b}\le u^{-b}$ の和である。
積分 $[M(M+D)]^t/t$ と右端和の誤差は $(2+1/t)h^t$ 以下。
さらに $|u^t-v^t|\le |u-v|^t$ より、$D^{-b}$ を除いた $W_h$ と $d^{-b}$ を除いた $W$ の差は異なる区間上で $(4+6/t)h^t\le12h^t$ 以下である。
異なる区間での $D^{-b}$ の行積分は $2^b/t$ 以下。
§3 の行比較で $s$ を $b$ に替えると、異なる区間での $|D^{-b}-d^{-b}|$ の行積分は $2h^t/t$ 以下、同じ区間での $d^{-b}$ の積分は $2^b h^t/t$ 以下である。
従って定数は $12\cdot2^b/t+(2+2^b)/t^2<25$ で足りる。端点の行にも適用できる。
$E$ については $|D^t-d^t|\le h^t$ と (3) で $3h^t/t^2$、$B$ には $2h^t/t$ が使える。

## 5　符号の決まる項

$w(x)=\int W(x,y)\,dy$、$w_0=w(0)=B/t$ と書く。
$|w|\le2$ であり、

$$
 \left|\frac{w(x)}{m(x)^2}-\frac{w_0}{A^2}\right|\le\frac{12x^a}{A^2}. \tag{8}
$$

これを確認する。$(1-x)^t$ の変化と $x^t$ の項の寄与は合わせて $2\cdot 2^b x^t/t^2$ 以下。
残る $|x-y|^{-b}$ と $y^{-b}$ の差の絶対積分は $y<x$ の側では $y=x/2$ で分けると $2(2^b-1)x^t/t$、$y>x$ の側で $x^t/t$ 以下。
$1\le m/A\le1+x^a$ と $1-(1+u)^{-2}\le2u$ を使えば
$(2\cdot2^b+2(2^b-1)+1)/t^2+4<12$ となり (8) を得る。

取り出すべき量は

$$
 D_s(h)=\int(f^2-f_h^2)=\frac1{1-2s}-h\sum_{p=1}^n(ph)^{-2s}.
$$

被積分関数が非負であるから、最初の区間だけ残した下界と (3) から

$$
 \frac{2s}{1-2s}h^{1-2s}\le D_s(h)\le \frac{h^{1-2s}}{1-2s}. \tag{9}
$$

これを使って

$$
 \left|Q(z,z)-Q_h(z_h,z_h)-\frac{w_0}{A^2}D_s(h)\right|
 \le 3000 h^a . \tag{10}
$$

実際、(4), (6) より $z$ を $z_h+P$ に置き換えたときの誤差は
$4\cdot40(4+4+4)h^a=1920h^a$ 以下。
差 $Q(P,2z_h+P)$ の非対角部分の絶対値は
$\|P\|_1\cdot2.5\cdot12\le30h^a$。
対角部分は $\int wP(2z_h+P)$ である。(5) により $z_h$ を $f_h/m$ に替える費用は $136h^a$ 以下で、その後には厳密に

$$
 \int \frac{w}{m^2}(f^2-f_h^2)
$$

が残る。$x^a(f^2-f_h^2)\le2x^{a-s}\delta\le2\delta$ だから、(8) による定数化の誤差は $24h^a$ 以下。
最後に (7) より $Q(z_h,z_h)$ と $Q_h(z_h,z_h)$ の差は $2\cdot25\cdot4^2h^t\le800h^a$ 以下。
以上の和は (10) の右辺を下回る。

## 6　入口のずれと線形項

### 入口のずれ

$\eta$ は $p<n$ で非負、最後の区間で $1-h^{-s}$ となる。
従って $\|\eta\|_1\le2h^a$、また $x\le1/2$ では平均値の定理で $|\eta|\le2h$。
§3 の縮小性から $\|d_h\|_1\le2h^a$ であり、

$$
 d_h=\eta/m_h+v_0,\qquad
 \|v_0\|_2\le 6\|d_h\|_1\le12h^a .
$$

(5) から $\int|\eta z_h|\le(2\cdot4+2\cdot28)h^a$。
従って (6) と対角・非対角の分離で

$$
 |Q(z_h,d_h)|\le(4\cdot4\cdot12+2\cdot64+2.5\cdot4\cdot2)h^a=340h^a .
$$

ここで必要なのは $Q_h$ なので核の差にも注意する。
$\|d_h\|_2\le\|\eta\|_2\le 2\|f_h\|_2\le8$ より (7) を使うと差は $1600h^t$ 以下。
$\mathcal E_h$ については
$|\mathcal E_h(d_h)|\le[24+(2/t+4)/t]h^a<34h^a$。
この三項の和は $400h^a+1600h^t$ 以下である。

### 端点値

端点の行を引くと

$$
 A(z(1)-z_h(1))=A_h-A+\int k(1,y)(z-z_h)(y)\,dy
 +\int (k(1,y)-k_h(1,y))(z_h(y)-z_h(1))\,dy .
$$

逆向きに単調な二関数の積の積分は積分の積以下である。これは二点での差の積を積分すれば分かる。
特に $\delta(y)\le y^{-s}-(y+h)^{-s}$ で右辺は減少し、積分は $Ah^a$ 以下なので、
$\int(1-y)^{-s}P(y)\,dy\le Ah^a$。
従って最初の積分は $(2+4\cdot40)h^a$ 以下。
最後の積分は $y\le1/2$ での核の差 $2h$、残りでの行の絶対差 $Ah^a$（同じ区間が $(A-1)h^a$、残りは左端和と積分の差で $h^a$ 以下）を使って
$[2(4+28)+2\cdot56]h^a$ 以下。
よって $|z(1)-z_h(1)|\le340h^a$。
同じ逆向き単調性で $\int TP\le Ah^a/t$。これと (4), (5), (7) から

$$
 |\mathcal T(z)-\mathcal T_h(z_h)|
 \le800h^a+50h^{1-3b}. \tag{11}
$$

### 出口項

$x^{-b}\delta\le x^{-3b}-X^{-3b}$ なので、(3) から $\int x^{-b}\delta\le h^{1-3b}/(1-3b)$。
反射した項も上記の単調な上界を使えば同じ評価が成り立つ。
実際 $\int x^{-b}(\mathcal R\delta)\le Ah^a/t$ であり、
$1/(at)\le1/(1-3b)$ である。従って (4), (7) から

$$
\begin{aligned}
 &|\mathcal E(2z-\mathcal R z)-\mathcal E_h(2z_h-\mathcal R z_h)|\\
 &\qquad\le240h^a+\left(\frac{3}{t(1-3b)}+18\right)h^{1-3b}
 \le240h^a+31h^{1-3b}.
\end{aligned} \tag{12}
$$

### 合計

(2), (7), (10)–(12) から一様に

$$
\boxed{
 \left|H_h-H-\frac{w_0}{A^2}D_s(h)\right|
 \le 6500h^a+100h^{1-3b}.
} \tag{13}
$$

(12) の $18$ は、$|E-E_h|$ の $x<y$ での積分が対称性により全体の半分であり、
$2z_h-\mathcal Rz_h$ の二点での差が $6h^{-s}$ 以下であることによる。
(13) では $h^t\le h^a$ を用いた。係数の合計はそれぞれ
$3000+400+1600+800+240+3=6043$ と $50+31=81$ 以下である。
これは既報の形式的な漸近展開を前提とせずに得た評価である。

## 7　零点を含む一様な結論

[連続係数の証明と計算記録](../../../generalN/beta_positivity/root/README.md) から次を使う。

* $[0,0.22]$ では $K>0.54$。
* $[0.22,0.23]$ では $K'<-28$。
* §1 の零点区間の左端は $K>0$、右端は $K<0$。

従って零点はこの範囲で一意であり、$b\le\beta_*$ で $H\ge0$。
$n\ge2^{34}$ として二つに分ける。

**$0\le b\le0.21$.** $H>0.27$ であり、(13) の右辺は
$6500/2^{19}+100/2^{12}<0.04$。ゆえに $H_h>0.23$。

**$0.21\le b\le\beta_*$.**
$w_0=\int y^{-b}(1-y)^t\,dy/t\ge1/(t^2(t+1))$。
これは $(1-y)^t\ge1-y$ による。従って (9) により

$$
 \frac{w_0}{A^2}\frac{D_s(h)}{h^{1-2s}}
 \ \ge\ \frac{0.54^2}{0.79^2\cdot1.79}\frac{0.84}{0.16}>1.35 .
$$

他方、(13) の誤差を同じ $h^{1-2s}$ で割ると

$$
 6500h^s+100h^b\le 6500/2^{14}+100/2^7<1.18 .
$$

よって
$H_h>H+0.17h^{1-2s}$。
**$H=0$ の端点でも狭義に正**である。
$A_h<2$ なので、二つの範囲を合わせて

$$
 \boxed{\quad n\ge2^{34},\quad 0\le\beta\le\beta_*
 \quad\Longrightarrow\quad c_N(\infty,\beta)>0.085\,n^{5\beta}.\quad}
$$

残りは §1 の表にある二つの証明から、いずれも $c_N/n^{1+\beta}>1/32$。
いずれも $\beta$ の閉区間上の不等式を検証し、隣接する $n$ の範囲は端で重なる。
$1+\beta>5\beta$ かつ $0.085>1/32$ なので、全ての $N\ge3$ に対する主張を得た。

## 8　丸めた値の反例と臨界点の漸近形

(3), (9), (13) により $0\le b\le0.23$ で $c_N/n^{1+b}\to K(b)$。
従って $\beta_*<b\le0.23$ の各点では十分大きい $N$ で負となる。

特に $b=0.2298033$ では [零点の検証記録](../../../generalN/beta_positivity/root/results.txt) より
$K<-1.9\cdot10^{-6}$ である。$n=2^{400}$ とすれば、(9), (13) から

$$
 H_h<-9.5\cdot10^{-7}
       +25\cdot2^{-32}+6500\cdot2^{-216}+100\cdot2^{-124}<0 .
$$

よって **$N=2^{400}+1$ は丸めた小数に対する反例**である。これは負になる最初の $N$ を求める計算ではない。

最後に、$0<u<1$ で

$$
 Z(u)=\sum_{j=1}^{\infty}\left(\int_{j-1}^j x^{-u}\,dx-j^{-u}\right)
$$

とおく。各項は正で $j\ge2$ では $(j-1)^{-u}-j^{-u}$ 以下だから収束し、第 $n$ 項まで取った残りは $n^{-u}$ 以下。
$D_s(h)/h^{1-2s}$ は $Z(2s)$ の第 $n$ 部分和である。従って (13) から $\beta=\beta_*$ で

$$
 c_N\sim C_* n^{5\beta_*},\qquad
 C_*=\left.\frac{2w_0}{A^4}Z(4\beta)\right|_{\beta=\beta_*}>0 .
$$

この表示はゼータ関数の解析接続にも、既報の三項漸近式の仮定にも依存しない。

## 9　系　最初に負になるサイズの発散則

$N_c(\beta)=\min\{N\ge3:c_N(\infty,\beta)<0\}$ とする。上の結果から
$\beta_*<\beta\le0.23$ では有限である。$\beta\downarrow\beta_*$ のとき

$$
 \boxed{\displaystyle
 N_c(\beta)\sim
 \left(\frac{C_*}{-K'(\beta_*)\,(\beta-\beta_*)}\right)^{1/(1-4\beta_*)}.}
$$

実際、$[0.22,0.23]$ 上で $p(b)=1-4b$、
$C(b)=2w_0 Z(4b)/A^4$ とする。§8 の級数の残りの評価から $C$ は連続で正。
(3), (13) と $A_h\ge1$ より、この閉区間で一様に

$$
 c_N/n^{1+b}=K(b)+n^{-p(b)}(C(b)+o(1)).
$$

ここでは $A_h$ の置き換えが $O(n^{-a})$、(13) の誤差が $O(n^{-(1-3b)})$、
級数の打ち切りが $O(n^{-1})$ であり、いずれも $n^{-p(b)}$ より小さい。
各有限 $N$ の $c_N$ は平均ゼロ上の可逆行列から得られ $b$ について連続である。
既に示した $c_N(\beta_*)>0$ により、任意の有限個のサイズは $\beta_*$ の近傍で同時に正である。
ゆえに $m=N_c(b)-1\to\infty$。
最初に負になる $n=m$ とその直前 $n=m-1$ に一様式を用いると

$$
 C(b)+o(1)<-K(b)m^{p(b)},\qquad
 -K(b)(m-1)^{p(b)}\le C(b)+o(1).
$$

従って $-K(b)m^{p(b)}\to C_*$。
$K'(\beta_*)<0$ と $1/p(b)-1/p(\beta_*)=O(b-\beta_*)$ を使えば、
$(b-\beta_*)\log(b-\beta_*)\to0$ により主張を得る。
$N$ に関する単調性は一切仮定しない。

[定数の区間評価](../../../generalN/beta_positivity/root/critical_results.txt) は

$$
\begin{aligned}
 2.117515282630 &< C_* < 2.117515282631,\\
 12.378245919727 &< 1/(1-4\beta_*) < 12.378245919728,\\
 0.02508716808 &< C_*/(-K'(\beta_*)) < 0.02508716814 .
\end{aligned}
$$

を与える。これは $\beta_*$ への右極限での漸近同値であり、任意の距離での整数値 $N_c$ の決定式ではない。
