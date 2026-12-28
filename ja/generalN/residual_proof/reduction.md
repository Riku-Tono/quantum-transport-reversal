# 未証明の帯を二つの数列の評価に帰着する

[English](../../../generalN/residual_proof/reduction.md) · **日本語** · [研究概要](../../README.md)

この付録では、未証明の帯を覆うための**十分条件**を与える。二つの数列 $P_n$ と $Q_m$ を定める。いずれも勾配の連続変数を含まず、各項は有限行列と有限和を使って評価できる。

$$
\begin{array}{lll}
\text{条件 I} & P_n\le 2.58 & (n\ge3516),\\
\text{条件 II} & Q_m\le 2.18 & (m\ge5000).
\end{array}
$$

両条件が成り立てば、任意の $N\ge14,\ a>0$ で $\Delta F/a\ge .01$ である。さらに以下で
$$
 \limsup_{n\to\infty}P_n<1.63,\qquad
 \limsup_{m\to\infty}Q_m<1.62
$$
を示す。従ってそれぞれの不等式に違反する添字の集合は有限である。**その集合が空であることは示せていない。** 特に条件 II の一つの添字に対応する鎖長は無限個あり得るので、物理系の未証明の組が有限個という意味ではない。

## 1　鎖全体を使う数列

[同時極限の証明](joint.md) §2 の一方向だけを除く表示で
$$
 R_f=M_f-1.778C/n,\quad R_e=M_e,\quad
 R_d=a(V_d-\alpha_n C),\quad R_v=a(V_v-1.5\alpha_n C).
$$
ここで $V_s$ は [小勾配の証明](small.md) §2 の位置交換子、 $\alpha_n=1/(2R_n)$。偶の $M_e,M_f$ は同じ付録の §3 で与える。 $z=6.4/n$ とし、次の右辺を勾配 $z$ で一度だけ計算する。
$$
 P_n=\frac{\|R_f(z)\|_F\|R_v(z)\|_F+
            \|R_e(z)\|_F\|R_d(z)\|_F/2}{z}.
$$
偶の $R_s$ の定数項と一次項は反転で直交する。奇の $R_s$ は定数項がゼロである。従って $0<a\le z$ なら $|\rho|/a\le P_n$ である。 $m_1(n)>2.60$ なので条件 I でこの範囲を覆える。ここでは固有ベクトルを評価しなくても、二つの交換子方程式を有理数で解けば全行列を得られる。

同時極限の証明 (3) で射影の偏極を使う前のノルムをそのまま用いると
$$
 \limsup P_n\le
 .481\sqrt{.555^2+6.4^2\cdot.594^2/3}
 +.109\sqrt{1.155^2+6.4^2\cdot1.294^2/3}<1.63 .
$$

## 2　端の補正だけを使う数列

残った帯で $an>6.4$ とする。 $m=\lfloor 3.2/a\rfloor$ なら
$$
 m\ge5000,\quad n\ge 2m,\qquad 3.199<3.2m/(m+1)<am\le 3.2 .
$$
[端の補正](edge.md) §1–2 の記号を用いる。幅 $m$ の候補 $H_s$ は次節で指定する。 $u_s,t_s,y_s$ は同付録 §2 の上界を満たすように第 4 節で定め、同じ式で $x_s$ を作る。内積の符号を仮定せず、三角不等式を用いる。 $k=.305$ とし、右辺の $w,l_s,j_s,g$ は全て $n=2m$ で取る。

$$
 \begin{aligned}
 X_s&=k x_s+l_s+\mathbf1_{\mathrm{even}}(w+g),\\
 Y_s&=\sqrt2\,k\,y_s+j_s,\qquad
 Z_s=\sqrt{mX_s^2+3.2^2Y_s^2/m},\\
 Q_m&=(Z_f Z_v+Z_e Z_d/2)/3.199 .
 \end{aligned}
$$

偶の $f,e$ ではそれぞれ $d,b$ の片側の行列を使い、 $j_s$ は偶の式とする。勾配とサイズに依存する補正の上界は $n\ge 2m$ で増加しない。反転の直交性から $\sqrt m\|R_s\|_F\le Z_s$ である。この節の $R_s$ は二方向を除いた残差である。従って
$$
 |\Delta F/a-M(n)|\le (Z_fZ_v+Z_eZ_d/2)/(am)\le Q_m.
$$
ここで $M(n)>2.19$。条件 II があれば鎖長の上限なしに結論が従う。

## 3　候補の指定

[端の切り取り](taper.md) §1 を幅 $m$ と係数 $\alpha_m=1/(2R_m)$ で使う。 $U_b=A,\ U_d=B/R_m$ とし、 $T_s=F(U_s-J)F$ と置く。ここで $J$ の係数も $\alpha_m$。各 $s=b,d$ について
$$
 H_s^0=T_s/\alpha_m,\qquad
 z_i=[C_m,H_s^0]_{ii}/2,\qquad
 H_s=H_s^0+Y\left(\left(\sum_{i\le j}z_i\right)_{j=1}^{m-1}\right),
 \qquad H_v=H_d+H_b/2 .
$$
$Y$ の上隣接成分を引数の列とするので $\operatorname{diag}[C_m,H_s]=0$ が厳密に成立する。これらはすべて $m$ だけで決まる有理行列である。

[端の補正](edge.md) の半無限行列 $A_s=D^s+[C,H_s],\ B_s=[X,H_s+Y(w^s)]$ を考える。以下、記号 $D_s,Y_s^{\circ}$ は [同時極限の証明](joint.md) §1 の角度の関数 $D_s,Y_s$ を表す。 $\alpha_\infty=1/(2\zeta(2))$ と書き、下付き $0$ は左上の $m$ 点とする。このとき
$$
 \begin{aligned}
 \sqrt m\|A_{s,0}\|_F&\longrightarrow
      2\|D_s\|_2/(\sqrt3\,\alpha_\infty),\qquad
 \sqrt m\|A_s-A_{s,0}\|_F\longrightarrow0,\\
 \|B_{s,0}\|_F/\sqrt m&\longrightarrow
      \|Y_s^{\circ}\|_2/(\sqrt5\,\alpha_\infty).
 \end{aligned}\tag{1}
$$

この接続を確認する。切り取りの補題の $E$ を $\alpha_m$ で割った行列に、 $[C,Y(w^s)]$ を加えると、非対角は $D^s$ と一致する。対角は $d$ でゼロ、 $b$ では第 1 成分だけ $2(\zeta(2)-R_m)$ が残る。実際、 $i\ge1$ で $w_i^d-w_{i-1}^d=p_i-i^{-2}$、 $w_i^b-w_{i-1}^b=p_i-\zeta(2)\mathbf1_{i=1}$ である。ここで $p_i=\sum_{r\ge i}r^{-3}$。従って $A_s$ は、 $\mathcal R/\alpha_m$ に隣接補正を施した行列の非対角部分である。この補正は $b$ の第 1 成分に残る $O(1/m)$ の例外を除き、対角を消す。 $v$ には線形結合によりその半分の例外が残る。

詳しくは、合成された隣接列は $w_j^s+\sum_{i\le j}z_i$ であり、 $z_i$ は $i>m$ ではゼロとする。 $j<m$ では $\mathcal R/\alpha_m$ の対角の半分の累積和と $O(1/m)$ の差しかない。 $j\ge m$ では $\sum z_i=0$ より $w_j^s$ だけになる。[行列の極限](symbols.md) (4) の記号 $D_s$ の平均はゼロなので、 $\|\operatorname{diag}\mathcal R\|_2=o(m^{-1/2})$ であり、合成列の差分の 2 ノルムも $o(m^{-1/2})$ である。合成列自体は内側で一様に $o(1)$、外側で $O(1/j)$、従って 2 ノルムは $o(\sqrt m)$。これと [偶成分の補題](Z_bounds.md) (13) から、補正は (1) に寄与しない。切り取りの補題の外側の評価は半無限和を直接抑えている。よって行列の極限 (4),(8) から (1) が出る。 $v$ は近似を線形結合してからノルムを取る。

## 4　無限和を有限和で置き換える

$u_s=\|A_{s,0}\|_F,\ y_s=\|B_{s,0}\|_F+2b_s/\sqrt{m-1}$ とする。 $t_s$ のために $K_0=2m$ までを直接足す。 $i\le m,\ j>K_0$ の残りは [端の補正](edge.md) §3 の係数 $a_{ki},\gamma,b_s$ を用いる。 $k,l=0,\ldots,m+1$ に対し
$$
 W_{kl}=\sum_{j>K_0}\frac1{(j-k)(j-l)}
 =\begin{cases}
 \zeta(2)-\sum_{r=1}^{K_0-k}r^{-2}& k=l,\\
 (H_{K_0-k}-H_{K_0-l})/(l-k)& k\ne l .
 \end{cases}
$$
ここで $H_j$ は調和数である。第二式は部分分数分解による。 $L=K_0-m-1$ として
$$
 \begin{aligned}
 U_s^{\rm tail}&=
 \sqrt{\sum_{i=1}^m\sum_{k,l=0}^{m+1}a_{ki}W_{kl}a_{li}}
 +\frac{\sqrt m(\gamma+2b_s)}{\sqrt{3L^3}},\\
 t_s^2&=2\sum_{i\le m<j\le K_0}|(A_s)_{ij}|^2
       +2(U_s^{\rm tail})^2+c_s^2/m^2 .
 \end{aligned}
$$
平方根は $\sum_k a_{ki}/(j-k)$ の長方形部分の厳密なノルム、第二項は残る部分の上界で $O(1/m)$ である。従って $t_s$ は必要な上界であり、(1) と三角不等式から $\sqrt m\,t_s\to0$ も保たれる。以上の計算には有理数、 $\zeta(2),\zeta(3)$ と平方根しか要らない。

## 5　数列の上極限

(1) と [端の補正](edge.md) §2 の $x_s$ の式により、 $\sqrt m\,x_s$ の極限は $\sqrt{8/3}\|D_s\|_2/\alpha_\infty$ である。 $\sqrt m\,w\to 5.4k$。 $l_s,g$ は $\sqrt m$ を掛けるとゼロに、 $j_s$ は $\sqrt m$ で割るとゼロに収束する。従って $c=k/\alpha_\infty<.305\cdot 2\cdot1.645$ とすると
$$
 \lim Z_s=
 \sqrt{\left(c\sqrt{8/3}\,\|D_s\|_2+\mathbf1_{\mathrm{even}}\,5.4k\right)^2
       +3.2^2 c^2(2/5)\|Y_s^{\circ}\|_2^2}.
$$
積分の上界を入れれば $f,v,e,d$ の順に $2.558,\ 1.147,\ 4.493,\ .978$ 未満。従って
$$
 \limsup Q_m <(2.558\cdot1.147+4.493\cdot .978/2)/3.199 < 1.62.
$$

二条件を証明するためには、上の収束に有効な誤差上界を与えるか、数列を直接一様に抑える必要がある。条件に違反する項があっても、それだけでは $\Delta F\le0$ を意味しない。
