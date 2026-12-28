# 小勾配側の一様評価を $`an\le6.75`$ に延ばす

[English](../../../generalN/delta_proof/small675.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/delta_proof/](../../../generalN/delta_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

$`n=N-1,\ a=d/J,\ \beta=1`$ とする。[前報の小勾配評価](../residual_proof/small.md)、[対角成分の補題](../residual_proof/diagonal.md)、[偶の流れの補題](../residual_proof/Z_bounds.md) の記号と結果を用いる。

**定理**　 $`n\ge3516,\ 0<an\le6.75`$ なら $`\Delta F/a>0.024`$。

[既存の表](../residual_proof/report.md) によれば $a$ が、 $`3516\le n\le4095`$ では $`.00064`$、 $`4096\le n\le8191`$ では $`.00062`$、 $`8192\le n\le16383`$ では $.00055$ 以上なら $`\Delta F/a\ge.01`$。各区間の上端を $4095,8191,12272$ に取って下限に掛けるといずれも $6.75$ 未満である。従って $`14\le N\le12273`$ で全勾配を覆える。ここで示すのは条件 I の代わりになる片側評価であり、元の $`P_n`$ の上界は主張しない。

## 1　偏極の二項を一緒に評価する

$`\langle A,B\rangle_*=\operatorname{tr}(A^{\mathsf T}B)/n`$、 $`|A|_*^2=\langle A,A\rangle_*`$ とする。列にも同じ規格化を使う。 $`C_{ij}=1/|i-j|`$（対角はゼロ）、 $x=X-(n+1)I/2$ とする。以下の対応で添字を使う。

| $s$ | $`U_s`$ | $`H_s`$ | $`\varepsilon_s`$ | $`\ell`$ |
| --- | --- | --- | --- | --- |
| $b$ | $A$ | $`E_1`$ | $-1$ | $e$ |
| $d$ | $B/R$ | $`tt^{\mathsf T}/R`$ | $+1$ | $f$ |

$`[C,U_s]=H_s-H'_s`$ で、プライムは鎖の反転を表す。前報と同じく

$$
 V_s=[X,U_s],\quad V_v=V_d+V_b/2,\qquad
 L_\ell=n\left(H_s+H'_s+\left[C,\frac{\{x,U_s\}}{n+\varepsilon_s}\right]\right)-2I.
$$

$`D_\ell=\operatorname{diag} L_\ell`$ を地点基底の列とする。上隣接列を $`\sum_{j\le i}D_{\ell,j}/(2n)`$ とする反対称三重対角行列を $`Y_\ell`$ とし、

$$
 G_\ell=n[C,Y_\ell],\qquad
 W_\ell=\frac{\{x,V_s\}}{n+\varepsilon_s}+[X,Y_\ell].
$$

$`L_\ell+G_\ell`$ は地点対角がゼロになる。 $C$ 方向を除いた射影では次を用いてよい。

$$
 F=L_f-1.778C,\quad E=L_e,\quad V=V_v-.45C,\quad D=V_d-.30C .
$$

$`w=6,\ u=19,\ \tau=6.75,\ k=2.235`$ とする。前報の偏極と反転偶奇による直交性から、

$$
 -\rho/a\le
 \frac{|F+G_f-wV|_*^2+\tau^2|W_f|_*^2}{4w}+
 \frac{|E+G_e+uD|_*^2+\tau^2|W_e|_*^2}{8u}.
 \tag{1}
$$

前報 §3 から $`|F+G_f|_*^2\le k|F|_*^2,\ |E+G_e|_*^2\le k|E|_*^2`$。また偶の流れの補題 (13) で $`|G_\ell|_*^2\le k|D_\ell|_*^2`$ となる。以下、(1) の交差項と位置の重みを個別に扱う。

## 2　地点対角の補正に伴う交差項

この節で $`J=[X,C]`$ とし $`T_i=\sum_j J_{ij}U_{s,ij}`$ と置く。 $b$ のとき $`g_i=0`$、 $d$ のとき $`g_i=(t_i+t'_i)/R`$ として、

$$
 (n+\varepsilon_s)(D_{\ell,i}+2)/(2n)=T_i+g_i .
$$

これは偶の流れの補題 §1, §7 の $`Z_A,Z_B`$ を地点対角で読むと分かる。 $`[U_s,J]_{i,i+1}=T_{i+1}-T_i`$、 $`(H_s-H'_s)_{i,i+1}=g_i-g_{i+1}`$ である。従って

$$
 [V_s,C]_{i,i+1}
 =(-[X,H_s-H'_s]-[U_s,J])_{i,i+1}
 =\frac{n+\varepsilon_s}{2n}(D_{\ell,i}-D_{\ell,i+1}).
$$

$`\operatorname{tr}(V_s[C,Y_j])=\operatorname{tr}([V_s,C]Y_j)`$ で右辺の二行列は反対称である。差分の部分和を取れば

$$
 \langle V_s,G_j\rangle_*=-\frac{n+\varepsilon_s}{2n}\langle D_\ell,D_j\rangle_*.
 \tag{2}
$$

$C$ の固有基底で非対角を取る操作を $`\mathcal O`$ と書く。 $`\mathcal O`$ は結果を元の基底に戻すものとし、 $`G_j=\mathcal O G_j`$ なので $`\langle C,G_j\rangle_*=0`$。 $`\kappa=(n+1)/(2n)`$ として (2) から

$$
 -\tfrac12\langle V,G_f\rangle_*+\tfrac14\langle D,G_e\rangle_*
 =\tfrac{\kappa}{2}|D_f|_*^2-\tfrac1{4n}\langle D_e,D_f\rangle_*
 \le k|\mathcal O V_d|_*^2+1/n .
 \tag{3}
$$

実際、 $`\kappa|D_f|_*^2\le |\mathcal O V_d|_*\sqrt k |D_f|_*`$ である。また $`|D_e|_*\le |E|_*<2,\ |D_f|_*\le |F|_*<2`$ は偶の流れの補題 (1) と $`|C|_*^2<3.29`$ による。

## 3　位置の重みで小さくなる分

$`\omega_{ij}=(x_i+x_j)^2/n^2`$、 $`x_i=i-(n+1)/2`$ とする。 $`\langle A,B\rangle_{\omega}=n^{-1}\sum_{ij}\omega_{ij}A_{ij}B_{ij}`$ とし、 $`1-\omega`$ でも同様に定める。三次式の差の恒等式と $`[C,U_s]=H_s-H'_s`$ から

$$
 3n^3\langle C,V_s\rangle_\omega
 =4\operatorname{tr}(x^3(H'_s-H_s))-\sum_{ij}|i-j|\,V_{s,ij}.
$$

実際 $`3(x_i+x_j)^2+(x_i-x_j)^2=4(x_i^2+x_i x_j+x_j^2)`$ である。 $`|V_b|_*^2<2.373,\ |V_d|_*^2<.774`$ は前報 (3) の導出から従う。 $`H_s`$ と $`H'_s`$ はトレース 1 の半正定値行列、 $`\sum_{ij}(i-j)^2=n^2(n^2-1)/6`$ なので

$$
 \langle C,V_s\rangle_\omega \le \frac13+\frac{1.55}{3\sqrt{6n}}<.337.
$$

一方 $`\langle C,V_s\rangle_*>.996`$ は前報のトレースの式による。距離 $j-i=r$ ごとに足すと

$$
 \langle C,C\rangle_{1-\omega}
 =2\sum_{r=1}^{n-1}\frac{y_r}{r^2}
  \left(1-\frac{y_r^2}{3}+\frac{1}{3n^2}\right)
 <2.194,\qquad y_r=1-r/n .
$$

括弧と $`y_r`$ の積は $`[0,1]`$ で増加する。よって $`1-\omega`$ に関するコーシー・シュワルツにより

$$
 |V_s|_\omega^2\le |V_s|_*^2-\frac{(.996-.337)^2}{2.194}.
$$

$`|W_\ell|_*\le \frac n{n+\varepsilon_s}|V_s|_\omega+|[X,Y_\ell]|_*`$ に、前報 §3 の上界

$$
 |[X,Y_\ell]|_*\le
 \frac{\sqrt2}{n+\varepsilon_s}\left(\frac12+
 \frac{1+\varepsilon_s}{2R}+\sqrt{n/8}\,|V_s|_*\right)
$$

を使う。 $`n/(n+\varepsilon_s)`$ は $s=d$ で 1 に上げ、残りの上界を $n=3516$ で取ると

$$
 |W_f|_*^2\le |V_d|_*^2-.183,\qquad
 |W_e|_*^2\le |V_b|_*^2-.154 .
 \tag{4}
$$

## 4　 $C$ 固有基底での非対角

以下の表の定数を順に $`l_e,l_f,b_0,d_0`$ と書く。

| $T$ | $E$ | $F$ | $`V_b`$ | $`V_d`$ |
| --- | ---: | ---: | ---: | ---: |
| $`\lvert\mathcal O T\rvert_*^2`$ の上界 | $.764$ | $.321$ | $.050$ | $.025$ |

$E,F$ には、前報 §2 の近い非対角の評価が $500/n$ 倍できることを使う。これは偶の流れの補題 (9) の分母を $n$ に戻したものである。従って上界は $`(n/(n-1))^2(.752+.076\cdot500/n)`$ と $`.294+.183\cdot500/n`$。

$`V_b,V_d`$ では $`\Delta=\lambda_i-\lambda_j`$ として $`|\Delta|>4`$ の範囲が前報 §2 によりそれぞれ $`.752/16,\ .294/16`$ 以下である。残りは同じ反転符号間で、 $`h_i=p_i`$ または $`\ell_i/\sqrt R`$ とすると前報 (2) と対数勾配から

$$
 |(V_s)_{ij}|\le 4h_i h_j(\cosh\Delta-1)/\Delta^2 .
$$

係数の二乗は級数の正値性から $`4+(6.6^2-4)\Delta^2/16`$ 以下である。偶の流れの補題 §5 の同符号対の和から、近い部分は順に $`[2+(6.6^2-4)\cdot1.645/16]/n`$、 $`.51\cdot6.6^2/n`$ 以下となる。

(3) を適用した後の交差項では、前報 (2) と偶の流れの補題 (2) の成分符号を使う。 $`\mathcal O E,\mathcal O V_b`$ は成分ごとに非正、 $`\mathcal O F,\mathcal O V_d`$ は非負である。従って

$$
 |\mathcal O V|_*^2\le d_0+b_0/4,\quad
 -\langle\mathcal O F,\mathcal O V\rangle_*/2+
 \langle\mathcal O E,\mathcal O D\rangle_*/4\le\sqrt{l_f b_0}/4 .
$$

## 5　対角の二乗とトレースを一緒に囲む

$C$ 固有基底における $`V_b,V_d,V,D,E,F`$ の対角を順に $`A_i,d_i,v_i,D_i,e_i,f_i`$ とする。この節の $`A_i,D_i`$ はスカラーである。 $`\mathbb E`$ は $i$ の等重み平均。添字を省略して

$$
 \begin{aligned}
 \mathcal I={}&\frac{(f-wv)^2+(k-1)f^2+\tau^2d^2}{4w}
 +\frac{(e+uD)^2+(k-1)e^2+\tau^2 A^2}{8u}\\
 &+2.4d+.9(\lambda A-1)+1.1(\lambda d-1).
 \end{aligned}
$$

最後の行は既知のトレースを利用するために加えた。 $`\mathbb E d=0,\ \mathbb E(\lambda A)=1-1/n,\ \mathbb E(\lambda d)=1+1/n-2H_n/(nR)`$ である。従ってこの行を取り除くときの増分は $`.9/n+1.1\cdot2H_n/(nR)`$ 以下である。

**区間計算の主張**　 $`n\ge3516`$ で $`\mathbb E\mathcal I<2.711`$。

[計算スクリプト](../../../generalN/delta_proof/small675.py) の integrate で検証した。対角成分の補題 (1) の $`A=a_i,\ d=d_i,\ e=e_i^*,\ f=f_i^*-1.778\lambda_i`$ と $`v=A/2+d-.45\lambda,\ D=d-.30\lambda`$ を代入する。同補題 (2),(3),(8) で $`c,b,\varepsilon`$ を囲み、 $`R\in[1.6446,1.645]`$ を使う。 $c,b$ の片方を固定すると各対角成分はもう一方の一次式だから、 $`\mathcal I`$ は各変数ごとに凸で、上界には四隅だけを使えばよい。 $r$ の上下界は同補題 §3, §5 に次の二つの改良を施す。

- $r$ の上界には、同補題 (5) で区間平均を取る。 $`x\mapsto\log(1/w(x))`$ は $`\int_0^1 x^s z^{1-s}\,ds`$ の対数であり凹関数である。 $`[0,\pi]`$ を 128 等分し、各区間で $`x=2-2\cos t`$ の正確な平均に関数を適用すると、イェンセンの不等式で上界となる。
- $1/r$ の上界には、定数項が 1 で次数 8 以下の多項式の最小エネルギーを使う。 $`W_0,W_1`$ は同補題 §3、 $`W_{j+1}+(z-2)W_j+W_{j-1}=1/j`$ による。次数 $j-1$ の最小化多項式 $P$ の係数の後ろに 0 を足した列を $`p`$、それを反転した列を $p'$ とする。二列は両端を除く全座標と $W$ 内積で直交する。 $`E=p^{\mathsf T}Wp`$ とすると $`p^{\mathsf T}Wp'=\sum_{i=0}^{j-1}p_i W_{j-i}`$。従って $`h=p^{\mathsf T}Wp'/E`$ に対して $p-hp'$ は次数 $j$ の最小化列で、エネルギーは $`E(1-h^2)`$。これを $`j=1,\ldots,8`$ と繰り返す。

両上界は $z$ についてそれぞれ非減少、非増加である。後者は正の重み $w$ が $z$ について減少するためである。固有値を角度に移す方法は同補題 §5 と同じで、 $`N_0=3516`$ とする。分割点は $`j/4096`$（ $`1\le j\le4096`$）と $`1/(4096\cdot2^j)`$（ $`1\le j\le20`$）。積分変数 $s$ の各小区間 $`[x,y]`$ で、角度を $`\pi`$ で割った量は $`[\max(x/4,x-1/N_0),\min(y+1/N_0,1)]`$ にあり、 $`x>1/N_0`$ では下限に $x/2$ も使う。 $`\lambda`$ の幅が $.06$ より大きければ角度区間を二分して上界の大きい方を使う。

最初の分割点 $`\delta`$ より左では $`Z=2\log(2/s)+2`$ と置く。同補題 §5 から $`|A|\le11,\ |d|\le1.54 Z,\ |e|\le18.64,\ |f|\le4.4Z,\ |\lambda|\le Z`$。 $`Z>40`$ なので $`|v|\le2.14 Z,\ |D|\le1.84Z`$ と合わせて $`\mathcal I\le100 Z^2`$ となり、積分は $`100\delta(Z_\delta^2+4Z_\delta+8)`$ 以下。これらの上界を Arb の 256 ビット区間演算で加えた値は $2.710296$ 未満であった。

## 6　結論

(1) を展開し、(3),(4)、§4 の表と §5 のトレースの補償分を入れると

$$
 \begin{aligned}
 -\rho/a\le\mathbb E\mathcal I
 &+\frac w4(d_0+b_0/4)+\frac u8 d_0\\
 &+\frac{k l_f+\tau^2(d_0-.183)}{4w}
  +\frac{k l_e+\tau^2(b_0-.154)}{8u}\\
 &+\frac{\sqrt{l_f b_0}}4+k d_0+\frac1n+\frac{.9}n+
 \frac{2.2H_n}{nR}.
 \end{aligned}
$$

$`\mathbb E\mathcal I`$ 以外の和は $-.082$ 未満である。従って $`-\rho/a<2.629`$。[先行する系 C](../claude_residual_proof/report.md) と同じく $`m_1(n)>2.6539`$ を使うと $`\Delta F/a>0.024`$ が従う。以上は既存の補題を前提にした計算機援用証明である。

### 検証方法

このフォルダーで次を実行する。上段のみが区間証明に必要である。下段の [数値検査](../../../generalN/delta_proof/small675_sanity.py) は $n=3,8,13,32,127,256$ の浮動小数計算で (2) と三次式の恒等式などを確かめる。

~~~text
python -X utf8 -B small675.py
python -X utf8 -B small675_sanity.py
~~~
