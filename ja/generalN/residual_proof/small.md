# 小勾配の一様評価

[English](../../../generalN/residual_proof/small.md) · **日本語** · [研究概要](../../README.md)

## 1　主張

本報告と同じ記号で $`n\ge500`$ とする。任意の $`a>0`$ について次の片側評価が成立する。

$$
\boxed{\quad
-\rho/a\le
\frac{(2.634+1.3\cdot .86)^2+(.906an)^2}{11.2}
+\frac{(3.625+2.5\cdot .70)^2+(1.585an)^2}{44}.
\quad} \tag{1}
$$

特に $`0<an\le 9/4`$ なら右辺は $2.574$ 未満。一方

$$
m_1=\frac{u(3n+1-4H_n/R)}{\|C\|_F^2}>
\frac{2}{1.645^2}\left(3-\frac{4H_{500}}{500\cdot1.642}\right)
\sum_{i\le500}\frac{H_{i-1}}{i^2}>2.60 .
$$

ここで $`u=t^{\mathsf T}Ct/R`$、 $`R=\sum_{i=1}^n i^{-2}`$、 $`H_j=\sum_{i=1}^j1/i`$。 $`Ru=4\sum_{i\le n} H_{i-1}/i^2`$ と $`\|C\|_F^2=2nR-2H_n`$ を使った。従ってこの範囲では $`\Delta F/a>0.026`$。

## 2　対角と非対角を分ける

以下、 $`|M|_*=\|M\|_F/\sqrt n`$ と書く。前報第 I 部の厳密な解 $A,B$ を用い、

$$
V_b=[X,A],\qquad V_d=[X,B/R],\qquad V_v=V_d+V_b/2 .
$$

とする。奇の源の代表元は $`M_d=aV_d,\ M_v=aV_v`$。偶の源については [偶成分の補題](Z_bounds.md) の §7 を適用する。そこでの対角補正前の定数項を $n$ 倍したものは

$$
L_e=\frac n{n-1}Z_A-2I,\qquad
L_f=\frac n{R(n+1)}Z_B-2I .
$$

$C$ の固有基底では対角が [対角成分の補題](diagonal.md) の $`e^*,f^*`$ に一致する。

非対角を具体的に調べる。この節のみ、成分表示は $C$ の固有基底を用いる。偶成分の補題 §2 の記号で $`\delta=\lambda_i-\lambda_j,\ P_i=p_i/x_i,\ L_i=\ell_i/x_i`$ と置く。 $`i\ne j`$ で同じ反転符号のとき

$$
 (V_b)_{ij}=-2x_i x_j\left(\frac{P_i-P_j}{\delta}\right)^2,\qquad
 (V_d)_{ij}=\frac{2x_i x_j}{R}\left(\frac{L_i-L_j}{\delta}\right)^2. \tag{2}
$$

異符号では両方ともゼロとなる。

導出を記す。 $`h=e_1,t`$ に対してそれぞれ $U=A,B$ とし、 $`m=W_*h,\ g=Gh,\ W_*=(n+1)I/2-X`$ と書く。 $`U_{ik}=2h_i h_k/(\lambda_i-\lambda_k)`$ と $`(W_*)_{ik}=x_i x_k/(\lambda_i-\lambda_k)^2`$ を $`UW_*-W_*U`$ に代入すれば

$$
 [X,U]_{ij}
 =\frac{2(h_i m_j-h_j m_i)}{\delta}
 +\frac{2(x_i h_j-x_j h_i)}{\delta^2}
                 \left(\frac{g_j}{x_j}-\frac{g_i}{x_i}\right).
$$

例えば $`s=\lambda_i-\lambda_k,\ t_0=\lambda_j-\lambda_k`$ として
$`1/(s t_0^2)=1/(\delta t_0^2)+(1/s-1/t_0)/\delta^2`$。
$`W_*e_1=(n-1)e_1/2,\ Ge_1=\mathbf1-e_1`$、また
$`W_*t=(n+1)t/2-\mathbf1,\ Gt=(C-H_n I)\mathbf1-\eta+t`$
を代入すると (2) が従う。

(2) の成分の符号は順に $`Z_A,Z_B/R`$ と同じである。絶対値は各々の対応する成分の絶対値の

$$
 \frac{\tanh(|\delta|/2)}{|\delta|}\le\min\left(\frac12,\frac1{|\delta|}\right)
$$

倍以下。実際、 $P,L$ の同符号内の対数勾配は $0$ 以上 $1$ 以下なので
$`|P_i-P_j|/(P_i+P_j)\le\tanh(|\delta|/2)`$ であり、 $L$ も同様である。

非対角の二乗和を $n$ で割った量について、偶成分の補題の表を外側に丸める。

| 行列 | $`\lvert\delta\rvert\le3`$ | $`\lvert\delta\rvert>3`$ |
|---|---:|---:|
| $`Z_A`$ | .076 | .752 |
| $`Z_B/R`$ | .183 | .294 |

従って $`V_b,V_d`$ の非対角の寄与はそれぞれ $.103,.079$ 未満である。
$`V_b,V_d`$ の非対角成分が逆符号であること、対角成分の補題 §1 を使うと

$$
\begin{aligned}
 |V_d-.30C|_*^2 &< .405+.079<.70^2,\\
 |V_v-.45C|_*^2 &< .634+.079+.103/4<.86^2,\\
 |V_d|_*^2&<.695+.079,\qquad |V_b|_*^2<2.27+.103 .
\end{aligned} \tag{3}
$$

さらに

$$
\begin{aligned}
 |L_e+3V_d-.90C|_*^2
 &\le4.32+(500/499)^2(.076+.752)+9\cdot.079<5.87,\\
 |L_f-1.5V_v-1.105C|_*^2
 &\le2.24+
 (\sqrt{.183}+.375\sqrt{.076})^2+
 (\sqrt{.294}+.25\sqrt{.752})^2 < 3.11 .
\end{aligned} \tag{4}
$$

最初は $`Z_A`$ と $`V_d`$ が逆符号である。次は $`nZ_B/(R(n+1))-1.5V_d`$ の各非対角成分が $0$ 以上 $`Z_B/R`$ の対応成分以下になる。その後に $`-.75V_b`$ の寄与を加えた。

## 3　地点基底での補正と偏極

ここから $`\operatorname{diag}`$ と $`\operatorname{off}`$ は地点基底に戻す。偶成分の補題 §7 の補正行列を $`Y_s`$ とし、

$$
 B_s=L_s+n[C,Y_s],\qquad
 W_s=[X,\{x,U_s\}/(n+\varepsilon_s)+Y_s],
 \quad (U_e,U_f)=(A,B/R),\quad
 (\varepsilon_e,\varepsilon_f)=(-1,1).
$$

このとき $`nM_s=B_s+an W_s`$ である。(4) の左辺の行列を $`D_s`$ とすると、 $`C,V_b,V_d`$ の地点対角はゼロなので、 $`D_s`$ の対角は $`L_s`$ の対角と等しい。補題 §7 の (13) から

$$
 \|D_s+n[C,Y_s]\|_F\le\|\operatorname{off}D_s\|_F+
    \frac{\pi}{2\sqrt2}\|\operatorname{diag}D_s\|_2
 \le\sqrt{1+\pi^2/8}\,\|D_s\|_F.
$$

この係数の二乗は $2.235$ 未満。従って

$$
 |B_f-1.5V_v-1.105C|_*<2.634,\qquad
 |B_e+3V_d-.90C|_*<3.625.
$$

第一式には (4) の丸め前の右辺が $3.104$ 未満であることを使った。

また $`|W_s|_*`$ は $`|[X,U_s]|_*`$ に次の量を加えた値以下である。

$$
 \frac{\sqrt2}{n+\varepsilon_s}
 \left(\frac12+\frac{1+\varepsilon_s}{2R}
          +\sqrt{n/8}\,|[X,U_s]|_*\right).
$$

これは偶成分の補題 §7 の (12) と $`|x_i+x_j|\le n-1`$ による。(3) から $`|W_f|_*<.906,\ |W_e|_*<1.585`$。

$`\Pi_\perp`$ を可換行列の非対角部分への射影から $C$ 方向を除いた射影とする。 $`\Pi_\perp C=0`$ である。偏極公式で非負の平方を捨てると

$$
-\frac{\rho}{a}\le
 \frac{|\Pi_\perp(nM_f-2.8V_v)|_*^2}{4\cdot2.8}
 +\frac{|\Pi_\perp(nM_e+5.5V_d)|_*^2}{8\cdot5.5}.
$$

第一項は $`B_f-1.5V_v-1.105C`$ に $`-1.3(V_v-.45C)`$ を加え、第二項は $`B_e+3V_d-.90C`$ に $`2.5(V_d-.30C)`$ を加えてよい。これらは反転で偶、 $`W_e,W_f`$ は奇である。射影前に直交性を使うことで (1) が得られる。
