# Extending the uniform small-gradient estimate to $`an\le6.75`$

**English** · [日本語](../../ja/generalN/delta_proof/small675.md) · [Project overview](../../README.md)

Set $`n=N-1,\ a=d/J,\ \beta=1`$. We use the notation and results of the [earlier small-gradient estimate](../residual_proof/small.md), [diagonal lemma](../residual_proof/diagonal.md) and [even-flow lemma](../residual_proof/Z_bounds.md).

**Theorem.** If $`n\ge3516,\ 0<an\le6.75`$, then $`\Delta F/a>0.024`$.

The [existing table](../residual_proof/report.md) gives $`\Delta F/a\ge.01`$ when $a$ is at least $.00064$ for $`3516\le n\le4095`$, at least $.00062$ for $`4096\le n\le8191`$, or at least $.00055$ for $`8192\le n\le16383`$. Taking the respective upper endpoints $4095,8191,12272$ and multiplying by the corresponding lower bounds gives products below $6.75$ in all three cases. Thus we cover every positive gradient for $`14\le N\le12273`$. We prove a one-sided estimate that replaces condition I. The original bound on $`P_n`$ remains open.

## 1. Estimating both polarization terms together

Let $`\langle A,B\rangle_*=\operatorname{tr}(A^{\mathsf T}B)/n`$ and $`|A|_*^2=\langle A,A\rangle_*`$. Use the same normalization for vectors. Set $`C_{ij}=1/|i-j|`$ with zero diagonal and $x=X-(n+1)I/2$. The indices correspond as follows.

| $s$ | $`U_s`$ | $`H_s`$ | $`\varepsilon_s`$ | $`\ell`$ |
| --- | --- | --- | --- | --- |
| $b$ | $A$ | $`E_1`$ | $-1$ | $e$ |
| $d$ | $B/R$ | $`tt^{\mathsf T}/R`$ | $+1$ | $f$ |

We have $`[C,U_s]=H_s-H'_s`$, with a prime denoting reflection of the chain. As in the preceding report, set

$$
 V_s=[X,U_s],\quad V_v=V_d+V_b/2,\qquad
 L_\ell=n\left(H_s+H'_s+\left[C,\frac{\{x,U_s\}}{n+\varepsilon_s}\right]\right)-2I.
$$

Let $`D_\ell=\operatorname{diag} L_\ell`$ be the vector of diagonal entries in the site basis. Let $`Y_\ell`$ be the skew-symmetric tridiagonal matrix with first superdiagonal $`\sum_{j\le i}D_{\ell,j}/(2n)`$, and set

$$
 G_\ell=n[C,Y_\ell],\qquad
 W_\ell=\frac{\{x,V_s\}}{n+\varepsilon_s}+[X,Y_\ell].
$$

Then $`L_\ell+G_\ell`$ has zero site diagonal. For the projection with the $C$ direction removed, we may use

$$
 F=L_f-1.778C,\quad E=L_e,\quad V=V_v-.45C,\quad D=V_d-.30C .
$$

Set $`w=6,\ u=19,\ \tau=6.75,\ k=2.235`$. The polarization argument of the preceding report and orthogonality by reflection parity give

$$
 -\rho/a\le
 \frac{|F+G_f-wV|_*^2+\tau^2|W_f|_*^2}{4w}+
 \frac{|E+G_e+uD|_*^2+\tau^2|W_e|_*^2}{8u}.
 \tag{1}
$$

Section 3 of the preceding report gives $`|F+G_f|_*^2\le k|F|_*^2,\ |E+G_e|_*^2\le k|E|_*^2`$. Equation (13) of the even-flow lemma also gives $`|G_\ell|_*^2\le k|D_\ell|_*^2`$. Below we treat the cross terms in (1) and the position weights separately.

## 2. Cross terms from the site-diagonal correction

In this section let $`J=[X,C]`$ and $`T_i=\sum_j J_{ij}U_{s,ij}`$. Set $`g_i=0`$ for $b$ and $`g_i=(t_i+t'_i)/R`$ for $d$. Then

$$
 (n+\varepsilon_s)(D_{\ell,i}+2)/(2n)=T_i+g_i .
$$

Read off the site diagonals of $`Z_A,Z_B`$ in §§1 and 7 of the even-flow lemma. We have $`[U_s,J]_{i,i+1}=T_{i+1}-T_i`$ and $`(H_s-H'_s)_{i,i+1}=g_i-g_{i+1}`$. Hence

$$
 [V_s,C]_{i,i+1}
 =(-[X,H_s-H'_s]-[U_s,J])_{i,i+1}
 =\frac{n+\varepsilon_s}{2n}(D_{\ell,i}-D_{\ell,i+1}).
$$

In $`\operatorname{tr}(V_s[C,Y_j])=\operatorname{tr}([V_s,C]Y_j)`$ both matrices on the right are skew-symmetric. Summing the differences by parts yields

$$
 \langle V_s,G_j\rangle_*=-\frac{n+\varepsilon_s}{2n}\langle D_\ell,D_j\rangle_*.
 \tag{2}
$$

Let $`\mathcal O`$ take the off-diagonal part in the eigenbasis of $C$, with $`\mathcal O`$ returning the result to the original basis. Since $`G_j=\mathcal O G_j`$, we have $`\langle C,G_j\rangle_*=0`$. With $`\kappa=(n+1)/(2n)`$, equation (2) gives

$$
 -\tfrac12\langle V,G_f\rangle_*+\tfrac14\langle D,G_e\rangle_*
 =\tfrac{\kappa}{2}|D_f|_*^2-\tfrac1{4n}\langle D_e,D_f\rangle_*
 \le k|\mathcal O V_d|_*^2+1/n .
 \tag{3}
$$

Indeed, $`\kappa|D_f|_*^2\le |\mathcal O V_d|_*\sqrt k |D_f|_*`$. Also $`|D_e|_*\le |E|_*<2,\ |D_f|_*\le |F|_*<2`$ follows from equation (1) of the even-flow lemma and $`|C|_*^2<3.29`$.

## 3. Reduction from the position weights

Let $`\omega_{ij}=(x_i+x_j)^2/n^2`$ and $`x_i=i-(n+1)/2`$. Define $`\langle A,B\rangle_{\omega}=n^{-1}\sum_{ij}\omega_{ij}A_{ij}B_{ij}`$ and similarly for $`1-\omega`$. The difference of cubes identity and $`[C,U_s]=H_s-H'_s`$ yield

$$
 3n^3\langle C,V_s\rangle_\omega
 =4\operatorname{tr}(x^3(H'_s-H_s))-\sum_{ij}|i-j|\,V_{s,ij}.
$$

Indeed, $`3(x_i+x_j)^2+(x_i-x_j)^2=4(x_i^2+x_i x_j+x_j^2)`$. The derivation of (3) in the preceding report gives $`|V_b|_*^2<2.373,\ |V_d|_*^2<.774`$. Both $`H_s`$ and $`H'_s`$ are positive semidefinite with trace 1, and $`\sum_{ij}(i-j)^2=n^2(n^2-1)/6`$, so

$$
 \langle C,V_s\rangle_\omega \le \frac13+\frac{1.55}{3\sqrt{6n}}<.337.
$$

On the other hand, the trace formula in the preceding report gives $`\langle C,V_s\rangle_*>.996`$. Summing by distance $j-i=r$ yields

$$
 \langle C,C\rangle_{1-\omega}
 =2\sum_{r=1}^{n-1}\frac{y_r}{r^2}
  \left(1-\frac{y_r^2}{3}+\frac{1}{3n^2}\right)
 <2.194,\qquad y_r=1-r/n .
$$

The product of the parenthetical factor and $`y_r`$ increases on $`[0,1]`$. Thus Cauchy–Schwarz with weight $`1-\omega`$ gives

$$
 |V_s|_\omega^2\le |V_s|_*^2-\frac{(.996-.337)^2}{2.194}.
$$

In $`|W_\ell|_*\le \frac n{n+\varepsilon_s}|V_s|_\omega+|[X,Y_\ell]|_*`$ use the upper bound from §3 of the preceding report,

$$
 |[X,Y_\ell]|_*\le
 \frac{\sqrt2}{n+\varepsilon_s}\left(\frac12+
 \frac{1+\varepsilon_s}{2R}+\sqrt{n/8}\,|V_s|_*\right)
$$

For $s=d$ raise $`n/(n+\varepsilon_s)`$ to 1. Evaluate the remaining upper bounds at $n=3516$ to obtain

$$
 |W_f|_*^2\le |V_d|_*^2-.183,\qquad
 |W_e|_*^2\le |V_b|_*^2-.154 .
 \tag{4}
$$

## 4. Off-diagonal part in the eigenbasis of $C$

Denote the constants in the following table by $`l_e,l_f,b_0,d_0`$, respectively.

| $T$ | $E$ | $F$ | $`V_b`$ | $`V_d`$ |
| --- | ---: | ---: | ---: | ---: |
| Upper bound on $`\lvert\mathcal O T\rvert_*^2`$ | $.764$ | $.321$ | $.050$ | $.025$ |

For $E,F$ multiply the near off-diagonal estimate from §2 of the preceding report by $500/n$. This restores the denominator $n$ in equation (9) of the even-flow lemma. The upper bounds are therefore $`(n/(n-1))^2(.752+.076\cdot500/n)`$ and $`.294+.183\cdot500/n`$.

For $`V_b,V_d`$ let $`\Delta=\lambda_i-\lambda_j`$. Section 2 of the preceding report bounds the contribution from $`|\Delta|>4`$ by $`.752/16,\ .294/16`$, respectively. The remaining entries couple modes of equal reflection parity. Taking $`h_i=p_i`$ or $`\ell_i/\sqrt R`$, equation (2) of the preceding report and the logarithmic slope bound give

$$
 |(V_s)_{ij}|\le 4h_i h_j(\cosh\Delta-1)/\Delta^2 .
$$

Positivity of the series coefficients bounds the squared coefficient by $`4+(6.6^2-4)\Delta^2/16`$. Summing over pairs of equal parity as in §5 of the even-flow lemma bounds the nearby contributions by $`[2+(6.6^2-4)\cdot1.645/16]/n`$ and $`.51\cdot6.6^2/n`$, respectively.

For the cross terms after applying (3), use the signs of the entries in (2) of the preceding report and (2) of the even-flow lemma. The entries of $`\mathcal O E,\mathcal O V_b`$ are nonpositive and those of $`\mathcal O F,\mathcal O V_d`$ are nonnegative. Therefore

$$
 |\mathcal O V|_*^2\le d_0+b_0/4,\quad
 -\langle\mathcal O F,\mathcal O V\rangle_*/2+
 \langle\mathcal O E,\mathcal O D\rangle_*/4\le\sqrt{l_f b_0}/4 .
$$

## 5. Bounding diagonal squares and traces together

Let $`A_i,d_i,v_i,D_i,e_i,f_i`$ denote the respective diagonals of $`V_b,V_d,V,D,E,F`$ in the eigenbasis of $C$. Here $`A_i,D_i`$ are scalars. Write $`\mathbb E`$ for the uniform average over $i$. Suppressing indices, set

$$
 \begin{aligned}
 \mathcal I={}&\frac{(f-wv)^2+(k-1)f^2+\tau^2d^2}{4w}
 +\frac{(e+uD)^2+(k-1)e^2+\tau^2 A^2}{8u}\\
 &+2.4d+.9(\lambda A-1)+1.1(\lambda d-1).
 \end{aligned}
$$

The final line incorporates the known traces. We have $`\mathbb E d=0,\ \mathbb E(\lambda A)=1-1/n,\ \mathbb E(\lambda d)=1+1/n-2H_n/(nR)`$. Thus removing this line increases the average by at most $`.9/n+1.1\cdot2H_n/(nR)`$.

**Interval calculation.** For $`n\ge3516`$ we have $`\mathbb E\mathcal I<2.711`$.

We checked this in the integrate function of the [calculation script](small675.py). Substitute $`A=a_i,\ d=d_i,\ e=e_i^*,\ f=f_i^*-1.778\lambda_i`$ from equation (1) of the diagonal lemma and $`v=A/2+d-.45\lambda,\ D=d-.30\lambda`$. Enclose $`c,b,\varepsilon`$ using (2), (3) and (8) there and take $`R\in[1.6446,1.645]`$. Fixing either of $c,b$ makes each diagonal entry affine in the other. Thus $`\mathcal I`$ is separately convex, so the four corners suffice for an upper bound. For $r$ we make two improvements to §§3 and 5 of that lemma.

- To bound $r$ from above, use interval averages in (5) of that lemma. The function $`x\mapsto\log(1/w(x))`$ is the logarithm of $`\int_0^1 x^s z^{1-s}\,ds`$ and is concave. Divide $`[0,\pi]`$ into 128 equal intervals and apply the function to the exact mean of $`x=2-2\cos t`$ in each interval. Jensen's inequality gives an upper bound.
- For the upper bound on $1/r$, use the minimum energy among polynomials of degree at most 8 with constant term 1. Use §3 of the same lemma for $`W_0,W_1`$ and the recurrence $`W_{j+1}+(z-2)W_j+W_{j-1}=1/j`$. For the minimizing polynomial $P$ of degree $j-1$, append a zero to its coefficient vector to obtain $p$ and reverse it to obtain $p'$. Both vectors are orthogonal to every interior coordinate in the $W$ inner product. With $`E=p^{\mathsf T}Wp`$ we have $`p^{\mathsf T}Wp'=\sum_{i=0}^{j-1}p_i W_{j-i}`$. Thus for $`h=p^{\mathsf T}Wp'/E`$ the minimizing vector of degree $j$ is $p-hp'$ with energy $`E(1-h^2)`$. Repeat for $`j=1,\ldots,8`$.

The two upper bounds are respectively nondecreasing and nonincreasing in $z$. The latter follows because the positive weight $w$ decreases with $z$. Convert eigenvalues to angles as in §5 of the same lemma, taking $`N_0=3516`$. Use partition points $j/4096$ for $`1\le j\le4096`$ and $`1/(4096\cdot2^j)`$ for $`1\le j\le20`$. On each subinterval $`[x,y]`$ of the integration variable $s$, the angle divided by $`\pi`$ lies in $`[\max(x/4,x-1/N_0),\min(y+1/N_0,1)]`$. For $`x>1/N_0`$ also use $x/2$ as a lower bound. If the width of the $`\lambda`$ interval exceeds $.06$, bisect the angle interval and take the larger upper bound.

To the left of the first partition point $`\delta`$ set $`Z=2\log(2/s)+2`$. Section 5 of the same lemma gives $`|A|\le11,\ |d|\le1.54 Z,\ |e|\le18.64,\ |f|\le4.4Z,\ |\lambda|\le Z`$. Since $`Z>40`$, combining this with $`|v|\le2.14 Z,\ |D|\le1.84Z`$ gives $`\mathcal I\le100 Z^2`$, and the integral is at most $`100\delta(Z_\delta^2+4Z_\delta+8)`$. Summing these upper bounds in 256-bit Arb interval arithmetic gave a value below $2.710296$.

## 6. Conclusion

Expand (1) and substitute (3), (4), the table in §4 and the trace correction in §5 to obtain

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

The terms other than $`\mathbb E\mathcal I`$ sum to less than $-.082$. Thus $`-\rho/a<2.629`$. Using $`m_1(n)>2.6539`$ as in the [earlier Corollary C](../claude_residual_proof/report.md) yields $`\Delta F/a>0.024`$. This is a computer-assisted proof conditional on the existing lemmas.

### Verification

Run the following commands in this directory. Only the first is needed for the interval proof. The second [numerical check](small675_sanity.py) uses floating-point calculations at $n=3,8,13,32,127,256$ to check (2), the cubic identity and related formulas.

~~~text
python -X utf8 -B small675.py
python -X utf8 -B small675_sanity.py
~~~
