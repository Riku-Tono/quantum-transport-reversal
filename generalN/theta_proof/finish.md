# Combining both ends to cover the remaining band

**English** · [日本語](../../ja/generalN/theta_proof/finish.md) · [Project overview](../../README.md)

Assume $`N=n+1,\ n\ge14034,\ an>6.75,\ 0<a<.000481`$. Setting $`m=\lfloor3.2/a\rfloor,\ L=m-1`$ gives

$$
 m\ge6652,\quad 3.199<3.2m/(m+1)<am\le3.2,\quad
 n>(135/64)m,\qquad r_*=\frac m{n-1}<.475 .
$$

Here $`r_*`$ is a length ratio. The two squares of width $m$ at opposite ends are disjoint. Set $`R_j=\sum_{i\le j}i^{-2},\ \alpha_j=1/(2R_j),\ \alpha_\infty=1/(2\zeta(2))`$. We use $k=.305$ and $`\xi=\alpha_n/\alpha_m\le1,\ \theta=\alpha_n/\alpha_\infty<1.0001=:\theta_*`$. The last bound follows from $`R_n\ge\zeta(2)-1/(2m)`$.

## 1. Normalization and correction at one end

We use the candidates from [§3 of the reduction to two sequences](../residual_proof/reduction.md). Here $`\mathcal T_s=F W_s F`$ is the tapered matrix in the [diagonal correction](correction.md), and $h$ is the combined sequence in that appendix. Let $`A_s,B_s`$ be the semi-infinite matrices from [§1 of the edge correction](../residual_proof/edge.md). Subscript $0$ denotes restriction to the first $m$ rows and columns. In the calculation we use

$$
 \widehat A_s=m\alpha_m A_{s,0},\qquad
 \widehat B_s=\alpha_m B_{s,0},\qquad Q=T_m(Q_0)=\alpha_\infty Q^{(0)}_0
$$

where $`Q_0=2S-1-\alpha_\infty\lambda^2`$ is the [symbol from the joint limit](../residual_proof/joint.md). Set $`|T|_*=\|T\|_F/\sqrt m,\ \langle A,B\rangle_*=\langle A,B\rangle_F/m`$.

The term $E$ comes from the [tapering identity](../residual_proof/taper.md). On the half-line, $`\alpha_m A_s=\operatorname{off}(E+[C,\mathcal T_s]+[C,Y(h)])`$. Indeed, adding $`\alpha_m[C,Y(w^s)]`$ to the off-diagonal part of $E$ gives $`\alpha_m D^s`$. The nearest-neighbor correction for $`H_s`$ supplies the remaining term in $Y$, and $`A_s`$ has zero diagonal by construction. The linear term is $`\widehat B_s=F V_s F+[X,Y(h)]_0`$. Thus, using $`M_s,T_s,\mathcal L`$ from the [interior bounds](theta.md) gives

$$
 \widehat A_s=\operatorname{off}\left(
 \frac mL\left\{\mathcal L(M_s)+2D_1-\frac{D_2-D_2'}L\right\}
 +m[C,Y(h)]_0\right).
 \tag{1}
$$

Here $`D_1,D_2`$ are divided-difference matrices, and a prime denotes reflection on $m$ sites.

### Finite-width error in the divided differences

Associate $`u_i=(i-1)\ell_i,\ c=-\alpha_m,+\alpha_m`$ with $b,d$, respectively. Set $`\tau_s=1,1,1.5`$ and use the linear combination for $v$. For both $b,d$ we have

$$
 |u_i-c|\le 2\alpha_m/i,\qquad
 |u_{i+1}-u_i|\le2\alpha_m/(i(i+1)).
$$

Indeed, $`h_i^{(2)}=\sum_{j\ge i}j^{-2}`$ lies between $1/i$ and $`1/i+1/i^2`$. The forward difference of $`(i-1)h_i^{(2)}`$ is $`h_{i+1}^{(2)}-(i-1)/i^2`$, which lies between $0$ and $`1/i^2`$. For $d$, reverse the sign and add $2/(i(i+1))$. Hence $`|(D_1)_{ij}|\le2\tau_s\alpha_m/(ij)`$. The derivative on the diagonal satisfies the same bound by $`0\le h_i^{(2)}-2(i-1)\sum_{j\ge i}j^{-3}\le2/i^2`$, which follows by the integral comparison in [§2 of the diagonal correction](correction.md). The entries of $`D_2`$ are $`u_j+(i-1)(D_1)_{ij}`$, so $`|(D_2)_{ij}-c|\le4\tau_s\alpha_m/j`$. The constant cancels in the difference under reflection. Thus in the $`|\cdot|_*`$ norm, the divided differences in (1) contribute at most

$$
 d_s^*=\frac m{L\sqrt m}
 \left(4k\tau_s\zeta(2)+\frac{8k\tau_s\sqrt{m\zeta(2)}}L\right)
$$

### Four bounds for one end

All triples below are ordered as $b,d,v$. The quantities $`\mu_2=(2L+1)/(6L),\ \mu_3=m/(4L)`$ are the means of the squares and cubes of $`f_i=(m-i)/L`$, respectively. Denote the second and third numerical columns of the [interior estimates](theta.md) by $`d_s^0,e_s^0`$. For the [diagonal correction](correction.md), denote the bounds on the constant term, rectangle and linear term by $`C_A=(.158,.0882,.116), C_R=(.0055,.0031,.0040), C_B=(.0078,.002,.0036)`$, respectively. Write $`V^0=(.642,.172,.314)`$ for the weighted bound on the [linear term](weighted_v.md) and $`T^0=(.278,.145,.146)`$ for the rectangular bound from [§6 of the preceding report](../delta_proof/report.md). We also use $`c_s=(5.5,2.75,2.167)`$ from the [edge correction](../residual_proof/edge.md). Suppressing the index $s$, we obtain the following bounds.

$$
\begin{aligned}
 |\widehat A|_* &\le u=\frac{2m}{\sqrt3 L}d^0+d^*+C_A,\\
 |\widehat B|_* &\le y=V^0+C_B,\\
 \sqrt m\,\alpha_m\|A-A_0\|_F &\le w=\sqrt{2(T^0+C_R)^2+k^2 c^2/m},\\
 |\widehat A-\mathcal L(T_s)|_* &\le e_A=\frac mL e^0+
 \frac{2\sqrt{\mu_2}}L\|D_s\|_2+d^*+C_A .
\end{aligned}\tag{2}
$$

The third line counts the rectangle and its transpose, using $`|D^s_{ij}|\le c_s/(ij)`$ when both indices exceed $m$. In the last line $`D_s`$ is the limiting symbol. Its mean vanishes, so $`\mathcal L(T_s)`$ has zero diagonal. The numbers displayed below are rounded upward. The script [finish.py](finish.py) uses (2) directly.

| $s$ | $u$ | $y$ | $w$ | $`e_A`$ |
|---|---:|---:|---:|---:|
| $b$ | 2.044 | .6498 | .402 | .922 |
| $d$ | .938 | .174 | .210 | .441 |
| $v$ | .887 | .3176 | .213 | .538 |

## 2. Bounding only the required inner products

The coefficient of $`Q_0`$ at index $`j\ge1`$ is $`q_j=4\alpha_\infty(h_{j+1}^{(2)}-H_{j-1}/j)`$. Set $`h=\log m+.58`$. Use $`|q_j|\le 4kh/j`$ for $`j\le m`$ and $`4k(\log j+.58)/j`$ for $`j>m`$. Bounding the square of the latter by integral comparison gives

$$
 2\sum_{j\ge1}\min(j/m,1)^2 q_j^2
 \le z_*^2=\frac{2(4k)^2}m(2h^2+2h+2),\qquad z_*<.297 .
$$

Let $`D_s,Y_s`$ denote the limiting symbols. The [integral bounds](../residual_proof/joint.md) give three estimates.

**(1)** We have $`\langle Q,\mathcal L(T_s)\rangle_*=\langle Q,T_s\rangle_*`$ because reflection takes $F$ to $I-F$. In the finite Toeplitz inner product the weight at each distance is $`(1-j/m)_+`$, so for $s=b,d$ we have

$$
 \langle Q,\widehat A_s\rangle_*\ge
 q_{A,s}=(-.444,.707)_s-z_*\|D_s\|_2-2.26 e_{A,s}.
$$

Use upper bounds on the norms on the right. The two results exceed $-2.919,-.447$, respectively.

**(2)** In $`\langle Q,F T_m(Y)F\rangle_*`$ the weight at distance $j$ is $`\nu_j=m^{-1}\sum_i f_i(f_i-j/L)_+`$. The estimate $`0\le\mu_2-\nu_j\le (m/(2L))\min(j/m,1)`$ follows because the mean of $`f_i`$ is $1/2$. Since $`Y_b+Y_d=2(Y_v-Y_d/2)`$, we have $`\langle Q_0,Y_b+Y_d\rangle>.988`$. Together with the [table for the linear term](weighted_v.md) this gives

$$
 \langle Q,\widehat B_b+\widehat B_d\rangle_*
 \ge q_B=.988/3-\frac{m z_*}{2L}(1.171+.218)-2.26(.145+.0078+.002)>-.227 .
$$

**(3)** In $`\langle\mathcal L(T_d),FT_m(Y_d)F\rangle_*`$ the coefficient at each distance belongs to $`[0,2\mu_3]`$. Indeed, $`f_i f_j(f_i+f_j)\le f_i^3+f_j^3`$. Subtracting $`\mu_3`$ from this coefficient leaves a remainder of absolute value at most $`\mu_3`$. Using $`\langle D_d,Y_d\rangle<-.071`$ gives

$$
 \langle\widehat A_d,\widehat B_d\rangle_*\le
 a_B=\mu_3(.532\cdot.218-.071)+e_{A,d}y_d+
 2\sqrt{\mu_2}\cdot.532(.074+.002)<.135 .
$$

None of these three estimates assumes that the finite-width inner products have the same signs as their limits.

## 3. Normalizing the residuals on the full chain

Use $`R_s=R_{s,0}+a R_{s,1}`$ from [§1 of the edge correction](../residual_proof/edge.md). Write $`\sqrt m\|R_{s,0}\|_F\le X_s,\ \|R_{s,1}\|_F/\sqrt m\le Y_s^*`$. For the even sources $f,e$ use the matrices for $d,b$, respectively. Keep the odd sources $v,d$ unchanged. Write $`\chi=1`$ for even and $`\chi=0`$ for odd. Set $`\omega_s=(1,0,.5), b_s=(1,.5,.5)`$ and suppress subscripts to obtain

$$
\begin{gathered}
 p=.475,\quad \ell=k\omega\cdot1.14/\sqrt m,\quad
 j=\begin{cases}.81\cdot2/(2m-1)&\chi=1,\\ k(b+\omega)/m&\chi=0,\end{cases}\\
 g=\frac{\sqrt m(2\sqrt2\, k(\log(2m)+.58)+5.46)}{2m-1},\qquad
 W=2.26\,\theta_*\sqrt{p(1+1/(2m-1))},\\
 x^2=2(u^2+2w^2+2uk c/\sqrt m),\\
 X=\sqrt{x^2+\chi(W^2-4p\theta_*q_A+4w W)}+\ell+\chi g,\qquad
 Y^*=\sqrt2\, y+J^*,\\
 E=\ell+\sqrt2\,k c/\sqrt m+\chi g,\qquad J^*=\frac{2\sqrt2\, k b}{\sqrt{mL}}+j .
\end{gathered}\tag{3}
$$

We bound the $`q_A`$ term only for even sources. On the two squares, the main constant term is the signed sum of $`\xi\widehat A/m`$ and its reflection. The sole contribution reaching one square from the opposite end comes from $`D^s`$, with norm at most $c/m$. Outside both squares we add the two tails using the triangle inequality. This is the calculation for $x$ in [§2 of the edge correction](../residual_proof/edge.md) with $`\xi\le1`$. More explicitly, we first sum the full squared norms at the separate ends, then split the inner product between the ends over the two squares and their exterior.

The extra matrix for even sources is $`\theta T_n(Q_0)/(n-1)`$. Its norm times $`\sqrt m`$ is at most $W$. The cross term inside the squares is $`-4r_*\xi\theta\langle Q,\widehat A\rangle_*`$. Since both values of $`q_A`$ are negative, $`-4p\theta_* q_A`$ is an upper bound. The exterior contributes at most $4wW$. The quantities $`\ell,j,g`$ bound the errors from §1 of the same appendix using $`n\ge2m`$. Here $E$ measures the error in approximating the constant term only inside the squares, while $`J^*`$ measures the error over the entire domain in restricting the linear term to the two squares. The first term of $`J^*`$ comes from the tail of the first off-diagonal.

## 4. Combining the mixed terms first

Set $`C_*=(\langle R_f,R_v\rangle_F-\langle R_e,R_d\rangle_F/2)/a`$. By reflection parity, the constant–constant and linear–linear inner products vanish. First restrict the linear terms to the two squares and replace the constant terms there by their leading expressions. The remaining inner products give

$$
 \xi^2\left(-2\langle\widehat A_d,\widehat B_v\rangle_*
 -2\langle\widehat A_v,\widehat B_d\rangle_*
 +\langle\widehat A_b,\widehat B_d\rangle_*
 +\langle\widehat A_d,\widehat B_b\rangle_*\right)
 +r_*\xi\theta\langle Q,2\widehat B_v-\widehat B_d\rangle_* .
$$

Substituting $v=d+b/2$ cancels the mixed products between $b,d$ exactly in the first parentheses, leaving only $`-4\langle\widehat A_d,\widehat B_d\rangle_*`$. The second argument of the last inner product is $`\widehat B_b+\widehat B_d`$.

For the error, first multiply the difference in the linear terms by the global bound $X$. Then multiply the difference in the constant terms inside the squares by $`Y^*`$. Hence, with $`L_{ij}=E_i Y_j^*+X_i J_j^*+E_jY_i^*+X_j J_i^*`$,

$$
 -C_*\le 4a_B+p\theta_*(-q_B)_++L_{fv}+L_{ed}/2<.718 .
$$

Finally set $`Z_s^*=\sqrt{X_s^2+3.2^2(Y_s^*)^2}`$. Reflection also makes the constant and linear terms of each source orthogonal, so $`\sqrt m\|R_s\|_F\le Z_s^*`$. Consequently,

$$
 \frac{\|R_f\|_F\|R_v\|_F+\|R_e\|_F\|R_d\|_F/2}{a}
 \le\frac{Z_f^*Z_v^*+Z_e^*Z_d^*/2}{3.199}<3.054 .
$$

The [decomposition with two directions removed](../residual_proof/joint.md) gives $`\Delta F/a=M(n)+(\langle\Pi R_f,\Pi R_v\rangle_F-\langle\Pi R_e,\Pi R_d\rangle_F/2)/a`$. Since $`\Pi`$ is an orthogonal projection, $`2\Pi-I`$ is an isometry and $`\langle\Pi A,\Pi B\rangle=(\langle A,B\rangle+\langle A,(2\Pi-I)B\rangle)/2`$. Inserting the [lower bound on the leading coefficient](../delta_proof/coverage.md), $`M(n)>2.219`$, yields

$$
 \boxed{\frac{F(-a)-F(a)}a>2.219-\frac{3.054+.718}{2}=.333>.33 .}
$$

The positive upper bounds and errors in (2) and (3) attain their maxima at $m=6652$. For $`q_A,q_B`$ we bound only the losses at this width and use lower bounds on the inner products. The script [finish.py](finish.py) computes the bound directly, without rounding intermediate values to the precision shown here. [Computation log](finish.txt)
