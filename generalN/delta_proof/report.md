---
title: "Column sums of the exact solution and finite-size residuals"
subtitle: "Quantum transport reversal at β = 1 · Subchain width m and number of internal sites n = N − 1"
lang: en
---

**English** · [日本語](../../ja/generalN/delta_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

# Results and remaining range

Set $`a=d/J>0`$, $n=N-1$ and $`\beta=1`$. Write the [criterion of the preceding report](../residual_proof/report.md) as $`\Delta F=F(-a)-F(a)`$. We obtain two results.

1. **Edge errors.** We prove that the column sums $`\delta`$ of the exact solution decay as $`1/\sqrt{\log m}`$. We determine the coefficient and give upper bounds valid for all $`m\ge1852`$. We also bound the third term of the residual extending beyond the edge region for every $`m\ge5000`$.
2. **Sign of the criterion.** Independently of the column-sum estimate, we extend the small-gradient range to $`an\le6.75`$ using the inner product of the diagonal correction and the position weights. Applying the existing certificate for width $1024$ to new gradient intervals extends coverage of all positive gradients from the [earlier range](../claude_residual_proof/report.md) $`N\le3704`$ to

$$
\boxed{14\le N\le14034,\quad a>0\quad\Longrightarrow\quad
 \Delta F/a\ge0.01.}
$$

This relies on the earlier analytical lemmas and computer-assisted proofs. The proof for every combination of $`N\ge14`$ and $`a>0`$ remains incomplete at this stage. The only range outside the explicit intervals is

$$
n\ge14034,\qquad 6.75/n<a<b(n)
$$

where $b(n)$ is given in the table below. The joint limit also excludes some cases without giving explicit intervals.

| Internal sites $n$ | $b(n)$ |
|---|---:|
| $`14034\le n<16384`$ | 0.000481 |
| $`16384\le n<20000`$ | 0.000475 |
| $`20000\le n<24000`$ | 0.000465 |
| $`24000\le n<32000`$ | 0.000460 |
| $`32000\le n<65536`$ | 0.000450 |
| $`65536\le n<131072`$ | 0.000435 |
| $`131072\le n`$ | 0.000425 |

**Remaining sufficient condition.** Take $`m=\lfloor3.2/a\rfloor`$ as in the [reduction to two sequences](../residual_proof/reduction.md). In the range above, $`m\ge6652`$, $`n>(135/64)m>2m`$ and $`3.199<am\le3.2`$. Thus **it suffices to show $`Q_m\le2.18`$ for all $`m\ge6652`$**. We do not use the original bound on $`P_n`$. Whether $`P_n\le2.58`$ holds remains undecided. The next step is to bound the weighted norms of the interior $`\Theta`$ and the linear term, including the diagonal correction.

This report focuses on the column-sum estimate. The combined edition also includes the separate notes on the [third edge term](leak.md), [small-gradient proof](small675.md) and [combination of certificates](coverage.md).

# Explicit bounds on column sums

For the column-sum decay observed in [§4 of the preceding report](../claude_residual_proof/report.md), we obtain the following estimates for every integer $`m\ge1852`$. All logarithms are natural.

$$
\boxed{
\|\delta_b\|_2<\frac{0.828}{\sqrt{\log m+1}},\qquad
\|\delta_d\|_2<\frac{0.253}{\sqrt{\log m+1/2}},\qquad
\|\delta_v\|_2<\frac{0.281}{\sqrt{\log m+1}} .
}
$$

| Column sum | All $`m\ge1852`$ | All $`m\ge5000`$ | $`\lim_{m\to\infty}\sqrt{\log m}\,\|\delta_s\|_2`$ |
|---|---:|---:|---:|
| $b$ | $`<0.284`$ | $`<0.269`$ | $(0.8160,0.8167)$ |
| $d$ | $`<0.090`$ | $`<0.085`$ | $(0.2442,0.2446)$ |
| $v$ | $`<0.097`$ | $`<0.092`$ | $(0.2724,0.2729)$ |

The rightmost intervals enclose the limiting coefficients. We compute them without extrapolating from measured values at finite widths. For example, the observed value $0.767$ at $m=4096$ underestimates the limiting coefficient for $b$.

## 1. Notation and scope

As in the [edge tapering construction](../residual_proof/taper.md), set $`C_{ij}=1/|i-j|`$ with zero diagonal, $`t_i=1/i`$, $`R_m=t^{\mathsf T}t`$ and $`R_\infty=\pi^2/6`$. A prime denotes reflection. For the skew-symmetric solutions of the [commutator equations](../toeplitz_proof/report.md) $`[C,A]=E_1-E_m,\ [C,B]=tt^{\mathsf T}-t't'^{\mathsf T}`$, define

$$
\delta_b=A^{\mathsf T}\mathbf 1,\qquad
\delta_d=(B^{\mathsf T}\mathbf 1-t+t')/R_m,\qquad
\delta_v=\tfrac12\delta_b+\delta_d .
$$

These vectors come from the exact solution before tapering. The width is $m$, and the full length with both ends in place is $`n\ge2m`$. These estimates alone do not imply $`Q_m\le2.18`$ in [condition II](../residual_proof/reduction.md).

## 2. Row sums of the inverse on a finite interval

Write $k$ for the matrix order to distinguish it from the subscript $b$. Fix $`0<z\le4`$, set $`x=2-2\cos\theta`$ and define

$$
w=\frac{\log x-\log z}{x-z},\qquad
f=\frac1w=\int_0^1 x^s z^{1-s}\,ds .
$$

Let $`T_k(g)`$ denote the Toeplitz matrix with symbol $g$ and $`g_j`$ the Fourier coefficient of index $j$. Set $`W_k=T_k(w)`$. Denote the upper-left entry of $`W_k^{-1}`$ by $`r_k`$ and the first row sum by $`\alpha_k`$. The notation $`\alpha_k`$ in this section is distinct from the tapering coefficient $`1/(2R_m)`$.

$$
c(k)=\mathbf1^{\mathsf T}W_k^{-1}\mathbf1,\qquad
D_k=z r_k/\alpha_k^2,\qquad c(0)=0.
$$

By [§4 of the even-component lemma](../residual_proof/Z_bounds.md), $`c(k)-c(k-1)=z/D_k`$ is positive and nonincreasing. For any $`k\ge2`$ we obtain the following new upper bound.

$$
\boxed{\quad
u=2H_{k-1}+\log z>0\quad\Longrightarrow\quad
\frac1{D_k}\le\frac1u+\frac{3.29}{u^3}.
\quad} \tag{1}
$$

### Comparing increments

Set $`C_f(k)=\mathbf1^{\mathsf T}T_k(f)\mathbf1`$. We show that the difference $`C_f(k)-c(k)`$ is nondecreasing in $k$. This monotonicity bounds the increment directly without first estimating the average row sum.

First replace $f$ by $`f+\epsilon`$ and replace $w$ in $c(k)$ by $`1/(f+\epsilon)`$, where $`\epsilon>0`$. In the quadratic form of the doubly infinite convolution, fix the entries on $`1,\ldots,k`$ at $1$ and minimize over exterior $`\ell^2`$ sequences. The Schur complement formula gives the regularized $c(k)$ as the minimum.

For $`j\ge1`$, $`f_j\le0`$ and $`f_{j+1}\ge f_j`$. Indeed, by the integral representation in [Part I, §2.2](../toeplitz_proof/report.md), $`-f_j`$ is a nonnegative mixture of geometric sequences. Also $`\sum_{j\ne0}|f_j|=f_0`$. The total energy is $`\epsilon\|u\|_2^2`$ plus the sum of $`(-f_{j-i})(u_i-u_j)^2`$ over all $`i<j`$. Clipping each entry to $`[0,1]`$ cannot increase the energy. The unique minimizer is reflection-symmetric, so its exterior values take the form $`u_{1-i}=u_{k+i}=v_i`$ for $`i\ge1`$.

The energy decrease relative to zero extension is

$$
2\max_{\substack{v\in\ell^2\\0\le v_i\le1}}
\{2h_k^{\mathsf T}v-v^{\mathsf T}F_kv\},\qquad
(h_k)_i=-\sum_{l=0}^{k-1}f_{i+l},\quad
(F_k)_{ij}=f_{i-j}+\epsilon\mathbf1_{i=j}+f_{k+i+j-1}.
$$

Let $`\Delta`$ denote the difference from $k$ to $k+1$. Then $`\Delta F_k`$ is entrywise nonnegative and telescoping gives $`\sum_{j\ge1}(\Delta F_k)_{ij}=-f_{k+i}=(\Delta h_k)_i`$. Thus for every admissible $v$ we have $`v^{\mathsf T}\Delta F_k v\le (\Delta h_k)^{\mathsf T}v`$. The maximum is therefore nondecreasing. Since $`1/(f+\epsilon)\le w`$ and $w$ is integrable, taking $`\epsilon\downarrow0`$ at fixed $k$ gives the required monotonicity. Consequently for $`k\ge2`$,

$$
\frac{z}{D_k}\le C_f(k)-C_f(k-1)= f_0+2\sum_{j=1}^{k-1}f_j .
$$

### Finite sums of Fourier coefficients

Let $`g_j(s)`$ denote the coefficient of index $j$ of $`x^s`$. For $`0<s<1`$, integrating the derivative of $`x^s\sin(\theta/2)\cos((j-1/2)\theta)`$ from $0$ to $`\pi`$ yields $`(j+s)g_j=(j-1-s)g_{j-1}`$. Induction gives

$$
g_0+2\sum_{j=1}^{k-1}g_j
=g_0\prod_{j=1}^{k-1}\frac{j-s}{j+s}\le g_0 e^{-2sH_{k-1}} .
$$

Applying Parseval's identity to $`(1-\rho e^{i\theta})^s`$ and taking $`\rho\uparrow1`$ gives

$$
g_0(s)=\sum_{j\ge0}\binom{s}{j}^2
\le 1+\zeta(2)s^2,
$$

since for $`j\ge1`$ the absolute binomial coefficient is $`(s/j)\prod_{l=1}^{j-1}(1-s/l)\le s/j`$. Dividing the increment above by $z$ and integrating in $s$ gives

$$
\frac1{D_k}\le
\int_0^1(1+1.645s^2)e^{-us}ds
\le\int_0^\infty(1+1.645s^2)e^{-us}ds ,
$$

which proves (1).

## 3. Cancellation in odd modes

Order the eigenvalues $`\lambda_i`$ of $C$ from largest to smallest. Let $`\sigma_i=(-1)^{i-1}`$ denote the reflection parity and $`v_i`$ the real orthonormal eigenvectors. Set $`p_i=v_i^{\mathsf T}e_1>0`$, $`q_i=v_i^{\mathsf T}t/p_i`$ and $`z_i=e^{-\lambda_i}`$. In what follows evaluate $`r_k,D_k`$ and related quantities at $`z=z_i`$.

Odd modes have even index $i$. By [§3 on edge tapering](../residual_proof/taper.md) and [equations (3) and (4) of the even-component lemma](../residual_proof/Z_bounds.md), both vectors vanish on even modes. On odd modes,

$$
v_i^{\mathsf T}\delta_b=p_i\alpha_{m+1},\qquad
v_i^{\mathsf T}\delta_d=-\frac{q_i^2}{R_m}p_i\alpha_{m+1},\qquad
\frac{m}{m+1}(2-z_i/2)\le m q_i p_i^2\le 2-z_i/2 .
$$

Set $`U=W_{m+2}^{-1}`$ and $h=m+1$ with indices $`0,\ldots,h`$. For odd modes $`1/q_i=U_{00}-U_{0h}`$ and $`r_{m+1}=U_{00}-U_{0h}^2/U_{00}\le1/q_i`$. Thus for any real $`b_0,d_0`$ we have

$$
\begin{aligned}
\|b_0\delta_b+d_0\delta_d\|_2^2
&=\frac1m\sum_{i\ {\rm even}}
\frac{z_i (m q_i p_i^2)\, r_{m+1}q_i}{D_{m+1}}
\left(\frac{b_0}{q_i}-\frac{d_0 q_i}{R_m}\right)^2\\
&\le \frac1m\sum_{i\ {\rm even}}
\frac{z_i(2-z_i/2)}{D_{m+1}}
\left(\frac{b_0}{q_i}-\frac{d_0 q_i}{R_m}\right)^2 .
\end{aligned} \tag{2}
$$

For $v$ in particular, substitute $`(b_0,d_0)=(1/2,1)`$. Bounding the two vectors separately and adding would lose the square of this difference.

### Endpoint coefficient for odd parity

Set $`q(z)=\exp\langle\log w\rangle`$. This is $`q(-\log z)`$ from the [limiting functions](../residual_proof/symbols.md), with the average taken over the angle. For odd modes,

$$
\boxed{\quad \frac1{q(z_i)}\le\frac1{q_i}
\le\frac1{q(z_i)}+\frac{1.34}{m}.\quad} \tag{3}
$$

The right inequality follows from the mean-logarithm lower bound $`1/U_{00}\ge q(z_i)`$ and [equation (3) of the diagonal lemma](../residual_proof/diagonal.md). To prove the left inequality, observe that $`q_i`$ is half the minimum energy of $`W_{m+2}`$ with endpoints fixed at $1,-1$. The infimum over finite one-sided sequences with first entry fixed at $1$ is $`q(z_i)`$ by [§3 of the proof of the limit](../residual_proof/symbols.md).

Extend any such sequence $a$ by zero, retain the part $`0\le j<h/2`$ and reflect it oddly about $h/2$. Set any integer midpoint to zero. The matrix $W$ is a nonnegative mixture of kernels $`\rho^{|i-j|}`$ with $`0<\rho<1`$. For each kernel half the reflected energy is

$$
\sum_{i,j<h/2}a_i a_j\big(\rho^{|i-j|}-\rho^{h-i-j}\big)
$$

which is at most the original total energy. Indeed, choose unit vectors $`e_y`$ with Gram kernel $`\rho^{|y-y'|}`$. Projecting away the component along the central vector $`e_{h/2}`$ makes the left and right families orthogonal. The preceding expression is what remains of the original squared norm after dropping the central direction and the right half. To construct this Gram representation, order any finite set of real points, multiply the preceding unit vector by $`\rho^{\text{distance between points}}`$ and add a component in a new orthogonal direction to restore length $1$. Integrating over the kernels and taking the infimum over $a$ yields $`q_i\le q(z_i)`$.

## 4. Interval arithmetic for all widths

Write $`t=\log m`$ and $`t_0=\log1852`$. With $`y_i=\theta_i/\pi`$ and $`z_i=4\sin^2(\theta_i/2)`$, [§3 of the even-component lemma](../residual_proof/Z_bounds.md) gives $`(i-1)/m\le y_i\le i/(m+1)`$. For odd modes $`i\ge2`$, hence $`z_i\ge4/m^2`$. The inequality $`H_m-\log m>0.575`$ follows from $`H_{500}-\log501>0.575`$ and integral comparison. Thus, setting $`\lambda=-\log z`$ gives

$$
u=2H_m-\lambda\ge u_0=\max(2.53,\,2t_0+1.15-\lambda).
$$

Match $`(b_0,d_0)=(1,0),(0,1),(1/2,1)`$ with $`\sigma=1,1/2,1`$, respectively. By (1),

$$
\frac{t+\sigma}{D_{m+1}}\le
\left(\frac12+\frac{(\sigma-0.575+\lambda/2)_+}{u_0}\right)
\left(1+\frac{3.29}{u_0^2}\right)=J_\sigma(\lambda).
$$

Thus to bound each summand in (2) after multiplying by $`(t+\sigma)`$, it suffices to bound the following expression from above.

$$
z(2-z/2)\,J_\sigma(\lambda)
\left(\frac{b_0}{q_i}-\frac{d_0q_i}{R_m}\right)^2 \tag{4}
$$

For $`q_i`$ use (3) and take $`R_\infty-1/1852\le R_m\le R_\infty`$.

The script [delta.py](delta.py) reuses the inner integral from the [limiting integral check](../residual_proof/limit.md) to enclose $q(z)$. We used inner subdivision parameter $96$ and $M=8192$ equal outer subintervals. On each interval of $y$, $q(z)$ is nonincreasing, so take the interval hull of the two endpoint enclosures. Arb interval arithmetic controls rounding.

Assign the contribution of each even $i$ to $`[(i-2)/m,i/m]`$. The weight $1/m$ in (2) then corresponds to half the integration measure. For $x$ in this interval, $`x-1/m\le y_i\le x+2/m`$. Thus for each $x$ cell use the maximum upper bound over neighboring cells up to $`\lceil M/1852\rceil`$ cells to the left and $`\lceil2M/1852\rceil`$ to the right. If $m$ is odd, cover the unused right end by a nonnegative upper bound as well.

For small angles $`0<y<1/1024`$ we have $`z<1/20000`$ and $`\lambda>9.9`$. Also $`q_i\ge1/4`$ and $`q_i\le q(z)\le\phi(\lambda)\le1+\lambda`$, where the final two inequalities follow from concavity of $`\log\phi`$ and $`\langle\log x\rangle=0`$. In all three cases the absolute value of the expression in parentheses is at most $`1+\lambda`$. Since $`J_\sigma\le\lambda`$, expression (4) is bounded by $`2e^{-\lambda}(1+\lambda)^2\lambda<0.12`$. Omitting $`J_\sigma`$ gives a bound below $0.012$. Both can be checked at $`\lambda=9.9`$.

Rounding up the results gives strict upper bounds of $0.827734,0.252333,0.280638$ for $`(t+\sigma)^{1/2}\|\delta_s\|_2`$, respectively. We also check the width-dependent bounds from the rounded coefficients at the beginning. [Computation log](delta.txt)

## 5. Decay rate and limiting coefficients

For fixed $`z>0`$,

$$
\frac{2\log k}{D_k}\longrightarrow 1 .
$$

Indeed, (1) gives the upper limit. Summing the same estimate over orders and combining it with $`c(k)\ge kz/(2\log k+1.16)`$ from [§4 of the even-component lemma](../residual_proof/Z_bounds.md) gives $`c(k)\sim kz/(2\log k)`$. In that sum, bound the terms through $`k/(\log k)^2`$ by the first increment. For the rest, $`\log j/\log k\to1`$ holds uniformly. Monotonicity of the increments gives $`1/D_k\ge(c(2k)-c(k))/(kz)`$ and hence the lower limit. These comparisons are uniform on $`z\in[\eta,4]`$ for every $`\eta>0`$.

In the equality in (2), $`r_{m+1}q_i=1+U_{0h}/U_{00}`$ converges uniformly to $1$ on this range. By (3), the convergence $`q_i\to q(z_i)`$ is uniform as well. Only even indices occur, so the angular density is one half. The bound in §4 makes the contribution from small $z$ uniformly negligible. Thus, with $`z=2-2\cos\theta`$,

$$
\boxed{\quad
\lim_{m\to\infty}\log m\,\|b_0\delta_b+d_0\delta_d\|_2^2
=\frac{1}{4\pi}\int_0^\pi z(2-z/2)
\left(\frac{b_0}{q(z)}-\frac{d_0q(z)}{R_\infty}\right)^2d\theta .
\quad} \tag{5}
$$

Integrating over the angular cells of §4 without widening them and taking square roots gives the intervals in the last column of the opening table. Since $`z(2-z/2)=2\sin^2\theta`$, we can integrate the cross term directly to obtain

$$
\lim_{m\to\infty}\log m\,\langle\delta_b,\delta_d\rangle
=-\frac{1}{4R_\infty}.
$$

## 6. Application to the residuals

Let $`L=m-1,\ f_i=(m-i)/L,\ F=\operatorname{diag}(f_i)`$. For the decomposition $`S-K=\Theta-P`$, $`P_{ij}=\operatorname{sgn}(j-i)\delta_j`$ from [§4.2 of the preceding report](../claude_residual_proof/report.md), set $`d(M)=\sqrt{3/m}\,\|MF+FM^{\mathsf T}\|_F/2`$. Up to sign, the entries of $`P F+F P^{\mathsf T}`$ are $`f_j\delta_j-f_i\delta_i`$. Thus

$$
d(P)^2=\frac32\left(\|F\delta\|_2^2-\frac{(\sum_i f_i\delta_i)^2}{m}\right)
\le \frac34\|\delta\|_2^2,\qquad
|d(S-K)-d(\Theta)|\le d(P).
$$

The inequality uses the odd parity of $`\delta`$ and the fact that reflection takes $f$ to $1-f$. This bounds a difference of norms without assuming orthogonality to $`\Theta`$.

Let $`T_{2,s}`$ denote the second term on the rectangle $`i\le m<j`$ in [edge tapering formula (2)](../residual_proof/taper.md). The estimate in that appendix gives

$$
\sqrt m\,\|T_{2,s}\|_F\le\sqrt{\frac{m}{2L}}\,\|\delta_s\|_2 .
$$

For all $`m\ge5000`$ the right-hand side is below $0.191,0.061,0.066$ for $b,d,v$, respectively.

We can also bound the first term directly. Here set $`\alpha=1/(2R_m)`$, $`\ell_{b,i}=-\alpha\sum_{k\ge i}k^{-2}`$, $`\ell_{d,i}=2\alpha/i+\ell_{b,i}`$ and $`\ell_v=\ell_d+\ell_b/2`$. With $`c_b=c_d=1,\ c_v=1/2`$ we have $`|\ell_{s,i}-\ell_{s,i+1}|\le c_s\alpha/i^2`$. Set $`r=m-i,\ q=j-m`$. Write the numerator as $`(1-f_i^2)(\ell_j-\ell_i)+f_i^2(\ell_j-\ell_{r+1})`$ and sum the inequalities $`1/k^2\le1/(k-1/2)-1/(k+1/2)`$ to obtain

$$
|(T_{1,s})_{ij}|\le
\frac{c_s\alpha}{L(j-1/2)}
\left(1+f_i+\frac{f_i(q+L-r)}{q+r}\right)
=\frac{c_s\alpha}{L(j-1/2)}
\left(2+(2f_i-1)\frac{q}{q+r}\right).
$$

At fixed $q$ square the parentheses and average over $`r=0,\ldots,L`$. Since $`2f_i-1=2r/L-1`$ changes sign under reflection and $q/(q+r)$ decreases, pairing $r$ with $L-r$ makes the sum of the cross terms nonpositive. Use $`q/(q+r)\le1`$ for the remaining squares. The mean of $`(2r/L-1)^2`$ is $(L+2)/(3L)$. The midpoint rule gives $`\sum_{j>m}(j-1/2)^{-2}\le1/m`$, so

$$
\|T_{1,s}\|_F\le\frac{c_s\alpha}{L}
 \sqrt{4+\frac{L+2}{3L}} .
$$

This bounds the rectangle at one end before diagonal correction.

Add the [third-term estimate](leak.md). For all $`m\ge5000`$ the following are upper bounds on the Frobenius norms multiplied by $`\sqrt m`$. For the first term we used $`\alpha<0.305`$.

| Source | First term | Second term (column sums) | Third term | Entire rectangle |
|---|---:|---:|---:|---:|
| $b$ | .009 | .191 | .078 | .278 |
| $d$ | .009 | .061 | .075 | .145 |
| $v$ | .0045 | .066 | .075 | .146 |

The table excludes the transpose, the region where both indices exceed $m$, renormalization by $`1/\alpha`$ and the nearest-neighbor diagonal correction. The bound on $`t_s`$ in the [edge correction](../residual_proof/edge.md) must include these contributions.

## 7. Retaining the position weights in the interior

We now relate the bound on $`\delta`$ to the interior problem. The following lemma lets us use the approximations in [§§2 and 5 of the proof of the limit](../residual_proof/symbols.md) at finite widths. Set $`\lambda(\theta)=-\log(2-2\cos\theta)`$, $`C=T_m(\lambda)`$ and $`|M|_*=\|M\|_F/\sqrt m`$. For the norm of a function with exponent $2$, use the probability measure on the circle.

For every Lipschitz function $`\psi:[-\log4,\infty)\to\mathbb R`$,

$$
\left|\psi(C)-T_m(\psi\circ\lambda)\right|_*
\le \operatorname{Lip}(\psi)
\sqrt{2(R_\infty-R_m)+2H_m/m}
\le\operatorname{Lip}(\psi)\sqrt{\frac{2H_m+2}{m}} .
$$

Indeed, let $`v_i`$ be orthonormal eigenvectors of $C$ and let $`\widehat v_i`$ be the Fourier polynomial with those entries as coefficients. Applying the matrix on the left to $`v_i`$ gives a finite set of Fourier coefficients of $`(\psi(\lambda_i)-\psi(\lambda))\widehat v_i`$. Extending the sum of squares to all coefficients gives an upper bound of $`\langle(\lambda_i-\lambda)^2|\widehat v_i|^2\rangle`$ times the squared Lipschitz constant. By $`\langle\lambda|\widehat v_i|^2\rangle=\lambda_i`$ and $`\sum_i|\widehat v_i|^2=m`$, the sum over all columns before this factor is $`m\langle\lambda^2\rangle-\|C\|_F^2`$.

For a reflection-invariant matrix $M$, write

$$
e_\psi(M)=|M-\psi(C)|_*+
\operatorname{Lip}(\psi)\sqrt{(2H_m+2)/m},\qquad
\mu_j=\frac1m\sum_{i=1}^m f_i^j
$$

Then the following estimates hold.

$$
\begin{aligned}
d(M)&\le\sqrt{3\mu_2}\,\|\psi\circ\lambda\|_2+
                  \sqrt{3/2}\,e_\psi(M),\\
|FMF|_*&\le\sqrt{\mu_4}\,\|\psi\circ\lambda\|_2+
                  e_\psi(M)/\sqrt2,\\
\mu_2&=\frac{2L+1}{6L},\qquad
\mu_4=\frac{(2L+1)(3L^2+3L-1)}{30L^3}.
\end{aligned}
$$

For the Toeplitz part, the sum of squares in each column is at most the integral of the squared symbol. The second inequality also uses $`f_i^2 f_j^2\le(f_i^4+f_j^4)/2`$. The remainder $`E=M-T_m(\psi\circ\lambda)`$ is reflection-invariant, and $`f_i^2+(1-f_i)^2\le1`$ gives $`|EF|_*^2\le |E|_*^2/2`$. This proves both estimates.

Thus for the constant term apply the first inequality to $`\Theta`$ and add $d(P)$ from §6. For the linear term apply the second inequality to $`[X,W]`$. This retains weights close to $1/3,1/5$ on the leading parts even at finite widths. It remains to bound $`|M-\psi(C)|_*`$ and the diagonal correction to the required accuracy.
