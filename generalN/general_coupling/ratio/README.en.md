# Positivity at every size from adjacent ratios alone

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Definitions and order of limits](../audit/README.en.md) · [Integer verification](check.py) · [Record](results.txt)

## Theorem

Let $`n=N-1\ge2`$. Choose arbitrary $`f_1,\ldots,f_n>0`$ and assume only

$$
 (j/(j+1))^{1/5}\le f_{j+1}/f_j\le1\qquad(1\le j<n)
$$

Then

$$
 \boxed{\displaystyle c_N[f]>\frac{9}{625}\,\frac{n}{f_n}>0.}
$$

Thus the central hypothesis holds for both $`b=0.1`$ and $`b=0.2`$. The local exponent may vary freely with distance. The proof checks finitely many rational inequalities. It uses neither the zero of the continuum equation nor the power-law positivity theorem.

## 1. Normalization

Take $`b=1/5,\ s=2b,\ t=1-b,\ h=1/n`$. Count from the exit with $`p=1,\ldots,n`$ and

$$
 a_j=f_j/f_n,\quad k_j=a_j^2,\quad \rho=h\sum_{j=1}^n k_j,\qquad
 Lg(p)=h\sum_{q\ne p} k_{|q-p|}(g_p-g_q).
$$

$`1\le a_j\le(jh)^{-b}`$, $`1\le\rho\le5/3`$.
set $`\langle g,v\rangle=h\sum g_p v_p`$. On the mean-zero subspace solve

$$
 LF=k-\rho,\qquad LU=\rho(n e_n-\mathbf1).
$$

Here $`F`$ is nonincreasing and $`U`$ nondecreasing. In general the action of $`L`$ on adjacent differences has diagonal $`h(\sum_{d\le i} k_d+\sum_{d\le n-i}k_d)`$ in row $`i=1,\dots,n-1`$ and off-diagonal entries
$`-h(k_{i-j}-k_i)`$ for $`j<i`$ and $`-h(k_{j-i}-k_{n-i})`$ for $`j>i`$.
Subtract adjacent rows and sum the differences to obtain this formula. The row sum is $`h(ik_i+(n-i)k_{n-i})>0`$ with nonpositive off-diagonal entries. The minimum principle gives an entrywise nonnegative inverse.

For the correspondence with the initial formula, write $`u^{\rm orig},v^{\rm orig}`$ for the solutions in order from the exit. Up to additive constants
we obtain $`F=-\rho n f_n^2 v^{\rm orig},\ U=\rho n f_n^2(nu^{\rm orig}-v^{\rm orig})`$.
Set $`p<q,\ d=q-p,\ X_{pq}=F_p-F_q,\ Y_{pq}=U_q-U_p`$. Define the weights

$$
\begin{aligned}
 J_{pq}&=dh\,a_d a_p a_q,\qquad
 G_d(m)=h\sum_{j=1}^m(2j+d)h\,a_j a_{j+d},\\
 W_{pq}&=a_d[G_d(n-q)-G_d(p-1)]
\end{aligned}
$$

and extend $`W`$ symmetrically with zero diagonal. The cancellation of intermediate triangles in the initial formula uses only distance dependence. Writing $`W`$ with positive sign toward the exit gives

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}
 =h^2\sum_{p<q}\{J_{pq}(2X_{pq}+Y_{pq})-W_{pq}X_{pq}(X_{pq}+Y_{pq})\}. \tag{1}
$$

Below we prove $`H>1/50`$. The theorem uses constant $`2/(50(5/3)^2)`$.

## 2. Controlling the cross term by reflection

Write $`\mathcal R`$ for $`p\mapsto n+1-p`$, let $`\mathcal P`$ project onto the mean and set $`D=(L+\mathcal P)^{-1}`$. Since $`L+\mathcal P=I+L_{k-1}`$, the matrix $`D`$ is nonnegative and symmetric with unit row sums. On the mean-zero subspace $`L\ge I`$.

Take $`v_p=k_{n-p}-k_{n+1-p}`$ ($`p<n`$) and $`v_n=0`$.
$`\mu=h(k_1-1)=h\sum v_p\le M=h^{3/5}-h`$, $`\lambda=\rho/(\rho+\mu)`$.
Applying $`L`$ gives, up to constants,

$$
 U=\lambda(n e_n+\mathcal RF+Dv).
$$

Applying $`L`$ to the last two terms in parentheses gives the reflection of $`(k_1,k_1,k_2,\dots,k_{n-1})`$ with its mean removed, a nondecreasing right-hand side. Hence the exit contribution of $`Y`$ is at least
$`\lambda B`$, where $`B=h\sum_{p<n}J_{pn}`$.

Let $`Q(g,j)=h^2\sum_{p<q}W_{pq}(g_p-g_q)(j_p-j_q)`$. The cross term in (1) is $`+Q(F,U)`$.
Reflection makes $`W`$ odd, hence $`Q(F,\mathcal RF)=0`$. Also $`W_{pn}\le0`$ gives $`Q(F,n e_n)\ge0`$.
The remaining $`Q(F,Dv)`$ is the inner product of the row quantities
$`S_p=h\sum_q W_{pq}(F_p-F_q)`$ and $`Dv`$.

We repeatedly use the estimate

$$
 G_d(m)\le\frac{[((m+1)h)((m+1+d)h)]^t}{t}
 \qquad(m+1+d\le n). \tag{2}
$$

Indeed, bound the summand by $`\psi(u)=(2u+dh)[u(u+dh)]^{-b}`$.
The derivative has the sign of $`2(1-2b)u(u+dh)-b(dh)^2`$ and changes sign exactly once.
Assign each node an interval of length $`h`$ to its left on the decreasing side and right on the increasing side. The interiors are disjoint and the integral bounds the sum from above. A primitive is $`[u(u+dh)]^t/t`$.
Therefore $`|W_{pq}|\le a_{|p-q|}/t`$.

For $`S_p`$ put $`l=\min(p-1,n-p)`$. Only the first and last $`l`$ points can give negative terms. On either side $`|F_p-F_q|`$ increases with distance and $`a_{|p-q|}`$ decreases. The mean product is at most the product of the means, with the mean of $`a`$ on either side at most $`(lh)^{-b}/t`$. Combining the sides cancels $`F_p`$. For $`l>0`$,

$$
 S_p\ge-\frac{(lh)^{-b}}{t^2}
 \left(h\sum_{q\le l}F_q-h\sum_{q>n-l}F_q\right)
 \ge-\frac{2^b}{t^2}\|F\|_2.
$$

The last step uses Cauchy–Schwarz and $`lh\le1/2`$. It holds also for $`l=0`$.
$`\|F\|_2\le\operatorname{sd}(k)\le\operatorname{sd}(((ph)^{-s})_p)`$.
The latter part follows from the pairwise-difference representation of variance and $`k_p-k_q\le (ph)^{-s}-(qh)^{-s}`$. The right-endpoint sample variance is at most the variance $`20/9`$ of $`x^{-s}`$ under the uniform distribution. At common relative positions within the cells, every pairwise difference is minimized at the right endpoint. Average conditional variance is at most total variance.

Thus choosing $`C=(9/5)\operatorname{sd}(((ph)^{-s})_p)\le 27/10`$ gives $`S_p\ge-C`$.
Since the mean of $`Dv\ge0`$ is $`\mu`$, taking $`y_q=qh`$ gives

$$
 H\ge \lambda(B-C\mu)-Q(F,F)+2h^2\sum_{p<q}J_{pq}X_{pq},
 \qquad B\ge B_0=h\sum_q(1-y_q)a_q . \tag{3}
$$

## 3. Row bounds for negative weights

The following estimate is central to completing the square.

$$
 Q(F,F)\le c\langle F,LF\rangle,\qquad
 c=18/25\ (n\ge2),\quad c=7/10\ (n\ge14). \tag{4}
$$

Set $`g_d=(1-dh)^t/t`$. Equation (2) gives $`W_{p,p+d}\le a_d g_d`$.
Since $`g_d\le 5/4<2c`$ and $`a_d\ge1`$,
$`a_d g_d-c a_d^2\le g_d-c`$.
For fixed $`p`$ the average of $`g`$ increases when only the first $`n-p`$ terms are used. We therefore retain the row length.
Retain the other factor in the product in (2) and put $`m=n-p`$ to obtain

$$
 W_{p,p+d}\le a_d\,((m+1)/n)^{2t}
 \frac{(1-d/(m+1))^t}{t}\qquad(1\le d\le m).
$$

Call the factor apart from $`a_d`$ on the right $`g_{p,d}`$. It decreases with $`d`$.
Jensen's inequality gives an average of $`((m+1)/n)^{2t} 2^{-t}/t<18/25`$.
The trapezoidal sum for a concave function also bounds the average
from above by $`((m+1)/n)^{2t}(25/36+5/(72m))`$.
This expression increases in $`m\ge1`$ and at $`m=n-1,\ n\ge14`$ is at most $`7/10`$.
The opposite monotonicities of this decreasing sequence and the increasing sequence $`X_{p,p+d}^2`$ give
$`\sum_d(W_{p,p+d}-c k_d)X_{p,p+d}^2\le0`$. Summing over all rows proves (4).

## 4. Completing the square with the positive exit term

Let $`L_0=28/25`$ and $`A_c=1/[4(L_0-c)]`$. From $`LF=k-\rho`$,

$$
 \langle F,LF\rangle=h^2\sum_{p<q}(k_p-k_q) X_{pq}
 =h^2\sum_{p<q}k_d X_{pq}^2 .
$$

Use (4) to combine these two forms by subtraction with multiplier $`L_0`$.
Since $`X_{pq}\ge0`$, put $`[u]_+=\max(u,0)`$ to get

$$
 Q(F,F)-2h^2\sum J_{pq} X_{pq}
 \le A_c h^2\sum_{p<q}
 \left[L_0(k_p-k_q)/a_d-2dh\,a_pa_q\right]_+^2.
$$

Set $`r=p/q,\ y=q/n,\ z=y^b a_q\in[y^b,1]`$. From $`a_d\ge a_q\ge r^b a_p`$,
$`(k_p-k_q)/a_d\le a_p(r^{-b}-r^b)`$. After taking the positive part we may bound the common factor $`a_p`$ by $`a_q r^{-b}`$.
This bounds the right-hand side by the following $`P`$.

$$
\begin{aligned}
 \Psi_u(r)&=[L_0(r^{-2b}-1)-2u(1-r)r^{-b}]_+^2,\\
 R_q(u)&=q^{-1}\sum_{p=1}^{q-1}\Psi_u(p/q),\\
 P&=A_c h\sum_{q=1}^n y^{3/5} z^2 R_q(y^t z).
\end{aligned} \tag{5}
$$

The argument uses both the **distance** involving $`1-r`$ and the **amplitude** involving $`a_pa_q`$.

## 5. Rational inequalities for $`2\le n\le512`$

The function $`R_q(u)`$ is nonincreasing and convex for $`u\ge0`$. From $`y^t z\ge y`$
$`z^2R_q(y^t z)\le(1-y)R_q(0)+yR_q(1)`$.
we use $`B_0\ge(1-h)/2`$ and $`\lambda\ge 1/(1+M)`$.
For each $`2\le n\le512`$ the finite routine in [check.py](check.py) checks

$$
 \frac{(1-h)/2-CM}{1+M}
 -\frac58h\sum_q y^{3/5}\{(1-y)R_q(0)+yR_q(1)\}>\frac1{10}
$$

in rational arithmetic. In particular positivity of the numerator justifies using the lower bound for $`\lambda`$ in (3).
Determine the floor of the fifth root scaled by $`D_0=10^8`$ by comparing integer fifth powers. Round the minuend of $`R_q`$ up and its subtrahend down. For the variance subtract the square of a lower bound on the mean from an upper bound on the mean square.

## 6. A uniform check for $`n\ge512`$

Take $`A_c=25/42`$. The function $`\Psi_u(r)`$ is nonincreasing in $`r`$.
Indeed, with $`w=r^{1/5}`$ the quantity $`r^{-2b}-1`$ decreases and
$`(1-r)r^{-b}/(r^{-2b}-1)=w(1-w^5)/(1-w^2)`$ increases. The latter equals $`w+w^3+w^5/(1+w)`$.
Thus the right-endpoint sum $`R_q`$ is bounded above by the integral

$$
 \Pi(u)=5\int_0^1 [L_0(1-w^2)-2u w(1-w^5)]_+^2\,dw
$$

The substitution has canceled the divergent power.

### 6.1. Margin in the continuum bound

The following average exceeds $`1/50`$.

$$
 h\sum_q\left\{(1-y)z y^{-b}-\frac{25}{42}y^{3/5}z^2\Pi(y^t z)\right\}. \tag{6}
$$

We give the finite inequalities verified by large in [check.py](check.py).
Set $`x=y^{1/5}`$ and $`m=512`$ and partition into $`x\in(i/m,(i+1)/m]`$, $`z\in[j/m,(j+1)/m]`$ and $`i\le j<m`$.
With $`X=(i+1)/m,\ Z=(j+1)/m`$ a lower bound on one term is

$$
 (1-X^5)\max(1,j/(mX))
 -\frac{25}{42}X^3 Z^2\Pi\left(\frac{\lfloor k\,i^4j/m^5\rfloor}k\right),\qquad k=1024 .
$$

In the integral of $`\Pi`$, on each $`w\in[l/k,(l+1)/k]`$, bound the expression inside the positive part
from above by taking $`w^2,w`$ at the left endpoint and $`w^5`$ at the right.
Round outward to integers at scale $`D_0`$. Let $`v_i`$ be the minimum over $`j`$ of the lower bound above capped at 1.
Denote the step-function integral in $`y`$ by $`I=\sum_i v_i((i+1)^5-i^5)/m^5`$ and the downward variation by $`V=\sum_i[v_i-v_{i+1}]_+`$.
At each cut $`u`$ the fraction of right-endpoint samples with $`y\le u`$ is $`\lfloor nu\rfloor/n`$. Partial summation thus bounds (6) below by $`I-V/n`$.
The check gives $`I\ge0.033216,\ V\le1.622994`$, proving (6).

### 6.2. Recovery in the first cell

For $`y\ge1/8`$ we have $`q\ge64`$. Retain only the discrepancy on the first cell of the right-endpoint sum.
Taking $`w_0=q^{-1/5}\le0.44`$ and $`u=y^t z`$ gives $`u w_0\le h^{1/5}\le0.29`$.
The square of the positive part is convex. Applying Jensen to the integral over $`[0,w_0]`$ and bounding the right-endpoint sample by $`L_0^2 w_0`$ gives

$$
 \frac{25}{42}(\Pi(u)-R_q(u))\ge
 \frac{25}{42}w_0\{5[L_0(1-w_0^2/3)-u w_0]_+^2-L_0^2\}
 \gt 0.9 w_0 .
$$

Thus restoring $`R_q`$ in place of $`\Pi`$ in (6) gives, by $`z\ge y^{1/5}`$, an improvement
of at least $`0.9h^{1/5}\,h\sum_{y\ge1/8} y^{4/5}\ge0.9h^{1/5}\cdot63/128`$.
Here we used $`y^{4/5}\ge y`$ and the right-endpoint sum.
Meanwhile restoring $`\lambda(B-C\mu)`$ in place of $`B_0`$ in (3) costs
at most $`(B_0+C)\mu\le3.4h^{3/5}`$.
Indeed $`B_0\le\int_0^1(1-y)y^{-1/5}dy=25/36`$.
Since $`3.4 h^{2/5}\le3.4(0.29)^2<0.9\cdot63/128`$, the improvement absorbs every loss.

This proves $`H>1/50`$ and hence the theorem. All checks use integer and rational arithmetic except for initial fifth-root guesses, which are always corrected by integer comparisons.
Run from the repository root as follows.

~~~sh
python -B generalN/general_coupling/ratio/check.py
~~~
