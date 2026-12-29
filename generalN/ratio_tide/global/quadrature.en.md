# Residuals and quadrature errors for 94 breakpoint positions

**English** · [日本語](quadrature.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

These details reproduce the node enclosures in [Theorem 1](README.en.md). Set $`0.08\le u\le1`$, $`b=b_*`$, $`s=2b,\ a=1-s,\ q=1-b`$ and $`F=F_u,\ P=F^2,\ A=\int P`$. Since $`0.22963<b<0.22964`$, we may use $`b\le0.23`$ for each upper bound. We apply the quadrature method of the [earlier proof by triangular subdivision](../../ratio_next/upper/README.en.md) to nonuniform spacing, including $`u<1/2`$.

## 1. Quantities to evaluate

For $`G(d,p)`$ in the [definition](../../ratio_wave/variation/README.en.md) set $`y=p+d,\ M_d=b(u-d)_+^2 F(u-d)/(q(2-b))`$, with the convention $`M_d=0`$ if $`u-d\le0`$. Splitting the integral at $`u-d,u`$ gives

$$
 G(d,p)=\begin{cases}
 pF(p)yF(y)/q& y\le u,\\
 M_d+pF(p)(2p/(2-b)+d/q)&p\le u<y,\\
 M_d+py+bu^2/(2-b)+bud/q &u<p .
 \end{cases}
$$

Set $`W(x,y)=F(d)(G(d,1-\max(x,y))-G(d,\min(x,y)))`$ and $`T(x)=F(1-x)G(1-x,x)`$. For a trial function $`v`$ define

$$
 \begin{aligned}
 Z(x)&=\int P(d)v(y)\,dy,\quad J(x)=\int(y-x)F(d)F(y)\,dy,\\
 U(x)&=\int W(x,y)(v(x)-v(y))\,dy,\qquad d=|x-y|,\\
 m(x)&=\int P(d)\,dy,\qquad V(x)=m(x)v(x)-Z(x)-P(x)+A,\\
 V_1&=Av(1)-Z(1)-1+A,\qquad I=\int T .
 \end{aligned}
$$

Compute $`m(x)`$ from $`\int_0^xP+\int_0^{1-x}P`$. Here $`V_1`$ is the residual for the left limit $`v(1)`$. If we replace $`v(1)`$ by $`v(1)-V_1/A`$ at that single point, the trial value is

$$
 H_v=\int\left(\tfrac12F(x)F(1-x)+T(x)(v(x)-v(1))
      +F(x)J(x)(2v(x)-v(1-x))-v(x)U(x)\right)dx+IV_1/A .
$$

Suppose $`\epsilon=\|V\|_2<0.001`$. Subtract a constant to match the means. Then $`\|z-v\|_L\le\epsilon`$. At the corrected endpoint the observation error is at most $`\|P\|_2\epsilon/A\le1.91\epsilon`$. Using $`\|z\|_L\le2.332`$ in the quadratic term of the [existing error estimate](../../ratio_next/upper/README.en.md), §2, gives

$$
 |H[F]-H_v|\le\frac{\epsilon}{0.77}
 \left(1.91/0.77+4/0.73+2\cdot2.332+\epsilon\right)<17\epsilon .
$$

The last strict inequality applies when $`\epsilon>0`$. The normalization gives $`F(x)\le x^{-b}`$, so we may use the constants for $`C=1`$.

## 2. Trial function and subdivision

The [integer table](trials.txt) is whitespace-delimited. Each row starts with $`10^6u`$, followed by the polynomial degree $`d_0`$, the number $`k`$ of fractional powers, the number $`l`$ of terms in the polynomials multiplying these powers, the outer maximum index and step size scaled by a thousand for the step, then the corresponding inner index and scaled step. The remaining coefficients are integers scaled by $`10^{15}`$. For $`u\le0.76`$ use $`0,u,1-u,1`$ and for $`u>0.76`$ use $`0,u,1`$, sorting in increasing order and removing duplicates. Using the local coordinate $`t`$ from the left of each interval, write the trial function as

$$
 v(x)=p_0(t)+\sum_{j=1}^k\left(t^{\lambda_j}p_j(t)+(1-t)^{\lambda_j}r_j(1-t)\right)
 +\mathbf1_{\text{first interval}} P(x)/A,\qquad
 \lambda_j=ja-\mathbf1_{j\ge2}
$$

The coefficients are listed by interval from left to right in the order $`p_0,p_1,\ldots,p_k,r_1,\ldots,r_k`$, from low to high degree within each polynomial. We have $`d_0\le11,\ k\le4,\ l\le5`$ and the sum of the absolute coefficients is at most 32 on each interval. We assume no rounding accuracy for the weighted least-squares fit used in [numerical candidate generation](fit.py).

**Subdivision of the domain.** Split the outer variable $`x`$ at those points of $`0,u,1-u,2u,1-2u,1`$ that lie in $`[0,1]`$. Split the inner variable $`y`$ at those points of $`0,u,1-u,x,x-u,x+u,1`$ that lie in $`[0,1]`$. The order of the inner endpoints stays fixed on each outer interval. Hence the trial-function intervals at $`x,y`$, the ordering of $`d`$ and $`u`$, and the branch of $`G`$ are fixed in each region. Omit zero-length intervals and parametrize the outer and inner intervals linearly from the left by $`t,l\in(0,1)`$ respectively. For $`Z(1)`$ in $`V_1`$ use only the inner subdivision at $`x=1`$.

For each real variable use $`\sigma(w)=e^w/(1+e^w)`$ and apply the infinite trapezoidal rule with the derivative of the transformation included. For the inner integral, evaluate all regions together for each $`x`$. For the outer integral, sum all intervals. Denote the finite-sum operator by $`S`$. We do not renormalize by adjusting for $`S[1]`$.

## 3. Analytic truncation error

For step $`h`$ and maximum index $`n`$ use §4 of the [proof of the infinite trapezoidal rule](../../ratio_next/upper/README.en.md). Suppose the absolute integral after transformation is at most $`M`$ on both boundary lines $`|\Im w|=2.4`$ and the absolute value on the real axis before transformation is at most $`B\min(t,1-t)^{-\gamma}`$. Then

$$
 {\rm Trap}(M,h)=\frac{2M}{e^{4.8\pi/h}-1},\qquad
 {\rm Tail}(B,\gamma,n,h)=\frac{4B e^{-(1-\gamma)nh}}{1-\gamma}
$$

gives an error bound by summing the terms. For each variable the following constants apply to **the sum over all regions including interval lengths**. Where there are several tail terms, add their bounds.

|Integral|$`M`$|$`(B,\gamma)`$|
|---|---:|---|
|Inner $`Z`$|$`10^{10}`$|$`(650,0.46)`$|
|Inner $`J`$|$`2000`$|$`(24,0.46)`$|
|Inner $`U`$|$`4\cdot10^{11}`$|$`(3000,0.46)`$|
|Outer $`V^2`$|$`10^{19}`$|$`(600000,0)`$|
|Outer $`T`$|$`2000`$|$`(2,0.23)`$|
|Corrected integrand for outer $`H_v`$|$`3\cdot10^{19}`$|$`(30000,0.46),(750,0.69)`$|

Multiply each inner row error by $`x^{-s}`$ as well. For $`V_1`$ take $`x=1`$.

### Complex strip

Keep the other variable real. Each nonzero base raised to a power is a nonnegative linear combination of $`t,1-t`$ or $`l,1-l`$. The ratio of its magnitude to its original positive value lies between $`1/3`$ and 3. The ratio of the absolute derivatives of the logistic transformation is at most 9. Under deformation of the outer variable the inner width likewise has a factor of at most 3. Below, $`x,y,d`$ denote real coordinates corresponding to the real parts.

We have $`|F(x)|\le2x^{-b},\ |P(x)|\le2x^{-s},\ |G|\le40,\ |T|\le80(1-x)^{-b},\ |W|\le160d^{-b}`$. To bound $`G`$ use $`|u|,|d|,|p|,|p+d|,|u-d|\le3`$ in the expressions in §1, bounding $`pF(p)`$ by $`3`$ for instance. The bound $`|v(x)|\le N x^{-s},\ N=6\cdot10^6`$ follows from $`32\cdot3^{11}+2<N`$. The row integrals of $`d^{-s},d^{-s}y^{-s},d^{-b}y^{-s}`$ are at most $`4,19,8`$ respectively, by direct integration or Cauchy–Schwarz. Including the factor 3 for the inner width but deferring the factor 9 for the logistic derivative gives

$$
 |Z|\le3\cdot2 N\cdot19,\quad |J|\le3\cdot3\cdot2\cdot2\cdot2,\quad
 |U|\le3\cdot160N\cdot12\,x^{-s}.
$$

For $`J`$ we used $`d^{1-b}\le1`$. Including the factor 9 gives the inner constants in the table. When deforming the outer variable, these bounds and an integrable majorant in the inner variable give holomorphy after integration.

We have $`|m|\le24`$. On the first trial interval write $`m v-P=m(v-P/A)+(m-A)P/A`$. Then $`|m-A|\le24x^a`$. Indeed, split the integrals of length $`x`$ at the origin and terminal end at the breakpoint, using a factor of 3 for each width and 2 for $`P`$. Both real integrals are at most $`x^a/a`$. The other trial intervals satisfy $`x\ge0.08`$. Thus $`|V|\le24N+3\cdot2N\cdot19+4000`$ gives the constant for $`V^2`$ in the table. In $`H_v`$ subtract $`IP^2/A^2`$ from $`vU`$ and restore it using the exact moment $`M_4=1+2su/(1-2s)`$. Since the integral of $`x^{-2s}`$ is at most 13, the absolute integral on the strip is at most $`9N\cdot3\cdot160N\cdot12\cdot13`$ for the $`vU`$ term. The remaining terms together contribute at most $`9\cdot10^{15}`$. These estimates use the constants above, $`|v(1)|\le33`$ and Cauchy–Schwarz to bound the integral of a product of powers at opposite endpoints by 13.

### Real axis

Let $`\ell`$ be the width of an inner interval and set $`\mu=\min(l,1-l)`$. Since $`d,y\ge\ell\mu,\ \max(y,d)\ge x/2`$,
we have $`\ell d^{-s}y^{-s}\le3 x^{-s}\mu^{-s}`$. By $`|v|\le33x^{-s},\,|W|\le1.3d^{-b}`$ and the maximum of six inner intervals, the three inner rows require only the coefficients $`6\cdot33\cdot3,\ 6\cdot2,\ 6\cdot2\cdot33\cdot4`$. The bound $`|V|\le2.6\cdot32+33\cdot19+10`$ follows from cancellation on the first interval and $`P\le 0.08^{-s}`$ elsewhere.

Set $`M_W(x)=\int W(x,y)\,dy`$. The [row-sum proof](../../ratio_crest/upper/transfer.en.md) gives $`|M_W-I|\le20x^{1-b}`$, and we also have $`|M_W|\le2.6`$. To obtain $`|v^2-P^2/A^2|\le1156x^{-s}`$, expand on the first trial interval and use $`P\le 0.08^{-s}`$ elsewhere. Thus

$$
 |vU-IP^2/A^2|\le
 (1156\cdot2.6+20+33\cdot1.3\cdot8\cdot33)x^{-s}<16000x^{-s}.
$$

For the remaining terms we have $`|J|\le1.3,\ T(x)\le1.3(1-x)^{-b}`$. Each term is a product of negative powers of $`x`$ and $`1-x`$, with total exponent magnitude at most $`3b`$. Applying the weighted arithmetic–geometric mean inequality to bound each product by a convex combination of $`x^{-3b}`$ and $`(1-x)^{-3b}`$ gives a coefficient sum at most $`1+1.3(99+33+33)`$.

**Sum including outer widths.** Order the intervals increasingly and write $`L_i`$ for the left endpoints and $`w_i`$ for the widths. Since $`x_i=L_i+w_it\ge (L_i+w_i)t`$,

$$
 \sum_i w_i x_i^{-\gamma}\le \frac{t^{-\gamma}}{1-\gamma}.
$$

Here we used a right endpoint sum comparison. For $`1-x_i`$ reverse the order. Thus we may use $`16000/0.54<30000`$ for the quadratic term and $`(1+1.3\cdot165)/0.31<750`$ for the rest. For $`T`$ alone we have $`1.3/0.77<2`$.

## 4. Transferring errors from the finite sums

The [output](sums.txt) records the integer position, upper bounds on $`S[\widehat V^2]`$ and $`|\widehat V_1|`$, a lower bound on $`\widehat H`$ defined below, and an upper bound on $`Q_0=S[P^2]`$. The 16 central points have an additional final upper bound on $`|\widehat H|`$. A hat means that the inner integral has been replaced by its finite sum.

$$
 \widehat H=S\bigl[\tfrac12F(x)F(1-x)+T(x)(v(x)-v(1))
      +F(x)\widehat J(x)(2v(x)-v(1-x))-v(x)\widehat U(x)\bigr]
      -S[T]\cdot(M_4-Q_0)/A^2+S[T]\widehat V_1/A .
$$

In this calculation $`Q_0`$ is the exact finite-sum value, enclosed by ball arithmetic.

Denote the six error bounds in the table in order by $`e_Z,e_J,e_U,e_V,e_T,e_H`$. By symmetry of the outer subdivision,

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]\le q_0=Q_0/u^{0.92} .
$$

The triangle inequality for positive weights and Cauchy–Schwarz give

$$
 \begin{aligned}
 \|V\|_2&\le\sqrt{S[\widehat V^2]+e_V}+\sqrt{q_0}e_Z,\\
 |H_v-\widehat H|&\le e_H+(13+Q_0+|\widehat V_1|)e_T
        +2e_Z+q_0(99e_J+33e_U).
 \end{aligned}
$$

We used $`I<1.122`$ and $`M_4<13`$ and handled reflected mixed powers by the symmetry above. The [cross-check](check.py) uses these two expressions and the estimates of §1. It checks that the residual bound is below $`0.001`$ at every point.

## 5. Interval computation in binary64

[sums.cpp](sums.cpp) computes with pairs consisting of a center and a nonnegative radius. Each operation rounds the center to nearest. Radius propagation uses $`r_a+r_b`$ for addition and subtraction and $`(|a|+r_a)r_b+|b|r_a`$ for multiplication. For division with $`b>r_b`$ and rounded quotient $`y`$, use $`(r_a+|y|r_b)/(b-r_b)`$. In each case add $`2\cdot10^{-16}`$ times the absolute rounded center, multiply the sum by $`1+10^{-14}`$ and add $`10^{-290}`$. For division, first bound $`a-yb`$ by $`b`$ times the rounding error of the center. Each radius calculation uses fewer than 12 operations, so the multiplier above absorbs the loss from unit roundoff $`2^{-53}`$. Denominators are limited to integers, constants of at least 1, or quantities greater than $`0.01`$. Absolute underflow errors in tiny products are far smaller than the additive constant. The 17-digit output includes an extra margin of $`10^{-14}`$. The exponent and $`\log 2`$ are enclosed about $`0.22963485289499074,\ 0.6931471805599453`$ respectively, extending $`10^{-16}`$ on each side.

For the exponential, divide the argument by $`2^8`$ or $`2^9`$, add $`10^{-24}`$ to the error allowance for the degree-24 Taylor polynomial, then square repeatedly. The reduced argument has magnitude at most $`0.55`$ and $`2(0.55)^{25}/25!<10^{-24}`$.

**Negative powers of positive bases.** We use no rounding-error assumption for a general library power function. Decompose the center $`x`$ in binary as $`2^kt,\ 0.75\le t<1.5`$. Check $`|k|\le512`$ and $`r_x\le10^{-7}x`$. Interval arithmetic as above verifies a relative radius below $`7\cdot10^{-13}`$ for the table of $`2^{-kb}`$. For the remaining $`t^{-b}`$ set

$$
 t_0=j/64,\quad j=\lfloor64t+1/2\rfloor,\qquad
 t^{-b}=t_0^{-b}\left(1-\frac{j-64t}{j}\right)^{-b}
$$

The coefficients $`c_0=1,\ c_i=c_{i-1}(b+i-1)/i`$ in the binomial series of $`(1-y)^{-b}`$ satisfy $`0<c_i<0.23`$ for $`i\ge1`$. Interval calculations verify relative radii below $`10^{-13}`$ for the table.

- The quantity $`y=1-j/64`$ is exact in binary and $`|y|\le1/2`$. The tail after degree 54 is at most $`0.46\cdot 2^{-55}`$. The absolute error from coefficient rounding is at most $`0.23\cdot10^{-13}`$ and the rounding error in the 108 operations of Horner's method is at most $`1.24\cdot108\cdot2^{-53}/(1-108\cdot2^{-53})`$. Since $`t_0^{-b}>0.9`$ the relative error is below $`5\cdot10^{-14}`$.
- We have $`|y|=|(j-64t)/j|\le1/96`$. The numerator is exact as the difference of nearby binary numbers. The tail after degree 8 is at most $`0.23(1/96)^9/(1-1/96)`$. Even adding the final rounding of the division to the same error estimate as above gives a relative error below $`10^{-14}`$.

Combining both tables and the final product gives a relative error below $`8\cdot10^{-13}`$. Including the mean-value estimate for the input radius at exponent $`b<0.23`$, we use $`10^{-12}+0.24r_x/x`$ times the magnitude of the computed result as the radius. We handle a zero at a trial-function endpoint separately because the entire product of positive powers then vanishes.

This encloses the finite sum itself. The transfer to the integral uses the separate estimates of §§3–4.
