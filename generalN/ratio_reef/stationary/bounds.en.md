# Enclosing breakpoint sensitivity with the primal and response residuals

**English** · [日本語](bounds.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Theorem](README.en.md) · [Location interpolation](interpolation.en.md) · [Finite sums](sums.cpp) · [Cross-check](check.py)

## 1. Trial values and residuals

Take $`F=F_u,\ b=b_*,\ s=2b,\ a=1-s,\ q=1-b,\ P=F^2,\ A=1+su/a`$. Set $`p(x)=\mathbf1_{x>u}`$. Let $`L_p`$ be the Laplacian with distance kernel $`p`$ and define $`U_W`$ analogously. Dots on weights indicate differentiation of the deformation from $`F`$ to $`F\exp(\theta\mathbf1_{x<u})`$ with respect to $`\theta`$. Below $`L,L_p`$ annihilate constants, so solutions can be shifted freely by constants.

For trial functions $`v,j`$ define

$$
 V=Lv-P+A,\quad D=Lj-2(L_pv-p+1-u),\qquad
 \epsilon=\|V\|_2,\quad\eta=\|D\|_2
$$

Determine endpoint values separately by imposing $`V(1)=D(1)=0`$, independently of one-sided limits. Use

$$
 v_1=(1-A+\langle RP,v\rangle)/A,\quad
 j_1=(\langle RP,j\rangle+2((1-u)v_1-\langle Rp,v\rangle-u))/A
$$

Here $`R`$ denotes reflection. The trial sensitivity is

$$
 \mathscr S=\int_0^1\left[
 \mathbf1_{x<u} F RF+\dot T(v-v_1)+T(j-j_1)
 +\dot e(2v-Rv)+e(2j-Rj)-v U_{\dot W}v-2j U_W v
 \right]dx .
$$

For exact $`z,w`$ this equals $`S_{F_u}(u)`$.

**Residual propagation.** Use the norms in §3 of [the second position variation](../../ratio_tide/global/README.en.md). After matching means,

$$
 \|v-z\|_L\le\epsilon,\qquad \|j-w\|_L\le d:=\eta+2\epsilon
$$

This follows from $`L\ge1,\ 0\le L_p\le L`$. Endpoint errors are bounded respectively by $`1.91\epsilon,\ 1.91d+4.82\epsilon`$. For the latter use $`\|Rp-\int Rp\|_2\le1/2`$ for the mean-zero difference. Take $`K=1.3\cdot1.37+3\cdot1.05`$ and $`\epsilon,\eta<0.01`$, applying $`|\dot W|\le3|W|`$ after canceling the common integration range. Then

$$
 \begin{aligned}
 |S_{F_u}(u)-\mathscr S|
 &\le 3(K+1.122\cdot1.91)\epsilon+K d+1.122(1.91d+4.82\epsilon)\\
 &\quad+3\cdot1.3(2\cdot2.332+0.01)\epsilon
 +2.6(5.664\epsilon+2.342 d)
 <87\epsilon+14\eta
 \end{aligned}
$$

whenever either error is positive. Adding constants to the solutions leaves the trial value unchanged.

## 2. Trial functions and quadrature

Partition $`[0,1]`$ at $`0,u,1-u,1`$ into three intervals and parametrize each from the left by $`t\in[0,1]`$. To form $`v,j`$ add $`P/A,cP/A`$ respectively to the regular parts on all intervals. Here $`c=2(1-u)/A`$. For the regular parts use these 25 terms in order.

$$
 1,t,\ldots,t^6,\qquad
 y^{ia-\mathbf1_{i\ge2}+k}
 \quad(y=t,1-t;\ i=1,2,3;\ k=0,1,2).
$$

The [trial coefficients](trials.txt) give position as an integer scaled by $`3\cdot10^8`$, followed in order by $`v,j`$ with 25 terms per interval for three intervals, scaled to integers by $`10^{15}`$. Each block of 25 has absolute coefficient sum at most 128. The difference from the interpolation coefficients has absolute sum at most $`10^{-11}`$ per block, as [verified here](check.py).

As in the [earlier quadrature](../../ratio_tide/global/quadrature.en.md) use the primitive of $`G(d,x)`$, splitting the outer integral at $`0,u,1-u,2u,1-2u,1`$ and the inner at $`0,u,1-u,x,x-u,x+u,1`$. Omit points outside the integration range. Set $`y=x+d,\ M_d=b(u-d)_+^2 F((u-d)_+)/(q(2-b))`$ and $`N_d=M_d+u(u-d)_+F((u-d)_+)/q`$. If a positive part vanishes set the entire term to zero. The dot differentiates the two inner amplitudes of $`G`$, giving

$$
 \dot G(d,x)=
 \begin{cases}
 2G &y\le u,\\
 N_d+x F(x)(2x/(2-b)+d/q) &x\le u<y,\\
 N_d+u(2u/(2-b)+d/q)&x>u.
 \end{cases}
$$

This applies to the formula for $`G`$ the operator $`u\partial_u/b`$. For the derivative of $`F(d)G`$ additionally include $`\mathbf1_{d<u}F(d)G`$.

On each interval truncate the infinite trapezoidal rule after the logistic transformation. Use maximum index 335 and spacing 0.215 outside, 190 and 0.305 inside. Denote the outer operator by $`\Sigma`$. The inner rows are

$$
 Z=\int P(d)v(y)dy,\quad J=\int P(d)j(y)dy,\quad Y=\int p(d)v(y)dy,
 \quad e/F,\quad \dot e/F,\quad U_W v,\quad U_{\dot W}v .
$$

In $`e/F,\dot e/F`$ leave the denominator $`F`$ undifferentiated. For $`m=\int P(d)dy,\ m_p=(x-u)_++(1-x-u)_+`$,

$$
 V=mv-Z-P+A,\qquad D=mj-J-2(m_pv-Y-p+1-u).
$$

Columns two and three of the [finite-sum table](sums.txt) give $`\Sigma[V^2],\Sigma[D^2]`$ with finite inner sums. Column four replaces the trial integral by its finite sum and adds

$$
 -\frac{\Sigma[\dot T]+2c\Sigma[T]}{A^2}
 \left(1+\frac{2su}{1-2s}-\Sigma[P^2]\right)
$$

The last column gives $`\Sigma[P^2]`$. This correction restores the exact integral of the terms in $`vU_{\dot W}v+2jU_Wv`$ proportional to $`x^{-2s}`$.

## 3. Quadrature error

As in §§3–4 of [the trapezoidal error analysis](../../ratio_tide/global/quadrature.en.md), use strip height 2.4 with boundary integral bound $`M_0`$, real-axis coefficient $`B_0`$ and exponent $`\gamma`$. For spacing $`h`$ and maximum index $`n`$ the error is bounded by

$$
 \frac{2M_0}{\exp(4.8\pi/h)-1}+\sum_{(B_0,\gamma)}
 \frac{4B_0\exp(-(1-\gamma)nh)}{1-\gamma}
$$

Multiply inner bounds in the table by $`x^{-s}`$. Outer sensitivity denotes the integrand after removing the singular term above.

|Quantity|$`M_0`$|$`(B_0,\gamma)`$|
|---|---:|---|
|Each inner row|$`10^{11}`$|$`(25000,0.46)`$|
|Outer $`V^2,D^2`$|$`10^{16}`$|$`(10^8,0)`$|
|Outer $`T,\dot T`$|$`10^5`$|$`(10,0.23)`$|
|Outer sensitivity|$`10^{22}`$|$`(10^7,0.46),(200000,0.69)`$|

**Complex strip.** Vary one variable at a time. As before, magnitude ratios for nonnegative affine quantities lie in $`[1/3,3]`$ and the transformation derivative ratio is at most 9. Use $`|F|\le2x^{-b},\ |P|\le2x^{-s}`$ and $`|v|,|j|\le N x^{-s},\ N=94000`$. The last constant follows from $`128\cdot3^6+4<N`$. Here $`x,y,d`$ denote undeformed coordinates. The bounds $`|G|\le40,\ |\dot G|\le120`$ follow by inserting $`|u|,|d|,|x|,|y|,|u-d|\le3`$ into the three formulas above. Thus $`|W|\le160d^{-b},\ |\dot W|\le480d^{-b}`$. Including the inner width factor 3, the row integrals for $`d^{-s},d^{-s}y^{-s},d^{-b}y^{-s}`$ are bounded by $`4,19,8`$. Hence $`Z,J,Y`$ have magnitudes at most $`3\cdot2N\cdot19`$ and the last two rows at most $`3\cdot480N\cdot12 x^{-s}`$. The inner $`M_0`$ suffices even after multiplying the transformation derivative by 9.

We have $`|m|\le24,\ |m-A|\le24x^a,\ |m_p|\le3,\ |m_p-(1-u)|\le6x`$. In $`V,D`$ the singular coefficients are $`m-A`$ and $`c(m-A)-2(m_p-(1-u))`$ divided by $`A`$. Since $`a>s`$ we obtain $`|V|,|D|\le 24N+3\cdot2N\cdot19+2(3N+3N\cdot2)+500<1.6\cdot10^7`$, which we square and multiply by 9. For the quadratic part of outer sensitivity use $`9\cdot N\cdot(3\cdot800N\cdot12)\cdot13`$. The last factor 13 bounds $`\int x^{-2s}`$. For the remainder use $`|T|\le80(1-x)^{-b},\ |\dot T|\le320(1-x)^{-b},\ |e|,|\dot e|\le1000 x^{-b}`$, the real-axis endpoint bound 4,000 and Cauchy–Schwarz to bound reflected mixed powers by 13. Even then the result is at most $`10^{16}`$.

**Real axis.** We have $`|v|,|j|\le130x^{-s}`$. For inner width $`\ell`$ and local distance $`\mu`$ to the nearer endpoint, $`\ell d^{-s}y^{-s}\le3x^{-s}\mu^{-s}`$. With six intervals and $`|\dot W|\le3\cdot1.3 d^{-b}`$ the coefficient $`6\cdot4\cdot130\cdot4<25000`$ suffices. For real-axis $`V,D`$ the same singular terms cancel as in the complex strip. Since $`m\le2.6,\ |m-A|\le x^a/a,\ |m_p-(1-u)|\le2x`$ a bound of 10,000 suffices.

Writing $`M_W(x)=\int W(x,y)dy`$, we have $`|M_W-I|\le20x^q`$ and $`|\dot M_W-\dot I|\le100x^q`$. To check the latter, on $`y>x`$ use $`d=y-x`$ and from the distance integral of $`I`$ subtract $`d>1-x`$, $`G(d,1-d)-G(d,1-x-d)`$ and $`G(d,x)`$. Each derivative costs at most three times the original integral. The first loss is at most $`1.3x^q/q`$. For the remaining two use $`(2t+d)F(t+d)\le2`$ to bound each by $`2x^q/q^2`$. The row contribution from $`y<x`$ is also at most $`1.3x^q/q`$.

Insert $`|M_W|\le2.6`$, $`|v^2-P^2/A^2|, |vj-cP^2/A^2|\le17000x^{-s}`$ and $`\int d^{-b}y^{-s}dy\le8`$ into the quadratic term above. The corrected magnitude is bounded by

$$
 [5(2.6\cdot17000+130^2\cdot1.3\cdot8)+100+4\cdot20]x^{-s}
$$

For the other terms use $`|v_1|,|j_1|\le4000,\ T(x)\le1.3(1-x)^{-b},\ |e|\le1.3F`$ and weight derivative factor 3. Each product has exponent sum at most $`3b`$ so a convex combination of $`x^{-3b}`$ and $`(1-x)^{-3b}`$ bounds it above. Coefficients total at most $`1+1.3(4\cdot4130+12\cdot130)`$. Summing over outer interval widths gives factors at most $`1/0.54,1/0.31`$ respectively, within the tabulated constants.

**Propagation from finite sums.** The outer sum of $`x^{-2s}`$ is at most 16. Indeed take half a step on each side of each transformed node. The log-density derivative bound $`1+2s\le1.92`$ makes the sum at most $`e^{1.92\cdot0.215/2}`$ times the integral. Reflection gives the same. Inner errors are each at most $`5.5\cdot10^{-9}x^{-s}`$, and for $`V^2,D^2`$ outer errors are at most $`10^{-14}`$. Hence the norm error is bounded by $`3\cdot4\cdot5.5\cdot10^{-9}+10^{-7}<2\cdot10^{-7}`$. The outer sensitivity error is below $`0.00053`$, and the inner contribution bounded by $`16(9\cdot130+20)\cdot5.5\cdot10^{-9}<0.00011`$. In the rows of $`e/F,\dot e/F`$ use coefficient $`3\cdot130`$ each, in the quadratic term $`3\cdot130`$, and for endpoint row errors $`1.3(3+5)`$. Using sums of $`T,\dot T`$ in the correction introduces error below $`10^{-12}`$.

## 4. Roundoff in finite sums

For nodes and negative-power tables use interval arithmetic from §5 of the [previous binary64 check](../../ratio_tide/global/quadrature.en.md). Elsewhere expand into sums of products and multiply the sum of absolute magnitudes by the factors below, avoiding relative bounds on cancellation. Use MSVC on Windows x64 with IEEE 754 binary64 nearest rounding, no reassociation or fused multiply-add contraction. Binary decomposition of negative powers uses this environment's significand and exponent bits.

* Check relative errors below $`10^{-12}`$ for logistic nodes and complements and below $`2\cdot10^{-12}`$ for weights. Subtract partition points as integers first. Widths, positions, local coordinates and distances use only positive sums of products and integer division, giving each monomial relative error below $`2.1\cdot10^{-12}`$. For $`m_p`$ alone use absolute error $`5\cdot10^{-12}`$. All computed bases are positive normal numbers bounded below by $`e^{-73-59}/(4\cdot3\cdot10^8)`$.
* The earlier negative-power table and degree-eight approximation have errors at most $`10^{-12}`$. Including the argument factor $`0.24`$ bounds errors of negative powers by $`1.6\cdot10^{-12}`$, and of $`F`$ by $`2.7\cdot10^{-12}`$. Monomials of $`v,j`$ use sixth powers of local coordinates or products of at most six negative powers and four local coordinates. Including integer conversion and division their error is at most $`2\cdot10^{-11}`$. Even allowing an additional absolute interpolation discrepancy $`10^{-11}x^{-s}`$ gives a factor at most $`10^{-13}`$ against the absolute monomial sum bound $`130x^{-s}`$. Each positive monomial in $`F(d)G`$ and its derivative contains at most two coordinates and three amplitudes, allowing $`1.5\cdot10^{-11}`$.
* Bound each monomial of $`V,D`$ and sensitivity by its a priori magnitude. Quadratic sensitivity uses two trial functions, signed components of weight $`W`$ or its derivative, two quadrature weights and two widths. The endpoint-inclusive linear terms use one trial function and $`P`$, $`T`$ and similar quantities, within the same bound. For terms containing $`m_p`$ use absolute bound 1. The remaining arithmetic on any one product-sum path uses at most 5,000 operations including the 381 inner and at most 3,355 outer summands. Unit roundoff $`2^{-53}`$ gives a factor below $`6\cdot10^{-13}`$. Even corrections involving the reciprocal of $`1-2s`$ have coefficient error at most $`10^{-13}`$. Thus use a common factor $`10^{-10}`$. Subnormal results in near-zero addition or subtraction have absolute error at most $`10^{-307}`$. Even multiplying by $`10^{100}`$ and summing across all operations gives at most $`10^{-180}`$.

The positive inner finite sums of $`d^{-s}, d^{-s}y^{-s}, d^{-b}y^{-s}`$ and similar terms are at most $`e^{1.92\cdot0.305/2}<1.4`$ times the integrals by the log derivative. Thus replacing each summand by its absolute value gives the following bounds.

$$
 \begin{array}{c|c}
 Z,J & 1.4\cdot130\cdot19\\
 Y & 1.4\cdot130\cdot 2\\
 e/F,\ \dot e/F & 1.82,\ 5.46\\
 U_W v,\ U_{\dot W}v & 5680x^{-s},\ 3\cdot5680x^{-s}
 \end{array}
$$

For the last, add the two primitives of $`W`$ to get $`1.4\cdot130\cdot2.6(4+8)<5680`$. For $`v_1,j_1`$ use $`\int (1-y)^{-s}y^{-s}dy<4`$ to obtain the bound 4,000. Each positive sum for $`V,D`$ is at most $`5500x^{-s}`$, propagating error at most $`4\cdot5500\cdot10^{-10}`$ to the weighted norm. Including the nonnegative squared norm sum, 17-digit output rounding and the preceding section's errors, a norm allowance of $`4\cdot10^{-6}`$ suffices. Absolute sensitivity contributions total at most $`16\cdot5\cdot130\cdot5680`$ for the quadratic term and $`10^6`$ for linear terms, constants and corrections together. Combined with the preceding section this is below $`0.009`$.

Thus with columns two, three and four denoted by $`r_1,r_2,r_3`$ the result available for [location interpolation](interpolation.en.md) is

$$
 \boxed{\epsilon\le\sqrt{r_1}+4\cdot10^{-6},\quad
 \eta\le\sqrt{r_2}+4\cdot10^{-6},\quad |\mathscr S-r_3|<0.009.}
$$
