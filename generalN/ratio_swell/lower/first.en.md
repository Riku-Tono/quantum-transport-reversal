# Two comparisons on the first cell

**English** · [日本語](first.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`b=37/162,\ s=2b,\ a=1-s,\ k=F^2,\ \rho=\int k,\ Z(x)=x^sk(x)`$ and $`\xi=2^{-20},\ \delta=2^{-10}`$. We follow the notation and identities of §1 of the [proof for cut sums](../../ratio_peak/positive/README.en.md). We have $`L_k z=k-\rho`$ and $`\nu=-dz\ge0`$. Use the refinements below only for rows with $`0<p\le\delta`$. The [implementation](refine.py) uses Python's zero-based indices. For $`\ell_1\le Z(\delta)\le t`$ the bounds are lo[0] and hi[0], respectively, divided by 1000.

## 1. Probability comparison for the linear exit term

Use $`\rho_+\ge\rho`$ and $`M\ge 2\int xk`$ from the [earlier short-distance estimate](../../ratio_peak/positive/short.en.md). For $`q\ge1/16`$,

$$
(q-p)F(q-p)F(q)\ge(q-\delta)k(q)=w(q).
$$

Set $`B=\int_{1/16}^1w`$. On each grid cell replace $`k`$ by the square of the amplitude lower bound and further reduce the distance from the right by one grid step. Denote the resulting value by $`B_0`$. This is B in coeff. The function $`w`$ itself is nondecreasing in $`q`$ since $`q^s k(q)`$ and $`(q-\delta)q^{-s}`$ are both nondecreasing.

Fix $`p`$. On $`[p,1]`$ integrate $`k(q-p)`$ and normalize to a probability distribution with cumulative distribution function $`X`$. On $`[1/16,1]`$ let the density $`w/B`$ have cumulative distribution function $`Y`$. Comparing the nonincreasing and nondecreasing densities with uniform densities gives

$$
 X(y)\ge\frac{y-p}{1-p}\ge\frac{(y-1/16)_+}{1-1/16}\ge Y(y)\qquad(p\le y\le1).
$$

Since $`\Delta(p,q)=z(p)-z(q)`$ is nondecreasing in $`q`$, the difference of the two expectations is $`\int_p^1(X-Y)d\nu`$. For $`q<p`$, $`\Delta\le0`$, so the primal equation gives a lower bound of $`(k(p)-\rho_+)/\rho_+`$ on the expectation under $`X`$. Here we use the bound $`\rho_+`$ on the one-sided row mass of $`k`$ only when the check $`k(p)\ge4`$ succeeds.

For $`y\ge\delta`$,

$$
 \rho_+(X-Y)(y)\ge
 E(y)=\left[
 \ell_1\frac{(y-\delta)^a-s\delta^a}a
 -\rho_+\frac{(y-1/16)_+}{1-1/16}\right]_+ .
$$

Indeed, in $`\rho_+X(y)\ge\int_0^{y-\delta}k`$ substitute $`k(x)\ge\ell_1\max(x,\delta)^{-s}`$. For $`y-\delta<\delta`$ the tangent to the concave power lies above the power, so the same lower bound works. The expression inside the positive part is concave. Hence on each cell use the smaller endpoint value as the minimum of $`E`$.

From $`y=\delta`$ to $`1/2`$, denote this lower bound on each cell $`[x_i,x_{i+1}]`$ by $`E_i`$ and take

$$
 C_0\le\frac{25}{64}\sum_i E_i(k(x_i)-k(x_{i+1}))
 \le\rho_+\int_p^1(X-Y)d\nu
$$

In the first sum apply summation by parts and use a lower bound for $`k(x_i)`$ if its coefficient is positive and an upper bound if negative. The lower bound is $`\max(1,\ell_1 x_i^{-s})`$ and the upper bound $`u_3\min(x_i,1/4)^{-s}`$. A negative result can be raised to zero. The last step follows from the [solution difference inequality](../../ratio_peak/positive/short.en.md) in the sense of $`d\nu`$.

Thus for $`2J`$, on the unused difference $`F(p)-f_0`$ in the first cell,

$$
 2\int_{1/16}^1 w(q)\Delta(p,q)dq\ge
 \frac{2B_0}{\rho_+}(k(p)-\rho_++C_0).
$$

Include also the remainder $`0.49(F(p)-f_0)`$ of the reflected product $`B`$. With $`\kappa\le 2B_0/\rho_+`$, $`K\ge\max(0,\rho_+-C_0-0.49/\kappa)`$ and $`B_1\ge f_0`$ take

$$
 R_J(k)=\kappa(\sqrt k-B_1)(k-K)
$$

as a lower bound. Here $`f_0`$ is the constant amplitude lower bound on the first cell. Require $`K\le k`$ for use of this estimate. Even if rounding to $`B_1`$ makes the difference negative, the bound remains valid.

## 2. Accumulating distance-dependent denominators before taking a tangent for the quadratic term

First perform the calculation of §4 of the [previous short-distance partition](../../ratio_tide/lower/README.en.md). Below we construct an independent upper bound, taking the smaller at the end. Use alternative only for $`\ell_1\ge0.6`$. If $`Z(\xi)\le0.991t`$, in the first integral $`p<\xi`$ use $`k(p)\le0.991t p^{-s}`$ and retain the usual tangent elsewhere.

If $`Z(\xi)\ge0.991t`$ then for $`d\ge\xi`$ we have $`k(d)\ge0.991t d^{-s}`$. For $`d\ge\delta`$ take the maximum of this coefficient and $`\ell_1`$. Divide each dyadic band from $`\xi`$ to $`1/16`$ into 64 equal parts and list the subintervals $`(x_j,y_j]`$ in increasing distance. With corresponding coefficient $`l_j`$,

$$
 \omega(d)=c_* k(d)-W(p,p+d)\ge c_0 k(d)-(M-3x_j/4)\sqrt{k(d)}.
$$

Here $`c_0`$ is the [row coefficient lower bound](../../ratio_peak/positive/README.en.md). For $`d\le\delta`$ we have $`\omega\ge0`$. Farther out use the monotone decrease of $`c_0\sqrt{l_j}d^{-b}-M+3d/4`$ as in the [earlier proof](../../ratio_peak/positive/short.en.md). When including an interval with $`y_j>\delta`$ check pointwise nonnegativity at the endpoint as well. Thus distances shorter than the end of the last included interval can be discarded. The next section handles longer distances.

The right side is convex in $`k`$. Its interval average is at least the positive part of the result of substituting the mean lower bound $`w_j=l_j((x_j+y_j)/2)^{-s}`$. Indeed convexity of the power gives a mean of $`k`$ at least $`w_j`$, and when the substituted value is positive the function is increasing from that point onward. Round $`w_j`$ downward and denote the resulting lower bound on the average by $`r_j`$. On the interval with $`y_j=\delta`$ use only $`0.991t`$.

Let $`m=\max(0.5,u_3)`$. For $`d\in(x_j,y_j]`$ we have $`k(d)\le X_j=m x_j^{-s}`$. On $`[0,y_j]`$ the degree $`D`$ is at most $`\rho_++m y_j^a/a-y_j`$. Make the sequence of reciprocal lower bounds nonincreasing. For $`p<\xi`$ take its first value, and for $`\xi\le p\le\delta`$ take the value at $`y_j=\delta`$. Denote the selected value by $`v_0`$. Cap all reciprocal lower bounds at $`v_0`$ to obtain $`v_i`$. Then

$$
 Y_j=\frac{\sum_{i=1}^j(v_{i-1}-v_i)X_i+v_j X_j}{v_0},
 \qquad \Delta(p,p+d)\ge v_0(k(p)-Y_j)_+ .
$$

If $`d>p`$ simply accumulate $`-dk/D`$ on $`[p,d]`$. At each boundary $`x_i`$ where the reciprocal drops, raise $`k(x_i)`$ to $`X_i`$. When $`p<\xi`$ holds, $`v_0`$ also provides a lower bound on $`[p,\xi]`$. If $`p\ge d`$ we have $`Y_j\ge X_j\ge k(p)`$.

Use $`K_c=4500`$ or $`95`$ in the respective $`p`$ regions and set $`h=(1-Y_j/K_c)_+`$. The tangent in $`1/k`$ gives

$$
 (k-Y_j)_+^2\ge h(2-h)k^2-2hY_j k .
$$

The expression remains valid with $`Y_j`$ rounded up. Multiply by $`r_jv_0^2(y_j-x_j)`$ and sum. For $`h(2-h)`$ use a downward-rounded $`h`$, and for $`2hY_j`$ use an upper bound obtained directly from the rounded $`Y_j`$.

## 3. Using the tail-sum margin even on short rows

Use this step only when the row coefficients come from the table. For $`q\in[9/128,1]`$ use $`\widetilde E`$ of §3 of the preceding [tail-sum comparison](../../ratio_tide/lower/README.en.md). At distances beyond the last interval included in §2 set $`h=1-p`$ and use

$$
 \int_{q-p}^{h}\omega(d)\,dd\ge
 h^{3-3b}\widetilde E((q-p)/h)\ge0
$$

This follows by dropping nonnegative terms from §4 of the [row decomposition](../../ratio_peak/positive/README.en.md). On the remaining range $`q<9/128`$ the lower bound zero suffices. For $`q\in[j/128,(j+1)/128]`$ we have $`(q-p)/h\in[q-\delta,q]`$, so let $`E_j'`$ be the minimum from index $`32j-4`$ through $`32j+31`$ in the 4,096-cell partition. If subtracting the deduction for coefficient truncation gives a negative value, set it to zero.

Integrate by parts against $`\Delta(p,q)^2`$, dropping the nonnegative lower endpoint term and retaining the derivative only for $`q\ge9/128`$. Since $`q-p>1/16`$ this does not overlap the range included in §2. Use $`r_0=1/d_0`$ and $`K_0`$ from §2 of the [short-distance estimate](../../ratio_peak/positive/short.en.md). With $`k_0=\ell_1\delta^{-s}>K_0`$,

$$
 \Delta(p,q)\ge k(p)(1-K_0/k_0)/d_0 .
$$

Thus we may add the following coefficient times $`k(p)`$ to the lower bound.

$$
 \frac{2(1-\delta)^3}{d_0}(1-K_0/k_0)
 \frac{25}{64}\sum_{j=9}^{127} E_j'
       \left(k(j/128)-k((j+1)/128)\right).
$$

The credit routine applies summation by parts as in §1. Here use all four constraints to form both bounds at each endpoint. Omit this contribution if $`k_0\le K_0`$ or if the sum has a nonpositive lower bound. This section also contributes zero if the table gives no row coefficient.

## 4. Final integration and integer sizes

Write the sum of §§2–3 as $`\zeta k^2-\eta k`$, with $`\eta`$ taken after the deduction from §3. Check $`\zeta\le0.05`$ in both regions before use. In the final cost, the quadratic coefficient in $`k`$ is $`e=\bar c/A_0-\zeta`$, the coefficient of $`k^{3/2}`$ is $`-\kappa`$ and that of the square root is $`\kappa K`$. For $`k\ge4,\ 0\le K\le k`$ the second derivative is at least $`2e-\kappa/2`$. We have $`e\ge0.52/2-0.05=0.21`$, and for $`p<\xi`$ the routine tail_bound checks $`2e>\kappa/2`$. For $`\xi\le p\le\delta`$ we supplement $`\kappa\le2\int q k(q)dq/\rho_+`$ with the following checks.

- For $`\zeta`$ of the usual tangent the condition checked by tail_bound before acceptance continues to hold.
- For the new tangent in alternative use the following uniform estimate directly.

From $`B_0\le\int q k(q)dq`$ and $`\rho_+\ge A_0`$ we have $`\kappa/2\le 1/((2-s)A_0)`$. Also $`2e\ge(1.04-0.1 A_0)/A_0\ge0.84/A_0`$ and $`1/(2-s)<0.65`$, giving convexity in both regions. For $`p<\xi`$ also check the endpoint condition combining the negative linear term and negative power term of order $`3/2`$, then integrate using primitives of powers. In the two cases of the split, take the larger result after integration over the entire first cell and then take the smaller of this and the previous upper bound. Indeed, one of the two conditions on $`Z(\xi)`$ holds throughout.

The new integer arrays use scale $`T=10^6`$ and the cost in $`k`$ uses scale $`10^5`$. The following accumulations fit in signed 64-bit integers.

- In §1 we have $`E\le2`$, the endpoint upper bound for $`k`$ is 25, and the sum of products of differences is at most $`512\cdot2\cdot25 T^2`$. In §3 we have $`E_j'\le0.3`$ and at most 120 points.
- We have $`X_i\le600`$ and the reciprocals are at most 1. The differences telescope in the weighted cumulative sum, so its numerator is at most $`600T^2`$. We have $`Y_j\le600`$ and the scaled numerator of $`2Y_j(4500-Y_j)_+`$ is at most $`2\cdot600\cdot4500 T^2`$. Since $`r_j<380`$ and the upper bound on the linear coefficient is at most 1000, the intermediate product is at most $`380\cdot1000 T^2`$. The total distance width in units of $`2^{26}`$ is at most $`2^{22}`$. First round the linear coefficient up in increments of 100, so the sum of products is at most $`(380\cdot1000 T/100+1)2^{22}`$.
- In the final sum within the first cell $`k<600`$. The bound $`r_j\le380`$ alone is coarse, but $`r_j\le0.62 x_j^{-s}`$, $`Y_j\le600`$ and the total width give $`|\eta|\le 1000\cdot0.62(65/64)^s(1/16)^a/a+1<270`$. Even with the coarser 270 the calculation works after returning each product to scale $`10^5`$. The total width of the first cell in units of $`2^{31}`$ is $`2^{21}`$. Even including $`|V|<2200,\ g\le5`$ the absolute cost is below $`2\cdot10^6`$, so the inner product is below $`2\cdot10^{11}2^{21}`$.
