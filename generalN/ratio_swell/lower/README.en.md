# Positivity at all sizes for general couplings

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**[Result with further subdivision](extension.en.md)** Combining the certificate below with the supplementary weights gives $`b_{\rm sup}>9083965/39772134>0.22840024123422695`$. For $`b\le0.2284`$ we have $`H_n>0.00005922`$ and $`c_N[f]>0.00003495\,n/f(n)`$. First we prove a uniform lower bound at a slightly smaller exponent using the main certificate alone.

**Theorem.** Let $`b_0=37/162=0.2283950617\ldots`$ and $`0\le b\le b_0`$. Suppose a positive amplitude sequence satisfies, for every positive integer $`j`$,

$$
 (j/(j+1))^b\le f(j+1)/f(j)\le1
$$

Then for $`n=N-1\ge2`$ and $`\rho_n=n^{-1}\sum_{j=1}^n (f(j)/f(n))^2`$ we have

$$
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}>\frac1{1000},\qquad
 c_N[f]>0.0005901539\,\frac n{f(n)} .
$$

We impose no conditions on the amplitude ratio or number of breakpoints. Furthermore, the [rate of change with the exponent](slope.py) yields the following bound on the critical exponent for general couplings.

$$
 \boxed{b_{\rm sup}=b_\infty>\frac{37}{162}+\frac1{245502}
       =\frac{252326}{1104759}>0.22839913501496706}
$$

This rational lower bound is less than $`0.229`$.

[Main check](verify.py) · [Triangle and tail-sum checks](rows.en.md) · [First cell](first.en.md) · [Exponent calculation](slope.txt) · [Log of saved-weight checks](replay.txt)

## 1. Continuous problem and four-point conditions

By inclusion of the admissible sets it suffices to treat $`b=b_0`$. For every continuous profile satisfying $`F(1)=1`$ and $`1\le F(x)/F(y)\le(y/x)^b`$ for $`0<x\le y\le1`$ we prove that the [continuous coefficient](../../ratio_wave/variation/README.en.md) satisfies $`H[F]>1/1000`$. On grids with amplitude ratio at most 180 the [earlier theorem](../../ratio_crest/cap/README.en.md) applies for $`b\le0.23`$. For ratios of at least 180, use log–log linear interpolation with a pure-power extension on the first cell. By (2) and (3) of [transfer to the grid](../../ratio_crest/upper/cutoff.en.md) we get $`H_n>H[F]`$. This comparison does not require the steps assuming $`b\le b_\infty`$. The conclusion for $`c_N[f]`$ follows from $`\rho_n\le1/(1-2b)`$.

Set $`s=2b,\ a=1-s,\ r=1-2s`$ and $`k=F^2,\ \rho=\int_0^1 k,\ Z(x)=x^s k(x)`$. Then $`k`$ is nonincreasing and $`Z`$ nondecreasing. Use the notation of the [previous proof on the full domain](../../ratio_tide/lower/README.en.md) and §§1–6 of the [continuous cut identities](../../ratio_peak/positive/README.en.md). Denote the mean-zero solution of $`L_k z=k-\rho`$ by $`z`$ and put $`\eta=-dk,\ \nu=-dz`$. For cuts $`x,t`$ let $`M(x,t)`$ denote the integral over the region $`p<\min(x,t),\ q>\max(x,t)`$ crossing both cuts of the kernel $`k(q-p)`$, and set

$$
 A(x)=\int_0^1 [\min(x,t)-xt-M(x,t)/\rho]\,\eta(dt).
$$

The identity with row coefficient $`c_*`$ reads

$$
 \begin{aligned}
 H={}&B-\frac{c_*}\rho\operatorname{Var}(k)
  +\int(2J+J^r+T-c_*A)\,d\nu\\
 &+\int_{p<q}\left[c_* k(q-p)-W(p,q)\right]\,(z(p)-z(q))^2\,dp\,dq .
 \end{aligned}
$$

Assume $`H\le1/1000`$. We check that a conditional lower bound from this identity contradicts that assumption. Below we justify the estimates that have changed since the preceding chapter.

Set $`L=1024,\ \delta=1/L,\ Y=17/32,\ T_0=1/4`$. At the four points $`v=(\delta,Y,T_0,D)`$ impose on $`Z`$ the bounds $`\ell_i\le Z(v_i)\le u_i`$. Take $`D=m/L,\ m=544,\ldots,1024`$ and use $`D=Y`$ in regions where the fourth point is unused. The bounds on squared amplitude are

$$
 L_0(x)=\max(1,\max_i\ell_i\max(x,v_i)^{-s}),\qquad
 U(x)=\min(x^{-s},\min_{2\le i\le4}u_i\min(x,v_i)^{-s}).
$$

On $`C_i=((i-1)/L,i/L]`$ denote lower bounds for $`\sqrt{L_0}`$ at the right endpoint and midpoint by $`f_i,g_i`$. The final integral also uses the constraint on $`u_1`$. For the cut matrix use the cellwise second primitives of [§2 of the previous chapter](../../ratio_tide/lower/README.en.md). If the right endpoint $`j/L`$ of a distance band exceeds $`m/L`$, round the multiplier $`(j/m)^s`$ upward by dividing the upper bound on $`(m/L)^{-s}`$ by the lower bound on $`(j/L)^{-s}`$ and rounding up. Proceed similarly when the upper endpoint is $`Y`$.

## 2. Direct integration of the cut error

Combine the [previous moving average](../../ratio_peak/positive/inner.en.md) and the [additional deduction in the preceding chapter](../../ratio_tide/lower/README.en.md) with the following upper bound. Changing the order of integration in the cut definition gives

$$
 A(x)=\int_{p<x<q}\left(1-\frac{k(q-p)}{\rho}\right)
                             \big(k(p)-k(q)\big)\,dp\,dq .\tag{1}
$$

Use [cutx.py](cutx.py) for $`x\ge\delta`$. Let $`l_i\le k\le h_i`$ be constant bounds on each cell and take $`\rho_+\ge\rho`$. For $`l_i`$ round $`f_i^2`$ down and for $`h_i`$ round up the left endpoint value of $`U`$. Only for the first cell use as $`h_1`$ the cell-average upper bound $`L u_1\delta^a/a`$. For $`\rho_+`$ integrate $`h_i`$, taking the minimum also with the cell averages of $`u_2 x^{-s}`$ up to $`Y`$ and of $`u_3 x^{-s}`$ up to $`T_0`$.

For $`i<j,\ p\in C_i,\ q\in C_j`$
round $`w_{j-i}=1-l_{j-i+1}/\rho_+`$ upward and set $`w_0=0`$. By $`q-p\le(j-i+1)/L`$ and $`k(p)\ge k(q)`$, the integrand in (1) is bounded above by

$$
 (w_{j-i})_+(h_i-l_j)+\min(w_{j-i},0)(l_i-h_j) .\tag{2}
$$

Within a single cell $`q-p\le\delta`$, so the contribution is nonpositive when $`l_1\ge\rho_+`$ and we may bound it by zero. If this condition fails, omit the method.

**First-cell exception.** For $`x\ge\delta`$ take $`i=1`$ and let $`p`$ vary. First use $`k(p)-k(q)\ge0`$ to raise the coefficient to $`w_{j-1}`$. Collecting the terms in $`k(p)`$ over all $`j`$ yields

$$
 \left(\int_{C_1} k(p)\,dp\right) B_1(x),
 \qquad B_1(x)=\sum_{j=2}^L |C_j\cap(x,1]|\,w_{j-1} .
$$

We check that $`w_1,\ldots,w_{L-1}`$ is nondecreasing and has nonnegative sum. Thus every tail average of this sequence is at least its overall average. Within a cell $`B_1(x)`$ interpolates linearly between its endpoint values, so $`B_1(x)\ge0`$ even for partial cells. Thus we may replace the initial integral by $`h_1/L`$. This is equivalent to using $`h_1`$ for $`k(p)`$ in both positive and negative terms of (2). For $`-w_{j-1} k(q)`$ choose upper or lower bounds according to the sign at each $`j`$.

Sum the sign-dependent upper bounds of (2) up to the nodal cut positions. For example the sum of $`w_{j-i}(f_i-g_j)`$ has increment at node $`i`$ given by
$`\sum_{j>i}w_{j-i}(f_i-g_j)-\sum_{j<i}w_{i-j}(f_j-g_i)`$
Here alone $`f,g`$ denote arbitrary arrays. Compute this expression using prefix sums and convolution. To specify what happens when a cut crosses a cell, denote the cell constants just constructed by $`b_{ij}`$. For $`x\ge\delta`$ the upper bound is

$$
 \sum_{i<j} b_{ij}|C_i\cap(0,x)|\,|C_j\cap(x,1]|
$$

We omit same-cell contributions by the nonpositivity above. As $`x`$ moves across a single cell, $`i<j`$ ensures that at least one of the two lengths in each product remains constant and the other is affine. The bound itself is thus piecewise linear and is bounded above by chords joining upward-rounded nodal values. This requires no sign condition on the derivative of $`A`$.

Choose **one chord per cell** from the chords of the earlier upper bound and those just computed. At each node take the larger of the right and left endpoint values of the adjacent chosen chords. The resulting linear interpolant on each cell lies above the chord chosen there. Retain the previous estimate from the origin to the third node.

### Reducing the error at the origin

For $`x<\delta`$ refine the coefficient in §4 of the [moving-average correction](../../ratio_wave/positive/shift.en.md). Let $`0<t\le\delta`$ and $`m_\delta=L^{-1}\sum_{i=2}^L f_i^2`$. In the cut formula $`P(t)=\int_0^t(k-\rho)=\int M(x,t)\nu(dx)`$, for $`x<t`$ we have $`M(x,t)\ge x\int_t^1 k\ge x m_\delta`$, and for $`x\ge t`$ we have $`M(x,t)\ge t(1-x)`$. Thus using $`\nu\ge(25/64)\eta`$ gives

$$
 \begin{aligned}
 m_\delta\int_0^t x\,\nu(dx)
 &\le P(t)-\frac{25}{64}t\left((1-t)k(t)-\int_t^1 k\right)\\
 &\le t\,k(t)\left(\frac1a-\frac{25}{64}(1-\delta)\right).
 \end{aligned}
$$

The last step used $`\int_0^t k\le t k(t)/a`$ and $`-\rho+(25/64)\int_t^1 k\le0`$. Since $`k(t)\le u_1t^{-s}`$, interchanging the integrals gives

$$
 \begin{aligned}
 \int_0^\delta x(\delta^r-x^r)\nu(dx)
 &=\int_0^\delta r t^{r-1}\left(\int_0^t x\,\nu(dx)\right)dt\\
 &\le\frac{u_1 r\delta^{a+r}}{a(a+r)}
       \frac{1-(25/64)a(1-\delta)}{m_\delta}.
 \end{aligned}
$$

Thus we may lower the factor $`1/(1-\delta)`$ in the previous upper bound to

$$
 \min\left\{\frac1{1-\delta},\frac{1-(25/64)a(1-\delta)}{m_\delta}\right\}
$$

We incorporate this estimate in the amount subtracted from the constant $`B`$ in the [main check](verify.py).

## 3. Two corrections for the decrease of the solution

Let $`D_k(x)=\int_0^x k+\int_0^{1-x}k`$ denote the degree. For the unit step that drops at $`t`$, application of $`L_k`$ gives
$`\int_t^1 k(q-x)\,dq`$ for $`x<t`$ and
$`-\int_0^t k(x-p)\,dp`$ for $`x>t`$.
At $`x=t`$ the result drops by $`D_k(t)`$. Its derivative on the two sides is

$$
 W_1(x,t)=
 \begin{cases}
 k(t-x)-k(1-x),&x<t,\\
 k(x-t)-k(x),&t<x .
 \end{cases}
$$

This is nonnegative. Superpose the step functions with measure $`\nu(dt)`$ and differentiate $`L_k z=k-\rho`$ in the sense of distributions to get

$$
 D_k(x)\nu(dx)=\eta(dx)+
                 \left(\int_0^1 W_1(x,t)\nu(dt)\right)dx .\tag{3}
$$

Indeed, on the support of a test function supported away from 0 and 1, when $`t`$ is near zero the result of applying the operator to the step function and $`W_1(x,t)`$ are both $`O(t)`$. This follows from local Lipschitz continuity of $`k`$ in the interior. The integral $`\int_0^{1/2}t\,\nu(dt)`$ is finite by $`z\in L^2`$ and monotonicity. Near the support $`\nu`$ is finite, and the integral of $`k(|x-t|)`$ with respect to $`x`$ is uniformly bounded. This justifies the interchange of integrals and the differentiation formula. The measure $`\nu`$ has no interior atoms.

### Partition into finitely many intervals

In [boostx.py](boostx.py) partition the range from $`\delta`$ to 1 into intervals $`I_i=[a_i,b_i]`$. In units of $`1/L`$ take nodes from 1 to 32 at spacing 1, then to 128 at spacing 2, to 512 at spacing 4 and to 1024 at spacing 8. For a lower bound on $`D_k(x)^{-1}`$ use $`r_i`$, obtained by evaluating the [degree upper bound](../../ratio_tide/lower/README.en.md) from §3 of the previous chapter at $`b_i`$, taking its reciprocal and rounding downward. The sequence $`r_i`$ is nonincreasing.

Let $`W_{ij}`$ be the nonnegative product of the interval width $`b_i-a_i`$, the bound $`r_i`$ and a lower bound on $`W_1`$ over $`I_i\times I_j`$. For the first term use a lower bound at the greatest distance. For the second use an upper bound on $`k(a_i)`$ if $`I_j`$ lies to the left and on $`k(1-b_i)`$ if it lies to the right. Set the entry to zero for a pair of identical intervals. Discard contributions from $`t`$ to the left of $`\delta`$. With $`v_i=\nu(I_i)`$ and $`h_i=r_i(k(a_i)-k(b_i))`$, (3) gives componentwise

$$
 v\ge h+Wv\ge h+Wh+W^2h .
$$

Use the following downward estimates for the terms on the right.

- For $`Wh`$ the first method subtracts an upper bound on $`k(b_j)`$ from a lower bound on $`k(a_j)`$ and takes the positive part. The second rounds $`J_{ij}=W_{ij}r_j`$ downward, then rewrites $`\sum_j J_{ij}(k(a_j)-k(b_j))`$ by summation by parts. At shared endpoints use a lower or upper bound for $`k`$ according to the sign of the difference between adjacent coefficients. Let $`v^{(1)}`$ denote the larger of the two bounds.
- For $`Wh+W^2h`$ use $`v^{(1)}+Wv^{(1)}`$. Differences of prefix sums of this expression provide the interval corrections.
- Collect the terms in the sum of $`h`$ by endpoint as well. For ordered nodes $`x_i`$ put $`a_i=x_i,\ b_i=x_{i+1}`$, giving

$$
 \sum_{i=l}^{m-1} h_i
 =r_l k(x_l)-r_{m-1}k(x_m)
 -\sum_{i=l+1}^{m-1}(r_{i-1}-r_i)k(x_i).
$$

  Only the first $`k`$ requires a lower bound.

This gives a lower bound on $`z(x_l)-z(x_m)`$. Finally use nonnegativity as well. No convergence assumption on the iteration is needed.

### Multiplication by tail sums

Let $`c_\triangle`$ denote the [row estimate](rows.en.md) coefficient, $`c_{\rm ref}`$ the reference constant and $`c_*`$ the smaller of the two. Let $`E`$ be a lower bound on $`c_\triangle D_0-N_0`$. As in [§3 of the previous chapter](../../ratio_tide/lower/README.en.md) use

$$
 \widetilde E
  =\big(E-2(\bar c+\mathrm{penalty}-c_{\rm ref})_+\big)_+
$$

and take zero when the table is unused. Here $`\mathrm{penalty}`$ bounds $`\gamma d_0`$ from above. For $`p>\delta`$ the third term of the [row decomposition](../../ratio_peak/positive/README.en.md) (4) gives

$$
 2\int_\delta^q (1-p)^{3-3b}
  \widetilde E\left(\frac{q-p}{1-p}\right)(z(p)-z(q))\,dp
$$

as a lower bound on the coefficient of $`\nu(dq)`$. Vary $`p`$ over $`I_i`$ and $`q`$ over $`I_j`$. Set the bound to zero for pairs with $`b_i\ge a_j`$. Otherwise use the lower bound above for $`z(b_i)-z(a_j)`$. Take the minimum over all cells covering the range of the ratio $`(q-p)/(1-p)`$ and use the right endpoint for powers of $`(1-p)`$. The [cross-check](check.py) examines 57,360 pairs of intervals including their endpoints. At cut nodes use a lower bound valid on the cells to both sides. For $`q\le\delta`$ the contribution vanishes. For the first and second row terms use the [previous tangent](tangent.py).

## 4. The three positive terms and amplitude at long distances

Use the weighted average from §5 of the [midpoint estimate](../../ratio_peak/positive/README.en.md). For a local cell coordinate $`t\in[0,1]`$ the mean weighted by a nonincreasing amplitude is at least $`(1-b)/(2-b)`$ and at most $`1/2`$. Thus the mean distance from $`C_i`$ to $`C_j`$ in units of cell width is bounded below by

$$
 j-i-\frac{b}{2(2-b)}
 \ge j-i-\frac{27}{400}.
$$

In the [main check](verify.py) the terms $`J,J^r`$ use this lower bound. In the sum for $`T`$ add $`2(1-b)/(2-b)\ge0.86`$ to the former coefficient $`(2j+D_i-3)`$ from the mean position of the integration variable. Treat the reflected product $`B`$ as before.

### Product remainder in $`2J`$

Let $`d=q-p`$ and $`\widehat F=\sqrt{L_0}`$. In forming the lower bound on $`2J`$ use $`\widehat F`$ as the baseline for the three factors of $`F(d)F(p)F(q)`$, lowering only the position factors on the first cell to $`f_1`$. The midpoint and cut arguments using cellwise convexity and $`-bF(x)/x\le F'(x)\le0`$ still apply to this baseline. For $`x\ge Y`$ we have

$$
 F(x)-\widehat F(x)\ge\frac{k(x)-L_0(x)}{2\cdot1.2}
$$

since $`Y^{-b}<1.2`$. In this section only write $`V(p),V(q)`$ for the position baselines and $`\widehat F(d)`$ for the distance baseline. Then

$$
 \begin{aligned}
 F(p)F(q)F(d)\ge{}&
 (F(p)-V(p))F(q)F(d)+V(p)V(q)\widehat F(d)\\
 &+V(p)(F(q)-V(q))\widehat F(d)+V(p)V(q)(F(d)-\widehat F(d)).
 \end{aligned}
$$

For $`p\le\delta`$ reserve the first term for the [proof on the first cell](first.en.md) and use the second for the earlier cut estimate. Use the increments in the third term for $`q\ge Y`$ and the fourth for $`d\ge Y`$. The two regions may overlap.

If $`q\ge Y`$ then $`k(q)\le u_2Y^{-s}`$, so by $`\Delta z\ge (25/64)(k(p)-k(q))`$ we have

$$
 I_j=f_j(f_j^2-u_2Y^{-s})_+,\qquad
 f_j\Delta z\ge(25/64)I_j\qquad(p\in C_j).
$$

For $`q\in C_i,\ i>544`$ include only $`j<i`$ and take $`d\ge(i-1-j)/L`$. For $`d\in C_i,\ i>544`$ include only $`j\le L-i`$ and take $`d\ge(i-1)/L`$. Thus in [bonus.py](bonus.py) use as a nonnegative coefficient of $`k(x)-L_0(x)`$ the downward-rounded value of

$$
 g_i=\frac{125}{384 L^2}
 \left[\sum_{j<i}(i-1-j)I_j+(i-1)\sum_{j\le L-i}I_j\right]
$$

In each term we used 1 for the remaining factor. Round $`L_0`$ upward at the left endpoint and subtract it as a constant. Add the coefficient of $`k`$ to the dual coefficient in the final integral.

## 5. Dual inequality and first cell

As in §6 of the [dual integral](../../ratio_peak/positive/README.en.md), with lower bound $`R(x)`$ for the cut, check

$$
 \sum_{t} M_U(x,t)v_t\le R(x),\qquad v_t\ge0
$$

at every node. For $`M_U`$ use the distance upper bound in §1. Convexity within each cell of the cut variable $`x`$ follows from monotonic decrease of $`U`$, so linear interpolation of the left side between nodes gives an upper bound. We also linearly interpolate the lower bound for $`R`$ between nodes. The deduction from the constant in §2 already accounts for any excess in the origin cell. Thus set $`V^*(x)=\sum v_t(\mathbf1_{x\le t}-t)`$ and round it downward to $`V`$ to extract $`\int Vk`$. Also apply the [distance-band lower bound](refine.py) to the remainder $`M_U-M`$.

Let $`w_0`$ be the step-function lower bound on $`k`$ obtained from the three constraints excluding the fourth point. Denote its downward-rounded mean by $`A_0`$ and set $`d_0=\int_Y^1(k-w_0)`$. Use the table under the condition $`\bar c<c_{\rm ref},\ \gamma A_0\le\bar c`$. When using only the reference constant take $`\bar c=c_{\rm ref},\ d_0=\Psi=0`$. The [upper bound for the extra contribution](extra.py) gives $`c_*\le c=\min(c_{\rm ref},\bar c+\mathrm{penalty})`$. In the implementation, when using the table, round penalty upward to at least one thousandth. Bound the negative cut contribution of $`c_*`$ using this $`c`$.

Let $`B_0`$ be the lower bound for the constant part and put $`D_1\le B_0+\int Vk-1/1000`$. The assumption $`H\le1/1000`$ implies $`P_0=\max(0,D_1)/c\le\operatorname{Var}(k)/\rho`$. Since $`\rho-A_0\ge d_0`$, for $`0\le g\le\bar c P_0/A_0`$ we have

$$
 \frac{c_*}\rho\operatorname{Var}(k)\le
 \frac{\bar c}{A_0}\int(k-A_0)^2
 -g(\rho-A_0-d_0)-P_0\Psi .
$$

Combine the right side with the linear terms and apply the [earlier integration of convex functions](../../ratio_surf/positive/README.en.md). Divide the interval from $`\xi=2^{-20}`$ to 1 into 20 dyadic bands, each split into 2,048 equal parts. Compare the two endpoint candidates for $`k`$ on each subinterval. On $`[\delta,1/8]`$ monotonic increase of $`Z`$ also permits the [at-most-one-switch argument](../../ratio_break/large/README.en.md) of §4.

For the integral over $`0<p\le\delta`$ use the [first-cell estimate](first.en.md). In the additional split, for each of $`Z(\xi)\le0.991u_1`$ and $`Z(\xi)\ge0.991u_1`$ add the upper bound from the primitive on $`p<\xi`$ to the upper bound for the convex-function integral over $`[\xi,\delta]`$. Take the **larger of the two sums**, compare it with the unsplit upper bound and use the smaller. In the latter integral, in units of $`2^{-31}`$ the width for band $`j`$ is $`2^{20-j}`$ for $`j=11,\ldots,20`$.

### Integer arithmetic

For signed 64-bit ranges use §7 of the [earlier estimates](../../ratio_peak/positive/README.en.md), §§2–4 of the [previous chapter's changes](../../ratio_tide/lower/README.en.md) and §4 of the [first-cell proof](first.en.md). The additions follow. The amplitude scale is $`F_0=1280`$, the scale for $`k`$ is $`S=10^5`$ and the intermediate calculations below use $`T=10^6`$.

- In [cutx.py](cutx.py) the upward error in $`x^a/a`$ scaled by $`10^{12}`$ is $`1/a+1<3`$. Add 4 to the endpoint difference. The largest cell mass is below $`0.05`$, and even after scaling $`0.05\cdot10^{12}\cdot1000L<2^{63}`$. Check that the integer sums of $`l,h`$ are each at most $`3LS`$ and the sum of $`|w|`$ is at most $`4LT`$. Even combining positive and negative parts, the convolution and prefix sums have absolute bound $`4\cdot3\cdot4 ST L^2<2^{63}`$.
- [boostx.py](boostx.py) uses 240 nodes. The initial integer lower bounds on $`W_{ij}`$ and $`h_i`$ are below $`25T`$. The sum of products arising from differences in summation by parts is bounded by $`2\cdot240\cdot25^2T^2<2^{63}`$. Check that the sum of $`v^{(1)}`$ is below $`100T`$ before applying the matrix again. Check that the lower bounds on $`\Delta z`$ are at most $`50T`$ and those on $`E`$ at most 300,000. The width-weighted sum of products is bounded by $`50T\cdot300000 L<2^{63}`$. Division by $`500L`$ gives the value at the cut scale $`10^9`$.
- In [bonus.py](bonus.py) we have $`I_j\le125`$, so the numerator is at most $`2L^2\cdot125T\cdot125`$. After returning the final coefficient to scale $`S`$ the inner product is at most $`82\cdot25 S^2 L`$.
- In $`4J`$ first round the distance weight down as $`(400i-27)f_{i+1}/100`$. Process the extra factor $`0.86`$ of the $`T`$ term before multiplying by the final amplitude. Since we check $`\sum g_i\le1.3 L F_0,\ i f_i\le L F_0`$ at integer scale we can use the same bound $`2(1.3)^2(LF_0)^3<2^{63}`$ as before.

## 6. Saved regions and weights

Partition the range of $`1000Z(Y)`$ at

$$
 0,750,770,790,800,810,\ldots,930,940,960,980,1000
$$

to obtain 21 parts. The three positions are ordered as $`\delta\le T_0\le Y`$. To choose the fourth point take $`544\le m\le1024`$ making $`\lfloor1000(m/L)^s\rfloor`$ closest to $`1000u_2`$. Set $`D=m/L`$ and round the bounds

$$
 \max(\ell_2,D^s)\le Z(D)\le\min(1,u_2(D/Y)^s)
$$

outward. After first splitting at the fourth point keep this point fixed. Incorporate the ordering of $`Z`$ and the above inequalities from monotonic decrease of $`k`$ into the lower and upper endpoints. Omit only branches with inconsistent endpoints.

When subdividing a region, consider axes wider than 1 in thousandths. Multiply their widths in coordinate order $`(\delta,Y,T_0,D)`$ by $`(32,10,5,5)`$ and choose the largest weighted width. Use the floor of the midpoint as the split point, except on the $`Y`$ axis for widths at least 8, where we use the nearest multiple of 5 if interior. Include the split point in both children.

The certificates from [part 0](parts/witness_00.csv.gz) through [part 20](parts/witness_20.csv.gz) are gzip-compressed CSV files without headers. Each row contains four lower endpoints, four upper endpoints, $`m`$ (0 if unused), the floor of the conditional lower bound times $`10^8`$, and 73 nonnegative dual weights scaled by $`10^8`$. When cell bounds are inconsistent, record empty for the floor and omit the weights. Numerical linear algebra is used only to propose weights.

The [recheck of saved weights](replay.txt) verified all 18,951 leaves. Of these, 31 were empty and 17,544 used a fourth point. The minimum floor was **100,001**. A [separate cross-check](check.py) uses a different procedure to confirm complete coverage and checks the slopes and tail-sum windows. All conditional lower bounds strictly exceed $`1/1000`$, contradicting the assumption. **The unconditional conclusion is $`H>1/1000`$.**

## 7. Critical exponent for general couplings

Fix an arbitrary log profile $`\ell`$ satisfying $`\ell(1)=0,\ 0\le\ell(x)-\ell(y)\le\log(y/x)`$ for $`0<x\le y\le1`$. In the [estimate in the exponent direction](../../ratio_peak/slope/README.en.md) take $`b_0=37/162,\ b_1=571/2500=0.2284,\ c=3.682`$. To estimate $`Q(z,u)`$ and $`I/A`$ there, use the last row $`u=1`$ of §5 of the [continuous reference constants at exponent 0.229](../../ratio_tide/positive/rows.en.md), with coefficient $`0.600`$. Indeed, if $`b\le b_1<0.229`$ then $`\exp(b\ell)`$ meets the conditions for exponent 0.229 and $`I/A`$ is the row ratio at starting point zero.

The [rational cross-check](slope.py) and [computation log](slope.txt) verify all required conditions and the bound

$$
 -\frac{d}{db}H[\exp(b\ell)]
 \le L'=1.2 M+Q_d+(F_0+2Q_z)W_0+W_1<245.502
$$

in the notation of that report. Even at $`b=b_0+1/245502<b_1`$ the continuous minimum is at least $`1/1000-L'/245502>0`$. By [existence of a zero and continuity](../../ratio_wave/global.en.md) and [agreement with the finite-size threshold](../../ratio_crest/upper/cutoff.en.md) this gives the opening lower bound on the critical exponent.

### Reproduction

Use Python and NumPy. Run the following from the project root. The main check also accepts multiple part numbers from 0 to 20.

~~~sh
python -B generalN/ratio_swell/lower/rowref.py
python -B generalN/ratio_swell/lower/triangle.py
python -B generalN/ratio_swell/lower/check_triangle.py
python -B generalN/ratio_swell/lower/verify.py
python -B generalN/ratio_swell/lower/check.py
python -B generalN/ratio_swell/lower/slope.py
~~~

[Row log](rows.txt) · [Coverage and weights log](replay.txt) · [Rate-of-change log](slope.txt)

[Further subdivision proof and reproduction](extension.en.md) · [Supplementary log](extension.txt)
