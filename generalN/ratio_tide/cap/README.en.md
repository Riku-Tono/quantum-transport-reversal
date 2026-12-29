# How far can finite-size counterexamples be excluded at exponent 0.229?

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Let $`0\le b\le 229/1000`$ and $`n=N-1\ge2`$. Suppose a positive sequence $`f`$ satisfies the following for every positive integer $`j`$.

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

Set $`\tau=f(1)/f(n)`$, $`\rho_n=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$ and $`H_n=\rho_n^2 f(n)c_{n+1}[f]/(2n)`$. Then the following implication holds.

$$
 \boxed{\displaystyle \tau\le 10000\quad\Longrightarrow\quad
 H_n>9/10000,\qquad c_{n+1}[f]>0.0005287752\,\frac{n}{f(n)}.}
$$

Since $`\tau\le n^{229/1000}`$, **the conclusion applies to every admissible sequence for $`3\le N\le293\,257\,351\,698\,624\,646`$**. Any nonpositive counterexample must have both $`N\ge 293\,257\,351\,698\,624\,647`$ and $`\tau>10000`$. This does not settle the existence or minimum size of such a counterexample. The theorem also applies beyond the stated range of $`N`$ whenever the amplitude ratio satisfies the condition.

In what follows take $`b=229/1000`$. Sequences admissible at smaller exponents are also admissible at this exponent. Write $`s=2b=0.458`$, $`a=1-s=0.542`$, $`r=1-2s=0.084`$ and $`C=10000`$. The [definition of the coefficient](../../general_coupling/audit/README.en.md) takes the strong-dephasing limit first.

## 1. An amplitude cap for continuous profiles

Assume $`F(1)=1`$, $`1\le F(x)/F(y)\le(y/x)^b`$ for $`0<x\le y\le1`$, and $`F(0+)\le C`$. For the [continuous coefficient](../../ratio_wave/variation/README.en.md) we will prove

$$
 \boxed{H[F]>1/1000}
$$

We use the continuous part of the [proof of all-size positivity in the previous chapter](../../ratio_peak/positive/README.en.md). We raise the exponent, incorporate an amplitude cap near the origin, and improve the triangular margin, the short-distance quadratic term and the cut error. The previous conclusion is never extrapolated to exponent 0.229. We detail the changes and their justification below.

Set $`k=F^2,\ Z(x)=x^s k(x),\ \delta=2^{-10},\ T_0=1/4,\ Y=17/32`$. Write $`\ell_j,u_j`$ for the lower and upper endpoints for $`Z`$ at the four points $`(\delta,Y,T_0,w/32)`$. We retain the coarse partition with $`L=1024`$, the 2048 subdivisions of each of the 20 dyadic bands toward the origin, the 73 cut points and the nonnegative dual weights from the previous chapter. All upward and downward rounding of exponent-dependent powers is recomputed at the new exponent. In particular, $`2(1/2)^a/a<64/25`$, $`2-3b=1.313>1.31`$ and $`Y^{-b}<1.2`$ allow the same coefficients in the degree and tangent estimates. Assuming $`H\le1/1000`$, we compute a contradictory lower bound in each region.

## 2. Distance-dependent margins and degree estimates

Let $`z`$ be the mean-zero solution of $`L_k z=k-\int k`$. By the [row comparison](../positive/rows.en.md), use $`N_0(\zeta)\le c_\triangle D_0(\zeta)-E(\zeta)`$ wherever the table applies. Here $`E`$ is a uniform lower bound on each cell of a partition into $`4096`$ parts, with zero on the first four cells. Use $`\ell_1`$ for $`\ell_0`$ in that report. We follow its conventions for selecting the table endpoints $`u`$ and $`\ell`$ and for $`c_\triangle=\bar c+0.32d_0-\Psi`$ and its correction. For the lower bound on the row coefficient use $`c_0=\bar c-0.091(u_2-\ell_1)`$, or $`c_0=c_{\rm ref}`$ without the table. Since we combine the estimate with the reference constant as $`c_*=\min(c_{\rm ref},c_\triangle)`$, we modify the margin as follows. Set $`c=\min(c_{\rm ref},\bar c+p)`$, where $`p`$ bounds $`0.32d_0`$ above in units of one thousandth. If necessary, increase $`c`$ by one step within the reference limit to make it at least $`\bar c+0.001`$.

$$
 E_*(\zeta)=\max\{0,E(\zeta)-2(\bar c+p-c)_+\}.
$$

Indeed, if $`c_\triangle>c_*`$, the difference is at most $`(\bar c+p-c)_+`$, and $`D_0(\zeta)\le1/a<2`$. The two comparisons give $`N_0\le c_*D_0`$. Where only the reference constant is used, without the table, set $`E_*=0`$.

By the [denominator bound for solution differences](../../ratio_peak/positive/short.en.md) we have $`-dz\ge(-dk)/D`$, where $`D(x)=\int_0^x k+\int_0^{1-x}k`$ is nondecreasing up to $`1/2`$ and nonincreasing thereafter. For $`p<q`$ set $`y=\min(q,1/2)`$. Then

$$
 D(x)\le D_+(q):=\min\left\{\frac{64}{25},\int_0^1 k+\int_0^y k-y\right\}
 \quad (p\le x\le q).
$$

Thus the third line of the [row decomposition in the previous chapter](../../ratio_peak/positive/README.en.md), §4, supplies the following contribution to the coefficient of $`-dz(q)`$ at $`q`$.

$$
 \int_\delta^q\frac{2(1-p)^{3-3b}}{D_+(q)}
 E_*\!\left(\frac{q-p}{1-p}\right)
 [k(p)-k(q)]\,dp .
$$

In the [computation](boost.py) of the integral for $`D_+`$, use $`u_3 x^{-s}`$ on the first cell only. On the subsequent cells take the left endpoint value of the upper bound obtained by dropping the condition on $`\delta`$. Group the nodes of $`q`$ and take a lower bound over the entire interval including both adjacent cells. When $`p,q`$ belong to $`[p_-,p_+]`$ and $`[q_-,q_+]`$ respectively, with $`p_+<q_-`$, the starting point of the row satisfies

$$
 \frac{q_--p_+}{1-p_+}\le\frac{q-p}{1-p}\le\frac{q_+-p_-}{1-p_-}.
$$

Take the minimum of $`E`$ including both endpoint cells. Round the length down to the nearest power of two. The union of the intervals of this length taken from the left and right covers the original interval. When $`p_+\ge q_-`$, the lower endpoint cell extends to 0, so this contribution vanishes. Discard positive contributions for $`p>896/1024`$. For the difference, use the positive part of the lower bound at $`p_+`$ minus the upper bound at $`q_-`$. When $`q_-=0`$, we already have $`E=0`$.

## 3. Capping the amplitude near the origin

Set $`\xi=2^{-20}`$. For $`0<x<\xi`$, $`v=k(x)`$ satisfies

$$
 v\le U(x)=\min(C^2,u_1 x^{-s}),\qquad
 x_0=(u_1/C^2)^{1/s}<\xi
$$

Here we used $`C^2>\xi^{-s}`$. Hence the [primitive with a cap](../../ratio_crest/cap/README.en.md) gives

$$
 J_t=\int_0^\xi U(x)^t dx
 =u_1^t \frac{\xi^{1-st}-st\,x_0^{1-st}}{1-st},
 \qquad t=1/2,1,3/2,2 .
$$

With the short-distance correction the integrand is

$$
 \Phi(v)=v(ev-\kappa\sqrt v-m)+\kappa K\sqrt v+d .
$$

We check $`e>0,\ m\ge0,\ e U(\xi)\ge\kappa\sqrt{U(\xi)}+m`$. The convex function in parentheses is nonpositive at 0 and nonnegative at $`U(\xi)`$. Thus on $`0\le v\le U(x)`$ an upper bound is $`\Phi(U(x))`$. The integral is therefore bounded above by

$$
 eJ_2-\kappa J_{3/2}-mJ_1+
 \kappa K\sqrt{u_1}\frac{\xi^{1-b}}{1-b}+d\xi .
$$

Only for the positive square-root term did we use the original power bound. If the correction is unavailable, revert to the quadratic with $`\kappa=0`$ and discard $`-m J_1`$ when $`e U(\xi)\ge m`$ cannot be verified. On the finite mesh over $`[\xi,\delta]`$ we retain the previous upper bound.

### Cases determined by the height near the origin

For $`\ell_1\ge0.6`$ we distinguish two cases using **a single value** $`Z(\xi)`$.

1. If $`Z(\xi)<0.97u_1`$, then $`Z(x)\le0.97u_1`$ for all $`x<\xi`$. We can replace $`u_1`$ by $`0.97u_1`$ throughout the integral above.
2. If $`Z(\xi)\ge0.97u_1`$, then $`k(d)\ge0.97u_1d^{-s}`$ for all $`d\ge\xi`$. For $`d\ge\delta`$ take the larger of this and $`\ell_1d^{-s}`$.

In the second case, take the distance bands in §3 of the [short-distance quadratic estimate](../../ratio_peak/positive/short.en.md) from $`\xi`$ to $`1/16`$, dividing each dyadic band into 64 parts. For $`d\in(x,y]`$ let $`w`$ be a lower bound for $`k(d)`$ and $`X=\max(0.5,u_3)x^{-s}`$ an upper bound. Round the following quantity down.

$$
 g_{x,y}=\frac{\bigl(c_0 w-(M-3x/4)\sqrt w\bigr)_+}{D_+(y)^2}
$$

Here alone $`D_+`$ and $`M`$ denote the short-distance upper bounds in §§1–2 of that report. For all $`0<d\le\delta`$ we have $`k(d)\ge k(\delta)`$, so the direct row remainder is nonnegative. Indeed, $`c_0\ge1/2`$ and $`0.5\sqrt{0.3}\delta^{-b}>1.3\ge2/(2-s)`$. For $`\delta\le d\le1/16`$ the lower bound is $`h d^{-s}`$ with the constant $`h=\max(\ell_1,0.97u_1)\ge0.3`$, and $`b c_0\sqrt h\,d^{-b-1}>3/4`$. Thus the remainder stays nonnegative through the last distance used, and only the remaining distances require the original suffix-sum comparison.

Let the row start at $`p<\xi`$ and set $`v=k(p)`$. For $`d>\xi`$ we have
$`z(p)-z(p+d)\ge z(p)-z(d)\ge(v-k(d))/D_+(y)`$.
Combining the direct remainder with the square of this difference gives a contribution from the band
of at least $`g_{x,y}(y-x)(v-X)_+^2`$. Treat $`(1-X/v)_+^2`$ as a convex function of $`1/v`$ and take its tangent at $`1/2000`$. If $`z_X=(1-X/2000)_+`$, then

$$
 (1-X/v)_+^2 v^2\ge (2-z_X)z_X v^2-2X z_X v.
$$

Multiply by $`g_{x,y}(y-x)`$ and sum over all distance bands. Round the quadratic coefficient down and the magnitude of the linear coefficient up to update $`e,m`$ in $`\Phi`$. Use this only for the integral over $`p<\xi`$. Its domain is disjoint from the existing lower bound for $`p\ge\xi`$. Take the larger of the two integral upper bounds, then the smaller of that value and the original bound without the case split. The same case applies throughout each profile.

## 4. Upper bound on the cut error

Use the notation of the [cut integral](../../ratio_peak/positive/inner.en.md). In this section only write $`d=1/2`$, $`C(q)=\int_0^q k/\rho`$ and $`D(p)=1-C(1-p)`$. Distinguish $`C(q)`$ from the amplitude cap $`C`$. For a cut at $`x\le d`$ let $`w=\min(x,t)`$ and $`l=\max(x,t)`$. Then

$$
 A(x)=\int_0^1 K_x(t)(-dk(t)),\qquad
 K_x(t)=\int_0^w[C(l-p)+D(p)-l]dp .
$$

In addition to the earlier upper bounds, the `more` routine of [cutloss.py](cutloss.py) uses the following three estimates.

**Cumulative ratio.** Denote the four positions by $`v_i`$ and set
$`L_0(t)=\max(1,\max_i\ell_i\max(t,v_i)^{-s})`$,
and $`U_0(t)=\min(t^{-s},\min_{2\le i\le4}u_i\min(t,v_i)^{-s})`$.
Take $`h=u_2`$ for $`q\le Y`$ and $`h=u_3`$ for $`q\le T_0`$. Then

$$
 C(q)\le \frac{h q^a}{a\int_0^1\max(L_0(t),h t^{-s})dt}.
$$

Indeed, for $`z=Z(q)`$, the mass on $`[0,q]`$ is at most $`zq^a/a`$. The remaining mass is at least $`\int_q^1\max(L_0(t),zt^{-s})dt`$. Together these give
$`C(q)\le (q^a/a)/(q^a/a+\int_q^1\max(L_0(t)/z,t^{-s})dt)`$
whose right-hand side is nondecreasing in $`z`$. Thus we can increase $`z`$ to $`h`$. For $`t\le q`$ we have $`L_0(t)\le k(t)\le ht^{-s}`$, proving the claim. Bound the integral below by a right endpoint sum, using $`h\delta^a/a`$ on the first cell only. For this multiplier of $`q^a`$ impose a floor of $`0.95`$ when $`h=u_2`$ and $`0.8`$ when $`h=u_3`$. Use the smaller of the former value and the previous $`\lambda`$ as the new $`\lambda`$, and the smaller of the latter and the new $`\lambda`$ as $`\mu`$.

**Integral on the opposite side.** Since $`D(p)/p`$ is nondecreasing, for $`w\le d`$ we have

$$
 \frac{2}{w^2}\int_0^w D(p)dp\le
 \frac{8}{\rho}\int_{1/2}^1(t-1/2)k(t)dt .
$$

Evaluate the numerator on the right with left endpoint values of $`U_0`$ and the denominator with right endpoint values of $`L_0`$. Also use the [previous upper bound](../../ratio_wave/positive/shift.en.md) of $`10/9`$ for the numerator. Clip the resulting ratio to $`[0.65,1]`$ and denote it by $`\beta`$. Clipping at the upper end is valid because $`D(p)\le p`$.

**Increment in height.** On $`[T_0,Y]`$,

$$
 -dk(t)=Z(t)s t^{-1-s}dt-t^{-s}dZ(t).
$$

First replace the integration kernel $`K_x(t)`$ by the previous nonnegative upper bound, then subtract the contribution of the second term on the right. We therefore need a **lower bound on the replacement kernel**. For $`T_0\le t\le d`$ the upper bound $`K^\lambda`$ divided by $`w`$ is concave in $`w`$. Its limit at $`w=0`$ and its value at $`w=l`$ are bounded below, respectively, by

$$
 0.95 l^a-l,\qquad \frac{0.95l^a}{1+a}-0.675 l
$$

Both expressions are concave in $`l`$, so take the smaller value at the endpoints $`l=T_0,d`$. For $`d\le t\le Y`$ the upper bound divided by $`x`$ is $`t^a-t\ge Y^a-Y`$. Let $`K_0>0`$ be the minimum of these five numbers. Using $`w/x\ge\min(1,T_0/x)`$ we can further reduce the upper bound on $`A(x)/x`$ by

$$
 K_0 Y^{-s}\min(1,T_0/x)(\ell_2-u_3)_+
$$

Indeed, $`\int_{T_0}^Y dZ(t)=Z(Y)-Z(T_0)`$. In the cells on either side of a node use the right endpoint value of $`x`$. Reduce the extra deduction from $`\mu`$ by a factor $`(1-j/256)_+`$ and the improvement by $`1-(j/512)^3`$, each factor lying between 0 and 1. Retain the earlier special treatment of the first cell and piecewise integration of the cut kernel.

## 5. Transfer to the lattice with the amplitude cap in place

For $`\tau\le180`$ the [earlier theorem with cap 180](../../ratio_crest/cap/README.en.md) gives $`H_n>1/1000`$. Now suppose $`180\le\tau\le C`$. We have $`n\ge4`$ and set $`h=1/n`$. Set $`F(jh)=f(j)/f(n)`$ and interpolate linearly in log-log coordinates between the lattice points. Only to the left of the first lattice point set

$$
 F(x)=\min(C,\tau(h/x)^b),\qquad 0<x<h
$$

Then $`F`$ is still admissible and retains $`F(0+)\le C`$. Write $`F_h`$ for the right endpoint samples. By (2) in §2 of the [transfer remainder estimate](../../ratio_crest/upper/cutoff.en.md),

$$
 H_n\ge H[F]+\frac{I}{\rho^2}\int_0^1(F^4-F_h^4)
                 -h\tau^2(30000+24\tau).
$$

The proof of this remainder uses the bounds $`F(x)\le\tau(h/x)^b`$ and $`\int_0^h F^k\le h\tau^k/(1-kb)`$ on the first cell, so it also applies to the present extension. No comparison of $`b`$ with the critical exponent is used here. We have $`I\ge1/2`$ and $`\rho\le1/a`$. Direct integration on the first cell, split at $`x=h(\tau/C)^{1/b}`$, gives

$$
 \int_0^1(F^4-F_h^4)
 \ge h\tau^4\frac{1-r}{r}\left(1-(\tau/C)^{r/b}\right).
$$

Set $`\mu_0=a^2(1-r)/(2r)`$. Consider the points
$`180,192,256,512,1024,2048,3500,7000,9800`$
For each adjacent pair $`v,w`$ we checked

$$
 \mu_0 v^2\left(1-(w/C)^{84/229}\right)>30000+24w
$$

The comparison is between $`(w/C)^{84}`$ and $`\left(1-(30000+24w)/(\mu_0v^2)\right)^{229}`$. We also verified positivity of the base in the latter expression. For $`180\le\tau\le9800`$ this yields $`H_n>H[F]>1/1000`$. For $`9800\le\tau\le C`$, nonnegativity of the leading term and $`\tau\le n^b`$ give

$$
 h\tau^2(30000+24\tau)
 \le\tau^{-542/229}(30000+24\tau)
 \le 9800^{-542/229}(30000+24\cdot9800)<1/10000.
$$

Thus $`H_n>9/10000`$. Since $`\rho_n\le1/a`$, the claim for $`c_N`$ follows. Finally, bisection determined the integer $`n`$ satisfying $`n^{229}\le C^{1000}<(n+1)^{229}`$. [Integer check](check.py)

## 6. Computer-assisted proof and replay

The [main check](verify.py) first divides the range of $`Z(Y)`$ into 21 closed intervals. As in [§7 of the previous chapter](../../ratio_peak/positive/README.en.md) it then bisects closed intervals while preserving the ordering of the four points. Both children include the split point. Use $`Y`$ in place of $`w/32`$ until the fourth point is active. Once activated, the point chosen for that branch stays fixed. Floating-point arithmetic selects candidate dual weights. All pass or fail decisions use integer inequalities and rational arithmetic. Comparisons with the adjacent integers verify or correct the initial estimates of square roots and powers.

[Part 0](weights/witness_00.csv.gz) through [part 20](weights/witness_20.csv.gz) are gzip-compressed CSV files without headers. The first nine entries are the four lower endpoints and four upper endpoints in thousandths, followed by $`w`$ (0 when unused). Entry ten is the floor of $`10^8`$ times the conditional lower bound. The next 73 entries are the dual weights multiplied by $`10^8`$. Where the upper and lower envelopes conflict, the row ends with `empty` as the tenth entry.

Of 20,933 regions, 37 are empty and 19,612 use the fourth point. The minimum floor among nonempty regions is **100,028**. All conditional lower bounds under $`H\le1/1000`$ strictly exceed $`1/1000`$, giving the unconditional conclusion $`H>1/1000`$.

### Integer ranges

For the earlier bounds see [§7 of the previous chapter](../../ratio_peak/positive/README.en.md) and the [row verification](../positive/rows.en.md). The changes are listed below. Set $`S=10^5,\ T=10^6`$.

- In the [suffix-sum integral](boost.py) the integer value of $`E_*`$ is at most $`0.3T`$, the power and the reciprocal degree are at most $`T`$, and the difference of squared amplitudes is at most $`25S`$. The sum of products is bounded by $`25S\cdot0.3T\cdot1024<2^{63}`$. Dividing by $`50L`$ at the end accounts for the width scale $`L`$ and the factor 2 in §2, yielding a lower bound scaled by $`10^9`$.
- At short distances the upper bound on $`X`$ is below $`600T`$ on the integer scale. The numerator of $`2X(2000T-X)`$ is bounded by $`2\cdot600\cdot2000\,T^2<2^{63}`$. The rounded $`g`$ is below $`400T`$ and the linear coefficient of the tangent is at most $`1000T`$. Rescale the product to units of $`T`$ first. The integer sum of widths is at most $`2^{26}/16`$, so the subsequent sum of products is also bounded by $`400\cdot1000T\cdot 2^{22}<2^{63}`$.
- In the [cut error](cutloss.py) the new lower bound on the squared amplitude is at most $`25\cdot10^{11}`$. The sum of products for $`\beta`$ is at most $`L^2\cdot25S`$. Before accumulating deductions we verify that the multiplier for each integral is less than $`7\cdot10^9`$. Undo the scaling by $`10^6`$ of the correction before applying the weights for the individual nodes.
- The quadratic numerator on the finite mesh is bounded by $`620(600S)^2<2^{63}`$. In the final accumulation we also check the product of the maximum absolute summand and the number of terms in each band. The integral below $`\xi`$ uses arbitrary-precision rational arithmetic.

### Reproduction

Run the following from the project root using Python and NumPy. The last check independently verifies consistency between the partition and the records, coverage of the intervals for the suffix-sum minima, the short-distance threshold and the transfer to the lattice.

~~~sh
python -B generalN/ratio_tide/positive/rowref.py
python -B generalN/ratio_tide/positive/triangle.py
python -B generalN/ratio_tide/positive/check_triangle.py
python -B generalN/ratio_tide/cap/verify.py
python -B generalN/ratio_tide/cap/check.py
~~~

To replay only part of the main check, specify multiple part numbers from 0 to 20. Use `--generate` only to rewrite the weights.

[Row verification log](../positive/rows.txt) · [Verification log for the proof with a bounded amplitude ratio](results.txt)
