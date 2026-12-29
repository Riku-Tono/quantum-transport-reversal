# Extension across the range containing the critical exponent and restrictions on counterexamples at 0.229

**English** · [日本語](window.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Derivative on a pure-power interval](prefix.en.md) · [Short-distance two-point check](../short/README.en.md) · [Rational check](window.py) · [Output](window.txt)

## 1. Conclusions

Assume $`0.2284\le b\le0.230`$. By [exclusion of the bounded case](README.en.md) a nonconstant first-order stationary point diverges at the origin. The initial interval with exponent $`b`$ has length strictly greater than $`R`$ in each applicable row below, regardless of the sign of $`H`$.

|Lower bound on $`b`$|$`R`$|
|---:|---:|
|0.2284|$`1/2400`$|
|0.229|$`1/2048`$|
|0.2296|$`1/1600`$|

In particular, at $`b_*`$ the length exceeds $`1/1600`$, and even at the actual critical exponent $`b_{\rm sup}`$ for general couplings it exceeds $`1/2400`$. Moreover, under $`0.2284\le b\le0.229`$ and $`H[F]\le0`$ a stationary point **is a pure power to beyond $`1/750`$**. Even for a nonstationary profile we can replace the initial segment up to this length by a pure power while preserving nonpositivity.

**Sign test for all sizes.** For $`b=0.229`$, positivity of the coefficient at every finite size for every admissible coupling is equivalent to proving $`H[F]\ge0`$ under the following conditions.

$$
 \begin{gathered}
 \alpha=b\ \text{a.e. on }(0,1/750),\qquad
 \alpha=0\ \text{a.e. on }(0.998,1),\\
 Z(1/750)>0.54,\qquad Z(1/4)-Z(1/750)<0.125,\qquad Z(x)=x^{2b}F(x)^2 .
 \end{gathered}
$$

No cap is imposed on the number of switches in the remaining middle interval. Nonnegativity for this problem is still unproved.

## 2. Upper bound on sensitivity

Take $`0<y\le R\le1/750`$ and suppose the exponent on $`(0,y)`$ equals $`b`$. Set $`M=F(y),\ X=1/M,\ P=F^2,\ k=\int P-1,\ p_i=y M^i/(1-ib)`$. In (2)–(4) of the [pure-power interval calculation](prefix.en.md) denote the lower bound on $`b`$ by $`\beta`$. Upper estimates of the integrals use only $`b\le0.23`$. Change only the lower bound on $`1/(1-4b)`$ to $`1/(1-4\beta)`$. Take $`p_2\le p,\ 4.4R^{0.77}+3.4R\le e,\ 139\sqrt R\le j`$. Writing $`D=1+k+p,\ I_0=0.5+0.525k,\ J_0=\min(0.65,(1+k)/2)`$ gives

$$
 \begin{aligned}
 \frac{S_F(y)}{yM^4}
 &\le-\frac{4(I_0-e)}{D^2}
       \left(\frac1{1-4\beta}-\frac1{0.54}\right)
 +\frac{6J_0 X}{0.31}+\frac{(0.16+3.65k)X^3}{0.77}\\
 &\quad+\frac{X^2}{0.54}\left[4I_0+4.72(p+k(1-1/D))\right]+j .
 \end{aligned}\tag{1}
$$

Check the constants for the increased radius. We have $`g=R^{0.77}<0.0062,\ R^{0.31}<0.129,\ F(1-y)<1.001`$ and $`2p_3+1.01kp_1<1`$. From §2 of the [left-end derivative breakdown](../global/prefix.en.md), use for $`\dot T`$ the bound $`2.63kp_1`$ and for $`-\dot Q`$ the bound $`(5.3Rk^2+8.3g)p_1`$. Hence the coefficient of the direct terms apart from $`2Jp_3`$ satisfies $`0.001+3.63k+9.3g+(26.6+5.3)R<0.16+3.65k`$. The row integral loss is at most $`4.4g+3.4R`$ and the adjoint term still uses (3) of the [same estimate](prefix.en.md). This requires no stationarity assumption.

## 3. Refining the squared integral according to amplitude

Partition $`X`$ into closed intervals $`[x,x+0.001]`$ of width one thousandth. For small $`M`$, using only the integral of the pure-power upper bound for $`p_2`$ overestimates it. Thus set

$$
 p=\min\left(p_{\max},\frac{R}{0.54 x^2}\right),\qquad
 k\le\min\left(0.852,\frac{23}{27}(1-x^{54/23})+p\right)
$$

For $`x=0`$ omit the second candidate when computing $`p`$. Here $`p_{\max}`$ bounds $`R^{0.54}/0.54`$ from above. For the estimate of $`k`$ use $`P(t)\le\min(M^2,t^{-0.46})`$ for $`t\ge y`$ and separately add $`p_2`$ for the part with $`t<y`$.

At a nonconstant stationary point with $`x\ge0.475`$ use the [necessary condition](moments.en.md) $`V_4=\int(P-4)_+^2>0.35u,\ u=\sup\{t:F(t)>1\}`$. The following method applies even when $`M`$ is slightly larger than 2. On $`(0,y)`$ integrate the fourth power of the pure power, and on $`[y,u]`$ use $`F\le M`$, giving

$$
 0.35u<V_4\le12.5 R/x^4+u(x^{-2}-4)_+^2.
$$

Since $`F(t)\le (u/t)^b`$ for $`t<u`$, we have $`k\le0.852u`$. Thus the additional upper bound is

$$
 k\le\frac{0.852\cdot12.5 R}{x^4(0.35-(x^{-2}-4)_+^2)} .
$$

The denominator is positive even at $`x=0.475`$. The right side of (1) is nondecreasing in $`k,p,X`$. For the negative term use $`0.525(1+p)<2(0.5-e)`$. We also checked that the coefficient of $`I`$ is negative. Thus we may substitute the upper endpoints of $`k,p`$ above and $`X=x+0.001`$.

|$`1/R`$|$`\beta`$|$`p_{\max}`$|$`e`$|$`j`$|Range of $`X`$ checked|Upper bound in (1)|
|---:|---:|---:|---:|---:|---|---:|
|2400|0.2284|0.0277|0.013|2.84|$`[0,1]`$|$`-0.162`$|
|2048|0.229|0.0302|0.015|3.08|$`[0,1]`$|$`-0.267`$|
|1600|0.2296|0.0345|0.018|3.48|$`[0,1]`$|$`-0.172`$|
|750|0.2284|0.052|0.032|5.08|$`[0,0.299]`$|$`-0.289`$|

The [check](window.py) determines a lower bound for $`x^{54/23}`$ in steps of $`10^{-6}`$ by integer power comparisons. Using the first three rows, if the initial pure-power interval ended at or before $`R`$ we would have $`S_F<0`$ at that endpoint. Sensitivity continuity and stationarity would then extend the interval, a contradiction.

## 4. Application to nonpositive profiles without stationarity

Take $`0.2284\le b\le0.229`$ and write $`Z_0(t)=t^{2\cdot0.229}F(t)^2`$. The profile belongs also to the class with exponent cap 0.229. If $`H[F]\le0`$ the [two-point test](../short/README.en.md) gives $`Z_0(1/1024)>0.54`$. Since $`Z_0`$ is nondecreasing, at $`R=1/750`$ we have

$$
 F(y)\ge F(R)>\sqrt{0.54}\,750^{0.229}>1/0.299,\qquad y\le R .
$$

Thus the last row of the table applies. This row makes no assumption on $`V_4`$. Write $`F_y`$ for the profile obtained by replacing the exponent on $`(0,y)`$ alone by $`b`$. Then $`F_y(y)=F(y)`$. Hence by the [replacement derivative](../../ratio_peak/stationary/README.en.md),

$$
 H[F_R]\le H[F]-0.28\int_0^R(b-\alpha)F^4 .
$$

For a nonconstant stationary point the same endpoint argument as in the previous section shows that the initial pure-power interval already extends beyond $`R`$ before replacement.

Finally let $`b=0.229`$. If $`H_n\le0`$ at some finite size, the [amplitude-ratio theorem](../../ratio_tide/cap/README.en.md) implies an amplitude ratio exceeding 10000. The interpolant used in [transfer to the grid](../../ratio_crest/upper/cutoff.en.md) gives $`H[F]<H_n\le0`$. First perform the above replacement and then [make the right end constant](../../ratio_peak/stationary/tail.en.md). The value remains strictly negative. Apply the two-point test again to the resulting profile. Since $`Z`$ is constant on $`(0,1/750)`$, all the opening conditions hold. Conversely, if a profile under those conditions satisfies $`H[F]<0`$ then [convergence under sampling](../../ratio_wave/global.en.md) gives negativity at sufficiently large finite sizes. This proves the equivalence.
