# The continuum limit determines the threshold for positivity at every finite size

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

**At $`b=0.227`$, for every $`N\ge3`$ and every admissible coupling, $`c_N[f]>0`$.** Moreover the all-size threshold $`b_{\rm sup}`$ equals the first exponent $`b_\infty`$ where the continuum minimum vanishes. Strict positivity persists at every finite size even at the threshold itself.

$$
 \boxed{\displaystyle 0.2270609880933139
 < b_{\rm sup}=b_\infty
 \le\beta(u_{\ast})<0.229634852894990732049344665.}
$$

The width has decreased from the [preceding bounds](../ratio_surf/README.en.md) by about $`23.34\%`$ to approximately $`0.002573865`$. The digits at the right endpoint reflect the precision of the counterexample.

**Is one breakpoint worst?** At critical exponent $`\beta(u_{\ast})`$ the candidate's own sensitivity is negative everywhere to the left and positive everywhere to the right. Its only zero is $`u_{\ast}`$. Sufficiently small changes cannot improve on this candidate, regardless of how many breakpoints are added or where. **Global optimality for general couplings remained open at this stage.** The question was whether a distant continuum profile could outperform or tie the candidate.

[Typeset report](report.en.html) · [Verification log](verification.txt) · [All-size positivity](positive/README.en.md) · [Equality of thresholds](upper/cutoff.en.md) · [Sensitivity over the full interval](sensitivity/README.en.md) · [Necessary conditions for an improvement](global.en.md) · [Counterexample](upper/README.en.md)

![Left, one-sided sensitivity bounds. Right, successive enclosures of the critical exponent for general couplings.](switch.en.svg)

The left plot uses $`r=i/8192`$ for $`2\le i\le8189`$, connecting upper bounds on $`S`$ to the left and lower bounds on $`S`$ to the right. The breakpoint value $`S=0`$ was proved separately. We subtracted $`3\cdot10^{-5}`$ from lower bounds on the integrated trial density, additionally used the guarantee $`|r-u_{\ast}|/2`$ near the center, and normalized with $`C^3\le1.331`$. See the [source table](sensitivity/density.csv) and [plotting script](figure.py). The curves do not determine the actual sensitivity magnitude or slope.

## 1. Guarantee at exponent 0.227

For a positive coupling sequence $`f`$ satisfying, for every $`j\ge1`$,

$$
 \left(\frac j{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

write $`f\in\mathcal F_b`$. Following the [transport coefficient definition](../general_coupling/audit/README.en.md), $`c_N[f]`$ takes the strong-dephasing coefficient at fixed exit ratio and then sends that ratio to infinity.

$$
 b_{\rm sup}=\sup\{b\ge0:\ c_N[f]>0\ \text{for all }f\in\mathcal F_b,\ N\ge3\}.
$$

Set $`n=N-1`$, $`\rho=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$ and $`H_n=\rho^2 f(n)c_N[f]/(2n)`$. Multiplying adjacent ratios gives $`f(j)/f(n)\le(n/j)^b`$. Bounding a decreasing function's right-endpoint sum by its integral gives $`\rho\le 1/(1-2b)`$. Thus the [positivity proof](positive/README.en.md) and $`H_n>1/1000`$ yield

$$
 \boxed{\displaystyle c_N[f]>\frac{(1-2b)^2}{500}\frac{n}{f(n)}
       \quad(0\le b\le47/207,\ N\ge3).}
$$

At $`b=0.227`$ the lower bound is $`0.000596232\,n/f(n)`$. Neither log-convexity nor any extra amplitude-ratio constraint is needed. Combining with [exponent differentiation and finite-lattice transfer](sensitivity/lower.en.md), §5, extends this formula to $`b\le 47/207+1/(900\cdot269)=0.22705727062119\ldots`$. Even at $`b=4214479/18561000=0.2270609880933139378\ldots`$ we guarantee $`H_n>1.93\cdot10^{-6}`$.

|Range|Exponents checked|Main argument|
|---|---|---|
|$`2\le n\le2^{24}`$|$`0.230`$|The [existing finite calculation](../ratio_break/finite/README.en.md) was [rechecked](positive/finite.txt).|
|$`n\ge2^{24}`$|$`227/1000,\ 47/207`$|We added a [row-position bound](row/README.en.md) and tangents to squared differences, checking 1265 and 1745 boxes respectively.|
|Continuum|To the right of $`47/207`$|Removing lattice errors leaves a minimum of at least $`19/9000`$. Combining this margin with [exponent differentiation](sensitivity/lower.en.md) raises the lower endpoint.|

## 2. No finite size reaches zero first

Denote the class of profiles satisfying $`F(1)=1`$, $`\log F(x)=\int_x^1\alpha(r)\,dr/r`$ and $`0\le\alpha\le b`$ by $`\mathcal A_b`$. Write the [continuum coefficient](../ratio_wave/variation/README.en.md) as $`H[F]`$. Let the first zero of $`m_\infty(b)=\min_{\mathcal A_b}H[F]`$ be $`B=b_\infty`$. The [convergence and variation results](../ratio_wave/global.en.md) establish its existence. Just above $`B`$, sampling a negative profile produces a finite counterexample. Thus $`b_{\rm sup}\le B`$.

For the converse take $`b=B`$ and split the admissible sequences according to $`\tau=f(1)/f(n)`$.

- For $`\tau\le180`$ the [bounded-ratio proof](cap/README.en.md) covers all $`b\le0.230`$ and gives $`H_n>1/1000`$.
- For $`\tau\ge180`$ set $`h=1/n`$ and fill the initial gap $`0<x<h`$ with $`F(x)=\tau(h/x)^B`$. Use log–log linear interpolation between lattice points. The [leading transfer term](upper/transfer.en.md) gives a positive first-cell contribution proportional to $`h\tau^4`$ with error at most $`h\tau^2(30000+24\tau)`$. Their [difference](upper/cutoff.en.md) gives $`H_n>H[F]+7962h\tau^2>0`$. The last inequality uses $`F\in\mathcal A_B`$ and thus $`H[F]\ge0`$.

These two cases prove $`b_{\rm sup}=B`$. The [short-distance sensitivity improvement](sensitivity/rate.en.md) further gives, for every admissible sequence and every $`n\ge2`$,

$$
 \boxed{H_n>4\cdot10^{-5} n^{-(1-4B)},\qquad
 c_N[f]>8\cdot10^{-5}(1-2B)^2\frac{n^{4B}}{f(n)}.}
$$

Writing $`B_n`$ for the first nonpositive exponent at each fixed size gives $`B_n>B`$ for all sizes. By the [asymptotic formula](upper/critical.en.md), $`n^{1-4B}(B_n-B)`$ converges to a finite positive limit. Monotonicity of $`B_n`$ is unnecessary.

## 3. Moving a breakpoint and adding more breakpoints

Write the exponent at which the continuum quantity for $`F_u(x)=(\min(x,u)/u)^{-b}`$ vanishes as $`\beta(u)`$. The [curvature estimate](../ratio_wave/variation/convexity.en.md) guarantees a unique minimizer on $`J=[0.666179,0.666216]`$. Call it $`u_{\ast}`$ and set $`b_{\ast}=\beta(u_{\ast})`$. We updated the [enclosures of the location and critical exponent](upper/README.en.md).

$$
 \begin{aligned}
 0.666197291683 &<u_{\ast}<0.666197291830,\\
 0.229634852894990732049321511 &< b_{\ast} <0.229634852894990732049344665 .
 \end{aligned}
$$

The lower endpoint in the second line applies only to **one breakpoint within the specified interval**. At the right endpoint the sequence $`f(j)=\min(j,0.66619729175\,n)^{-b}`$ gives a negative coefficient for every $`n\ge2^{1060}`$. Do not round $`0.66619729175\,n`$. This is a sufficient condition. The first negative size remains unknown.

**Checking the middle region.** At $`b=b_{\ast}`$ set $`F_{\ast}=F_{u_{\ast}}`$ and $`\alpha_{\ast}=b_{\ast}\mathbf1_{r<u_{\ast}}`$. The sensitivity $`S(r)`$ is the derivative of $`H`$ when the log amplitude is increased uniformly only on $`x<r`$. The [full-interval proof](sensitivity/README.en.md) establishes for the true $`u_{\ast}`$ and $`b_{\ast}`$ that

$$
 S(u_{\ast})=0,\qquad
 \operatorname{sgn}(r-u_{\ast}) S(r)\ge \frac{r|r-u_{\ast}|}{150}\qquad(0<r<1)
$$

We bounded the trial density from below on [8,187 closed cells](sensitivity/mesh.en.md) and separately estimated the [difference from the true solution](sensitivity/constants.en.md) and both endpoint singularities.

Towards any admissible exponent $`\alpha`$ take the path $`\alpha_\theta=(1-\theta)\alpha_{\ast}+\theta\alpha`$ and call its profile $`G_\theta`$. On the left the exponent can only decrease and on the right it can only increase. Thus for $`d=\int_0^1|\alpha-\alpha_{\ast}|dr`$,

$$
 \left.\frac{d}{d\theta}H[G_\theta]\right|_{0+}
 =\int_0^1 S(r)(\alpha(r)-\alpha_{\ast}(r))\frac{dr}r
 \ge\frac{d^2}{140} .
$$

This rate of increase at the starting point applies in every direction. The [local comparison](sensitivity/radius.en.md) and [short-distance improvement](global.en.md) further give

$$
 \int_{2^{-38}}^1|\alpha-\alpha_{\ast}|\frac{dr}r\le10^{-19}
 \quad\Longrightarrow\quad H[G_1]\ge d^2/2 .
$$

The radius is sufficient only. The number of breakpoints is unrestricted, and between zero and $`2^{-38}`$ the exponent can vary freely within the admissible range.

**Remaining question at this stage.** Equality $`B=b_{\ast}`$ holds exactly when every admissible continuum profile at exponent $`b_{\ast}`$ satisfies $`H\ge0`$. Sensitivity changes as the profile departs from the candidate. If a negative value can be reached, some profile has sensitivity of strictly opposite sign to the candidate at almost every modified position. Even a tie requires another **nonconstant stationary point** with positive value. The constant profile has sensitivity $`4r-2r^2>0`$, illustrating how the signs on either side can change with the profile. The [proof of necessary conditions](global.en.md) distinguishes these cases. At this stage the existence of such a competitor in general, and the comparison over all single breakpoints including those outside $`J`$, remained open.

## 4. Reverification

The proof combines analytic inequalities with computer-assisted integer, rational and interval calculations. It has not been formalized in a proof assistant. We combined chapter logs into [one file](verification.txt). Preserve the relative directory structure because the calculations use earlier lemmas and trial functions.

Use Python, NumPy and python-flint. The [batch checker](check.py) lists targets with `--list`. With no arguments it runs the chapter checks in order. It recomputes the 8192-cell sensitivity calculation. For the upper bound it reads saved main and adjoint sums to evaluate errors and signs. See the [upper-bound chapter, §5](upper/README.en.md) to regenerate all three main sums and the adjoint sum.

~~~sh
python -B generalN/ratio_crest/check.py --list
python -B generalN/ratio_crest/check.py
~~~
