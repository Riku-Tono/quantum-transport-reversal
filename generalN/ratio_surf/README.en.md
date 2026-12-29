# Results on all-size positivity and local optimality of one breakpoint

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

**At $`b=0.226`$, positivity holds for every $`N\ge3`$.** The same conclusion extends slightly further to $`31/137=0.22627737226\ldots`$. The critical supremum for general couplings satisfies

$$
 \boxed{\displaystyle \frac{31}{137}<b_{\rm sup}<0.22963485289499073204994 .}
$$

The width of the interval decreased by about $`26.09\%`$ from the [previous volume](../ratio_wave/README.en.md) to roughly $`0.00335748`$. The number of digits at the upper end reflects the precision attained for a particular counterexample.

**Multiple breakpoints.** At the one-breakpoint critical exponent in the continuum limit, adding arbitrarily many breakpoints cannot worsen the result if the changes are confined to sufficiently small neighborhoods of the breakpoint and both endpoints. Global optimality for changes throughout a broad intermediate region and for arbitrary finite sizes remained open at this stage.

[Rendered equations](report.en.html) · [Verification log](verification.txt) · [All-size proof](positive/README.en.md) · [Local comparison](local/README.en.md) · [Broad search](middle/README.en.md) · [Counterexample](upper/README.en.md)

## 1. Theorem for all sizes

Write $`f\in\mathcal F_b`$ if a positive sequence of coupling amplitudes $`f`$ satisfies

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

for every positive integer $`j`$. Following the [definition of the transport coefficient](../general_coupling/audit/README.en.md), we obtain $`c_N[f]`$ by taking the strong-dephasing limit at a fixed exit ratio to extract the coefficient, then letting the exit ratio tend to infinity. Set

$$
 b_{\rm sup}=\sup\{b\ge0:\ c_N[f]>0\ \text{for all }f\in\mathcal F_b,\ N\ge3\}.
$$

**Theorem.** If $`0\le b\le31/137,\ f\in\mathcal F_b,\ n=N-1\ge2`$ then

$$
 \boxed{c_N[f]>\frac{(1-2b)^2}{500}\frac{n}{f(n)}.}
$$

In particular, at $`b=0.226`$ the right side equals $`0.000600608\,n/f(n)`$. We impose no additional cap on the amplitude ratio, log-convexity assumption, or restriction on the number of breakpoints.

**Structure of the proof.** Since $`\rho=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2\le1/(1-2b)`$, it suffices to prove $`H_n=\rho^2 f(n)c_N[f]/(2n)>1/1000`$.

| Size | Upper endpoint checked | Key step |
|---|---|---|
| $`2\le n\le2^{24}`$ | $`0.230`$ | Rechecked the [existing finite-grid estimate](../ratio_break/finite/README.en.md). |
| $`n\ge2^{24}`$ | $`113/500`$ and $`31/137`$ | Added [short- and intermediate-distance lower bounds](positive/README.en.md) and verified 452 and 1046 regions, respectively. |

For strong short-distance couplings, the grid equation gives a lower bound on differences of the solution. These differences increase both a positive term and the remainder from bounding a negative term. Weaker couplings at intermediate distances reduce the upper bound on the negative term. We apply all three effects simultaneously to the same coupling. Together with the [row tail-sum lemma](positive/triangle.en.md) this gives a computer-assisted proof in integer and rational arithmetic.

The strict inequality at the left endpoint follows as well. At $`b=31/137`$ every finite minimum exceeds $`1/1000`$, and by §1 of the [convergence theorem in the previous volume](../ratio_wave/global.en.md) the continuum minimum is at least $`1/1000`$. Suppose nonpositive examples approached this exponent from the right. Bounded sizes would contradict continuity at fixed size. A subsequence of sizes diverging to infinity would contradict (2) of the same section. Thus positivity at all sizes persists a little farther to the right.

## 2. What happens as the number of breakpoints increases?

Normalize a continuum profile by $`F(1)=1`$ and write $`\log F(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b`$. Here $`H[F]`$ denotes the [continuum limit coefficient](../ratio_wave/variation/README.en.md). For the profile $`F_u(x)=(\min(x,u)/u)^{-b}`$ whose exponent switches once from $`b`$ to $`0`$, let $`\beta(u)`$ denote the exponent at which the functional vanishes. Let $`u_{\ast}`$ be the unique minimizing point on the branch over $`J=[0.666179,0.666216]`$ and put $`b_{\ast}=\beta(u_{\ast})`$.

![Left, numerical difference between three breakpoints and one. Right, rigorous enclosure of the minimizing position for one breakpoint.](switch.en.svg)

**Rigorous comparison.** Set $`b=b_{\ast}`$. There exists $`\epsilon>0`$ such that for every $`G\ne F_{u_{\ast}}`$ obtained by changing $`\alpha_{\ast} = b_{\ast}\mathbf1_{r<u_{\ast}}`$ arbitrarily and simultaneously in $`(0,\epsilon)`$, $`I=(u_{\ast}-\epsilon,u_{\ast}+\epsilon)`$, and $`(1-\epsilon,1)`$,

$$
 H[G]>H[F_{u_{\ast}}]=0,\qquad
 H[G]\ge\frac34\left(\int_I|\alpha-\alpha_{\ast}|\,dr\right)^2
$$

We have no explicit value for the width $`\epsilon`$. Near the breakpoint the sensitivity $`S`$ to increasing the local exponent grows to the right, with $`S^\prime_{F_{u_{\ast}}}(u_{\ast})>1.12`$. Concentrating decay as far to the left as possible while preserving the central integral $`\int_I\alpha\,dr/r`$ therefore decreases $`H`$. We compare the remaining single-breakpoint positions using the curvature of $`\beta`$. [Comparison proof](local/README.en.md) · [Computer-assisted proof for the sensitivity](local/certificate.en.md)

**Three-breakpoint example.** Stop decay, resume it, and stop it again at $`u_{\ast}-\delta,u_{\ast},u_{\ast}+\delta`$, respectively. The increase in $`H`$ is $`D\delta^2+o(\delta^2)`$ with $`D>0.38`$. Numerical integration at nearby representative values, tracking the breakpoints in distance, gave about $`0.793`$ for the increase divided by $`\delta^2`$. The [quadratic growth proof and quadrature comparison](middle/README.en.md) also include an example where naive quadrature reversed the sign.

**Necessary conditions for a reversal over a broad region.** By §4 of the [intermediate-region comparison](local/README.en.md), if a continuum profile gives a negative value at $`b_{\ast}`$, one of the following must occur. If the sensitivity at some point has the opposite of the expected sign on its side of the single breakpoint, reversing decay only near that point already produces a negative three-breakpoint example. Otherwise, either the one-breakpoint sensitivity vanishes on a set of positive measure, or another profile satisfies $`H=0`$ with sensitivity of the opposite sign or zero on a set of positive measure in the intermediate region.

**Broad search.** We fixed the profile from the origin to $`1/48`$ and split the rest into 12, 24, or 36 intervals. All 4096 binary combinations on 12 intervals and 1140 free-search trials favored one breakpoint. Another 276 trials forcing decay to resume partway through produced no worse example. These are numerical observations.

**A rigorous result over the broad region.** Restrict the number of switches between exponents $`0,b`$ to at most $`L`$. Let $`b_L`$ be the infimum of $`b`$ allowing a nonpositive value at some finite size under this restriction. By the [approximation theorem preserving two integrals](middle/approx.en.md), for some constant $`C'>0`$ and all integers $`K\ge1`$,

$$
 0\le b_{4K}-b_{\rm sup}\le C'/K^2 .
$$

Increasing the number of breakpoints can capture any deterioration due to general couplings to this accuracy. We prove only the existence of the constant. This estimate does not determine whether one breakpoint suffices.

## 3. Refinement from above

The [adjoint correction and exponent secant](upper/README.en.md) and [reassessment of breakpoint location](upper/location.en.md) give

$$
 \begin{aligned}
 0.666197291657 &< u_{\ast} <0.666197291856,\\
 0.22963485289499073204868 &< \beta(u_{\ast}) <0.22963485289499073204994 .
 \end{aligned}
$$

The critical exponent at $`v=0.66619729175`$ differs from $`\beta(u_{\ast})`$ by less than $`6.75\cdot10^{-23}`$. Moreover, at $`\widetilde b=\beta(v)+1.5\cdot10^{-23}`$ for the same $`m\ge2^{2304}`$, the sign is negative at $`v`$ and positive at both endpoints $`0.6661972915,\ 0.666197292`$ of the preceding enclosure.

For the upper bound on general couplings we use the explicit terminating decimal $`b_+=0.22963485289499073204994`$. For every integer $`m\ge2^{2304}`$ take

$$
 f(j)=\min(j,vm)^{-b_+},\qquad N=m+1
$$

Then $`f\in\mathcal F_{b_+}`$ and $`c_N[f]<0`$. We leave the breakpoint $`vm`$ unrounded. This sufficient condition follows from estimates on the integral-equation residual and the finite-size error. The first size admitting a counterexample is undetermined. [Quadrature error proof](upper/derivation.en.md) · [Numerical enclosures](upper/results.txt)

Let $`b_\infty`$ be the [exponent where the continuum minimum vanishes](../ratio_wave/global.en.md). The results above are related by

$$
 \boxed{31/137 < b_{\rm sup}\le b_\infty\le\beta(u_{\ast})< b_+ .}
$$

The enclosure width $`1.26\cdot10^{-21}`$ for $`\beta(u_{\ast})`$ applies to a single breakpoint in the specified interval. Establishing equality for general couplings requires examining both the possibility that another profile in the broad intermediate region reaches zero earlier and the possibility that a finite size precedes the continuum limit.

## 4. Verification materials

Each chapter gives derivations and instructions using Python, NumPy, and python-flint. For this volume we checked the positivity certificates at both exponents and the finite range, ran the height-variation quadrature for the local comparison, and evaluated the main quadrature, adjoint residual, and shifted-exponent quadrature for the upper bound. The [verification log](verification.txt) also includes numerical search records by chapter. The local comparison file `results.txt` records a reevaluation from saved quadrature sums. The upper bound can likewise be reevaluated from saved balls. We use analytic lemmas and proved derivative ranges from earlier volumes. The computer-assisted proofs rely on the mathematical estimates and verification programs described here. They have not undergone formal verification in a proof assistant.
