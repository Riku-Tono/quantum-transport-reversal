# Positivity for every size and the worst-case profile for general couplings

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

**At $`b=0.225`$ the coefficient is positive for every $`N\ge3`$.** The proof extends to a larger exponent. The bounds obtained here on the critical cap for general couplings are

$$
 \boxed{\displaystyle
 \frac{61}{271}=0.2250922509225\ldots
 < b_{\rm sup} < 0.229634852894990941689 .}
$$

The [previous interval](../ratio_break/README.en.md) $`[37/165,\,0.2296348528951)`$ narrowed by about $`15.76\%`$ to a width of about $`0.00454260`$. The digits at the right endpoint reflect the precision of the bound from one specific counterexample.

[Typeset report](report.en.html) · [Verification record](verification.txt) · [Rechecking earlier lemmas](recheck.txt)

## 1. Assuming only the adjacent-ratio condition

Set $`n=N-1`$. A positive sequence of coupling amplitudes $`f`$ belongs to the class $`f\in\mathcal F_b`$ if for every positive integer $`j`$,

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

Following the [definition of the transport coefficient](../general_coupling/audit/README.en.md), obtain $`c_N[f]`$ by taking the strong-dephasing coefficient at fixed exit ratio, then letting the exit ratio tend to infinity. Define

$$
 b_{\rm sup}=\sup\{b\ge0:\ c_N[f]>0\ \text{for all }f\in\mathcal F_b,\ N\ge3\}.
$$

**Positivity theorem.** If $`0\le b\le61/271`$, then

$$
 c_N[f]>\frac{(1-2b)^2}{500}\frac{N-1}{f(N-1)} .
$$

In particular **the prefactor at $`b=0.225`$ is $`0.000605`$**. We impose no convexity or breakpoint-count restriction. In fact, with $`\rho=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2\le1/(1-2b)`$ we proved $`H_n=\rho^2 f(n)c_N[f]/(2n)>1/1000`$.

| Range | Condition | Proof |
|---|---|---|
|$`2\le n\le2^{24}`$|$`b\le0.230`$|[Finite grid in the previous chapter](../ratio_break/finite/README.en.md)|
|$`n\ge2^{24}`$|$`b\le61/271`$|[Cut and row estimates](positive/README.en.md)|
|Every $`n\ge2`$|$`b\le0.230,\ f(1)/f(n)\le50`$|[Theorem with an amplitude-ratio cap](cap/README.en.md)|

Two observations made the large-size proof possible. The amplitude at a given distance appears in three places in the triangle sum. Increasing the long-distance amplitude also increases the denominator of the variance term. The [moving average](positive/shift.en.md) and [triangle lemma](positive/triangle.en.md) control these two losses. By the last row, at $`b\le0.230`$ any example with $`c_N[f]\le0`$ must have **$`N\ge24\,368\,350`$ and $`f(1)/f(n)>50`$**.

## 2. Testing the optimality of 0.6661973

For the continuum one-breakpoint profile $`F(x)=\min(x,u)^{-b}`$ write $`\beta(u)`$ for the nearby branch where the continuum coefficient vanishes. An earlier sign change as the exponent increases is worse. At $`u_0=0.6661973`$ we have $`\beta'(u_0)>0`$. Moving left therefore lowers the threshold further. Reducing the decay rate only on a short interval immediately before the breakpoint also improves on $`u_0`$ with a log-convex two-breakpoint profile.

**Rigorous result for one breakpoint.** Throughout $`J=[0.666179,0.666216]`$ we have $`0.0029<\beta''(u)<0.012`$, and $`u_*`$ is the unique minimizer on this interval.

$$
 \boxed{0.6661972915<u_*<0.6661972920},\qquad
 2.17\cdot10^{-19}<\beta(u_0)-\beta(u_*)<2.44\cdot10^{-19}.
$$

This follows from [breakpoint differentiation](variation/README.en.md) and [curvature bounds](variation/convexity.en.md). The difference between the exponents is smaller than the separate root enclosure widths. We evaluated it directly by integrating $`H_u`$ at a common fixed exponent.

**Comparison at the same exponent and finite size.** Put $`\widehat b=\beta(u_0)-10^{-19}`$ and $`f_{u,b}(j)=\min(j,um)^{-b}`$. Section 4.3 of the [sign comparison](variation/convexity.en.md) gives, for every integer $`m\ge2^{2048}`$,

$$
 c_{m+1}[f_{0.666197292,\widehat b}]<0<c_{m+1}[f_{0.6661973,\widehat b}] .
$$

![The left panel shows the numerical search over general variations. The right panel shows the certified minimizing position for a single breakpoint.](switch.en.svg)

**Finite counterexample for the upper bound.** For an integer $`m\ge2^{2048}`$ set

$$
 b_*=0.229634852894990941689,\qquad
 f(j)=\min(j,0.666197292\,m)^{-b_*}.
$$

Leave the product specifying the breakpoint unrounded. Then $`f\in\mathcal F_{b_*}`$ and $`c_{m+1}[f]<0`$. We use the [certified sign at the reference point](upper/README.en.md) and [transfer to the finite grid after shifting the breakpoint](variation/convexity.en.md). Continuity for fixed $`m`$ gives negativity at a slightly smaller exponent as well. The bound on $`m`$ suffices, and the smallest counterexample size remains unknown.

## 3. Minimizers for general couplings

Under the normalization $`F(1)=1`$ the [general-coupling theorem](global.en.md) defines $`b_\infty`$ as the first exponent where the continuum minimum is zero. A minimizer exists and

$$
 61/271<b_{\rm sup}\le b_\infty\le\beta(u_*)<b_*
$$

Every minimizer satisfies $`F(x)=c x^{-b_\infty}`$ exactly on a short-distance interval and $`F(x)=1`$ exactly on a long-distance interval. We derived these forms without prescribing a profile in advance.

**Direct comparison with the optimized candidate.** At $`b=\beta(u_*)`$ fix the local decay rate in the middle interval and vary it arbitrarily only in two sufficiently small intervals at the origin and the right endpoint. If the normalized coupling changes, the continuum value becomes strictly positive. [Section 5 of the general-coupling theorem](global.en.md) places no limits on the variation or number of breakpoints within those intervals. The proof only establishes existence of suitable widths.

**Questions left open at this stage.** Does the exponent switch just once in the middle? Can another position or several breakpoints produce a worse result than $`u_*`$? The numerical search at 121 points provides evidence about the sign of the general variation. A finite size could also conceivably reach criticality before the continuum limit. If $`b_{\rm sup}<b_\infty`$, an admissible sequence must attain zero at some finite size exactly at $`b=b_{\rm sup}`$.

## 4. Verification

This computer-assisted proof combines integer and rational certificate checks with Arb ball arithmetic and analytical error bounds. It has not undergone formal verification in a proof assistant. Run the commands in each chapter from the repository root with Python 3.10 or later in normal mode, NumPy and python-flint 0.9.0. The instructions distinguish quick checks from recomputation of the double quadratures. They refer to definitions, lemmas and code in earlier chapters. Use the [build script](build.py) and Pandoc for the typeset edition.
