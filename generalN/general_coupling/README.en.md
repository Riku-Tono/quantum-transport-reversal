# How far can adjacent ratios guarantee positivity?

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

> This chapter records the bounds at this stage. See the [subsequent bounds and open questions](../ratio_wave/README.en.md).

Take $`N\ge3,\ n=N-1`$. Write $`f(j)>0`$ for the coupling amplitude at distance $`j`$.
We study $`c_N[f]`$ in [equation (1) of the audit](audit/README.en.md).
Take the strong-dephasing limit at fixed exit ratio, then send the exit ratio to infinity in that coefficient.
Scaling amplitudes by $`\lambda>0`$ scales the coefficient by $`1/\lambda`$, so take $`f(1)=1`$.

## Main results

$$
 (j/(j+1))^b\le f(j+1)/f(j)\le1\qquad(j\ge1)
$$

For the sequences satisfying this condition let $`b_{\rm sup}`$ be the supremum of $`b\ge0`$ guaranteeing positivity at every size for all sequences.
The admissible set grows with $`b`$. Analytical arguments and finitely many certified computations give the following results.

$$
 \boxed{0.2005\le b_{\rm sup}<0.2297<\beta_*.}
$$

|Exponent cap|Conclusion|Main argument|
|---|---|---|
|$`0\le b\le 0.2`$|$`c_N[f]>(9/625)n/f(n)`$ for all sequences and sizes|[Adjacent differences, reflection, completing the square and integer checks](ratio/README.en.md)|
|$`0.2<b\le0.2005`$|$`c_N[f]>0.0035n/f(n)`$ for all sequences and sizes|[Rational margin estimates](ratio/sharpen.en.md)|
|$`b=0.2297`$|One sequence gives $`c_{2^{1024}+1}[f]<0`$|[Residual bound for the integral equation](extremal/README.en.md) and [explicit finite-sum error](finite_negative.en.md)|
|$`b=0.2297`$|Infinitely many sign changes for a single log-convex sequence decreasing strictly to zero|[Subsequence construction](oscillation.en.md)|
|Pure power law $`0\le\beta\le\beta_*`$|Positive at every size|[Earlier theorem](../beta_positivity/proof.md) and [correction analysis](../research_zeta_asymptotics/04_critical_sign.en.md)|

**Why decay profiles differ.** The finite sum combines a positive exit contribution with a signed quadratic form from interior triangles. Varying the exponent by distance shifts this balance. To prove positivity we use part of the exit term when bounding the interior contribution. In the negative example the profile stays close to a power law at short distances and gradually stops decaying at long distances. This refutes the conjecture that the pure power law is always the worst admissible sequence.

For an explicit example take $`m=2^{1024},\ b=0.2297`$ and

$$
 F(x)=x^{-b}\left(1+\frac{15b}{8-b}x^8-\frac{24b}{10-b}x^{10}
                   +\frac{10b}{12-b}x^{12}\right)\quad(0<x\le1),\qquad
 f(j)=F(\min(j/m,1))/F(1/m).
$$

The continuum value satisfies $`H<-0.000176`$ and its distance from the positively normalized finite quantity satisfies $`10^6\,m^{-1/25}<10^{-6}`$.
This gives negativity at the stated size. Continuity of the fixed finite sum preserves negativity for slightly smaller exponents, explaining the strict upper bound.
For the same sequence $`c_3>0`$, whereas for sufficiently large $`n`$ we have $`c_{n+1}\sim n/f(m)>0`$.
We can also construct a [sequence positive at all sizes with the same constant tail](regular.en.md). The huge size exhibited here is only a sufficient one.

## Assessing the conditions

|Condition|Sufficiency|Necessity|
|---|---|---|
|Positive amplitudes|$`c_{14}<0`$ for $`f(j)=1/j`$|Assumed in the basic class. Unnecessary if real couplings are allowed|
|Nonincrease, discrete convexity, log convexity, complete monotonicity|Insufficient individually and jointly. All hold for $`1/j`$|Each is unnecessary, as shown by a nearly constant alternating sequence|
|Uniform adjacent-ratio bound|Sufficient for a small cap as above|Unnecessary for any fixed cap|
|Regular variation|Negativity at $`N=6`$ is possible even at index zero. With eventual monotonicity the index determines the asymptotic sign in some ranges|Unnecessary|
|Global bound on decay|The condition $`j^{-b}\le f(j)\le1`$ alone has the counterexample below. Squared amplitudes in $`[0.99,1.01]`$ suffice|The narrow amplitude band is unnecessary, as shown by $`j^{-1/5}`$|

See [nearly constant sequences and a one-distance modification](audit/necessity.en.md) for the counterexamples to necessity.
See the [symbolic calculations and counterexamples](experiments/README.en.md) for the completely monotone example, the three-site necessary condition $`f(2)<\sqrt3`$ and the smallest counterexample size $`N=6`$ for nonincreasing sequences.

### Only imposing a lower bound at each distance

For any $`\gamma>0`$, even combining $`j^{-\gamma}\le f(j)\le1`$ with nonincrease and log convexity is insufficient.
Extend the above $`b=0.2297`$ and its $`F`$ by a constant and set $`\theta=\min(1,\gamma/b)>0`$.
For each integer $`n\ge2`$ define

$$
 D=\frac{n-n^\theta}{n^\theta-1},\qquad
 f_n(j)=\frac{F((j+D)/(n+D))}{F((1+D)/(n+D))}
$$

For $`1\le j\le n`$ concavity of $`x^\theta`$ gives $`(j+D)/(1+D)\le j^\theta`$.
The logarithmic derivative bound on $`F`$ gives $`f_n(j)\ge ((1+D)/(j+D))^b\ge j^{-\gamma}`$, including the constant tail.
Translation and scaling preserve log convexity. Since $`D/n\to0`$ the profile in §1 of the [rescaling limit](oscillation.en.md) is $`F/F(1)`$.
Indeed, the original cap $`b`$ applies to adjacent ratios, giving the same dominating function.
Hence fixing one sufficiently large $`n`$ yields $`c_{n+1}[f_n]<0`$.
This illustrates the difference between a power-law lower bound at each distance and the adjacent-ratio condition controlling decay on every interval.

## Extent of the classification

1. **Necessary and sufficient recursive test.** Given distances through $`n-1`$, the condition $`c_{n+1}>0`$ is equivalent to a [cubic inequality](experiments/README.en.md) in the next amplitude. For a nonincreasing prefix the positive admissible set is empty or one interval. Passing all steps is necessary and sufficient. A finite test deciding all steps remains open.
2. **Fixed regularly varying sequence.** For an eventually nonincreasing sequence with index $`-\alpha,\ 0\le\alpha<1/4`$, the [limit theorem](regular.en.md) gives $`f(n)c_{n+1}/n\to K(\alpha)`$. On either side of the critical exponent this determines the sign for sufficiently long chains. Even at index $`-\beta_*`$ one can [realize alternating signs](oscillation.en.md).
3. **Pure powers.** The ratio theorem independently recovers $`\beta\le0.2005`$. For the higher range $`\beta\le\beta_*`$ we rely on previous power-law-specific estimates. The counterexample precludes proving this full range for all sequences with the same local cap.

## Numerical observations and next questions at this stage

- Of [690 rational cases](experiments/families.csv), 437 were negative. The [first negative values](experiments/first_negative.csv) give the earliest verified counterexamples in each family. The [400 constrained searches](experiments/bounded.csv) found no negative value. Their range excludes the enormous counterexample size.
- The **first priority** was narrowing $`b_{\rm sup}`$ and deciding positivity at the endpoint. The [continuum candidate](extremal/README.en.md) $`b=0.22965`$ was uncertified. One possible improvement from below was to recover negative weights discarded in the row estimates when completing the square.
- Other questions concerned the first reversal in the explicit example, the optimal exponent under both complete monotonicity and adjacent-ratio constraints, and a single test covering every positive prefix. The [comparison with prior work](literature.en.md) does not establish priority.

## Reproduction

Use Python 3 in normal mode from the repository root. The first two commands use only the standard library. The others require packages listed by chapter, including python-flint, mpmath, NumPy and SymPy. Keep assertions enabled.

~~~sh
python -B generalN/general_coupling/ratio/check.py
python -B generalN/general_coupling/ratio/check_sharpen.py
python -B generalN/general_coupling/extremal/certify_profile.py
python -B generalN/general_coupling/audit/check.py
python -B generalN/general_coupling/audit/check_necessity.py
python -B generalN/general_coupling/experiments/symbolic.py
python -B generalN/general_coupling/experiments/search.py
python -B generalN/general_coupling/experiments/total_positivity.py
python -B generalN/general_coupling/extremal/explore.py
~~~

The first three lines suffice for the sign of the counterexample. The positivity check for the exponent cap and the counterexample check are independent.
To rebuild the two original Japanese HTML reports with equations, install Pandoc and run

~~~sh
python -B generalN/general_coupling/build_reports.py
~~~
