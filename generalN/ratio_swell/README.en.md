# The critical exponent for general couplings and the exclusion of bounded nonconstant stationary points

**English** · [日本語](README.md) · [Project overview](../../README.md) · [Appendix index](../../APPENDICES.md)

> **Later result.** The [final comparison](../ratio_current/README.en.md) proves that the one-breakpoint profile is the unique normalized global minimizer at the critical exponent. The bounds and open questions below record the results at this earlier stage.

With no cap on the amplitude ratio or the number of switches, we prove **positivity through $b=0.2284$ for all admissible couplings and every $`N\ge3`$**. The interval enclosing the critical exponent for general couplings narrowed by about **16.32%** from the [previous chapter](../ratio_tide/README.en.md).

$$
 \boxed{\displaystyle 0.22840024123422695
 < \frac{9083965}{39772134}
 < b_{\rm sup}=b_\infty
 \le b_* < 0.229634852894990732049344004181 .}
$$

We also **exclude all bounded nonconstant first-order stationary points for $`0\le b\le0.23`$**, regardless of the sign of their value or their distance from the candidate. This leaves profiles that diverge at the origin. Positivity for every profile at $b=0.229$, the exclusion of all distant unbounded stationary points and the equality $`b_{\rm sup}=b_*`$ remained open at this stage.

[Typeset report (English)](report.en.html) · [Lower bound for general couplings](lower/README.en.md) · [Tests at exponent 0.229](short/README.en.md) · [Stationary-point theorem](stationary/README.en.md) · [Comparison with one breakpoint](global/README.en.md) · [Verification script](run.py)

![The upper panel shows the remaining interval for the critical exponent. The lower panel shows where two values suffice to certify positivity at exponent 0.229.](bounds.en.svg)

## 1. A lower bound for every profile

Let $`n=N-1\ge2`$ and suppose that the positive coupling sequence satisfies $`(j/(j+1))^b\le f(j+1)/f(j)\le1`$. Denote the [strong-dephasing coefficient](../general_coupling/audit/README.en.md) by $`c_N[f]`$ and set

$$
 \rho_n=\frac1n\sum_{j=1}^n \left(\frac{f(j)}{f(n)}\right)^2,\qquad
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}
$$

Here $`b_{\rm sup}`$ is the supremum of exponent caps for which every admissible coupling gives a positive coefficient at every size.

| Exponent cap | Bound for every size | Bound on the original coefficient |
|---|---|---|
| $`37/162=0.2283950617\ldots`$ | $`H_n>0.001`$ | $`c_N[f]>0.0005901539\,n/f(n)`$ |
| $0.2284$ | $`H_n>0.00005922`$ | $`c_N[f]>0.00003495\,n/f(n)`$ |

Set $F(j/n)=f(j)/f(n)$ and interpolate linearly in log–log coordinates between grid points. On $0<x<1/n$ extend the profile by a pure power law with exponent $b$. The continuum profile then satisfies

$$
 \log F(x)=\int_x^1\alpha(r)\frac{dr}r,\qquad 0\le\alpha\le b
$$

Let $`b_\infty`$ be the first exponent at which the minimum of the [continuum functional](../ratio_wave/variation/README.en.md) $H$ is zero. The [transfer to the lattice](../ratio_crest/upper/cutoff.en.md) gives $`b_{\rm sup}=b_\infty`$. At the exponents considered here, use the [lattice bound](../ratio_crest/cap/README.en.md) when the amplitude ratio $f(1)/f(n)$ is at most 180. Above 180, use $`H_n>H[F]`$.

1. At exponent $37/162$ we strengthened the [cut and row estimates](lower/README.en.md). Even in the [first cell](lower/first.en.md), the lower integral bound now accounts for the decrease in amplitude over short distances. Among 18,951 leaves in 21 parts, 31 intervals were empty. We checked the remaining leaves using integer dual weights.
2. [Subdividing the 1,047 leaves with small margins into 2,095 leaves](lower/extension.en.md) gives $H>103/81000$ on the continuum side. The [rate of decrease with the exponent](lower/slope.py) is less than $245.507$. Thus the continuum minimum remains strictly positive even at $37/162+(103/81000)/245.507=9083965/39772134$.
3. The [critical exponent of the one-breakpoint family](../ratio_tide/upper/README.en.md) supplies the upper bound. Set $`F_{b,v}(x)=(v/\min(x,v))^b`$. At $`b=b_*`$ we have $`H[F_{b_*,u_*}]=0`$ with $`u_*\simeq0.66619729175655`$. The previous chapter enclosed $`b_*`$ itself in an interval of width $`7\cdot10^{-29}`$. The width for general couplings at this stage was still about $0.001235$.

## 2. Tests at exponent 0.229 without an amplitude-ratio cap

Set $`b=0.229,\ \delta=2^{-10},\ \xi=2^{-20},\ r=1-4b,\ Z(x)=x^{2b}F(x)^2`$. Any one row of the table suffices. The [proof and integer checks](short/README.en.md) for the first three rows raise the fourth-moment cap from $0.81$ in the previous chapter to $0.8857$.

| Condition | Guarantee for every size |
|---|---|
| $`Z(\delta)\le0.54`$ | $`H_n>0.001`$ |
| $`Z(1/4)-Z(\delta)\ge0.125`$ | $`H_n>0.001`$ |
| $`\mathcal M=r\int_0^\xi F^4/(\xi^r Z(\delta)^2)\le0.8857`$ | $`H_n>0.001`$ |
| On [opposite sides of the breakpoint](short/sides.en.md), $`L\le0.0168`$ and $`P\le0.0172`$ | $`H_n>0.0005`$ |
| [Distance](global/gap.en.md) $`d_b(2^{-16})\le0.0114`$ or $`d_b(2^{-12})\le0.0127`$ | $`H_n>0.0005`$ |

For $`t\le u_*,\ a=0.998`$, the distance and the left and right deviations can be computed as follows.

$$
 \begin{aligned}
 d_b(t)&=\int_t^a|\alpha-b\mathbf1_{r<u_*}|\frac{dr}r
       = b\log(u_*/t)-\log F(t)+2\log F(u_*)-\log F(a),\\
 L&=b_*\log(u_*/0.002)-\log(F(0.002)/F(u_*)),\qquad
 P=\log(F(u_*)/F(a)).
 \end{aligned}
$$

For example, $`d_b(0.002)\le0.0131`$ suffices for the fourth row. Treating the sides separately lets each side use its full allowance independently. If the left deficit is concentrated at short distances, the [same proof](short/sides.en.md) covers values up to $L=0.025$.

**Any counterexample** would have to satisfy $`N\ge293\,257\,351\,698\,624\,647`$ and $f(1)/f(n)>10000$ by the [lattice test in the previous chapter](../ratio_tide/cap/README.en.md). It would also have to evade every row above, the [additional tests on the two sides](short/sides.en.md) and the [test over all breakpoint positions](../ratio_tide/branch/distance.en.md). At this stage we could not determine whether a counterexample existed outside these ranges.

## 3. How far can we exclude stationary points?

**An equivalent test at exponent 0.229.** By the [short-distance replacement argument](stationary/window.en.md), positivity at all sizes follows if $`H\ge0`$ holds for profiles that are pure powers on $(0,1/750)$, constant on $(0.998,1)$ and satisfy $Z(1/750)>0.54$ and $Z(1/4)-Z(1/750)<0.125$. Conversely, any such profile with $H<0$ gives a negative coefficient for sufficiently large finite sizes.

Use the sensitivity $`S_F(t)=DH_F[\mathbf1_{x<t}]`$ with respect to log amplitude. First-order stationarity requires that almost everywhere, $`S_F<0`$ implies $`\alpha=b`$ and $`S_F>0`$ implies $`\alpha=0`$.

- For [bounded profiles](stationary/README.en.md), requiring nonnegative sensitivity at the origin gives an upper bound on the amplitude. Under that bound the sensitivity is positive where the final plateau of amplitude 1 begins, contradicting stationarity for any nonconstant profile. Only the constant profile remains.
- For [unbounded profiles](stationary/moments.en.md), set $`v=\sup\{x:F(x)>1\},\ k=\int(F^2-1)`$. The necessary conditions are $`k>0.09v,\ \int(F^2-1)^2>\max(v,2.4k),\ \int(F^2-4)_+^2>0.35v`$. The [initial pure-power interval](stationary/window.en.md) extends beyond $1/1600$ at $`b=b_*`$ and beyond $1/2400$ even at $`b=b_{\rm sup}`$.
- At $`b=b_*`$ choose $`2^{-16}\le R\le0.002`$. If $`d_{b_*}(R)\le0.001`$, the [comparison for general couplings](global/README.en.md) shows that $`F_{b_*,u_*}`$ is both the only stationary point and the only profile with $`H\le0`$ in this neighborhood. The distance allowance is ten times the previous one. Under the five-stage conditions in that section, $`d_{b_*}(R)`$ itself may be as large as $0.01$.
- When [only one breakpoint moves](branch/README.en.md), set $`h(v)=H[F_{b_*,v}]`$. For $`0.626697\le v\le0.705697,\ v\ne u_*`$, we have $`h'(v)/(v-u_*)>0.17`$. The [preceding chapter](../ratio_tide/global/README.en.md) established minimality across the entire one-breakpoint family.

**Necessary conditions for a tie or an improvement.** At $`b=b_*`$, if any other profile has $`H\le0`$, the [height estimate along continuous paths](global/README.en.md) requires at least two additional nonconstant stationary points. One has $`H\le0`$ and the other $`H\ge8.3\cdot10^{-8}`$. Both diverge at the origin and lie outside the neighborhood above. To prove $`b_{\rm sup}=b_*`$ alone, it suffices to rule out a negative global minimum. Classifying every stationary point is a stronger question.

## 4. Replaying the checks

Use Python, NumPy and python-flint from the project root. Compile the interval checker following the [C++17 instructions](stationary/README.en.md) and supply the path to the executable.

~~~powershell
python -B generalN/ratio_swell/run.py --quick --stationary .\stationary.exe
python -B generalN/ratio_swell/run.py --stationary .\stationary.exe
~~~

The first command runs the [short check](quick.txt). The second also checks the rows, triangles, integer weights and moments. Omitting the executable skips the C++ checks. Separate records cover [all general couplings](lower/README.en.md), [the checks at exponent 0.229](short/README.en.md) and the [interval tests for stationary points](stationary/results.txt).

These checks reuse the [quadrature sums](../ratio_tide/global/sums.txt), [sensitivity density table](../ratio_crest/sensitivity/density.csv), [certificate with an amplitude-ratio cap](../ratio_tide/cap/README.en.md) and analytical lemmas from earlier chapters. The replay does not regenerate all these inputs. The rigorous lower bounds are computer-assisted and depend on the stated arithmetic environment and the prior proofs. They have not undergone formal verification in a proof assistant.
