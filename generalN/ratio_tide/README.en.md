# The threshold for one breakpoint and bounds for general couplings

**English** · [日本語](README.md) · [Project overview](../../README.md) · [Appendix index](../../APPENDICES.md)

> **Later result.** The [final comparison](../ratio_current/README.en.md) proves that the one-breakpoint profile is the unique normalized global minimizer at the critical exponent. The bounds and open questions below record the results at this earlier stage.

Consider couplings that initially decay with the maximum allowed power-law exponent and then become constant. Allowing every possible breakpoint position, we prove that the critical exponent for positivity at all chain lengths in this family is $`b_*`$. For general couplings the enclosure at this stage is

$$
 \boxed{0.22815946770464218
 <\frac{2846536}{12476081}< b_{\rm sup}=b_\infty
 \le b_* < 0.229634852894990732049344004181 .}
$$

The width of the interval decreased by about **9.52%** from the [previous chapter](../ratio_peak/README.en.md). The target $0.229$ still lies inside it. **At this stage, positivity for all sizes at $b=0.229$ under general couplings and the exclusion of all distant nonconstant stationary points remained open.**

[Typeset report (English)](report.en.html) · [One-breakpoint proof](branch/README.en.md) · [Lower bound for general couplings](lower/README.en.md) · [Upper bound and finite counterexamples](upper/README.en.md) · [Verification script](run.py)

![Comparison of the enclosures for general couplings and the weighted distances over which the critical candidate is the only stationary point.](bounds.en.svg)

## 1. What can we guarantee at exponent 0.229?

Let $`n=N-1\ge2`$. For a positive sequence of couplings $f$ satisfying $`(j/(j+1))^b\le f(j+1)/f(j)\le1`$, write $`c_N[f]`$ for the [strong-dephasing coefficient](../general_coupling/audit/README.en.md). Normalize by setting $`\rho_n=n^{-1}\sum_{j=1}^n (f(j)/f(n))^2`$ and $`H_n=\rho_n^2 f(n)c_N[f]/(2n)`$. Each condition in the table independently guarantees positivity.

| Condition | Guarantee |
|---|---|
| $`3\le N\le293\,257\,351\,698\,624\,646`$ | $`H_n>0.0009`$ for every admissible coupling |
| [Amplitude ratio](cap/README.en.md) $`f(1)/f(n)\le10000`$ | $`H_n>0.0009`$ with no size restriction |
| [Short-distance fourth moment](moment/README.en.md) $`\mathcal M\le0.81`$ | $`H_n>0.001`$ with no size restriction |
| [Distance to some breakpoint](branch/distance.en.md) $`d_v\le0.00017`$ | $`H_n>0.001`$ with no size restriction |
| $f(j)$ proportional to $`\min(j,vn)^{-0.229}`$, $`0<v\le1`$ | Positive at every position and every size |

The fourth-moment and distance tests use [interpolation to a continuum profile](../ratio_crest/upper/cutoff.en.md). Set $F(j/n)=f(j)/f(n)$, interpolate linearly in log–log coordinates between grid points, and extend to $x<1/n$ with exponent $0.229$. Constant sequences also give a positive coefficient.

**A counterexample among general profiles would have to satisfy all of the following conditions.** Its size would be $`N\ge293\,257\,351\,698\,624\,647`$, the amplitude ratio would exceed 10,000, $`\mathcal M>0.81`$ would hold and every $`9/2^{20}\le v\le0.998`$ would satisfy $`d_v>0.00017`$. These necessary conditions leave the existence of a counterexample undecided.

## 2. Lower and upper bounds for general couplings

**Lower bound.** At $b=47/206$ we proved $H>0.001$ for every profile in the continuum problem. We [rechecked 16,693 regions](lower/replay.txt) using the amplitude difference across a cut, the integration remainder at each distance and the quadratic term near the origin. Combining this with a one-sided derivative bound in the exponent for general profiles gives the rational lower bound above. At $b=0.229$, [a separate set of 20,933 regions](cap/results.txt) certifies the result with a cap on the amplitude ratio.

**Upper bound.** The [critical exponent and breakpoint](upper/README.en.md) of the one-breakpoint family satisfy

$$
 0.229634852894990732049344004111 < b_* <
 0.229634852894990732049344004181 ,
 \qquad 0.66619729175654992 < u_* < 0.66619729175655111 .
$$

At this stage, the narrow enclosure of width $`7\cdot10^{-29}`$ applies **only to the one-breakpoint family**. At the upper endpoint of the exponent interval, $u=0.66619729175655$ and $`n\ge2^{1169}`$ imply $`c_{n+1}<0`$. For three larger exponent caps, we also determined [the first power-of-two sizes giving finite counterexamples](upper/README.en.md) in the one-breakpoint family.

## 3. One breakpoint and stationary points for general profiles

Set $`F_{b,v}(x)=(v/\min(x,v))^b,\ h(b,v)=H[F_{b,v}]`$. At $v=0$ use the constant profile. Here $H$ denotes the [continuum functional](../ratio_wave/variation/README.en.md).

1. At [every breakpoint position](global/README.en.md), $`h(b_*,v)\ge0.04(v-u_*)^2`$. Even with both endpoints included, $`u_*`$ is the unique minimizer.
2. On $`0.228\le b\le0.230,\ 0<v\le1`$, the [derivative with respect to the exponent](branch/README.en.md) satisfies $`\partial_b h<-8v`$. The proof uses the sign of the quadratic term for reflected pairs and the contribution near the origin. No position in this family can therefore reach zero before the proposed critical exponent. On the grid, strict positivity holds at every size even at $`b_*`$.
3. For [general stationary points](global/exclusion.en.md), take $`b=b_*`$ and compare local exponents between the endpoints $`R=2^{-16},\ a_0=0.998`$. With $`\log G(x)=\int_x^1\alpha_G(t)dt/t`$, the weighted distance is

$$
 d_v=\int_R^{a_0}|\alpha_G(t)-b_*\mathbf1_{t<v}|\frac{dt}{t}
 =b_*\log(v/R)-\log G(R)+2\log G(v)-\log G(a_0).
$$

If $`d_{u_*}\le10^{-4}`$, the candidate is the only first-order stationary point. This increases the radius by a factor of about 16.7 from $`6\cdot10^{-6}`$ in the previous chapter. Any other profile that ties or improves on the candidate must satisfy the [lower bound](branch/distance.en.md) $`d_v\ge(v-u_*)^2/1475`$ for every $`R\le v\le a_0`$.

4. Any such tie or improvement among general couplings would require at least two additional nonconstant stationary points. One would satisfy $`H\le0`$, the other $`H\ge1.5\cdot10^{-9}`$, and both would have $`d_{u_*}>10^{-4}`$. **The argument in this chapter does not exclude such a pair.**

## 4. Reproduction and scope of the proof

This computer-assisted proof combines analytical inequalities with integer and rational arithmetic, Arb ball arithmetic and finite sums with error bounds. It uses lemmas from the preceding chapters and saved quadrature sums. It has not undergone formal verification in a proof assistant.

Run the following commands from the repository root using Python 3, NumPy and python-flint. The first runs the [short check](quick.txt), skipping row recomputation and the checks of all dual inequalities. The second includes both. Neither command changes the saved data.

~~~sh
python -B generalN/ratio_tide/run.py --quick
python -B generalN/ratio_tide/run.py
~~~

In addition to the short check, the original verification ran the row checks for both exponents and all 21 parts of each dual certificate separately. It also evaluated the new finite sums at 94 points and the additional quadrature for the upper bound. Normal replay reads the saved quadrature sums. For recomputation, see [finite sums at 94 points](global/quadrature.en.md), [residuals for the upper bound](upper/errors.en.md) and [the critical exponent branch](upper/wide.en.md).
