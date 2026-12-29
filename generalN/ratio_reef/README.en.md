# Positivity at exponent 0.229 without an amplitude-ratio cap and bounds on unbounded stationary points

**English** · [日本語](README.md) · [Project overview](../../README.md) · [Appendix index](../../APPENDICES.md)

> **Later result.** The [final comparison](../ratio_current/README.en.md) proves that the one-breakpoint profile is the unique normalized global minimizer at the critical exponent. The bounds and open questions below record the results at this earlier stage.

**At $b=0.229$ every admissible coupling and every $`N\ge3`$ satisfy $`c_N[f]>0`$.** There is no upper bound on the amplitude ratio, number of switches or grid size. The enclosure of the critical exponent for general couplings narrowed by about **48.89%** from the [previous chapter](../ratio_swell/README.en.md).

$$
 \boxed{0.2290038587839428
 <\frac{59346121}{259149000}
 < b_{\rm sup}=b_\infty
 \le b_*<0.229634852894990732049344004181 .}
$$

At $`b=b_*`$, we determine the sign of the derivative at every breakpoint position. Within the one-breakpoint family, $`u_*`$ gives the only nonconstant first-order stationary point. For general profiles, we obtain exclusion criteria for both nearby and distant profiles. **At this stage, excluding every distant unbounded stationary point and proving $`b_{\rm sup}=b_*`$ remained open.**

[Typeset report (English)](report.en.html) · [Central argument](central/README.en.md) · [All one-breakpoint profiles](stationary/README.en.md) · [Excluding distant profiles](stationary/far.en.md) · [Comparison with general profiles](comparison/README.en.md) · [Replay](run.py)

![The upper panel encloses the critical exponent for general couplings. The lower panel bounds the profiles remaining after the two endpoint replacements and the two-point test.](bounds.en.svg)

## 1. Theorem for all sizes

Let $`n=N-1\ge2`$ and let the positive sequence $f$ satisfy

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
 \qquad (1\le j<n)
$$

Denote the [strong-dephasing coefficient](../general_coupling/audit/README.en.md) by $`c_N[f]`$ and set

$$
 \rho_n=\frac1n\sum_{j=1}^n(f(j)/f(n))^2,\qquad H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}
$$

The uniform bound in this chapter is

$$
 \boxed{0\le b\le0.229\quad\Longrightarrow\quad
 H_n>0.001,\qquad c_N[f]>0.000587528\,\frac{n}{f(n)} .}
$$

Here $`b_{\rm sup}`$ is the supremum of the exponent caps that guarantee positivity for every admissible sequence and every size. For the continuum problem, take $`F(1)=1,\ \log F(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b`$ and use $H[F]$ from §2 of the [continuum functional](../ratio_wave/variation/README.en.md). The [earlier transfer theorem](../ratio_crest/upper/cutoff.en.md) identifies the first exponent $`b_\infty`$ where the continuum minimum reaches zero with $`b_{\rm sup}`$.

### Covering every continuum profile

Set $`b=0.229,\ \delta=1/1024,\ Z(x)=x^{2b}F(x)^2`$. Suppose for a contradiction that $`H[F]\le0.001`$.

1. The two sets of integer certificates in §1 of the [two-point test](../ratio_swell/short/README.en.md) give $`Z(\delta)>0.54`$ and $`Z(1/4)-Z(\delta)<0.125`$. The replay covered 397 and 817 leaves respectively.
2. Since $Z$ is nondecreasing, $`F(1/750)>\sqrt{0.54}\,750^{0.229}>1/0.299`$. The last estimate in §§2–4 of the [left endpoint replacement](../ratio_swell/stationary/window.en.md) needs only this amplitude condition. Let $`F_1`$ be the profile obtained by setting $`\alpha=b`$ on $(0,1/750)$. Then $`H[F_1]\le H[F]-0.28\int_0^{1/750}(b-\alpha)F^4\le0.001`$. This step makes no stationarity assumption.
3. Set the exponent to zero on $(0.998,1)$ to obtain $`F_2`$. With $`\tau=\log F_1(0.998)\ge0`$ the [right endpoint replacement](../ratio_peak/stationary/tail.en.md) gives

$$
 H[F_2]+\frac{2}{1155}
 \le e^{-3\tau}\left(H[F_1]+\frac{2}{1155}\right)
 \le 0.001+\frac{2}{1155}.
$$

4. Apply the two-point test again to $`F_2`$. The resulting profile satisfies simultaneously both inequalities in step 1 and both endpoint conditions in steps 2 and 3. Equation (1) of the [central theorem](central/README.en.md) gives $`H[F_2]>0.015`$, contradicting step 3.

Hence **$H>0.001$ for every continuum profile**. The stronger lower bound $0.015$ applies to the profiles remaining after the reduction above.

The key fact in the central argument is that if we choose the reference profile $`F_u=(u/\min(x,u))^b`$ to match the amplitude at the left endpoint, then $`F_2^2/F_u^2-1`$ is nonnegative, nondecreasing up to $u$ and nonincreasing thereafter. Each superlevel set is a single interval. We enclosed its two endpoints in closed intervals and estimated the residuals of the solution and the adjoint solution at the same level. This also allows continuous variation of the exponent in the middle. See the [46 reference positions](lower/README.en.md), [quadratic form of the signed kernel](central/energy.py), [interval arithmetic errors](central/interval.en.md) and [output for all 46 intervals](central/replay.txt).

### Transfer to finite sizes

If $`\tau=f(1)/f(n)\le180`$, the [direct lattice estimate](../ratio_crest/cap/README.en.md) gives $`H_n>0.001`$. If $`\tau>180`$, set $F(j/n)=f(j)/f(n)$, interpolate linearly in log–log coordinates between grid points and use $`F(x)=\tau(nx)^{-b}`$ for $x<1/n$. Equations (1)–(3) of the [transfer estimate](../ratio_crest/upper/cutoff.en.md) give

$$
 H_n-H[F]>\frac{\tau^2}{n}
  (9\cdot0.145\,\tau^2-30000-24\tau)>0 .
$$

Since $`\tau\le n^b`$, the required condition $`1/n\le1/4`$ holds automatically. The coefficient bound follows from $`\rho_n\le\int_0^1x^{-2b}dx=1/(1-2b)`$ and $`2(1-2b)^2\,0.001=0.000587528`$. The admissible class at exponent 0.229 contains every sequence admissible at a smaller exponent.

### Raising the lower bound for the critical exponent

Use the [proof of the exponent derivative bound](../ratio_peak/slope/README.en.md) on $[0.229,0.229005]$ with $c=3.692$ and the same row constant $0.605$. The [rational check](slope.py) verifies the conditions on the constants in each lemma. For every admissible direction $`\ell`$ this yields

$$
 \frac{d}{db}H[\exp(b\ell)]\ge-L,\qquad
 L\le259.148572<259.149
$$

Thus even at $b=0.229+0.001/259.149$ the continuum minimum is bounded below by $0.001-L(0.001/259.149)>0$. [Continuity of the minimum](../ratio_wave/global.en.md) yields the strict lower bound at the start of this chapter. For the upper bound we use the [earlier enclosure of the critical candidate](../ratio_tide/upper/README.en.md). The remaining width for general couplings at this stage is less than $0.000630995$.

## 2. Stationary points at the candidate critical exponent

From now on set $`b=b_*`$ and take $`u_*\simeq0.66619729175655`$. The sensitivity with respect to log amplitude is $`S_F(x)=DH_F[\mathbf1_{t<x}]`$. First-order stationarity requires that almost everywhere $`S_F<0`$ implies $`\alpha=b`$ and $`S_F>0`$ implies $`\alpha=0`$. This condition is independent of the sign of the functional.

**The one-breakpoint family.** For $`h(u)=H[F_u]`$ the [check over all positions](stationary/README.en.md) gives

$$
 h'(u)<0\quad(0<u<u_*),\qquad h'(u_*)=0,\qquad
 h'(u)>0\quad(u_*<u<1).
$$

The calculation used new finite sums at 1,348 points, interpolation on 23 intervals and direct comparisons on 150 intervals. Separate inequalities cover the neighborhood of the origin, the region around the candidate and the right endpoint. The sensitivity on the tail excludes $u=1$. The constant profile is also stationary, with $H=1/2$.

**Arbitrary nonconstant stationary points.** By the [theorem in the previous chapter](../ratio_swell/stationary/README.en.md), every such profile diverges at the origin and follows a pure power law at least up to $1/1600$. Moreover, §§3–4 of the [extension using the terminal condition](stationary/far.en.md) show that the initial pure-power interval extends beyond $R=1/1024$. Let $a=0.998$ and set

$$
 d=\min_{0<r\le1}\operatorname{osc}_{[R,a]}\log(F/F_r),\qquad
 U=\sup\{x:F(x)>1\},\qquad V=R F(R)^{1/b}.
$$

Here the oscillation is the difference between the maximum and minimum on the interval. The position $V$ is determined by the coefficient of the pure power at the origin. The position $U$ marks the start of the final plateau of amplitude 1. If the profile differs from the candidate, then

$$
 \boxed{0.00002<d\le\log F(V)\le b\log(U/V)<0.71212,\qquad V/U>0.045.}
$$

The left bound comes from the [distance to all breakpoints](stationary/distance.en.md). The extension near the origin makes it applicable at $R=1/1024$. We can compute the distance from three values using $`d=\log(F(v)/F(a))`$ and $v=R(F(R)/F(a))^{1/b}$. The right bound follows from the [comparison of the fourth moment and the terminal behavior](stationary/far.en.md). When $F(a)>1$, distinguish $v$ from $V$.

**Distribution of deviations from the critical profile.** Put $t=1/1024$ and measure the local exponent deviations on either side of the breakpoint by

$$
 L=\int_t^{u_*}(b-\alpha)\frac{dx}x,\qquad
 P=\int_{u_*}^a\alpha\frac{dx}x,\qquad D=\max(L,P),\qquad m=\tanh D
$$

Here $D$ differs from the distance $d$ minimized over all positions above. The [sensitivity-weighted integral](comparison/stationary.en.md) is

$$
 J_0=\int_t^a |S_{F_{u_*}}(x)|\,|\alpha(x)-b\mathbf1_{x<u_*}|\frac{dx}{x}
$$

At every stationary point with $`m\le0.01`$, a necessary condition is $`J_0\le17m^2`$. This includes points with $H>0$.

For [comparable deviations on both sides](comparison/balanced.en.md), if $`\min(L,P)\ge0.90D,\ D\le0.011`$ then the candidate is the only profile with $`H\le0`$. In the special case $L=P$, the same conclusion holds up to $`L+P\le0.044`$. This comparison leaves open the possibility of stationary profiles with a positive value.

**Questions left open in this chapter.** The arguments so far do not rule out unbounded stationary profiles with several switches or intermediate exponents that meet the above conditions. By the [earlier theorem using continuous paths](../ratio_swell/global/README.en.md), any other nonpositive profile would require at least two additional nonconstant stationary points. One would have $`H\le0`$ and the other $`H\ge8.3\cdot10^{-8}`$. To prove $`b_{\rm sup}=b_*`$, it suffices to exclude a negative global minimum at $`b=b_*`$.

## 3. Replaying the checks

Use Python, NumPy and python-flint from the repository root. In a Visual C++ 2022 x64 developer environment, run

~~~powershell
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_reef/central/check.cpp /Fe:reef-central.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_reef/stationary/far.cpp /Fe:reef-far.exe
python -B generalN/ratio_reef/run.py --central .\reef-central.exe --far .\reef-far.exe --jobs 3
~~~

GCC also requires C++17, IEEE 754 binary64, round-to-nearest, no reassociation of expressions and no multiply-add contraction. For example, use `-O2 -fno-fast-math -ffp-contract=off`. Omitting an executable skips the corresponding C++ checks. The `--quick` option skips the earlier row checks and the two-point integer checks. The [execution record](replay.txt) combines a full replay with subsequent checks of the strengthened estimates at the origin and the terminal point.

This chapter generated tables for the [reference positions](lower/README.en.md), [interpolation in the position](stationary/interpolation.en.md) and [interval pairs](comparison/README.en.md). The replay above reads saved quadrature sums, the density table by cell and a table of 15,138 interval pairs. Each section gives instructions for regenerating its own tables. The calculation also reuses lemmas, quadrature sums, sensitivity tables and integer certificates from earlier proofs. The original checks did not regenerate all earlier data. This computer-assisted proof combines the stated analytical bounds, computing environment and recorded results. It has not undergone formal verification in a proof assistant.
