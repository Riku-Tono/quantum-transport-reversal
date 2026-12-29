# Results at exponent 0.229 without an amplitude-ratio restriction

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`b=229/1000,\ s=2b,\ r=1-2s,\ a=1-s,\ \xi=2^{-20},\ \delta=2^{-10}`$. Normalize the log–log linear interpolant of the positive couplings at the last point, then extend left of the first sample by a pure power of exponent $`b`$, as in the [transfer theorem](../../ratio_crest/upper/cutoff.en.md). Set $`k=F^2,\ Z(x)=x^s k(x)`$. Each of the following three conditions alone guarantees $`H[F]>0.001`$ in the continuous problem and $`H_n>0.001`$ at all finite sizes.

$$
 \begin{aligned}
 &Z(\delta)\le 0.54,\\
 &Z(1/4)-Z(\delta)\ge 0.125,\\
 &\mathcal M=\frac{r}{\xi^r Z(\delta)^2}\int_0^\xi F(x)^4dx\le0.8857 .
 \end{aligned}
$$

**Example.** The inequality $`Z(\xi)\le0.941 Z(\delta)`$ suffices for the third condition. Since $`Z`$ is nondecreasing, $`\mathcal M\le0.941^2=0.885481`$. In particular, $`Z(\xi)\le0.508`$ implies either the first or third condition. More generally, $`r\,\xi^{-r}\int_0^\xi F^4\le0.54^2\cdot0.8857`$ suffices.

In addition, the [separate test on the two sides of the breakpoint](sides.en.md) and the [single-distance test](../global/gap.en.md) give $`H_n>0.0005`$. These tests also include, for example, profiles with $`\mathcal M=1`$ outside the first two conditions. The union of these criteria without amplitude-ratio restrictions still leaves some profiles uncovered.

## 1. Checks on values at two points

The [main check](verify.py) sets the exponent in the [previous general-coupling proof](../../ratio_tide/lower/README.en.md) to $`0.229`$. Use the [rows verified at this exponent](../../ratio_tide/positive/rows.en.md) and the [cut constants at this exponent](../../ratio_tide/cap/README.en.md). For $`p<\xi`$ in the first cell retain the usual tangent and use $`k(p)\le u_1 p^{-s}`$ without an additional amplitude cap. A split based on $`Z(\xi)`$ is also unnecessary.

The positions in order are $`(\delta,17/32,1/4,D)`$. Under the first condition cap the upper endpoint of $`Z(\delta)`$ at 0.54. For the second it suffices to check $`Z(\delta)\ge0.54`$ outside that range, including the boundary. In each region raise the lower endpoint of $`Z(1/4)`$ to at least the lower endpoint of $`Z(\delta)`$ plus 0.125. Conversely, lower the upper endpoint of $`Z(\delta)`$ to at most that of $`Z(1/4)`$ minus 0.125. Neither operation discards any point meeting the assumption. Use closed intervals to check the boundaries as well.

|Condition|Leaves checked|Empty leaves|Smallest floor of the lower bound under $`H\le0.001`$ scaled by $`10^8`$|
|---|---:|---:|---:|
|[First condition](short.txt)|397|15|108342|
|[Second condition](gap.txt)|817|4|103249|

On empty leaves we confirmed that the grid interval bounds were inconsistent. On the remaining leaves we check every dual inequality using the integer weights for that leaf. The saved data consist of 14 parts each for the [first condition](parts/witness_00.csv.gz) and [second condition](gap/witness_00.csv.gz).

## 2. Fourth-moment criterion

In the [previous moment lemma](../../ratio_tide/moment/README.en.md), $`\mathcal M\le0.81`$ sufficed. Here we use the [bounded amplitude-ratio certificate](../../ratio_tide/cap/verify.py) unchanged, revisiting only the comparison of costs for $`x<\xi`$ in the first cell. Previously, of the upper bounds split according to $`Z(\xi)`$ we compared against the branch using $`0.97t`$. Here we compute the other tangent coefficients on each leaf and deduct only the differences in the quadratic and linear coefficients.

We may assume $`Z(\delta)>0.54`$. Let $`t\ge Z(\delta)`$ be the upper endpoint of the leaf and take $`h=t x^{-s}`$. Under the usual tangent the cost is

$$
 \Phi(k)=e k^2-fk^{3/2}-m k+j\sqrt k+C,
 \qquad e=\bar c/A_0-\zeta,\quad f,j\ge0,\quad 0\le m\le12
$$

Without a tangent set $`\zeta=f=j=0`$. For $`m\le12`$ use $`V_1\le5`$, $`g\le5`$ and $`\bar c\le0.6`$ from the [earlier weight check](../../ratio_tide/moment/check.py). The lower bound $`0\le m`$ is checked before acceptance. From $`k\le h`$ and monotonicity,

$$
 \Phi(h)-\Phi(k)\ge h^2(1-k^2/h^2)(e-f/\sqrt h-12/h).
$$

Under the probability measure obtained by normalizing $`h^2 dx`$, both parenthetical factors on the right are nonincreasing. Thus the mean of their product is at least the product of their means. With $`J=t^2\xi^r/r`$ we obtain

$$
 \int_0^\xi\Phi(k)\le \int_0^\xi\Phi(h)
 -J(1-\mathcal M)(e-fm_3-12m_2),\qquad
 m_3=\frac{r}{(1-3b)\sqrt{560t}},\quad m_2=\frac r{560ta}.
$$

We used $`\xi^{-s}>560`$ and $`1-(Z(\delta)/t)^2\mathcal M\ge1-\mathcal M`$.

With only the usual tangent the [previous cost upper bound](../../ratio_tide/cap/README.en.md) is at least $`\int\Phi(h)-JeL`$, where

$$
 L=0.102\, t^{42/229}>
  2s(t\,10^{-8})^{r/s}/\xi^r .
$$

This drops the compensation from the two negative terms against the decrease in the quadratic term due to the cap. The positive square-root term still uses the uncapped primitive as in the previous chapter. Without a tangent the entire negative linear term may be dropped, which also preserves the comparison.

On leaves using the split let the additional tangent coefficients be $`\zeta',\eta'`$ and take $`e'=\bar c/A_0-\zeta'`$. Since $`m`$ contains the term $`-\eta`$, evaluating both tangents at $`h`$ gives an ordinary-minus-additional difference bounded above by

$$
 J\{e-e'+(\eta-\eta')_+m_2\}
$$

The decrease in the additional tangent due to the cap is at most $`Je'L`$. The larger of the two cases after splitting is always at least this additional upper bound. Thus even with the step of taking the minimum with the ordinary upper bound, it suffices that both ratios below be at most $`1-\mathcal M`$.

$$
 \frac{eL}{e-fm_3-12m_2},\qquad
 \frac{e-e'+(\eta-\eta')_+m_2+e'L}{e-fm_3-12m_2}.
$$

For the 20,714 nonempty leaves with $`t>0.54`$ the [coefficient check](moment.py) reconstructs the coefficients from the leaf endpoints and the same integer formulas as in the previous chapter. It also checks the ratio without a tangent. The denominators are positive and the largest upper bound overall is

$$
 \frac{91763546360041093748388976309}{802907140494456655772500000000}
 <0.1143 .
$$

See the [computation log](moment.txt). This extends the result to $`\mathcal M\le0.8857`$. For finite grids combine the [existing theorem for all grids](../../ratio_crest/cap/README.en.md) with amplitude ratios of at most 180 and the transfer result for larger ratios.

## 3. Rechecking

~~~sh
python -B generalN/ratio_swell/short/verify.py
python -B generalN/ratio_swell/short/verify.py --gap
python -B generalN/ratio_swell/short/moment.py
python -B generalN/ratio_swell/short/near.py
python -B generalN/ratio_swell/global/verify.py
~~~

The moment check supplements the previous chapter's [full check of rows and weights](../../ratio_tide/cap/README.en.md).
