# Comparing deviations from the single-breakpoint profile by averaging intervals

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Comparison at the critical candidate](balanced.en.md) · [Necessary stationarity conditions](stationary.en.md) · [Quadratic remainder](method.en.md) · [Interval verification](cells.en.md) · [Origin estimate](prefix.en.md)

Let $`\beta=b_*,\ u=u_*`$ denote the [single-breakpoint critical exponent and location](../../ratio_tide/upper/README.en.md). Take $`F(1)=1`$, $`\log F(x)=\int_x^1\alpha(y)dy/y`$ and $`0\le\alpha\le b`$. Consider $`b=\beta`$ or $`b=.229`$. Neither switch count nor amplitude at the origin is restricted.

$$
\begin{aligned}
 t&=1/1024,\quad a=.998,\\
 L&=\beta\log(u/t)-\log(F(t)/F(u)),\qquad P=\log(F(u)/F(a)),\\
 D&=\max(L,P),\qquad m=\tanh D .
\end{aligned}
$$

Here $`L`$ is the left exponent deficit and $`P`$ the integrated right exponent. Assume $`m\le.1`$ in each comparison.

**Critical candidate $`b=\beta`$.** By the [balance check](balanced.en.md), if $`\min(L,P)\ge.90D,\ D\le.011`$ the only profile with $`H\le0`$ is the single-breakpoint candidate. When $`L=P`$ we allow $`D\le.022`$, equivalently $`L+P\le.044`$. We obtain four further ratios and a [necessary condition on the sensitivity integral](balanced.en.md) without assuming balance. This comparison leaves open stationary points with positive values.

**Necessary conditions for every first-order stationary point.** At the same exponent $`b=\beta`$ define $`J_0=\int_t^a |S_*(x)|\,|\alpha(x)-\beta\mathbf1_{x<u}|\,dx/x`$. In the ranges $`m\le.01,.02,.05`$ the [rate comparison](stationary.en.md) gives respectively $`J_0\le17m^2,23m^2,53m^2`$. For instance, if $`m\le.01`$, on $`[t,.10]`$ the exponent deficit integrated against $`dx/x`$ is bounded by the [sensitivity margin](../../ratio_swell/global/density.en.md) by $`(17/3.60)m^2`$.

**Alternative proof at exponent $`b=.229`$.** Each condition below suffices for $`H[F]>.0005`$. When the log-log interpolant of the grid satisfies one, at every size we obtain $`H_n>.0005`$.

1. $`L\le.080,\ P\le.085`$.
2. $`-.018\le L-P\le.005`$.
3. $`.830\le t^{2b}F(t)^2\le.867`$.

The third condition implies the second. Indeed $`\tau=\log F(a)`$ satisfies $`0\le\tau\le-b\log a`$ and

$$
 t^{2b}F(t)^2=u^{2\beta}t^{-2(\beta-b)}e^{-2(L-P)+2\tau}.
$$

This proof covers these three conditions and the table below. Transfer to finite grids uses the results for [amplitude ratios at most 180](../../ratio_crest/cap/README.en.md) and [ratios above 180](../../ratio_crest/upper/cutoff.en.md).

## 1. Normalizing the profile and obtaining the cut distribution

The [right endpoint replacement](../../ratio_peak/stationary/tail.en.md) lets us flatten $`[a,1]`$ and normalize the tail to 1. This preserves $`L,P`$. A positive lower bound on $`H`$ after replacement holds before it too, while a nonpositive original value stays nonpositive. Write $`F`$ for the modified profile. Since $`F(t)=e^{P-L}(u/t)^\beta>4`$, setting the exponent on $`(0,t)`$ to $`\beta`$ gives a profile $`F_t`$ to which the [origin gain](prefix.en.md) applies.

Set $`F_*=(u/\min(x,u))^\beta`$ and define

$$
 \widetilde F=\sqrt{1+m}\,e^{-P} F_t,\qquad
 1+mh=(\widetilde F/F_*)^2 .
$$

If $`m=0`$ then $`F_t=F_*`$, and if originally $`H\le0`$ neither endpoint was changed. Assume $`m>0`$ below. On the left set $`l(x)=\int_{\max(x,t)}^u(\beta-\alpha)dy/y`$ and on the right $`p(x)=\int_u^{\min(x,a)}\alpha\,dy/y`$. On the left $`1+mh`$ equals $`(1+m)e^{-2l(x)}`$ and on the right $`(1+m)e^{-2p(x)}`$, with $`-1\le h\le1`$ on both sides.

The function $`h`$ is a probability average over intervals containing $`u`$ of $`2\mathbf1_{r<x\le s}-1`$. Indeed the left cut $`r`$ has density

$$
 d\mu(r)=\frac{1+m}{m}e^{-2l(r)}(\beta-\alpha(r))\frac{dr}r
 \quad(t<r<u),
$$

The right cut $`s`$ has density

$$
 d\nu(s)=\frac{1+m}{m}e^{-2p(s)}\alpha(s)\frac{ds}s
 \quad(u<s<a).
$$

Place missing probability on the left at $`r=0`$ and on the right at $`s=1`$. Choose the sides independently. The side attaining $`D`$ has no atom. The other atom has mass

$$
 \frac{1-m}{2m}(e^{2|L-P|}-1)
$$

The representation of $`h`$ follows by differentiating the two integrals or comparing their values directly. Hence by the [quadratic remainder comparison](method.en.md) with pair coefficients $`E_m(r,s)`$,

$$
 H[\widetilde F]\ge
 \iint\{m(|S_*(r)|+|S_*(s)|)-m^2 E_m(r,s)\}\,d\mu\,d\nu .\tag{1}
$$

Here $`S_*(0)=S_*(1)=0`$ is the definition for the constant direction including both endpoints. The case $`b=\beta`$ is checked [separately](balanced.en.md).

## 2. Checking exponent .229

For each of the 15,138 pairs from the [interval check](cells.en.md) take $`m\in[m_-,m_+]`$ of width $`.0001`$. The lower bound $`T_{ij}`$ for the integrand in (1) uses $`m_-`$ on the sensitivity lower bound and $`m_+`$ on the quadratic loss. From the [existing density table](../../ratio_crest/sensitivity/density.csv) discard the cell containing $`u`$ and accumulate lower bounds on both sides. Subtract trial error $`.00003`$ and divide by $`1.324`$ as in the [earlier integration](../../ratio_swell/global/density.en.md). By the [global sensitivity sign](../../ratio_crest/sensitivity/README.en.md) we can raise negative lower bounds to zero.

For matrix $`T`$ verify $`p_i+q_j\le T_{ij}`$ for all valid pairs. Thus in (1) add lower bounds for the expectations of $`p,q`$ under the left and right distributions respectively. Impose the following constraints on interval masses.

* On an interior interval of log width $`w`$ the upper bound on both sides is $`w\beta(1+m_-)/m_-`$. On the left use lower bound $`w(\beta-b)(1-m_+)/m_+`$.
* When $`|L-P|\le\eta`$, bound atom masses above using $`\eta,m_-`$ in the formula of Section 1.
* Order interior intervals starting at $`u`$ and bound the cumulative mass through $`x`$ by

$$
 \frac{1+m_-}{2m_-}\big(1-e^{-2\beta|\log(x/u)|}\big)
$$

This follows from the density primitive and exponent cap. For an interval extending just beyond $`[t,a]`$ we may use its farther endpoint.

**Lower bound on expectation.** On one side denote individual mass bounds by $`l_i`$ and $`u_i`$ and the cumulative upper bound through interval $`j`$ by $`A_j`$. Subtract the lower bounds, leaving $`R=1-\sum l_i`$. Let the set of the cheapest $`k`$ indices be $`E_k`$. Bound the remaining mass assignable to $`E_k`$ by

$$
 C_k=\min\left(R,\ \sum_{i\in E_k}(u_i-l_i),\
 \min_j\left[A_j-\sum_{i\le j}l_i+
        \sum_{i\in E_k,\ i>j}(u_i-l_i)\right]\right)
$$

Each term follows directly from the mass constraints. If $`C_k<0`$ or if $`C_k<R`$ for the full index set, no such distribution exists. Otherwise assign $`C_k-C_{k-1}`$ in increasing price order to bound the expectation below by prefix comparison. This assignment need not itself be realizable. Price selection also uses calculations without cumulative bounds. The final bound uses the displayed formula.

**Final comparison.** With [the origin proof's](prefix.en.md) $`v=(u/t)^\beta e^{-\operatorname{arctanh}(m_+)}`$ add to (1)

$$
 (1+m_-)^{3/2} e^{P_-}tV(t,v)
$$

Use $`P_-=m_-`$ as the lower bound when the right side is larger. When the left is larger take $`P_-=\max(0,m_--\eta)`$. The result bounds $`(1+m)^{3/2} e^{-3P}H[F]`$ below. The [checked](check.py) limits on $`(m_+,\eta)`$ are listed below in increasing order for each side.

|Larger side|Limits on $`(m_+,\eta)`$|
|---|---|
|Left|$`(.080,.101),(.085,.050),(.090,.035),(.093,.025),(.094,.020),(.095,.015),(.096,.011),(.097,.007),(.0973,.005)`$|
|Right|$`(.085,.101),(.088,.035),(.090,.025),(.0923,.018)`$|

Since $`m\ge\tanh((\beta-b)\log(u/t))>.004`$ and $`P\le b\log(a/u)<.092555`$, the table covers the first two opening conditions. Start the lower endpoint of $`m`$ at $`.004`$ and whenever $`\eta`$ changes continue from the previous $`m_+`$. The smallest lower bound in the [record](results.txt) is $`.000766861>.0006`$. Even after returning to the original profile we have $`.0006/1.1^{3/2}>.0005`$.

## 3. Verification

Use the existing [sensitivity density table](../../ratio_crest/sensitivity/density.csv) and the new [pair table](pairs.txt). Run from the repository root with Python, NumPy and python-flint.

~~~sh
python -B generalN/ratio_reef/comparison/balanced.py
python -B generalN/ratio_reef/comparison/check.py
~~~

The latter calculation rounds residuals, loss coefficients and sensitivities outward at scale $`10^6`$, and prices and probabilities at scale $`10^9`$. Use units of $`10^{-4}`$ for $`m`$ and compute the sum of sensitivity and loss at scale $`10^{14}`$ before flooring. Arb uses 140 bits. In signed 64-bit arithmetic check the upper endpoint of $`X`$ is at most 20 and $`|c|,|d|`$ at most 1 and 3 respectively before adding error at most $`10^{-5}`$. The largest quadratic intermediate is at most $`10000(22\cdot10^6)^2<2^{63}`$, price candidates have magnitude below $`4\cdot10^9`$ and their probability inner products are at most $`4\cdot10^{18}`$. Multiplication for cumulative bounds stays within $`11000\cdot10^{12}`$. Since log widths are below 1 and there are fewer than 260 intervals, the upper bounds total at most $`260\cdot10^{11}`$. Python arbitrary-precision integers mark infeasible cases.

To repeat the slower [interval calculation](cells.en.md) compile [residual.cpp](residual.cpp) with C++17. For GCC use the following. We tested MSVC x64 with /O2 /std:c++17 /fp:precise /EHsc.

~~~sh
g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off generalN/ratio_reef/comparison/residual.cpp -o residual
python -B generalN/ratio_reef/comparison/replay.py ./residual
~~~

Compare integers in the recomputed and saved tables, then use the new table to check both exponents. This computer-assisted proof uses analytical endpoint results and earlier trial solutions and sensitivity tables. It has no formal proof-assistant verification.
