# Proving positivity at every size for two exponents

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

For integer $`n=N-1\ge2`$ set $`a_j=f(j)/f(n),\ k_j=a_j^2,\ \rho=n^{-1}\sum_{j=1}^n k_j`$. If each adjacent ratio lies between $`(j/(j+1))^b`$ and $`1`$, then

$$
 \boxed{\displaystyle H_n=\frac{\rho^2 f(n)c_N[f]}{2n}>\tau=\frac1{1000}
 \qquad (0\le b\le61/271).}
$$

We check $`b=9/40=0.225`$ and $`b=61/271`$ directly. Inclusion of admissible sets gives the result for all smaller exponents. The [previous finite-size proof](../../ratio_break/finite/README.en.md) covers $`0\le b\le0.230,\ 2\le n\le2^{24}`$. Henceforth assume $`n\ge2^{24}`$.

## 1. Separate coefficients for cuts and variance

Use (1)–(8) of the [previous large-size proof](../../ratio_break/large/README.en.md) with the following modified inequalities. Let $`h=1/n,\ h_0=2^{-24},\ s=2b,\ \alpha=1-s,\ r=1-2s`$. Define $`a`$ by interpolating the values $`a_j`$ at $`x=j/n`$ linearly in log–log coordinates and extending constantly over $`x<h`$. Put $`k=a^2,\ k_h(x)=k_{\lceil nx\rceil},\ Z(x)=x^s k(x)`$. Use the two positions $`\delta=1/1024,\ Y=17/32`$ to partition the region by

$$
 \ell_1\le Z(\delta)\le u_1,\qquad
 \ell_2\le Z(Y)\le u_2
$$

Since $`Z`$ is nondecreasing, adjust the endpoints to satisfy $`\ell_1\le\ell_2,\ u_1\le u_2`$.

Let $`L_h`$ be the Laplacian with weights $`k_{|p-q|}/n`$ and $`F`$ the mean-zero solution of $`L_h F=k-\rho`$. Then $`\nu_i=F_i-F_{i+1}\ge0`$. Let $`Q`$ be the quadratic form in the [row decomposition](../../general_coupling/ratio/README.en.md). Using the row bound $`Q(F,F)\le c_*\langle F,L_hF\rangle`$, the previous equation (2) becomes

$$
 H_n\ge \lambda B-e_0-\frac{c_*\operatorname{Var}(k)}{\rho}
 +\sum_{i<n}\nu_i(2J_i+\lambda J_i^r+\lambda T_i-c_* A_i),\qquad
 \operatorname{Var}(k)=\int_0^1(k_h-\rho)^2.
 \tag{1}
$$

Here $`\lambda=\rho/(\rho+h(k_1-1))`$ and $`e_0=1/950`$. The `prepare` routine of the [main check](verify.py) rechecks exponent-dependent error and interpolation conditions.

Write $`c`$ for the reference row constant. At $`b=9/40`$ use the [previous table](../../ratio_break/large/rows.txt) unchanged. For $`61/271`$ we [rechecked](rows_plus.py) a [separate table](rows_plus.txt) with the same 26 cutoffs, increasing each $`c`$ by $`1/1000`$. Both use the [weighted row lemma](../../ratio_next/row/README.en.md) with distance $`17/32`$. Take $`0\le c_*\le c\le0.600`$.

For $`A_i`$ in the cut estimate also use the [moving-average upper bound](shift.en.md). The previous bound used the mass from the endpoint to $`l`$. Here we retain the row dependence of distance $`l-p`$ and integrate the difference of cumulative masses at the two ends. Since the upper bound on $`A_i`$ is nonnegative, multiplying by $`c`$ bounds $`c_* A_i`$ from above regardless of the sign of $`A_i`$. The deduction from the constant term for the first coarse cell is

$$
 E=\frac{c u_1u_2(K+6/25)r\,\delta^{\alpha+r}}
         {\alpha(\alpha+r)(1-\delta)},\qquad K=\frac{s^2}{\alpha r}.
$$

Use the other positive-term bounds, distance-based cut-kernel interpolation and elimination by nonnegative dual weights from §§2–3 of the preceding chapter. Specifically, let $`M_h`$ denote the total weight across both cuts and $`R`$ the piecewise linear cut lower bound. Check $`\sum_y v_y\overline M(x,y)\le R(x)`$ at every coarse node. Since interpolation of $`\overline M`$ still gives an upper bound between nodes and $`\sum_i\nu_i M_h(ih,y)=\int_0^y(k_h-\rho)`$, rounding $`V(x)=\sum_y v_y(\mathbf1_{x\le y}-y)`$ down and denoting the result again by $`V`$ yields

$$
 H_n\ge B_0-e_0+\int_0^1 V k_h-\frac{c_*\operatorname{Var}(k)}{\rho}.
 \tag{2}
$$

Here $`B_0`$ equals the earlier lower bound on $`\lambda B`$ minus $`E`$. This is where reducing the row coefficient of the variance term first helps.

## 2. Offsetting the long-distance increase through the variance denominator

Denote the lower bound on $`k_h`$ in each coarse cell by $`w(x)`$. Round $`\max(1,0.9999(f'_j)^2)`$ from the previous §4 down to five decimal places. Round $`\int w`$ down again to obtain $`A`$ with $`1\le A\le\rho`$.

Among rows of the [triangle lemma](triangle.en.md) satisfying $`\ell\le\ell_1,\ u\ge u_2`$, if any, choose the smallest $`C`$ and set

$$
 \bar c=\frac{\lceil 1000(C+10^{-6})\rceil}{1000},\qquad
 \gamma=8/25,\qquad
 d_h=\int_Y^1 (k_h-w)\ge0
$$

For $`x\ge Y`$ we have $`w(x)\le\max(1,Z(Y)x^{-s})`$ because each multiplier in the lower bound at the right endpoint of the coarse cell is at most $`Z(Y)`$. Monotonicity gives $`\int_Y^1(k-k_h)\le h k(Y)<2h_0`$, so $`\Delta`$ in the lemma is at most $`d_h+2h_0`$. Hence we can use

$$
 c_*=\min(c,\bar c+\gamma d_h)
$$

The rounding margin $`10^{-6}`$ exceeds $`2\gamma h_0`$. We use this improvement only when $`\bar c<c,\ \gamma A\le\bar c`$. Otherwise, including when no table row is available, set $`c_*=\bar c=c,\ d_h=0`$ and proceed as in the previous chapter.

Assume $`H_n\le\tau`$ and let $`D`$ bound $`B_0-e_0-\tau+\int V k_h`$ from below. Equation (2) implies $`c\,\operatorname{Var}(k)/\rho\ge\max(0,D)`$. Moreover $`\rho-A\ge d_h`$, so

$$
 \begin{aligned}
 \frac{c_*\operatorname{Var}(k)}\rho
 &\le \frac{\bar c}A\operatorname{Var}(k)
  -\frac{\bar c}A(\rho-A-d_h)\frac{\operatorname{Var}(k)}{\rho}\\
 &\le \frac{\bar c}A\int_0^1(k_h-A)^2-g(\rho-A-d_h),\qquad
 0\le g\le\frac{\bar c\max(0,D)}{cA}.
 \end{aligned}
 \tag{3}
$$

The first inequality follows directly from $`c_*\le\bar c(1+d_h/A)`$. This avoids counting the same increase twice.

Set $`J`$ equal to $`[Y,1]`$ if the improvement applies and to the empty set otherwise. Then

$$
 \begin{aligned}
 \Phi_x(v)&=\frac{\bar c}{A}(v-A)^2-V(x)v-g\mathbf1_{x\notin J}(v-A),\\
 H_n&\ge B_0-e_0-\int_0^1\Phi_x(k_h(x))\,dx+g\int_J(w-A).
 \end{aligned}
 \tag{4}
$$

Keep the sign of the final term when adding it. For $`g`$ round the allowed upper endpoint down in increments of $`10^{-5}`$. The previous convex integral bound applies unchanged. Over $`[1/1024,1/8]`$ also use the earlier (8) for nondecreasing $`Z`$ and take the smaller upper bound. The set $`J`$ affects neither this interval nor the origin estimate for $`x<2^{-20}`$.

## 3. Checking every region

| Exponent | Certificate regions | Empty | Triangle lemma used | Improved by earlier (8) | Minimum conditional bound rounded down |
|---|---:|---:|---:|---:|---:|
|[9/40](witness225.csv)|1,238|6|1,007|1,222|0.0010387295|
|[61/271](witness_plus.csv)|2,612|6|2,192|2,596|0.0010002095|

For both exponents (4) exceeds $`\tau`$ in every nonempty region. Thus the assumption $`H_n\le\tau`$ fails. **The unconditional lower bound is $`1/1000`$.** The CSV column `lower_1e6` records the conditional value multiplied by $`10^6`$ and rounded down. Some regions in the second certificate record 1000. The actual decision uses the rational value before rounding.

Use the same fixed-point arithmetic as in the preceding §5. The quadratic numerator is at most $`600(550S)^2`$ with $`S=10^5`$. The correction product is at most $`5\cdot550 S^2`$. Both are below $`2^{63}`$. Storage bounds are checked before summation within bands. Integer power comparisons on both sides confirm floors of fractional powers. The decision is independent of the accuracy of the linear system solve.

The [cross-check](crosscheck.py) verifies coverage of 500,500 ordered unit cells, 1,194,864 distance-band integrals, 14,336 switching subintervals and cut ratios for all regions, empty or otherwise. It expands each cut ratio as a linear expression in two coefficients, checks weighted dual sums with Python integers and verifies (4) with a common denominator. Amplitudes, scalar bounds and positive convolutions are shared with the main check. All triangle-table rows are checked separately, some also by direct sums without convolution.

[Record for 9/40](results.txt) · [Record for 61/271](results_plus.txt) · [Auxiliary constants](shift.txt)

~~~sh
python -B generalN/ratio_break/large/rows.py
python -B generalN/ratio_wave/positive/rows_plus.py
python -B generalN/ratio_wave/positive/triangle.py
python -B generalN/ratio_wave/positive/check_triangle.py
python -B generalN/ratio_wave/positive/verify.py
python -B generalN/ratio_wave/positive/crosscheck.py
python -B generalN/ratio_wave/positive/triangle.py --plus
python -B generalN/ratio_wave/positive/check_triangle.py --plus
python -B generalN/ratio_wave/positive/verify.py --plus
python -B generalN/ratio_wave/positive/crosscheck.py --plus
~~~

To regenerate the tables add `--generate` to `triangle.py`. For the dual certificates add it to `verify.py`. Run the normal checks after regeneration.
