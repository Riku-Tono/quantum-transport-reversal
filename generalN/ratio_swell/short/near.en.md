# Positivity near a single breakpoint using the exponent gap

**English** · [日本語](near.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

The admissible range expands if we supplement the first-order estimate here with the [left-end integral](../global/gap.en.md) and then [separate the left and right exponent differences](sides.en.md).

Set $`b=0.229`$ and use the [enclosure of the critical candidate](../../ratio_tide/upper/README.en.md) for $`u=u_*`$ and $`\beta=b_*`$. Put $`a=0.998`$. From the local exponent $`\alpha`$ form

$$
 d_b(t)=\int_t^a|\alpha-b\mathbf1_{r<u}|\frac{dr}{r}
       = b\log(u/t)-\log F(t)+2\log F(u)-\log F(a)
$$

Satisfying any one row below implies $`H[F]>0.0005`$. The amplitude ratio, number of switches and exponent outside the interval are subject only to the original admissibility conditions.

|$`t`$|Upper bound on $`d_b(t)`$|Lower bound $`J_t`$ for the sensitivity integral|
|---|---:|---:|
|$`2^{-16}`$|0.0069|44|
|$`2^{-12}`$|0.0070|34|
|0.002|0.0061|23|

Hence [transfer from the continuous problem](../../ratio_crest/upper/cutoff.en.md) gives $`H_n>0.0005`$ at all finite sizes as well. Here the position is fixed at $`u_*`$. The [previous test at all positions](../../ratio_tide/branch/distance.en.md) remains a separate criterion with free choice of position.

## 1. Handling the two ends

We have $`d=d_\beta(t)=d_b(t)+(\beta-b)\log(u/t)`$. First replace the exponent for $`x<t`$ by $`\beta`$. This step uses an exponent larger than $`b`$ in order to compare with the critical candidate. For $`t=2^{-16}`$ apply [replacement by a pure power](../../ratio_peak/stationary/extend.en.md). For $`t=2^{-12}`$ the bound $`F(t)\ge (u/t)^\beta e^{-d}>3.75`$ permits the [initial interval estimate](../stationary/prefix.en.md) in the case $`M\ge2`$. For $`t=0.002`$ use $`d<0.01`$ and the [initial interval estimate in a neighborhood](../global/README.en.md). Thus $`H`$ never increases. Next set the exponent to zero on $`a<x<1`$ and denote the resulting profile normalized to 1 at the endpoint by $`G`$. By the [right-end lemma](../../ratio_peak/stationary/tail.en.md), if $`H[G]>0.0005`$ then the same lower bound holds for the original profile.

## 2. Remainder around the critical candidate

Write $`F_*(x)=(u/\min(x,u))^\beta`$. Rescale $`G`$ once more by a constant to obtain $`\widetilde G=e^g F_*`$ with

$$
 g(x)=\int_t^a(\alpha-\beta\mathbf1_{r<u})(\mathbf1_{x<r}-1/2)\frac{dr}{r},
 \qquad |g|\le d/2.
$$

By cubic homogeneity the multiplier on returning to $`G`$ is at least $`e^{-3d/2}`$. Assume $`d\le0.025`$ below. Let $`P,L,z,\lambda,I,A,C=I/A`$ refer to the reference profile, with tildes denoting quantities for $`\widetilde G`$. By the [reference norms and mixed term](../global/hessian.en.md),

$$
 \|z\|_2\le X=1.71,\quad \|\lambda\|_2\le Y=1.96,\quad
 \|P\|_2\le p=2.92,\quad \|P-A\|_2\le V=2.48,\quad
 I<0.832,\quad C<0.532 .
$$

By convexity of $`P`$ the operator $`L`$ is bounded above by the maximum row sum $`2u^{2\beta}2^{2\beta-1}/(1-2\beta)<2.2`$. Thus $`E=\sqrt{VX},\,J=Y\sqrt{2.2}`$ bound the $`L`$ energy norms of the primal and adjoint solutions, respectively.

In the [identity with the endpoint eliminated](../../ratio_surf/upper/derivation.en.md) use the exact reference solutions $`z,\lambda`$ as trial functions.

$$
 \begin{aligned}
 D&=\widetilde Lz-\widetilde P+\widetilde A,\quad w=\widetilde L^{-1}D,\\
 R&=\widetilde L\lambda-
 (\widetilde T+2\widetilde e-\mathcal R\widetilde e-2\widetilde U z-
                 \widetilde C\mathcal R\widetilde P),\\
 H[\widetilde G]&=H_{\widetilde G}[z]+\widetilde C D(1)
 -\langle\lambda,D\rangle+\langle R,w\rangle-\langle w,\widetilde U w\rangle .
 \end{aligned}
$$

Here $`\mathcal R`$ denotes reflection. Both $`D,R`$ vanish at the reference profile. Set $`d_0=0.025,\ f(j)=(e^{jd_0}-1)/d_0`$. In the dual norm for $`L`$,

$$
 \begin{aligned}
 \|D\|_{L,*}&\le d D_0,\quad D_0=f(1)(p+E),\\
 \|R\|_{L,*}&\le d R_0,\quad
 R_0=f(1.5)(1.45+3\cdot1.05+2\cdot0.82 X)+Cp f(3.5)+J f(1).
 \end{aligned}
$$

Indeed the two-factor multiplier changes by at most $`df(1)`$ and the three-factor multiplier by at most $`df(1.5)`$. For $`C\mathcal RP`$, including the reciprocal denominator, use $`df(3.5)`$. We first cancel the common range of the two integrals in $`W`$, leaving a fixed sign, so §3 of the [mixed-term estimate](../global/hessian.en.md) applies directly to the multiplier difference. From $`\widetilde L\ge e^{-d}L`$ we get $`\|w\|_L\le e^d dD_0`$. The sum of the absolute values of the last two terms is bounded by

$$
 d^2(e^{d_0}D_0R_0+0.86e^{3.5d_0}D_0^2)
$$

Here the estimate $`|W|\le0.86P`$ was used only at the reference profile.

After subtracting the expansion through first order from the first three terms, the absolute remainder is at most

$$
 d^2\left[
 2\cdot0.82EX\cdot1.125 e^{1.5d_0}
 +(pY+EJ+2I)e^{d_0}/2+2I f(1) f(2.5)
 \right]
$$

The first term of this bound follows because $`H[F_*]=0`$ bounds the absolute integral of the three-factor terms at fixed state by $`2\cdot0.82EX`$. The second applies the quadratic estimate for $`e^h-1-h`$ to $`D`$ and $`CD(1)`$. For the endpoint we have $`Z=z-z(1)\ge0,\ \int (\mathcal RP)Z=A-1`$, so the absolute integral of the two-factor coefficients of $`D(1)`$ including 1 for the endpoint itself is at most $`1+A+(A-1)=2A`$. The last term bounds $`(\widetilde C-C)D(1)`$. The [calculation](near.py) gives a total coefficient below $`144.913`$.

## 3. Lower bound from the exponent gap

Since $`H[F_*]=0`$ the first-order term in the constant scaling direction vanishes. By the [global sign of the first-order sensitivity](../../ratio_crest/sensitivity/README.en.md) the first-order term is a nonnegative integral, giving

$$
 H[\widetilde G]\ge
 \int_t^a |S_*(r)|\,|\alpha-\beta\mathbf1_{r<u}|\frac{dr}{r}
 -145d^2
 \ \ge\ (\beta-b)J_t-145d^2.
$$

For $`J_t`$ use a lower bound on $`\int_t^u |S_*|\,dr/r`$. Accumulate the [existing sensitivity density table](../../ratio_crest/sensitivity/density.csv) with 8,192 cells to the left of the breakpoint. From the smaller endpoint lower bound of each cell subtract the trial error $`0.00003`$, then divide the positive part by $`1.324`$. For log width use $`\log(1+1/i)\ge2/(2i+1)`$. For the row $`t=0.002`$ it suffices to start at $`17/8192`$. In the row $`t=2^{-16}`$ add the [sensitivity lower bound](../global/README.en.md) $`3.6\log(16)`$. For each row of the table we verified $`e^{-3d/2}((\beta-b)J_t-145d^2)>0.0005`$. [Results](near.txt)
