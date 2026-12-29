# Interval endpoints, singular terms and arithmetic errors

**English** · [日本語](interval.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Central theorem](README.en.md) estimates (3)–(5) are checked by [check.cpp](check.cpp). Use the same notation. Here $`n=1024,\ \Delta=1/n,\ N=2n`$ specifies the integration subdivision, independent of the coupling sequence length.

## 1. Covering heights and endpoints

Let id index the reference profile. In units of $`\Delta`$ use endpoint nodes $`0,0,1,2,4,8`$, then multiples of the step greater than 8, finally any missing members of $`n-8,n-4,n-2,n`$. Use step 8 for indices 62–69 and 16 otherwise. Consecutive nodes define closed intervals. Reserve the initial $`[0,0]`$ for layers starting at zero. Skip $`[0,1]`$ for the left endpoint since $`a>0`$ implies $`a\ge\delta=\Delta`$. For the right endpoint $`d\le0.998`$ the enclosing interval ends at most at $`1022\Delta`$.

Write the bounds on endpoint boxes $`a,d`$ as $`L(a),H(a),L(d),H(d)`$. Only for $`a>0`$ impose lower height bound $`(1+w_-)/P(L(a))-1`$. Use upper bound $`M(L(d))`$, additionally using $`m_0`$ when $`a=0`$. Here $`w_-`$ is the lower endpoint of the peak range. The code rounds outward and further decrements the lower height index by one. For $`x\ge u`$ one may bound $`M(x)`$ above by $`x^{-s}-1`$ alone. Discard boxes with $`H(d)<u`$ or $`L(a)>u`$. These filters retain every layer. A candidate with nonnegative lower bound needs no comparison since the empty layer always has a nonpositive lower bound.

## 2. Direct terms and endpoints

For the density use the $`N`$-cell [table](../lower/README.en.md) of §2. Take the full-width lower bound for cells necessarily included, and only the negative part for cells possibly covered in part. When $`a,d`$ share a box count its negative part only once. Compute the cost over the entire possible interval.

For a zero left endpoint add half of Slower to the ordinary linear term. Also take the following expression

$$
 \int_0^1D_v=3J+\langle\lambda,D\rangle-B+2C
 \ \ge\ 3J_--4\epsilon-B+2C
$$

and subtract the upper bound on $`[d,1]`$, keeping the larger lower bound. Upper bounds include only the positive part for partial cells. For the last three cells relax the [right endpoint integral](../lower/README.en.md) of §3 from $`0.11`$ to $`0.12`$.

**Cost at the origin.** Each triple-product coefficient satisfies $`|\theta-1/2|\le p/8\le m/8`$. Indeed, with $`r=\sqrt{1+p}`$ we obtain $`(E(p)-1/2)/p=(2r+1)/(6(r+1)^2)\le1/8`$, and similarly for the lower side. If the absolute contributions on $`[0,\delta]`$ total less than 6, the cost $`0.75m`$ suffices. To verify this use

$$
 \|z\|_2\le1.74,\quad |z_1|\le1,\quad |z(1-r)|\le2\quad(0\le r\le\delta),\quad
 \|P\|_2<3.5,\quad A<1.85
$$

The first three follow from the [reference table check](../lower/check.py). Since $`\int_0^\delta F<0.0063,\ \int_0^\delta P<0.044`$ we get $`\int_0^\delta F|z|<0.52`$. Write the arguments as $`d,t,w=t+d`$. Fix one at $`r`$ and factor out $`F(r)`$.

- The reflected product leaves 1. For the weight carrying $`2t+d`$ the integrals with $`d,t,w`$ respectively fixed are at most $`1/q,\ 1/q+2\delta,\ 4\delta`$, totaling less than $`2.62`$. For the quadratic term bound each squared difference integral by $`4\|z\|_2^2`$, giving a total at most 48. Including $`z_1`$ use $`49\cdot2.62`$. For $`z(1-d)`$ with $`d`$ fixed use $`2\cdot1.3`$. Each other contribution is at most $`2\|P\|_2\|z\|_2`$ by Cauchy–Schwarz on the squared product of the remaining two factors.
- For terms carrying $`d`$ we have $`d\le1`$. There are four terms with varying argument in $`2z-\mathcal Rz`$, each bounded by $`3\|P\|_2\|z\|_2`$. Among fixed terms the weight for $`t=r`$ satisfies $`dF(d)F(d+r)\le1`$ and the integrated weight for $`w=r`$ is at most $`\delta A`$. The fixed terms including integration in $`r`$ total at most $`(1+\delta A)(2\cdot0.52+2\cdot0.0063)`$.

Thus the total is bounded by

$$
 0.0063(1+49\cdot2.62+2.6+16\cdot3.5\cdot2.45)+1.002(1.04+0.0126)<3.
$$

This leaves ample margin for $`0.75m`$.

## 3. Kernel integration and distance indicators

Take position cells $`i,j\in\{0,\ldots,n-1\}`$. Fix $`x`$ in $`i`$ and integrate $`y`$ over $`j`$. Only here $`y`$ denotes position. For $`k=|i-j|`$ the distance lies in $`[\max(0,k-1),k+1]\Delta`$. A primitive of $`P`$ is, for $`t\le u`$, $`tP(t)/(1-s)`$ and otherwise $`t+su/(1-s)`$. This encloses $`g_y`$. For $`d_y`$ enclose the reflection and product cellwise.

For the three distance-kernel integrals $`\int k_y,\int k_y z,\int k_y\lambda`$ form separate positive and negative prefix sums at each position $`x`$ in order of distance index $`k`$. For a zero left endpoint first cancel the subtracted $`P`$ in (3) and use the negative integral over $`[d,1]`$. All selected distances are therefore at least $`\Delta`$. Omit $`k=0`$, and even for $`k=1`$ use $`P(\Delta)`$ as an upper bound. In distance band $`[a,d]`$ cells certainly included satisfy $`k+1\le L(d),\ k-1\ge H(a)`$ and possible cells satisfy $`k-1<H(d),\ k+1>L(a)`$. Endpoints are in units of $`\Delta`$. Contact at equality alone does not affect the integral. Accordingly Series and segment bound the certain part below and the possible part above.

**Endpoint cells.** Represent singular trial functions by regular parts and powers as in §2 of the [reference table](../lower/README.en.md). Verify on the entire endpoint cells that $`z`$ is positive on the left and $`\lambda`$ negative at both ends using the regular part and $`F(\Delta)`$. This lets us use fixed-sign integral bounds also on subintervals. On the integration side combine the means of the two fine cells for each endpoint cell. Use value ranges for nonsingular columns.

## 4. Triple-product integration

In $`G(D,t)=\int_0^t(2v+D)F(v)F(v+D)\,dv`$ extend $`F`$ constantly beyond 1. Then $`G`$ is nondecreasing in both variables, using $`1-b(2v+D)/(v+D)>0`$ for distance. Apply the [closed form](../../ratio_tide/global/quadrature.en.md) of §1 as follows. Set $`r=(u-D)_+,\ c=br^2 F(r)/(q(2-b))`$ and for $`r=0`$ take $`c=0`$.

$$
 G(D,t)=
 \begin{cases}
 tF(t)(t+D)F(t+D)/q & t+D\le u,\\
 c+tF(t)(2t/(2-b)+D/q) & t\le u<t+D,\\
 c+t(t+D)+bu(u/(2-b)+D/q)&u<t .
 \end{cases}
$$

For each endpoint box $`s_0`$ form prefix integrals summing the indicator $`\mathbf1_{x<s_0}`$ over the three arguments. Separate the signs. For each nonnegative quantity subtract the left prefix from the right and truncate below at zero. Multiply each quantity by the coefficient $`[\ell(m),E(m)]`$ before taking the signed difference. Coefficients may vary with position.

- For $`W`$ take $`D=|x-y|`$ and multiply the oriented integral between $`\min(x,y)`$ and $`1-\max(x,y)`$ by $`F(D)`$. Ordering the interval as $`[a_0,a_1]`$, the three terms are the full integral times $`\mathbf1_{D<s_0}`$ and two integrals with upper limits cut at $`s_0,s_0-D`$ respectively. Clamp the endpoints to the interval and subtract values of $`G`$. Allow both signs in cells with uncertain order. Multiply columns y and yz by $`-2z(y)`$ and $`2`$ respectively, finally multiplying the latter by $`z(x)`$.
- For $`-2e+\mathcal Re`$ use monotonicity of $`DF(D)`$, the factors $`F(y),F(1-y)`$ and the three indicators. Multiply columns ef and er by $`F(x),F(1-x)`$ at the end. For $`-T`$ subtract the analogous three terms of $`G(1-x,x)`$ in er. For $`I`$ multiply by $`F(1-x)`$ and add to it.
- When $`k\le1`$ permits zero distance, over the $`y`$ cell the mean of $`F(D)`$ is at most $`2F(\Delta)/q`$ and its mean square at most $`2F(\Delta)^2/(1-2b)`$. If $`z(y)`$ also lies in the left endpoint cell bound the product mean by mean squares. For prefix integrals use minimum weights over full cells at lower limits and maximum weights at upper limits.
- When $`a=0`$ and subtracting the original $`Y`$, divide the full-domain prefix integral by 3 since all three indicators equal 1.

## 5. Norms and rounding

On output position cells represent v and adj as $`c_0+c_1F+c_2F^2`$. At the right end use reflected $`F`$. Power coefficients vanish in the interior. On endpoint cells $`M_j=F(\Delta)^j/(1-jb)`$ gives the moments for $`j\le4`$, yielding the mean and a mean-square bound $`B_i`$ by expansion with absolute coefficients. Denote the interval for the integral from the left by $`P_i`$. Within each cell,

$$
 \frac{(\int_0^x v)^2}x\le
 \begin{cases}
 \Delta B_i &i=0,\\
 (|P_i|+\Delta\sqrt{B_i})^2/(i\Delta)&i>0 .
 \end{cases}
$$

Multiply by the cell increment of $`1/m_F`$. The identity $`m_F=A-s\int_0^xP`$ holds for $`x\le u`$ and the value farther right is 1. Use $`1/m_F`$ at the right endpoint for the ordinary squared integral. These are the two terms in normstep.

Use IEEE 754 binary64 rounding to nearest, without contraction or reassociation. Expand each endpoint after basic arithmetic or square root outward by $`10^{-15}|x|+\mathrm{pad}`$. Set $`\mathrm{pad}`$ to $`10^{-300}`$ through power preparation and $`10^{-70}`$ thereafter. This covers unit roundoff $`2^{-53}`$ and subnormal error including rounding in the expansion itself. Check CSV integers are below $`2^{53}`$ before rescaling. Verify enclosures of proposed noninteger powers by interval comparison of integer powers, normalizing both sides by powers of two as needed. Use the binary representations of the seven trial values of $`r`$ directly as positive real numbers.

Only the nonnegative sums in Signed::raw receive one combined inner error allowance. Check both bounds in the $`G`$ table are nonnegative and below 9 and multiplier magnitudes below 9. The three weights sum to at most 28 and each summand has magnitude at most 252. Taking the positive part cannot increase the error. Including differences of $`G`$, two additions and product rounding, each path from term to final sum uses at most $`1024+8`$ operations. Thus the absolute error is bounded by

$$
 1024\cdot252\,\frac{1032\cdot 2^{-53}}{1-1032\cdot2^{-53}}+10^{-290}<10^{-7}
$$

In fix expand both sides by $`10^{-7}`$. All other candidate selections and bound comparisons use the safe interval endpoint. Check the final lower bound before rounding for decimal display.
