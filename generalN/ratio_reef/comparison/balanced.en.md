# Measuring changes on both sides at the candidate critical exponent

**English** · [日本語](balanced.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Basic comparison](method.en.md) · [Check](balanced.py) · [Record](balanced.txt)

Set $`b=\beta=b_*`$. Take $`u=u_*,t=1/1024,a=.998`$. The quantities $`L,P,D=\max(L,P),m=\tanh D`$ and the left and right cuts $`r,s`$ are defined in the [main text](README.en.md). Assume $`m\le.1`$. Use the following integrals.

$$
 J_0=\int_t^a |S_*(x)|\,|\alpha(x)-\beta\mathbf1_{x<u}|\frac{dx}{x}.
$$

## 1. Necessary conditions for every profile

If $`H[F]\le0`$ then

$$
 \boxed{\displaystyle (1-4m)(1-m)J_0\le(6.08+22.3m)m^2 .}
$$

Indeed, the [endpoint operations](README.en.md) preserve nonpositivity after imposing an initial pure power and a constant right end. Denote each combination's loss coefficient by $`E_m`$. The [comparison](method.en.md) gives $`mJ(h)\ge(1-m)J_0`$. For all possible pairs we also have

$$
 E_m\le6.08+22.3m+4\big(|S_*(r)|+|S_*(s)|\big)
$$

Verify at endpoints $`m=0,.1`$ using the [table](pairs.txt) and [sensitivity lower bound](../../ratio_crest/sensitivity/density.csv) and apply convexity in between. In particular $`(\|X\|+m B)^2/(1-m)`$ is convex. The conclusion follows because $`J(h)`$ averages the expression in parentheses.

## 2. Changes of comparable size on both sides

Assume $`\min(L,P)\ge \rho D`$. In each row the reference profile alone satisfies $`H\le0`$.

|$`\rho`$|Upper limit on $`m`$|For $`m>.0004`$, lower bound on normalized $`H/m^2`$|
|---:|---:|---:|
|.85|.004|.126|
|.90|.011|.115|
|.94|.015|.152|
|.97|.018|.153|
|.99|.020|.138|
|1|.022|.059|

Normalization refers to the [main text's](README.en.md) $`\widetilde F`$. For $`m\le .0004`$ we have $`L+P\le2\operatorname{arctanh}(.0004)<.001`$ so the [earlier comparison theorem](../../ratio_swell/global/README.en.md) applies. The table **excludes nonpositive values** for other profiles. It leaves positive first-order stationary points undecided.

### Remainder in the reflected endpoint product

Sharpen the lower [three-factor estimate](method.en.md) only for the reflected product $`B`$. Separate concavity in each argument means that proving

$$
 \kappa+.65\ge1.025-.52\sum_{i=1}^3(1+h_i)
$$

requires checking only the vertices. When all coordinates equal $`-1`$ we have $`(1-m)^{3/2}\ge1-1.5m+.375m^2`$. At all other vertices the right side is negative. Insert the interval representation of $`h`$ and add the following to the loss coefficient.

$$
 -1.025B+1.04\left(\int_r^s F_*(x)F_*(1-x)dx+B\mathbf1_{s=1}\right).
$$

For $`B`$ multiply the [earlier enclosure](../../ratio_crest/sensitivity/constants.en.md) by $`u^{3\beta}`$ to obtain $`.698<B<.700`$. Include outer cells of the interval in the integral, taking the left endpoint value of $`F_*(x)`$ and right endpoint value of $`F_*(1-x)`$ on each cell. Replace a singular endpoint factor by its exact cell mean. Denote the corrected coefficient by $`E'_m`$.

### Sensitivity at small distances

The existing trial sensitivity table gives, for $`x=|y-u|\le.1`$,

$$
 |S_*(y)|\ge
 \begin{cases}1.67x+4x^2-.000023 & y\le u,\\
               1.67x-5x^2-.000023 & y\ge u .
 \end{cases}
$$

For each cell on the left and right verify trial density at least $`1.324(1.67+8x)`$ or $`1.324(1.67-10x)`$ respectively and integrate from $`u`$. The error is $`.00003/1.324<.000023`$. For $`x\ge.1,\ t\le y\le a`$, prefix sums give $`|S_*|\ge.1`$. Thus when $`m\le.022`$ we can bound $`\min(|S_*|,4m)`$ below on each side by a function nondecreasing in $`x`$.

Set $`z=\beta|\log(y/u)|/m`$. For $`0\le z\le1`$ bound $`x/m`$ below on the left by $`g_L(z)=2.9z(1-2.18 m_+ z)`$ and on the right by $`g_R(z)=2.9z(1+2.17m_-z)`$. Here $`[m_-,m_+]`$ contains $`m`$ and has width $`.0001`$. This follows from $`u/\beta>2.9,\ 2.17<1/(2\beta)<2.18`$ and the quadratic lower bound for the exponential. Even at $`z=1`$ we have $`x<.1`$.

Endpoint atoms have zero sensitivity. Thus the part of $`mJ(h)`$ using $`\min(|S_*|,4m)`$ divided by $`m^2`$ is bounded below on each side by

$$
 (1-m_+)\int_0^{v} \min\left(4,\left[
 1.67g(z)+c\,g(z)^2-\frac{.000023}{m_-}\right]_+\right)dz
$$

Use $`c=4m_-`$ on the left and $`c=-5m_+`$ on the right. In the [cut density](README.en.md) the multiplier of the amplitude is at least $`1-m`$. Dividing the exponent difference by $`\beta`$ gives values in $`[0,1]`$ with integral against $`dz`$ equal to $`L/m`$ on the left and $`P/m`$ on the right. The larger is at least 1 and the smaller at least $`\rho`$. Thus use $`v=1,\rho`$ respectively in the integral of the increasing lower bound. Take the smaller sum over both assignments.

### Subtracting residual sensitivity from the loss

Evaluate each corrected coefficient at $`m_+`$ and also take the following expression

$$
 (|S_*(r)|/m_+-4)_+ + (|S_*(s)|/m_+-4)_+
$$

and subtract its lower bound from the coefficient. This uses the remaining part of $`mJ(h)`$. Let $`p_0`$ bound the largest remaining coefficient for interior cut pairs, and $`p_1`$ the largest including endpoint atoms. The side attaining $`D`$ has no endpoint atom. The other side has interior probability at least $`(1-e^{-2\rho D})/(1-e^{-2D})\ge\rho`$. Thus the mean loss is at most $`\rho p_0+(1-\rho)p_1`$.

The [integer check](balanced.py) covers $`m\in[.0004,.022]`$ with 216 subintervals. For $`z`$ use step $`1/5000`$ and left sums. Round $`g`$ down to a grid of $`10^{-6}`$. The subsequent polynomial increases in the relevant range, allowing each term to be rounded down at the same precision. For $`g`$ the numerator is bounded using $`29\cdot5000\cdot(10^6+218\cdot220)\cdot5000<10^{15}`$ and the quadratic term using $`5\cdot220\cdot(3.1\cdot10^6)^2<2\cdot10^{16}`$. The table rounds the [output](balanced.txt) downward.
