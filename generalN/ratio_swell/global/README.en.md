# Restoring the exponent from the outside and reducing arbitrary central switches to one breakpoint

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Extension from the origin](prefix.en.md) · [Second variation](hessian.en.md) · [Sensitivity density and interval averages](density.en.md) · [Check](verify.py) · [Run log](results.txt)

When the exponent cap is lowered to $`0.229`$, an [alternative lower bound using integration from the origin](gap.en.md) gives a single condition on distance in the middle region.

Let $`b=b_*`$ and $`u=u_*`$ be the [critical exponent and position for a single breakpoint](../../ratio_tide/upper/README.en.md). This chapter treats profiles with arbitrary measurable local exponent $`0\le\alpha\le b`$ of the form

$$
 F(x)=\exp\left(\int_x^1 \alpha(r)\frac{dr}{r}\right).
$$

The comparison profile is $`F_*=(u/\min(x,u))^b`$ with local exponent $`\alpha_*=b\mathbf1_{r<u}`$. We use $`H`$ as in the [definition of the continuous quantity](../../ratio_wave/variation/README.en.md). We have $`H[F_*]=0`$.

## 1. Exclusion region

Choose any $`2^{-16}\le R\le 0.002`$ and set $`a=0.998`$ and $`\tau=\log F(a)`$. For $`R\le t\le u`$ define

$$
 d(t)=\int_t^a|\alpha-\alpha_*|\frac{dr}{r}
 = b\log(u/t)-\log F(t)+2\log F(u)-\log F(a),\qquad
 \delta=d(R).
$$

**Theorem.** If $`\delta\le0.001`$, then regardless of behavior at the two ends,

$$
 \boxed{\displaystyle
 H[F]\ge 0.083e^{3\tau}\delta^2+\frac{2}{1155}(e^{3\tau}-1)
              +\int_0^R(b-\alpha)F^4\,dr.}\tag{1}
$$

Thus the only profile here with $`H\le0`$ is $`F_*`$. The only first-order stationary point in this range is also $`F_*`$. By first-order stationarity we mean that almost everywhere $`S_F<0`$ implies $`\alpha=b`$ and $`S_F>0`$ implies $`\alpha=0`$. Here $`S_F(r)`$ is the derivative in the direction of raising the log amplitude on $`x<r`$.

**Extension in stages.** The same conclusions hold if the following five upper bounds hold simultaneously.

|Left endpoint $`t`$|$`R`$|$`0.10`$|$`0.24`$|$`0.34`$|$`0.43`$|
|---|---:|---:|---:|---:|---:|
|Upper bound on $`d(t)`$|$`0.01`$|$`0.0055`$|$`0.0034`$|$`0.002`$|$`0.001`$|

The uniform bound is ten times the [previous chapter's](../../ratio_tide/global/exclusion.en.md) uniform range of $`10^{-4}`$. When the error is concentrated at short distances the table allows up to a hundredfold increase in $`\delta`$ itself.

Choosing $`R=0.002`$ leaves only the constraint $`0\le\alpha\le b`$ on the first and last intervals of width $`0.002`$ each. If the unweighted distance $`d_1=\int_0^1|\alpha-\alpha_*|\,dr`$ is at most $`2\cdot10^{-5}`$, the table holds since $`d(t)\le d_1/t`$. In this case we also have $`H[F]\ge0.083d_1^2`$. Indeed, writing $`e`$ for the contribution of the two ends to $`d_1`$ gives $`e\le0.23(R+1-a)<0.001`$ and $`d_1\le\delta+e`$. The last two terms of (1) sum to at least $`2e/385`$, so apply $`0.083(2\delta+e)<2/385`$.

**Global implication.** If a profile other than the candidate has $`H\le0`$, two further nonconstant stationary points distinct from the candidate are necessary. One satisfies $`H\le0`$ and the other satisfies

$$
 H\ge8.3\cdot10^{-8}.
$$

Both must violate at least one condition in the table. The second height exceeds 55 times the value $`1.5\cdot10^{-9}`$ in the [previous chapter](../../ratio_tide/global/exclusion.en.md). This result alone leaves open the existence of distant stationary points or a reversal at a distant profile and thus the equality $`b_{\rm sup}=b_*`$ for general couplings.

## 2. Changing the sensitivity reference

First assume $`\alpha=b`$ on $`(0,R)`$ and $`\alpha=0`$ on $`(a,1)`$. We remove these assumptions at the end. When varying the exponent at position $`r`$, subtract the effect of an overall scale factor from the effect of uniformly raising the left side. For this purpose use

$$
 n=\int_R^a(\alpha-\alpha_*)\frac{dr}{r},\qquad
 \widehat H=e^{-3n/2}H,\qquad
 \widehat S(r)=e^{-3n/2}\left(S_F(r)-\tfrac32H[F]\right)
$$

Set $`h_r(x)=\mathbf1_{x<r}-1/2`$. Writing $`DH_F`$ for differentiation with respect to log amplitude, cubic homogeneity gives $`\widehat S(r)=e^{-3n/2}DH_F[h_r]`$. Varying $`\alpha`$ with velocity $`\eta`$ gives

$$
 \dot{\widehat H}=\int_R^a \widehat S(r)\eta(r)\frac{dr}{r},\qquad
 \dot{\widehat S}(r)=e^{-3n/2}\int_R^a D^2H_F[h_r,h_t]\eta(t)\frac{dt}{t}.
$$

We justify differentiability and interchange of integration and differentiation in §1 of the [second variation](hessian.en.md). In this formula both directions have magnitude at most $`1/2`$.

## 3. Fixing the two sides in succession

Interpolate the local exponent linearly from the reference profile to the current one and use $`|n|\le\delta`$. Denote the margin of the [reference sensitivity](density.en.md) by $`m`$ and the [second variation](hessian.en.md) bound by $`B`$. If $`\delta\le d`$ at the current stage, then

$$
 |\widehat S(r)-S_{F_*}(r)|\le e^{3d/2}Bd .
$$

Use the constants below at the positions $`r`$ in each row. The first six rows have $`S_{F_*}<-m`$ and the last two $`S_{F_*}>m`$.

|Position|$`d`$|$`m`$|$`B`$|
|---|---:|---:|---:|
|$`[R,0.10]`$|0.01|3.60|300|
|$`[0.10,0.24]`$|0.0055|1.95|300|
|$`[0.24,0.34]`$|0.0034|1.19|300|
|$`[0.34,0.43]`$|0.002|0.70|300|
|$`[0.43,0.52]`$|0.001|0.352|285|
|$`[0.52,0.54]`$|0.001|0.290|251|
|$`[0.81,0.99]`$|0.001|0.171|165|
|$`[0.99,a]`$|0.001|0.157|142|

In each row $`m-e^{3d/2}Bd>0.005`$. Take the six left intervals in order from the top and linearly restore the local exponent to $`b`$ on that interval alone. To the left of the current interval we already have $`\alpha=\alpha_*`$, so the current $`\delta`$ meets the bound in §1. The bound persists throughout the operation on this interval. Then restore the exponent to 0 on the two right intervals. By now the left side has been fixed up to $`0.54`$, so any $`t`$ that varies during interpolation must be at least $`0.54`$. The values of $`B`$ in the last two rows use this fact.

Set $`I=[0.54,0.81]`$. Denote the distance with respect to $`dr/r`$ removed in these operations by $`d_o`$ and the remaining distance by $`d_i=\delta-d_o`$. Then $`\widehat H`$ decreases by at least $`0.005d_o`$. This argument requires neither a choice of a longest flat interval nor finitely many switches.

## 4. Comparison with a single breakpoint at fixed total exponent in the middle region

Denote the profile after fixing the outside by $`G`$ and its local exponent by $`\gamma`$. On $`I`$ preserve the integral of $`\gamma`$ with respect to $`dr/r`$ by choosing a position $`c`$ such that

$$
 \alpha_c=b\mathbf1_{r<c},\qquad
 b\log(c/u)=\int_I(\gamma-\alpha_*)\frac{dr}{r},\qquad
 |b\log(c/u)|\le d_i\le0.001 .
$$

Thus $`0.663<c<0.670`$. Set $`F_c=(c/\min(x,c))^b`$. The function $`\log(G/F_c)`$ vanishes outside $`I`$. Within $`I`$ it is nonnegative and nondecreasing up to $`c`$, then nonincreasing.

Interpolate linearly from $`\alpha_c`$ to $`\gamma`$. During interpolation $`n`$ is constant and $`d(R)\le d_i`$ by convexity of absolute value. The interval average of sensitivity for the reference profile and the [proof of the density change bound](density.en.md) give, for every $`r\in I,\ r\ne c`$,

$$
 \frac{\widehat S(r)-\widehat S(c)}{r-c}\ge1.13-960e^{0.0015}d_i>0.16 .
$$

This does not require $`S_{F_*}'`$ to be at least $`1.13`$ throughout $`I`$. We estimated averages over intervals with one endpoint at $`c`$.

Since the exponent difference has integral zero we may subtract $`\widehat S(c)`$ in the derivative formula. On the left $`\gamma-\alpha_c\le0`$ and on the right $`\gamma-\alpha_c\ge0`$. Thus

$$
 \widehat H[G]-\widehat H[F_c]\ge
 0.16\int_I |r-c|\,|\gamma-\alpha_c|\frac{dr}{r}
 \ge\frac{0.16}{4p}e_i^2,\qquad
 p=\frac{0.23}{0.54},\quad e_i=\int_I|\gamma-\alpha_c|\frac{dr}{r}.
$$

For the last step the distance contained in an interval of radius $`t`$ is at most $`2pt`$ and $`\int_0^\infty(e_i-2pt)_+dt=e_i^2/(4p)`$.

By the [quadratic lower bound as a function of position](../../ratio_tide/upper/README.en.md), $`H[F_c]\ge0.73\cdot0.4145(c-u)^2>0.30(c-u)^2`$ for $`c\ne u`$ and the value is zero at $`c=u`$. From $`d_i\le e_i+p|c-u|`$ and Cauchy–Schwarz,

$$
 \widehat H[G]\ge
 \frac{e^{-0.0015}d_i^2}{4p/0.16+p^2/0.30}
 \ge0.085d_i^2 .
$$

For the original profile $`\delta\le0.01`$, so $`0.085(\delta^2-d_i^2)\le0.085\cdot0.02d_o<0.005d_o`$. Thus $`\widehat H[F]\ge0.085\delta^2`$ and $`H[F]\ge0.085e^{-0.015}\delta^2>0.083\delta^2`$ for $`\delta>0`$.

## 5. Endpoints and stationary points

Allow arbitrary exponents at both ends again. Apply [replacement from the origin](prefix.en.md) to make $`(0,R)`$ alone a pure-power interval, then [right-end replacement](../../ratio_peak/stationary/tail.en.md) to make $`(a,1)`$ constant. The former lowers $`H`$ by at least $`\int_0^R (b-\alpha)F^4`$. In the latter, the value of $`H+2/1155`$ before the operation is at least $`e^{3\tau}`$ times its value afterward. Neither operation changes the local exponent on $`[R,a]`$. This proves (1).

A first-order stationary point is nonconstant since $`F(R)\ge(u/R)^b e^{-0.01}>3.75`$. By the [theorem on bounded stationary points](../stationary/README.en.md) and [extension from the origin](prefix.en.md), it is a pure power on the left. Since (1) gives $`H\ge0`$, it is also constant on the right.

For the six left rows of §3 we have $`|H|\le27d`$ when $`d\le0.01`$ and $`|H|\le24d`$ when $`d\le0.001`$ from the [second variation calculation](hessian.en.md). Taking $`f(d)`$ to be 27 and 24 respectively gives in each row

$$
 m-e^{3d/2}\bigl(B+1.5 f(d)\bigr)d>0 .
$$

Thus the original $`S_F`$ is also negative. Stationarity successively forces $`\alpha=b`$. In the two right rows $`\widehat S>0`$ and $`H\ge0`$ yield $`S_F>0`$, hence $`\alpha=0`$. For the remaining middle region use the integral inequality of §4 at the profile itself. If $`\gamma\ne\alpha_c`$, the first variation toward $`\alpha_c`$ is strictly negative, again contradicting stationarity. Finally the [derivative sign for a single breakpoint](../../ratio_tide/upper/wide.en.md) shows that the only stationary position in $`c\in[0.663,0.670]`$ is $`c=u`$.

**Mountain pass.** For this argument take $`R=2^{-16}`$ and use [replacement from the origin](../../ratio_peak/stationary/extend.en.md) without a closeness assumption. As in the [deformation argument of the preceding chapter](../../ratio_tide/global/exclusion.en.md), if a profile distinct from the candidate has $`H\le0`$, it remains distinct after replacement at the origin. Every continuous path from the candidate to that profile crosses the level $`0.001`$ of the continuous quantity $`\delta`$ determined by three points. At this level (1) gives $`H\ge0.083(0.001)^2=8.3\cdot10^{-8}`$. We may therefore apply [existence of a stationary point by deformation](../../ratio_crest/global.en.md) directly. The sign theorem at the origin ensures that a positive stationary point in the problem with the origin fixed remains stationary after the restriction is lifted. In addition, a nonpositive global minimizer other than the candidate is necessary.

## 6. Rechecking

From the project root run the following with Python and python-flint.

~~~sh
python -B generalN/ratio_swell/global/verify.py
~~~

This reuses the [existing sensitivity lower-bound table](../../ratio_crest/sensitivity/density.csv). It rechecks the trial solution norms, cumulative sums for all cells, error constants and range of applicability at each stage. To recompute the table itself see the [instructions for generating the sensitivity table](../../ratio_crest/sensitivity/mesh.en.md).
