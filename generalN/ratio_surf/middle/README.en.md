# Comparing multiple breakpoints with a single breakpoint in the interior

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Rigorous results.** The [local comparison theorem](../local/README.en.md) gives the quadratic increase when an arbitrary number of breakpoints are inserted in a narrow interval. The [approximation theorem for a bounded number of breakpoints](approx.en.md) also relates the number of switches of the local exponent to the critical supremum without restricting the width of the intermediate interval.

**Numerical search over a broad region.** We allowed the local exponent to vary freely over 12, 24, or 36 intervals. All 1,140 trials returned to a single breakpoint at the same location. Another 276 trials forced the exponent down to zero and then back to its upper bound. None produced a worse outcome than the one-breakpoint profile. Optimality over all couplings requires a separate proof.

## 1. Quadratic increase for changes concentrated around the breakpoint

Here $`u=u_{\ast},\ b=\beta(u_{\ast}),\ F_c(x)=\min(x,c)^{-b}/c^{-b}`$ and $`H[F_u]=0`$. As in the [local comparison for a single breakpoint](../local/README.en.md), $`S`$ is the cumulative integral of the density for log amplitude, and $`S'_{F_u}(u)>1.12`$. For a width parameter $`\delta>0`$, change the exponent on $`u-\delta<r<u+\delta`$ to

$$
 \alpha_\delta(u+\delta t)=b\,a(t),\qquad -1<t<1,\qquad 0\le a(t)\le1
$$

Leave the exponent of $`F_u`$ unchanged elsewhere and denote the resulting coupling by $`G_\delta`$, normalized by $`G_\delta(1)=1`$. The function $`a`$ may be any measurable function satisfying the bounds above. Define

$$
 \begin{aligned}
 \mu&=\int_{-1}^1 a(t)\,dt-1,\qquad
 V=\int_{-1}^1 |t-\mu|\,|a(t)-\mathbf1_{t<\mu}|\,dt,\\
 L&=\left.\frac12\frac{d^2}{dc^2}H[F_c]\right|_{c=u},\qquad
 D=\frac bu S'_{F_u}(u).
 \end{aligned}
$$

**Theorem.** Uniformly as $`\delta\downarrow0`$,

$$
 \boxed{H[G_\delta]=\delta^2\{L\mu^2+D V\}+o(\delta^2)},
 \qquad L>0.13,\quad D>0.38 .
 \tag{1}
$$

The first term is the cost of representing the exponent allocation by a single breakpoint. The second is the extra cost of departing from that single-breakpoint shape within the interval while keeping the same total allocation. For fixed $`a`$ the quadratic coefficient vanishes only when $`a(t)=\mathbf1_{t<0}`$ almost everywhere.

**Proof.** Set $`I=(u-\delta,u+\delta)`$. For $`\alpha_c=b\mathbf1_{r<c}`$ choose $`c`$ so that $`\int_I(\alpha_\delta-\alpha_c)\,dr/r=0`$. In other words,

$$
 c=(u-\delta)\exp\!\left(\delta\int_{-1}^1\frac{a(t)}{u+\delta t}\,dt\right)
   =u+\delta\mu+O(\delta^2) .
$$

The remainder bound is independent of $`a`$. By the [curvature estimate in the previous volume](../../ratio_wave/variation/convexity.en.md) the unnormalized $`H(b,c)`$ satisfies $`H=H_c=0`$ and $`H_{cc}>0.47`$ at $`c=u`$. Thus $`H[F_c]=c^{3b}H(b,c)`$ gives $`L>0.47/(2\cdot1.1^3)>0.13`$. The lower bound on $`S'`$ and the ranges of $`b,u`$ give $`D>0.38`$.

Interpolate the exponent linearly from $`\alpha_c`$ to $`\alpha_\delta`$ and denote the coupling by $`G_\theta`$. Since the change in exponent is confined to $`I`$, all intermediate $`G_\theta`$ converge locally uniformly to $`F_u`$ as $`\delta\downarrow0`$. By [joint continuity of the sensitivity](../local/README.en.md),

$$
 S_{G_\theta}(r)-S_{G_\theta}(c)
   =(S'_{F_u}(u)+o(1))(r-c),\qquad r\in I
$$

uniformly in $`a,\theta`$. Thus

$$
 \begin{aligned}
 H[G_\delta]-H[F_c]
 &=\int_0^1\int_I(S_{G_\theta}(r)-S_{G_\theta}(c))
          (\alpha_\delta-\alpha_c)(r)\frac{dr}{r}\,d\theta\\
 &= (S'_{F_u}(u)+o(1))\int_I |r-c|\,|\alpha_\delta-\alpha_c|(r)\frac{dr}{r}\\
 &= D\delta^2 V+o(\delta^2).
 \end{aligned}
$$

The last step uses $`(c-u)/\delta=\mu+O(\delta)`$. Moving the indicator threshold affects only a set of length $`O(\delta)`$. Adding $`H[F_c]=L\delta^2\mu^2+o(\delta^2)`$ proves (1).

**A three-breakpoint profile with left and right reversed.** With $`a(t)=\mathbf1_{t>0}`$, decay stops at $`u-\delta`$, resumes at $`u`$, and stops again at $`u+\delta`$. Since $`\mu=0,\ V=1`$,

$$
 \lim_{\delta\downarrow0}H[G_\delta]/\delta^2=D>0.38 .
$$

The numerical search in the following sections also examines this profile directly.

## 2. Setup of the broad search

The computations below are approximate and use the representative values

$$
 b=0.22963485289499074,\qquad u=0.66619729175 .
$$

This search does not determine the last digits of the critical zero or its location. Fix the exponent to $`b`$ up to $`r_0=1/48`$. Divide $`[r_0,u]`$ into $`m=8,16,24`$ equal intervals and $`[u,1]`$ into $`4,8,12`$ equal intervals, respectively. Vary the exponents $`\alpha_j=b\,a_j,\ 0\le a_j\le1`$ independently on these intervals, without a monotonicity constraint. The reference is the one-breakpoint profile with all entries $`1`$ on the left and $`0`$ on the right.

| Free intervals | Unconstrained trials | Trials forcing the exponent back up | Maximum updates | Recomputed $`H-H_{\mathrm{ref}}`$ for the forced candidate minimizing $`H`$ |
|---:|---:|---:|---:|---:|
| 12 | 564 | 44 | 4 | $`0.00559804`$ |
| 24 | 380 | 92 | 5 | $`0.00136011`$ |
| 36 | 196 | 140 | 5 | $`0.000599905`$ |

In each row we minimized $`H`$ and $`H/A^2`$ separately. The trial counts combine both objectives. Since $`A=\int F^2`$, the signs agree for a given profile, though minimization paths can differ. We computed the reported differences for the candidates minimizing $`H`$. In every row the closest three-breakpoint profile switched at $`r_{m-1},r_m=u,r_{m+1}`$. The differences in the table determine neither the sign at finite sizes nor the gap between critical exponents.

- For 12 intervals we evaluated all $`2^{12}=4096`$ vertices. The reference profile minimized the computed $`H`$ and was the only vertex satisfying the first-order necessary conditions for the box constraints. [All vertex results](corners.csv)
- The free search used starting points with a switch at each possible location from the upper bound to zero or vice versa, alternating strong and weak values, random vertices, and random continuous initial values. At each step we chose the vertex minimizing the inner product with the gradient and moved after checking for sufficient decrease. We halved the step when the decrease was insufficient. We stopped when the absolute directional derivative from the current free variables toward the best vertex fell below $`2\cdot10^{-13}`$. Every free search stopped at the reference one-breakpoint profile. For a nonconvex objective, this does not guarantee global minimality. [All search results](search.csv)
- In trials forcing additional breakpoints, we fixed each consecutive pair of intervals in turn to exponents $`(0,b)`$ and optimized all other intervals. For each fixed pair we used two initial points, the reference profile modified to meet the constraint and a random initial point. [Search summary](results.txt)

## 3. Discrete gradient and cross-checks

In the [discretization and gradient calculation](multi.py) we interpolated $`\log F`$ linearly in log distance. For the outer nodes $`x_i`$ we split the domain at the interval endpoints and their reflections. We used a two-point Gauss–Legendre rule on each subinterval, except at the two ends where we used a 13-point rule with a fifth-power transformation. Write $`w_i`$ for the weights. Reflection reverses the array. Set $`f_i=F(x_i),\ P_i=f_i^2`$ and

$$
 A_h=\sum_i w_iP_i,\quad
 Mz=P-A_h,\quad
 (Mz)_i=\sum_{j\ne i}w_j F(|x_i-x_j|)^2(z_i-z_j)+\sum_j w_jz_j .
$$

At the endpoint we used $`z_1=(1-A_h+\sum_iw_iP_i(Rz)_i)/A_h`$. The factors in $`T,E,W,B`$ are the same as in the [continuum formulas](../../ratio_wave/variation/README.en.md). To integrate $`G(d,p)`$, we split at points where $`t`$ or $`t+d`$ passes an interval endpoint, changed variables to $`[t(t+d)]^{1-b}/(1-b)`$, and applied a two-point rule on each subinterval. To correct the leading term of $`-Q`$ at the origin we added

$$
 -\frac{I_h}{A_h^2}\left(\int_0^{r_0}F^4-\sum_{x_i<r_0} w_i P_i^2\right),\qquad I_h=\sum_i w_i T_i
$$

For the gradient we solved $`M^\mathsf{T}\lambda_h=\partial H_h/\partial z`$ and applied the chain rule including the direct dependence of $`M`$, the right side, and the objective. For both objectives, comparison with central differences in random directions gave a maximum absolute difference below $`2.8\cdot10^{-10}`$. This checks differentiation of the discrete functional. It gives no error bound relative to the continuum problem.

The coarse search quadrature produces a negative bias in the reference $`H_h`$, approximately $`-0.001869`$ for 12 intervals and $`-0.000102`$ for 36 intervals. We did not use these values to identify negative counterexamples. We recomputed promising candidates with a different implementation to check the differences.

### 3.1. Antiderivatives and recomputation for multiple breakpoints

In the [independent calculation](compare.py) we used $`F(x)=a_i x^{-e_i}`$ with $`e_i\in\{0,b\}`$, determining the coefficients from continuity across intervals and $`F(1)=1`$. For $`G(d,p)`$ we used the product of the coefficients for the intervals containing $`t,t+d`$, respectively, multiplied by the difference of the antiderivative values below. Set $`q=1-b`$.

| $`e_i,e_j`$ | Antiderivative of $`(2t+d)t^{-e_i}(t+d)^{-e_j}`$ |
|---|---|
| $`b,b`$ | $`[t(t+d)]^q/q`$ |
| $`b,0`$ | $`t^q(2t/(1+q)+d/q)`$ |
| $`0,b`$ | $`(t+d)^q(2(t+d)/(1+q)-d/q)`$ |
| $`0,0`$ | $`t(t+d)`$ |

We also calculated $`A`$ and $`\int F^4`$ directly on each interval. We combined the partition points of the candidate and the reference to construct outer nodes and evaluated both on the same nodes. See the [full results](refine.csv) for orders $`6,12,24,36`$ per interval and the [summary of differences](refine.txt). For examples with 5, 7, and 11 widely separated breakpoints, the 36-point rule gave differences of approximately $`0.24958,\ 0.67331,\ 0.37701`$, respectively.

### 3.2. Accuracy for very narrowly spaced switches

For the reversed three-breakpoint profile of §1 with $`\delta=10^{-5}`$, the 24-point rule in §3.1 gives $`H-H_{\mathrm{ref}}\simeq-4.37\cdot10^{-10}`$ and the 36-point rule gives $`+6.65\cdot10^{-11}`$. A simple product rule fails to partition finely enough where $`d=|x-y|`$ passes through the narrow interval.

We therefore performed a [calculation partitioning by distance as well](split.py). For each fixed outer $`x`$, split the inner integral at $`y=x`$ and wherever **either** $`y`$ or $`|x-y|`$ passes a breakpoint, accounting for both sets of crossings. Write $`z=P/A+v`$ and interpolate the remaining $`v`$ by piecewise polynomials on fixed nodes. With $`m(x)=\int P(|x-y|)\,dy`$, apply collocation to

$$
 Lv=\frac1A\int P(|x-y|)P(y)\,dy
     -\frac{m(x)-A}{A}P(x)-A
$$

with an additional term fixing the mean. Compute $`m(x)`$ by an antiderivative. The outer order is $`n`$ and the inner rule uses $`n+4`$ points with the transformation $`t\mapsto10t^3-15t^4+6t^5`$ on each interval. For integral corrections we use both the $`F^4`$ term of $`Q`$ and the leading term $`2F^3\int yP(y)\,dy/A`$ of $`E`$ at the origin. We evaluate $`H`$ separately on a common partition and subtract.

| $`\delta`$ | $`n=8`$ | $`n=12`$ | $`n=16`$ |
|---:|---:|---:|---:|
| $`10^{-2}`$ | 0.79563 | 0.79573 | 0.79578 |
| $`10^{-3}`$ | 0.79259 | 0.79248 | 0.79247 |
| $`10^{-4}`$ | 0.79287 | 0.79255 | 0.79240 |
| $`10^{-5}`$ | 0.79316 | 0.79277 | 0.79260 |

The table gives estimates of $`(H-H_{\mathrm{ref}})/\delta^2`$. For the narrow three-breakpoint profiles the values remained positive across orders, consistent with quadratic growth. At $`n=16`$ the reference value itself is approximately $`5.4\cdot10^{-5}`$. The tiny differences rely on cancellation of common errors. Numerical stability of these differences provides no rigorous sign guarantee. This exploratory calculation with fixed representative values is independent of (1), which uses the true $`b,u_{\ast}`$. [Differences and individual values](split.csv) · [Computation log](split.txt)

## 4. Reproduction

Run the following with Python 3.10 or later and NumPy. The search uses fixed random seeds and writes the corresponding CSV files.

~~~sh
python -B generalN/ratio_surf/middle/optimize.py
python -B generalN/ratio_surf/middle/compare.py
python -B generalN/ratio_surf/middle/split.py
python -B generalN/ratio_surf/middle/audit.py
~~~

The [results check](audit.py) verifies the trial counts, final points, and recomputed differences. It also tests the interval placement preserving the two integrals in the [breakpoint approximation theorem](approx.en.md) on 500 random examples. [Check log](audit.txt)

Evaluating finitely many candidates and establishing necessary conditions for a continuum minimum are separate problems. At this stage it remained open whether another local minimum existed over a broad intermediate interval and whether one breakpoint alone attained the supremum for general couplings.
