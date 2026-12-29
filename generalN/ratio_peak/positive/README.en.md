# Positivity at exponent 0.228 for all sizes

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Set $`b=57/250=0.228`$. Assume $`f`$ is positive and for all $`j\ge1`$ satisfies

$$
  (j/(j+1))^b\le f(j+1)/f(j)\le1
$$

Then for $`n=N-1\ge2,\ \rho_n=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$ we have

$$
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}>\frac1{1000},\qquad
 c_N[f]>0.000591872\,\frac n{f(n)}.
$$

Indeed $`\rho_n\le\int_0^1x^{-2b}\,dx=1/(1-2b)`$. Inclusion of admissible sets gives the same bound for $`0\le b\le0.228`$. We assume neither a breakpoint count nor log convexity.

**Transfer from continuum profiles.** For $`F(1)=1,\ \log F(x)=\int_x^1\alpha(t)dt/t,\ 0\le\alpha\le b`$ we prove throughout the domain of the [continuum functional](../../ratio_wave/variation/README.en.md) that

$$
 \boxed{H[F]>1/1000}
$$

All grids with $`f(1)/f(n)\le180`$ fall under the [existing proof](../../ratio_crest/cap/README.en.md) for $`b\le0.23`$. For larger amplitude ratios the [transfer inequality](../../ratio_crest/upper/cutoff.en.md), applied to the log-log linear interpolant extended on $`x<1/n`$ with exponent $`b`$, gives $`H_n>H[F]`$. We stop just before the lemma uses $`H[F]\ge0`$.

[Main check](verify.py) · [Refined cuts](inner.en.md) · [Row suffix sums](triangle.py) · [Cross-check](check_triangle.py) · [Weight replay record](replay.txt)

## 1. Cut sums in the continuum

Set $`s=2b,\ a=1-s,\ r=1-2s,\ k=F^2,\ \rho=\int k,\ Z(x)=x^s k(x)`$. Then $`F,k`$ are nonincreasing and $`Z`$ is nondecreasing. Let $`z`$ be the mean-zero solution of

$$
 L_k z(x)=\int_0^1 k(|x-y|)(z(x)-z(y))dy=k(x)-\rho
$$

Here $`z`$ is nonincreasing and continuous away from the origin. For $`0<x<y<1`$,

$$
 z(x)-z(y)\ge \frac{25}{64}\,(k(x)-k(y)).
 \tag{1}
$$

In §2 of the [adjacent difference comparison](../../ratio_surf/positive/README.en.md) take $`2(1/2)^a/a<64/25`$, then pass to the [grid limit](../../ratio_crest/upper/transfer.en.md) for the sampled solutions and their differences. For the $`L^2`$ limit take an almost everywhere convergent subsequence and pass to continuous representatives off the endpoints. Write $`\nu=-dz,\ \eta=-dk`$ below.

For cuts $`x,t`$ let the integral over the crossing rectangle $`0<p<\min(x,t),\ \max(x,t)<q<1`$ of $`k(q-p)`$ be $`M(x,t)`$. Set $`G(x,t)=\min(x,t)-xt`$. Integrating the primal equation over an interval and using the representation of $`\Delta z=z(p)-z(q)`$ gives

$$
 P(t)=\int_0^t(k-\rho)=\int M(x,t)\nu(dx),\qquad
 \langle z,L_k z\rangle=\frac{\operatorname{Var}(k)}{\rho}+\int A(x)\nu(dx),
 \quad
 A(x)=\int (G(x,t)-M(x,t)/\rho)\eta(dt).
$$

The second identity uses $`\int G(x,t)\nu(dx)\eta(dt)=\langle z,k-\rho\rangle`$ and $`\int P(t)\eta(dt)=\operatorname{Var}(k)`$. Both follow by integrating products of nonnegative differences and are finite by $`k,z\in L^2`$.

Write $`d=q-p,\ J_{pq}=dF(d)F(p)F(q)`$. Let $`J(x)`$ be the integral over $`p<x<q`$ of $`J_{pq}`$ and let $`J^r(x)`$ integrate $`J_{1-q,1-p}`$ over the same domain. Also set

$$
 \begin{aligned}
 G_d(p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\qquad
 W(p,q)=F(d)(G_d(1-q)-G_d(p)),\\
 T(x)&=\int_0^x F(1-y)G_{1-y}(y)\,dy,\qquad
 B=\tfrac12\int F(x)F(1-x)\,dx .
 \end{aligned}
$$

For any row coefficient $`c_{\ast}`$ the identity is

$$
 \begin{aligned}
 H&= B-\frac{c_{\ast}}\rho\operatorname{Var}(k)+
 \int(2J+J^r+T-c_{\ast} A)\,d\nu+\mathcal D,\\
 \mathcal D&=\int_{p<q}(c_{\ast}k(d)-W(p,q))(\Delta z)^2\,dp\,dq .
 \end{aligned}\tag{2}
$$

Substitute the two identities above into §2 of the [continuum formula](../../ratio_wave/variation/README.en.md). No grid-specific errors need to be deducted.

## 2. Conditions at four distances

Set $`L=1024,\ \delta=1/L,\ T_0=1/4,\ Y=17/32`$. Here $`T(x)`$ denotes the entrance integral and $`T_0`$ a position. List the positions in code order as

$$
 (v_1,v_2,v_3,v_4)=(\delta,Y,T_0,D),\qquad D=w_3/32\ge Y
$$

Subdivide $`\ell_i\le Z(v_i)\le u_i`$ in increments of one thousandth. Some regions take $`D=Y`$, duplicating the fourth point. In each region,

$$
 L_0(x)=\max(1,\max_i \ell_i\max(x,v_i)^{-s}),\qquad
 L_0(x)\le k(x)\le \min(x^{-s},\min_i u_i\min(x,v_i)^{-s}).
$$

Only for the upper cut kernel $`U`$ omit $`i=1`$ from the minimum on the right. Then $`U`$ is nonincreasing.

On coarse cell $`C_i=((i-1)/L,i/L]`$ let the right endpoint and midpoint lower bounds on $`\sqrt{L_0}`$ be $`f_i,g_i`$, respectively. Use amplitude units of $`1/1280`$, first rounding powers down in units of $`10^{-8}`$ and then rounding square roots down. Convexity of $`\sqrt{L_0}`$ within each cell makes $`g_i`$ a lower bound on the cell mean as well. For the square take $`w`$ equal to $`\max(1,0.9999 f_i^2)`$ rounded down in units of $`10^{-5}`$. Omit $`D`$ and repeat at three positions to obtain $`w_0`$. Define $`A_0`$ by rounding $`\int w_0`$ down in units of $`10^{-5}`$. In particular for $`x\ge Y`$ we have $`w_0(x)\le\max(1,Z(Y)x^{-s})`$. Omitting the fourth point here is necessary for the denominator correction in the next section.

Obtain $`M_U`$ from $`M`$ by replacing $`k`$ with $`U`$. On each side of fixed $`t`$, $`M_U`$ is convex in $`x`$, allowing chords between upper bounds at coarse nodes. In §3 of the [cut kernel integration by bands](../../ratio_break/large/README.en.md), on band $`(j/32,(j+1)/32]`$ ($`j\ge17`$), multiply $`x^{-s}`$ by the minimum of $`1,u_2((j+1)/17)^s,u_4\max(1,((j+1)/w_3)^s)`$. Through $`Y`$ use $`u_2`$, reducing it further through $`T_0`$ to $`u_3`$. For the upper bound on the cut loss $`A(x)`$ and the separate first-cell deduction see the [supplement](inner.en.md) and §4 of [moving averages](../../ratio_wave/positive/shift.en.md).

## 3. Distance-dependent remainder from suffix sums

In §§2–5 of the [previous triangle integral](../../ratio_crest/row/README.en.md) denote $`\mathcal N(z),\mathcal D(z)`$ here by $`N_0(z),D_0(z)`$. Thus $`N_0(z)=\int_z^1 F(t)G_t(1-t)dt`$ and $`D_0(z)=\int_z^1 k(t)dt`$. Let $`\gamma=8/25`$ and

$$
 \begin{aligned}
 d_0&=\int_Y^1(k-w_0),\qquad
 \Psi=\int_{5/32}^Y0.7(x-5/32)(u_2x^{-s}-k(x))dx,\\
 E(z)&=\min\{0.19(z-0.065)_+,\,0.065,\,0.24(1-z)\}.
 \end{aligned}
$$

For each [table](coefficients.csv) entry $`(1000u,1000\ell,10^6 C)`$, if $`u\ge u_2,\ \ell\le\ell_1`$ then

$$
 C'=C-\max(0,0.021-0.105(u-\ell))(u-u_3),\qquad
 N_0(z)\le (C'+\gamma d_0-\Psi)D_0(z)-E(z).\tag{3}
$$

Indeed, the previous $`\Delta`$ is at most $`d_0`$. The table's $`u`$ gives a value of $`\Psi`$ at least as large as $`\Psi`$ above.

**Modified prefix sums.** The earlier proof decomposed $`u-Z(x)`$ into level-set indicators and used the maximum integral from the origin. Now every level through height $`u-u_3`$ has right endpoint at least $`T_0`$. Over all right endpoints in $`[\,\delta,Y\,]`$ let the maximum be $`A`$. Restricting endpoints to at least $`T_0`$ gives maximum $`A_T`$. Denote an upper bound on $`D_0(z)`$ by $`M^+`$ and the preceding $`\max(0,\ldots)`$ by $`\theta`$. The corrected upper bound is

$$
 (u-\ell)\{A+(A_T-A+\theta M^+)_+\}.
$$

This follows from $`0\le u-u_3\le u-\ell`$ and corresponds to am, right and req in the [integer check](triangle.py). Substituting this value and $`E`$ into [the previous equation (4)](../../ratio_crest/row/README.en.md) gives a negative result. The same piecewise affine dependence applies after splitting between the start and right endpoint, and $`T_0`$ is a grid point. For $`E`$ use a common upper bound for both neighboring cells. At starting point $`j/4096`$ use $`j+1`$ for the first component and $`j-1`$ for the third, ensuring validity inside each linear piece.

For $`z\le\delta`$ we have $`E=0`$. When using the table, $`Z(\delta)\ge0.6`$ gives $`F(z)\ge\sqrt{0.6}\,1024^b>3`$. On the additional interval the integrand ratio is at most $`1/((1-b)F(\delta))<1/2`$. For $`z\ge3/4`$ we have $`F(t)G_t(1-t)/k(t)\le(1-t)^{1-b}/(1-b)`$. Using $`C'+\gamma d_0-\Psi\ge1/2`$ by the [uniform table bound](audit.py) $`132347/250000`$ gives

$$
 \tfrac12 D_0(z)-N_0(z)
 \ge (1-z)\left[\tfrac12-\frac{(1/4)^{1-b}}{(1-b)(2-b)}\right]
 \ge0.24(1-z).
$$

Here we used $`k(t)\ge1`$ to bound the nonnegative integrand below. Check the rounding above with $`4^{193}>(1/(0.26(1-b)(2-b)))^{250}`$.

**Selecting coefficients.** Denote the [reference constant](rowref.py) by $`c_{\rm ref}`$. It gives $`N_0\le c_{\rm ref}D_0`$. Indeed, use the integer check of the [weighted row lemma](../../ratio_crest/caprow/README.en.md) with the present exponent and take the limit in the first row of sampled sequences. Round the smallest tabulated $`C'`$ up to a thousandth to obtain $`\bar c`$. Use the table only if $`\bar c<c_{\rm ref},\ \gamma A_0\le\bar c`$.

$$
 c_{\ast}=\min(c_{\rm ref},\bar c+\gamma d_0-\Psi),\quad
 c_0=\bar c-0.091(u_2-\ell_1),\quad
 c=\min(c_{\rm ref},\bar c+\text{penalty}).
$$

The variable penalty bounds $`\gamma d_0`$ above, rounded up to a thousandth with at least one unit retained in the implementation. The [calculation](extra.py) starts at $`Y`$ and in each cell takes the upper bound from $`u_2,u_4`$ minus $`w_0`$. Use $`c_0\le c_{\ast}\le c`$ and $`c_0\ge1/2`$. The bound on $`c_0`$ follows from $`\Psi\le0.091(u_2-\ell_1)`$. **Keep $`E`$ only if the test penalty rounded up to a thousandth plus $`\bar c`$ remains at most $`c_{\rm ref}`$.** Otherwise set the remainder in (3) to zero. Without the table every coefficient equals $`c_{\rm ref}`$ and we omit $`d_0,\Psi,E`$.

## 4. Integrating over row lengths and remainders

Fix $`p`$ and set $`h=1-p,\ m=2-3b`$. Applying $`F(ht)\le h^{-b}F(t)`$ to the three factors gives

$$
 W^+(p,d)=F(d)G_d(h-d)
 \le h^m F(d/h)G_{d/h}(1-d/h).
$$

Thus each row coefficient in $`\mathcal D`$ admits a lower bound split into three parts.

$$
 \begin{aligned}
 c_{\ast}k(d)-W(p,p+d)\ \ge\
 &c_0(1-h^m)k(d)+F(d)G_d(p)\\
 &+c_0 h^m(k(d)-k(d/h))\\
 &+h^m(c_{\ast} k(d/h)-F(d/h)G_{d/h}(1-d/h)).
 \end{aligned}\tag{4}
$$

The first two lines are nonnegative. The third is signed, with integral over $`d\ge d_0'`$ at least $`h^{m+1}E(d_0'/h)`$ by (3), or at least zero in regions omitting $`E`$. The weight in $`\mathcal D`$ is $`(z(p)-z(p+d))^2`$, nondecreasing in $`d`$.

**Third line.** On rows with $`p>\delta`$, integration by parts with the suffix sum and (1) give the following lower bound.

$$
 \int R_E(q)\nu(dq),\qquad
 R_E(q)=\frac{50}{64}\int_\delta^q
 (1-p)^3 E\!\left(\frac{q-p}{1-p}\right)[w(p)-U(q)]_+\,dp
$$

We use $`m+1\le3`$ and, for continuous $`z`$, the identity $`d(\Delta z)^2=2\Delta z\,\nu(dq)`$. This holds as an ordinary Stieltjes integral on each row away from the origin. The [calculation](margin.py) groups $`p`$ over several coarse cells and uses $`w`$ at their right endpoint. At node $`q=j/L`$ put a lower bound valid on both full neighboring cells. Multiplying $`E`$ by $`(1-p)^3`$ gives the product of $`(1-p)^2`$ and

$$
 \min\{[0.19(q-p)-0.01235(1-p)]_+,\,0.065(1-p),\,0.24(1-q)\}
$$

Thus evaluate $`p`$ at the right endpoint, $`q`$ at the left endpoint for the first component and the right endpoint for the third, and use the left endpoint upper bound for $`U(q)`$. On the extra range $`p\ge q`$ the lower bound is zero. Sum the $`p`$ intervals except the final width, discarding the last interval.

**First two lines.** With the nodes in §§2–3 of the [tangent method](../../ratio_crest/positive/README.en.md) split $`p,q`$ into pairs of intervals. Use this only for $`p>\delta`$. Bound $`1-h^m`$ below by the earlier polynomial $`R(p)`$ without deducting the grid term $`0.00015`$. In addition to $`G_d(p)\ge pq F(p)F(q)`$, take the left endpoint of the $`p`$ interval to be $`p_-`$ and the lower distance endpoint to be $`d_-`$, and use

$$
 G_d(p)\ge F(q)\int_0^{p_-}(2v+d_-) f(v)\,dv
$$

Here $`f`$ is the step lower bound from right endpoints. If the intervals for $`p,q`$ have endpoints $`p_\pm,q_\pm`$, then

$$
 h^m\ge(1-p_+)^2,\qquad d/h\ge (q_--p_+)/(1-p_+).
$$

Round the last right-hand side down to a coarse node and use $`U`$ there to bound $`k(d/h)`$. Omit the correction at position zero. With nonnegative lower bound $`\omega`$ use the [tangent](tangent.py)
to get $`\omega(\Delta z)^2\ge2\omega t\Delta z-\omega t^2`$. Each interval pair may use any nonnegative $`t`$. As before, integrate positive interval areas up to the cut position, and round the subtracted constant upward before deduction.

**Rows starting near the origin.** For $`0<p\le\delta`$ omit the addition from (4). Use §5 of the [short-distance remainder](../../ratio_surf/positive/README.en.md) and the [improved denominator](short.en.md). Apply the direct estimate only through distances where $`c_0 k(d)-M(d)\sqrt{k(d)}`$ is guaranteed positive and use the original nonnegative suffix sums thereafter. Here $`M(d)`$ bounds $`W^+(p,d)/F(d)`$ above. Call this quadratic remainder $`R_Q`$.

## 5. Midpoint bounds for the three positive terms

From $`C_i`$ to $`C_j`$ ($`i<j`$) denote the distance by $`d`$. For a cut at a cell boundary $`d\le(j-i+1)/L`$ implies $`F(d)\ge f_{j-i+1}`$. With the other two factors as weights the mean satisfies

$$
 \mathbb E[d]\ge (j-i-1/4)/L .
$$

Indeed, within each cell the mean position under a nonincreasing amplitude in units of cell width is at most $`1/2`$ and at least $`(1-b)/(2-b)>1/4`$ from the lower endpoint. In local coordinates $`v`$, the function $`v^b F((i-1+v)/L)`$ is nondecreasing, so comparison with the mean weighted by $`v^{-b}`$ gives the result. Reflection reverses both directions and preserves the distance bound. Thus each pair contributes to $`J`$ at least

$$
 L^{-3}(j-i-1/4) f_{j-i+1} g_i g_j .
$$

For $`J^r`$ reverse the order of $`g`$.

Only for $`2J`$ replace the position factors $`F(p),F(q)`$ by the constant $`f_1`$ in the first cell. Elsewhere use the original amplitude. In the first cell $`g_1=f_1`$ and we leave $`F(d)`$ unchanged. For $`p\le\delta,\ q\ge1/16`$ this extracts from $`F(p)-f_1`$ the [first-cell exit term](../../ratio_surf/positive/README.en.md) of §4, $`R_J`$. For $`J^r`$ we omit this extraction.

**Cuts inside cells.** Write the position factor above as $`v`$ and set $`D(d)=dF(d)`$. The derivative of the cut integral is

$$
 v(x)\left(\int_x^1D(y-x)v(y)dy-\int_0^xD(x-y)v(y)dy\right).
$$

Inside each open cell $`-bv(x)/x\le v'(x)\le0`$. Differentiating the parenthesis and using $`D'(d)\ge(1-b)F(d)`$ gives an upper bound of $`-(1-b)\int F(|y-x|)v(y)dy`$. Even when the parenthesis is negative the positive contribution from $`v'`$ is bounded by $`b v(x)\int_0^x F(x-y)v(y)dy`$. Thus the cut integral is concave in each cell, allowing linear interpolation of endpoint lower bounds. For reflection take $`x\mapsto 1-x`$ in the original coordinates and repeat the proof. Despite the singularity at the origin the derivative bounds are locally integrable inside each open cell, and the cut integral itself is continuous.

For $`T`$ put $`x\in C_i,\ D_i=L-i+1`$, so $`d=1-x`$ lies in $`[(D_i-1)/L,D_i/L]`$. In the sum for $`G_d(x)`$ use only $`C_j,\ 1\le j\le L-D_i`$. This bounds the integrand of $`T`$ below by

$$
 L^{-2} f_{D_i}\sum_{j=1}^{L-D_i}(2j+D_i-3)g_j f_{j+D_i}
$$

Integrate this cell constant. To bound $`B`$ below use $`f_i f_{L+1-i}`$ and for $`i\le544`$ include $`(g_i-f_i)f_{L+1-i}`$ in both orders. For $`i>544`$ reserve the increment for §4 of the [additional reflected product term](../../ratio_crest/positive/README.en.md), omitting $`g_i-f_i`$ here. In the first cell $`g_1=f_1`$, leaving available for $`R_J`$ the fraction $`0.49`$ of the increment.

## 6. One-variable integration and the test

Apply Sections 2–5 to (2). Evaluate the cut sum using the nonnegative weights in §3 of the [dual integral](../../ratio_break/large/README.en.md). The remainder from the new $`M_U`$ is at least

$$
 \int_{p<q}(U(d)-k(d))(z(p)-z(q))(V^{\ast}(p)-V^{\ast}(q))\,dp\,dq
$$

Here $`V^{\ast}(x)=\sum_t v_t(\mathbf1_{x\le t}-t)`$, and $`V`$ is its downward rounding. In §6 of the [distance-band lower bound](../../ratio_surf/positive/README.en.md) set the constant to $`25/64`$. For the subtracted $`k`$ the positive lower bound on $`U`$ includes both constraints $`T_0`$ and $`D`$. The added term from $`\Psi`$ uses the original bound for $`u_2 x^{-s}`$. [Accumulate these separately](refine.py).

Assume $`H\le1/1000`$. Let $`B_0`$ bound the constant term below. If $`D_1\le B_0+\int Vk-1/1000`$ then $`P_0=\max(0,D_1)/c\le\operatorname{Var}(k)/\rho`$. For $`0\le g\le\bar cP_0/A_0`$,

$$
 \frac{c_{\ast}}\rho\operatorname{Var}(k)
 \le\frac{\bar c}{A_0}\int(k-A_0)^2-g(\rho-A_0-d_0)-P_0\Psi .
$$

This uses $`\rho-A_0\ge d_0`$ and $`\gamma A_0\le\bar c`$. In §§3–7 of the [variance correction and convex integration](../../ratio_surf/positive/README.en.md), only the terms involving $`d_0`$ and $`A_0`$ use the three-position $`w_0`$. Cell ranges and linear lower bounds use the four-position $`w`$. Without the table set $`d_0=\Psi=0`$. Add $`R_Q,R_J`$ on the first cell, evaluating $`x<2^{-20}`$ using power antiderivatives. Divide each of the remaining 20 dyadic bands into 2,048 equal pieces. On $`[\delta,1/8]`$ use monotonicity of $`Z`$ to construct the [secant integral upper bound](../../ratio_break/large/README.en.md) of §4 with $`\ell_1,u_3`$. Take the better of this and the independent bound on each subinterval. This gives a conditional lower bound in each region contradicting $`H\le1/1000`$.

## 7. Replaying the computational proof

The [coefficient table](coefficients.csv) divides the triangle integral into 4,096 parts and checks 286 rows across 49 upper endpoints. The [cross-check](check_triangle.py) uses integer power comparisons, direct calculation without convolution in 1,228 selected cells and a backward recurrence in arbitrary-precision integers for all 887,172 suffix comparisons. It shares the table and some arrays with the main check.

For $`Z(Y)`$ split the closed interval $`[0,1]`$ into 21 parts and recursively bisect each region. Maintain $`\ell_i\le Z(v_i)\le u_i`$ throughout and tighten endpoints in the order $`\delta\le T_0\le Y\le D`$. On first subdividing the fourth point choose from $`w_3=17,\ldots,32`$ a value whose $`(w_3/32)^s`$ rounded down to a thousandth is nearest to $`u_2`$. Fix $`D=w_3/32`$ for this child and its descendants.

$$
 \max(\ell_2,D^s)\le Z(D)\le\min(1,u_2(D/Y)^s)
$$

Round the left endpoint down and right endpoint up to obtain the range. Prune a branch only when the endpoints reverse. Both children include the split point. Numerical linear algebra may select weights. Integer checks of nonnegativity and the dual inequalities at every node determine acceptance.

The saved certificates ([part 0](parts/witness_00.csv.gz) through [part 20](parts/witness_20.csv.gz)) are gzipped headerless CSVs. Each row begins with four lower endpoints, four upper endpoints, $`w_3`$ (zero if unused) and the floor of $`10^8`$ times the conditional lower bound. Nonempty rows continue with 73 dual weights scaled by $`10^8`$. Rows with incompatible bounds are marked empty. Among 19,887 regions, 33 are empty and 18,560 split the fourth point. The minimum floor is **100,005**. Thus every region strictly exceeds the assumed $`1/1000`$. This floor gives a contradiction under $`H\le1/1000`$. The unconditional claim is $`1/1000`$.

**Integer ranges.** In addition to §§3–5 of the [previous accumulation](../../ratio_crest/positive/README.en.md) and §3 of the [row check at exponent 0.23](../../ratio_crest/caprow/README.en.md), verify the following.

- Set $`F_0=1280`$ and check $`\sum g_i\le1.3 L F_0,\ i f_i\le L F_0`$ in integer units. All positive contributions to four times $`J`$ sum to at most $`2(1.3)^2(LF_0)^3<2^{63}`$. For $`T`$ the same bound follows from $`2(j+d) f_{j+d}\le2L F_0`$. Use Python integers for products after summing the cuts. The product before taking the amplitude square root satisfies $`25\cdot10^8\cdot1000\cdot1280^2<2^{63}`$.
- For row suffixes $`A_T`$ is at most $`A`$, so the addition in integer units is at most $`21000\cdot 2\cdot10^6\cdot4096`$. Even after multiplying by $`1000(u-\ell)\le400`$ and including the earlier prefix sum, the result stays below $`2^{63}`$. The correction for $`E`$ is at most $`65000\cdot4096\cdot10^6`$. The sum of $`R_E`$ is at most $`65000\cdot1024\cdot25\cdot10^5`$ and the [calculation's](margin.py) final divisor $`128L`$ corresponds to multiplication by $`(50/64)10^9/(10^6\cdot10^5 L)`$.
- The [tangent check](tangent.py) verifies nonnegative weights at most $`145`$ and contact points at most $`20`$, so the previous bounds apply. The squared distance before correction is at most $`25`$ and after scaling by $`10^6`$ still at most $`25\cdot10^6\cdot1024^2`$. See the [short-distance chapter](short.en.md) for denominators and accumulation.
- On the final finite integration mesh $`k<600`$, and the numerator of the quadratic term with multiplier $`10^5`$ satisfies $`602(600\cdot10^5)^2<2^{63}`$. Before accumulation, check the largest absolute value times the term count in each block. Floor negative numbers toward negative infinity and obtain ceilings by negation. The final decision uses rational arithmetic.

Run these commands in order from the project root with Python and NumPy. The last command optionally accepts several part numbers from 0 through 20. Use `--generate` only to regenerate and overwrite coefficient tables or weights.

~~~sh
python -B generalN/ratio_peak/positive/rowref.py
python -B generalN/ratio_peak/positive/triangle.py
python -B generalN/ratio_peak/positive/check_triangle.py
python -B generalN/ratio_peak/positive/audit.py
python -B generalN/ratio_peak/positive/verify.py
~~~

[Row and endpoint records](rows.txt) · [Replay from saved weights](replay.txt)
