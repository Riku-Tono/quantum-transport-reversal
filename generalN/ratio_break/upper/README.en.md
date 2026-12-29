# A stronger counterexample by moving the breakpoint away from $`2/3`$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## 1. Comparison at the same exponent and chain length

All decimals below denote exact rationals.

$$
 b=0.229634852896,\qquad m=2^{1500},\qquad N=m+1,\qquad
 f_u(j)=\min(j,um)^{-b}\quad(j=1,2,\ldots).
$$

Leave $`um`$ unrounded. The sequence is positive, nonincreasing, log-convex and convex, with $`f_u(1)=1`$. Indeed $`\log f_u(x)`$ is the maximum of $`-b\log x`$ and a constant, and $`x^b f_u(x)`$ is nondecreasing. Thus for every $`j`$,

$$
 (j/(j+1))^b\le f_u(j+1)/f_u(j)\le1 .
$$

Set $`F(x)=\min(x,u)^{-b}`$ and use the [previous chapter's](../../ratio_next/upper/README.en.md) continuum quantity $`H`$ and normalization of the finite sum,

$$
 A_m=m^{-1}\sum_{j=1}^m F(j/m)^2,\qquad
 H_m=\frac{A_m^2 c_{m+1}[f_u]}{2mF(1/m)}
$$

The [verification results](results.txt) rounded outwards are as follows.

|Breakpoint $`u`$|Enclosure of $`H`$|Enclosure of $`H_m`$|Sign of $`c_{m+1}`$|
|---|---:|---:|---:|
|$`0.666179`$|$`[1.540,1.981]\times10^{-11}`$|$`[1.523,1.998]\times10^{-11}`$|Positive|
|$`0.6661973`$|$`[-1.451568,-1.407407]\times10^{-10}`$|$`[-1.453305,-1.405671]\times10^{-10}`$|Negative|
|$`0.666216`$|$`[2.292,2.705]\times10^{-11}`$|$`[2.274,2.722]\times10^{-11}`$|Positive|
|$`2/3`$|$`[1.054337,1.054378]\times10^{-7}`$|$`[1.054335,1.054380]\times10^{-7}`$|Positive|

Hence

$$
 \boxed{c_{m+1}[f_{0.6661973}]<0<c_{m+1}[f_{2/3}]},
 \qquad \boxed{b_{\rm sup}<0.229634852896}.
$$

The opposite signs at equal exponent and chain length rule out $`2/3`$ as a universal minimizer of either $`H`$ or $`c_{m+1}`$ even within this one-breakpoint family. At fixed $`m`$ the Laplacian is nonsingular on the mean-zero subspace, so $`c_{m+1}`$ depends continuously on $`(b,u)`$. Negative examples persist at slightly smaller exponents, yielding a strict upper bound.

Both $`H_m`$ and $`c_{m+1}`$ attain a minimum on the closed interval $`[0.666179,0.666216]`$. Their values are positive at the endpoints and negative at an interior point, so both minima occur in the open interval. Each quantity has a negative local minimum and at least one zero on either side of $`0.6661973`$. The same holds for the continuum quantities $`H`$ and $`K=2H/A^2`$. Indeed, as the change in $`u`$ tends to zero, differences of $`F`$ and $`F^2`$ tend uniformly to zero. The operator $`L`$ is continuous in operator norm and its inverse on the mean-zero subspace has norm at most one. Thus the solution $`z`$ is continuous in $`L^2`$. The endpoint equation and the integrable bounds below give continuity of $`H`$. Alternatively use uniform convergence from §4.

These arguments leave open coincidence and uniqueness of the minimizers, global optimality over the entire family and optimality over all admissible sequences.

### Cancellation near $`2/3`$

Separate $`H[z]=B+T_z+E_z-Q_z`$ and the integrals in §2 term by term. Moving the breakpoint from $`0.6661973`$ to $`2/3`$ changes each contribution as follows.

|Contribution|Change in units of $`10^{-6}`$|
|---|---:|
|$`B`$|$`-258.12571`$|
|$`T_z`$|$`+172.24307`$|
|$`E_z`$|$`+90.04325`$|
|$`-Q_z`$|$`-4.05503`$|
|Total $`H`$|$`+0.10558`$|

Each row has error below $`0.00002`$ in the displayed units. Equation (1) bounds the sum of absolute errors over terms, and the quadrature estimates in §3 apply separately to each term. Allow less than $`2.3\cdot10^{-12}`$ per term per breakpoint, then add the errors for the difference and display rounding. Increases in $`T_z,E_z`$ largely offset the decrease in $`B`$. The small remainder including $`-Q_z`$ determines the location. The subdivision below keeps the integration branches in the same arrangement across $`u=2/3`$.

## 2. Integrals with a variable breakpoint

Use the definitions and residual bounds from the [previous chapter, §§2–4](../../ratio_next/upper/README.en.md). Write

$$
 s=2b,\quad a=1-s,\quad q=1-b,\quad C=u^{-b},\quad
 A=C^2\left(\frac{u}{a}+1-u\right),\quad
 M_4=C^4\left(\frac{u}{1-2s}+1-u\right).
$$

Let $`d=|x-y|`$, $`k(x,y)=F(d)^2`$ and $`Lz=\int_0^1 k(x,y)(z(x)-z(y))\,dy`$. Use the mean-zero solution of $`Lz=F^2-A`$. For a trial solution $`v`$ put $`D=Lv-(F^2-A)`$ and $`m(x)=\int k(x,y)\,dy`$.
The piecewise formula for $`G(d,p)=\int_0^p(2r+d)F(r)F(r+d)\,dr`$ remains valid for general $`u`$. Indeed, with $`P_d=Cb(u-d)_+^{2-b}/[q(2-b)]`$,

$$
 G(d,p)=
 \begin{cases}
 [p(p+d)]^q/q & p+d\le u,\\
 P_d+C p^q(2p/(2-b)+d/q)& p\le u<p+d,\\
 P_d+C^2[p(p+d)+bu^2/(2-b)+bud/q]& u<p .
 \end{cases}
$$

All subsequent integrals are over $`[0,1]`$.

$$
\begin{aligned}
 W(x,y)&=F(d)\{G(d,1-\max(x,y))-G(d,\min(x,y))\},\\
 T(x)&=F(1-x)G(1-x,x),\quad I=\int T(x)\,dx,\\
 Z(x)&=\int k(x,y)v(y)\,dy,\quad J(x)=\int(y-x)F(d)F(y)\,dy,\\
 U(x)&=\int W(x,y)(v(x)-v(y))\,dy,\\
 H[v]&=\int\left[\tfrac12 C F(x)F(1-x)+T(x)(v(x)-v(1))\right]\,dx\\
 &\quad+\int\left[F(x)J(x)(2v(x)-v(1-x))-v(x)U(x)\right]\,dx .
\end{aligned}
$$

We have $`D=m(x)v-Z-F^2+A`$. Setting $`H=H[z]`$, for $`\epsilon\ge\|D\|_2`$ we obtain

$$
 |H-H[v]|\le \frac{C^3}{q}\left[
 \frac{|D(1)|+\sqrt{M_4}\epsilon}{Aq}
 +\frac{4\epsilon}{\sqrt a}
 +\epsilon(2\sqrt{M_4-A^2}+\epsilon)\right].
 \tag{1}
$$

This follows from the [energy and endpoint residual bounds](../../general_coupling/extremal/README.en.md), §3. We have $`F(x)\le Cx^{-b}`$, $`k\ge1`$ and $`|W|\le(C^3/q)d^{-b}\le(C^3/q)k`$.

### Domain subdivision

Set $`l=1-u,\ h=2u-1`$ with left endpoints $`(a_i)=(0,l,u)`$ and widths $`(w_i)=(l,h,l)`$. Denote $`a_i+w_i t`$ by $`X_i(t)`$. Each width exceeds $`0.33`$. For $`x=X_i(t)`$ use inner variable $`y=X_j(t')`$ with

$$
 t'=t+(1-t)\xi\quad\text{or}\quad t'=t(1-\xi),\qquad 0<\xi<1
$$

For the two outer intervals $`X_2(t')-X_0(t)=u+l(t'-t)`$. All other pairs lie in the same or adjacent intervals, so $`d\le u`$. Neither $`d=u`$ nor $`d=0`$ crosses a region's interior. The branches of $`F(x),F(y)`$, their reflections and $`G`$ are fixed as well. **The three intervals may have unequal lengths.**

The [implementation](clipped.py) uses the region $`t'>t`$ and its simultaneous reflection. Reflection reverses the signs of $`W`$ and $`y-x`$. With $`r=1-t,\ r'=1-t',\ \delta=t'-t`$ the distance table is

$$
 (d_{ij})=
 \begin{pmatrix}
 l\delta & lr+ht' & u+l\delta\\
 ht+lr' & h\delta & hr+lt'\\
 u-l\delta & lt+hr' & l\delta
 \end{pmatrix}.
$$

The lower-left entry can be written $`u-l\delta=h+l(1-\delta)`$. Except at the upper right, the absolute difference between each distance and $`u`$ also admits a linear expression with nonnegative coefficients. This avoids cancellation near endpoints and the diagonal.

### Trial solution

On interval $`i`$ at $`x=X_i(t)`$ use

$$
 v(x)=\mathbf1_{\{i=0\}}x^{-s}/A+p_i(t)
   +\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
   [t^\lambda p_{i,\lambda}(t)+(1-t)^\lambda r_{i,\lambda}(1-t)] .
$$

The first 13 coefficients in each row represent $`p_i`$ of degree at most 12. Four groups of six coefficients follow for $`p_{i,\lambda}`$ of degree at most five, then four analogous groups for $`r_{i,\lambda}`$. All coefficients are in ascending degree. Divide the integer tables for the [center](trial0.json), [equal thirds](trial1.json), [left endpoint](trial2.json) and [right endpoint](trial3.json) by $`10^{16}`$. The absolute coefficient sum in each row is below ten. Take $`v(1)`$ as the left limit. Continuity at subdivision points is unnecessary.

## 3. Bounding quadrature errors

Use the infinite trapezoidal rule from the [previous chapter, §4](../../ratio_next/upper/README.en.md). Set $`t=\sigma(z)=e^z/(1+e^z)`$ and transform $`\xi`$ similarly. Complexify only one variable at a time. Suppose the absolute integral including the derivative on either boundary of the strip $`|\Im z|\le2.4`$ is at most $`M`$, and the real-axis bound before transformation is $`B\min(t,1-t)^{-\gamma}`$. For step $`\eta`$ and truncation $`|k|\eta\le R`$ the error bound is

$$
 \mathcal T(M,\eta)+\mathcal R(B,\gamma,R)
 =\frac{2M}{\exp(2\pi\cdot2.4/\eta)-1}
  +\frac{4B e^{-(1-\gamma)R}}{1-\gamma}.
$$

Here $`R`$ is an integer multiple of the step.

### Bounds in the strip

Fixing one variable makes each power base a function $`c(1-t)+dt`$ of the other, with $`c,d\ge0,\ c+d>0`$. Branch selection removes identically zero pieces. Since $`1/3<\cos(1.2)`$, for $`\tau=\sigma(\Re z)`$ the modulus of the complex base lies between $`1/3`$ times and three times its value at real $`\tau`$, and $`|\sigma'(z)|\le9\tau(1-\tau)`$. These powers are holomorphic in the strip. Right sides of the bounds below use real coordinates corresponding to the real parts.

- We have $`|F(x)|\le2x^{-b}`$, $`|F(x)^2|\le2x^{-s}`$ and $`|k|\le2d^{-s}`$. The nonsingular terms of the trial solution are bounded by $`10\cdot3^{12}`$, so $`|v(x)|\le6\cdot10^6 x^{-s}`$.
- Obtain $`|G|\le40`$ by substituting $`|p|,|p+d|,|d|,|u-d|\le3`$ into the branches of §2. Then $`|W|\le160d^{-b},\ |T|\le80(1-x)^{-b}`$.
- The inner width $`|dy/d\xi|`$ is at most three times its real value in modulus. We have $`\int d^{-s}dy\le4,\ \int d^{-s}y^{-s}dy\le19,\ \int d^{-b}y^{-s}dy\le8`$, with the last two bounds by Cauchy–Schwarz.

Thus before including the factor nine from the logistic derivative, the integrals of absolute values over all inner regions satisfy

$$
 |Z|\le7\cdot10^8,\qquad |J|\le50,\qquad |U|\le4\cdot10^{10}x^{-s}.
$$

For example, use $`3\cdot3\cdot2\cdot2/q`$ for $`J`$ and $`3\cdot160\cdot6\cdot10^6(4x^{-s}+8)`$ for $`U`$. Hence $`10^{12}x^{-s}`$ suffices for the inner boundary integrals and for $`J`$ we may use $`10^{12}`$. This includes the endpoint $`Z(1)`$.

When the outer variable is complex, the inner real integral is holomorphic in the strip. Indeed, for $`\sigma(\Re z)`$ in a compact subset of $`(0,1)`$, each of $`y,d`$ is bounded below by a positive constant times $`\min(\xi,1-\xi)`$. Since $`2s<1`$, we have local uniform integrability.
We have $`|m(x)|\le24`$, and on the first interval

$$
 m(x)-A=x^a/a-C^2 x,\qquad
 m(x)v(x)-F(x)^2=m(x)(v(x)-x^{-s}/A)+(m(x)-A)x^{-s}/A .
$$

we use $`|m(x)-A|\le11x_{\rm real}^a`$ and $`a>s`$. On the other intervals $`x_{\rm real}\ge0.33`$, so throughout the domain $`|D|\le2\cdot10^9`$.

For $`H[v]`$ replace $`v(x)U(x)`$ in the integral by

$$
 v(x)U(x)-I x^{-2s}/A^2\tag{2}
$$

and restore $`I/((1-2s)A^2)`$ afterwards. Boundary integrals for $`D^2`$, the corrected integrand of $`H[v]`$ in (2) and $`T`$ are each at most $`10^{21}`$ including the derivative factor nine. For example, for $`vU`$ use $`9\cdot6\cdot10^6\cdot4\cdot10^{10}/(1-2s)`$ and $`I<3`$. For the other terms use $`\int x^{-\lambda}(1-x)^{-\lambda}dx\le1/(1-2\lambda)`$ with $`\lambda=b,s`$ to bound each by $`10^{14}`$. Inside the strip the outer integrand is likewise bounded by a constant times $`\min(t,1-t)^{-2s}`$. The same integrable bounds apply inside, yielding the required uniform exponential decay after transformation.

### Real-axis tails

On the real axis $`|v|\le11x^{-s}`$ and $`|W|\le2d^{-b}`$. In each inner region set $`\ell=|dy/d\xi|,\ \mu=\min(\xi,1-\xi)`$. Then $`y,d\ge\ell\mu`$ and $`\max(y,d)\ge x/2`$. Thus

$$
 d^{-s}y^{-s}\le2^s x^{-s}(d^{-s}+y^{-s}).
$$

Including the width, $`U`$ is bounded on each region by $`22\ell d^{-s}(x^{-s}+y^{-s})\le110x^{-s}\mu^{-s}`$. The same bound applies to $`Z`$. For $`J`$ we have $`|(y-x)F(d)F(y)|\le2 y^{-s}`$ and need no factor $`x^{-s}`$. Summing over six regions, $`4000x^{-s}\mu^{-s}`$ suffices for each and $`4000\mu^{-s}`$ for $`J`$.

On the real axis set $`w(x)=\int W(x,y)\,dy`$. Then $`w(0)=I`$ and $`|w(x)-I|\le20x^q`$. The argument in the [preceding chapter, §4.3](../../ratio_next/upper/README.en.md) needs only $`|G|\le2`$, $`|G(d,p)-G(d,p')|\le4|p-p'|^q`$ and $`12C/q<20`$. Combining these with

$$
 |v^2-x^{-2s}/A^2|\le120x^{-s},\qquad |w|\le6,\qquad
 \int|W(x,y)v(y)|\,dy\le176
$$

and using $`vU=v^2w-v\int Wv`$ bounds (2) by $`3000x^{-s}`$. From $`|F(x)J(x)|\le2x^{-b}`$ and $`|T(x)|\le2(1-x)^{-b}`$ the remaining three terms of $`H[v]`$ sum to at most $`120\min(x,1-x)^{-3b}`$. Since $`\min(x,1-x)\ge0.33\min(t,1-t)`$ and $`\sum_i w_i=1`$, before the outer transformation we may use $`2\cdot10^4\min(t,1-t)^{-3b}`$, or for $`T`$ alone $`8\min(t,1-t)^{-b}`$.

### Combining errors

The [decision code](certify.py) also checks the following inequalities with Arb.

|Integral|Step $`\eta`$|Maximum index|Upper bound on $`\mathcal T+\mathcal R`$|
|---|---:|---:|---:|
|Inner $`Z,U`$|0.225|400|$`4\cdot10^{-17}x^{-s}`$|
|Inner $`J`$ and endpoint $`Z(1)`$|0.225|400|$`4\cdot10^{-17}`$|
|Outer $`D^2`$|0.135|1000|$`7\cdot10^{-28}`$|
|Outer $`H[v]`$ after correction|0.135|1000|$`2\cdot10^{-13}`$|
|Outer $`I`$|0.135|1000|$`7\cdot10^{-28}`$|

Denote the positive outer quadrature sum by $`S`$. From the previous right-endpoint sum for the exponential,

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]
 \le(2/0.33)^{2s}\left(0.135+1+1/(1-2s)\right)<100 .
$$

Let $`\widehat D`$ denote the residual after inner quadrature. Then

$$
 \epsilon=\sqrt{\left(\sqrt{S[\widehat D^2]}+4\cdot10^{-16}\right)^2+7\cdot10^{-28}},
 \quad |D(1)|\le|\widehat D(1)|+4\cdot10^{-17}
$$

allows us to apply (1). In $`H[v]`$ replacing $`U,J`$ by inner quadrature introduces total error at most $`4\cdot10^{-17}\cdot100(11+1.1\cdot33)`$. For the $`J`$ term use $`x^{-b}(1-x)^{-s}\le(x^{-2s}+(1-x)^{-2s})/2`$. Replacing $`I`$ by $`S[T]`$ introduces additional error at most $`7\cdot10^{-28}\cdot113`$. Widen the 188-bit Arb ball for the quadrature value on both sides by $`4\cdot10^{-13}`$, including the outer error, plus the bound from (1).

## 4. Transfer to the finite lattice

We have $`F(x)\le1.1x^{-b}`$, $`1\le F`$, $`A<2`$ and $`b<0.23`$. Also $`F`$ is nonincreasing, $`xF(x)`$ is nondecreasing and
for $`0\le y<x\le1`$ we have $`xF(x)-yF(y)\le(x-y)F(x)\le1.1(x-y)^{1-b}`$.
Thus the [lattice comparison](../../general_coupling/finite_negative.en.md), §§1–2, and the [bound with the exact convergence exponent](../../ratio_threshold/upper/README.en.md), §3.3, apply.

$$
 |H_m-H|\le427704\, m^{-(1/2-2b)}<1.8\cdot10^{-13}
 \quad(m=2^{1500}).
$$

These hypotheses hold uniformly as $`u`$ varies in the interval of §1 without differentiability at the breakpoint. This certifies the signs in §1. To recover them for larger $`m`$, reconstruct $`f_u(j)=\min(j,um)^{-b}`$ for each size. The chosen $`m`$ suffices for the proof. The smallest counterexample size remains unknown.

## 5. Reproduction and numerical exploration

Use Python and python-flint 0.9.0 from the repository root. Read the trial functions directly from the supplied integer tables.

~~~sh
python -B generalN/ratio_break/upper/certify.py
python -B generalN/ratio_break/upper/certify.py --reference
python -B generalN/ratio_break/upper/certify.py --left
python -B generalN/ratio_break/upper/certify.py --right
~~~

[Candidate generation](choose.py) uses NumPy least squares. We regenerated all four integer tables and confirmed agreement with the supplied data. Least-squares rounding may vary by environment, so verification uses the supplied tables. The [exploration code](explore.py) integrates both triangles directly and uses the vertex of a parabola through the three points $`u=0.6661,0.6662,0.6663`$ to estimate $`u\simeq0.666197305`$. The proof fixes the nearby rational $`0.6661973`$. The last digits of the [exploratory table](sample.csv) include quadrature and least-squares errors and play no part in rigorous decisions.

~~~sh
python -B generalN/ratio_break/upper/explore.py
~~~

A [separate implementation](compare.py) sums the two inner orientations separately and evaluates $`G`$ by differences of antiderivative values on intervals. For each $`u`$ we compared 99 small quadrature sums with the symmetry-based calculation. This checks the distance table, weights and signs. The rigorous conclusion uses the quadrature error bounds above.

~~~sh
python -B generalN/ratio_break/upper/compare.py
python -B generalN/ratio_break/upper/compare.py --reference
python -B generalN/ratio_break/upper/compare.py --left
python -B generalN/ratio_break/upper/compare.py --right
~~~
