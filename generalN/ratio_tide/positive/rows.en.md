# Continuous triangular integrals and suffix-sum margins

**English** · [日本語](rows.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`b=229/1000`$, $`s=2b`$, $`t=1-b`$ and $`a=1-s`$. Assume the positive amplitude $`F`$ is nonincreasing, $`F(1)=1`$, and $`Z(x)=x^s F(x)^2`$ is nondecreasing. Write $`k=F^2`$, $`\delta=1/1024`$, $`T_0=1/4`$ and $`Y=17/32`$. The two tail integrals considered here are

$$
\begin{aligned}
 N_0(z)&=\int_z^1 F(x)\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy\,dx,\\
 D_0(z)&=\int_z^1 k(x)\,dx.
\end{aligned}
$$

The integrals of $`k`$ and $`F`$ converge by $`k(x)\le x^{-s}`$. We compare $`N_0`$ and $`D_0`$, in particular **retaining a lower bound on their difference for each starting point**. Both $`N_0,D_0`$ are continuous functions of the starting point.

## 1. Coefficients and corrections

Assume $`0.6\le\ell_0\le Z(\delta)`$, $`Z(Y)\le u_2\le1`$ and $`Z(T_0)\le u_3\le u_2`$. On the long-distance side choose a lower bound $`w_0`$ satisfying $`w_0(x)\le\max(1,Z(Y)x^{-s})`$. Use the following corrections and coefficients.

$$
\begin{aligned}
 \gamma&=8/25,\qquad d_0=\int_Y^1(k-w_0),\\
 \phi(x)&=0.7(x-5/32)_+\mathbf1_{x<Y},\qquad
 \Psi=\int_{5/32}^Y\phi(x)(u_2 x^{-s}-k(x))\,dx,\\
 c_\triangle&=\bar c+\gamma d_0-\Psi.
\end{aligned}
$$

Write each row of the [table](coefficients.csv) as $`(1000u,1000\ell,10^6 C)`$ and select rows satisfying $`\ell\le\ell_0,\ u\ge u_2`$.

$$
 \theta=\max(0,0.021-0.105(u-\ell)),\qquad
 C'=C-\theta(u-u_3).
$$

For $`\bar c`$ we may use any multiple of one thousandth at least as large as $`C'`$. Rounding the minimum $`C'`$ up to the next thousandth allows us to use all rows with $`C'\le\bar c`$. Checking $`\int \phi(x)x^{-s}\,dx<0.091`$ from the primitive gives

$$
 c_\triangle
 \ge \bar c-0.091(u_2-\ell_0)
 \ge C-(\theta+0.091)(u-\ell)
 \ge 0.52 .
$$

We check the last inequality for all 286 rows. The next section gives a lower bound for the difference $`c_\triangle D_0(z)-N_0(z)`$ on $`\delta\le z\le 3/4`$. Use this bound only when the row coefficient can be taken at least as large as $`c_\triangle`$. When lowering the coefficient using a reference constant, use only the range proved separately for that constant.

## 2. Refining the lower endpoint at short distances

Repeat the comparisons of §§2–5 of [row integrals and prefix sums](../../ratio_crest/row/README.en.md) and §3 of [using the breakpoint position](../../ratio_peak/positive/README.en.md) at $`b=0.229`$. We give the necessary formulas.

$$
 U(x)=\min(x^{-s},u\min(x,Y)^{-s}),\qquad
 L_\pm(x)=\max(1,\xi_\pm x^{-s}),\qquad
 (\xi_-,\xi_+)=(\ell,u).
$$

We have $`F\le\sqrt U`$, and for $`x\ge\delta`$ we have $`k\ge L_-`$. For a product of three factors, use the arithmetic mean of the ratios $`q=k/U`$ raised to the power $`3/2`$ as an upper bound. For $`x<\delta`$ raise the ratio to $`1`$. Elsewhere use the secant of $`q^{3/2}`$, taking the following coefficient of $`1-q`$ for each argument.

$$
 \lambda=\tfrac13\left(\sqrt{q_0}+(1+\sqrt{q_0})^{-1}\right),
 \qquad q_0=\begin{cases}\ell/u&x<Y,\\ \max(1/U,\ell)&x\ge Y\end{cases}
$$

Use the table value $`\ell`$ at this stage. Even when varying $`\ell_0`$ later, leave $`\lambda`$ and $`L_-`$ unchanged. For the long-distance correction use $`\Delta`$ from §3 of the same report. This suffices because $`d_0\ge\Delta`$ and $`\Psi`$ is at most the correction based on $`u`$ in that report.

Let $`M^+`$ be an upper bound on $`D_0(z)`$ and $`P_z`$ the signed coefficient from §4 of the same report. Denote by $`J_z`$ the sum of the long-distance upper bound and the integral of $`G-CU`$. This part is independent of $`\ell_0`$. The intermediate-distance term is

$$
 \int_\delta^Y P_z(x)(u-Z(x))\,dx+\theta(u-u_3)D_0(z).
$$

Let $`A`$ be the maximum of $`\int_\delta^v P_z`$ over $`\delta\le v\le Y`$, and $`A_T`$ the maximum restricted to $`T_0\le v\le Y`$. The superlevel sets of $`u-Z`$ are intervals starting at the left. Up to height $`u-u_3`$ from the bottom they contain $`T_0`$. By the assumption on $`\ell_0`$ the remaining height is at most $`u_3-\ell_0`$. Thus using $`A\ge0`$ gives the following upper bound on the expression above.

$$
 (u-u_3)(A_T+\theta M^+)+(u_3-\ell_0)A
 \le (u-\ell_0)\{A+(A_T-A+\theta M^+)_+\}.
$$

Denote this right-hand side by $`H_z(\ell_0)`$. Then $`J_z+H_z(\ell_0)`$ is affine in $`\ell_0`$. Consequently,

$$
 c_\triangle D_0(z)-N_0(z)
 \ge -J_z-H_z(\ell_0)+(\bar c-C')(1-z).
 \tag{1}
$$

The last term is the margin from $`k\ge1`$. When reducing the height, retain the secant and the long-distance integral constructed at the original larger height.

## 3. Two stored lower bounds

Use $`n_g=4096`$ subdivisions and scale $`S=10^6`$. At each node $`z=j/n_g`$ for $`4\le j\le3072`$, the [main check](triangle.py) computes lower bounds on $`-J_z-H_z(\ell_0)`$ at $`\ell_0=\ell`$ and $`\ell_0=u`$, multiplies by $`S`$ and rounds down. The latter expression is simply $`-J_z`$. The two endpoint values evaluate the affine expression. No actual profile need realize the endpoint values.

- For the triangular double integral use the [cellwise estimate](../../ratio_surf/positive/triangle.en.md), §3. Since $`(x+2y)\sqrt{U(x+y)}`$ is nondecreasing in each variable, its value at the upper right of a rectangle is an upper bound. The remaining factor $`\sqrt{U(x)}`$ is nonincreasing, so the whole-cell bound also applies to the average on the right portion of the cell containing the starting point.
- Divide the range of starting points into 34 intervals. Within each interval use common rounding for the slopes, denominators and long-distance correction. Bound $`A,A_T`$ above using [signed prefix sums](../../ratio_crest/row/README.en.md), §5. At shared endpoints take the smaller of the two computed lower bounds.
- Fix the cells containing the starting point $`z`$ and the right endpoint $`v`$ of a superlevel set. If they coincide, split into triangles according to $`z\le v`$ and $`v\le z`$. The upper bound obtained by integrating cell constants is affine in each region and $`T_0`$ is a grid point. Thus lower bounds at grid vertices extend to the entire cell. Interpolate in $`\ell_0`$ after applying (1) at each vertex.

The array `nodes` in the [stored table](suffix.npz) has shape $`(286,2,3069)`$ and signed 32-bit integer entries. The first axis follows row order in `coefficients.csv`, the second indexes the two heights above and the third indexes $`j=4,\ldots,3072`$. Write the node values as $`e_j^-,e_j^+`$. The arguments of `triangle.at_grid(l0,u2,u3,cb)` are **integers equal to 1000 times** $`(\ell_0,u_2,u_3,\bar c)`$. At each node use

$$
 e_j=e_j^-+
 \left\lfloor\frac{(\ell_0-\ell)(e_j^+-e_j^-)}{u-\ell}\right\rfloor
 +\left\lfloor S(\bar c-C')(1-j/n_g)\right\rfloor
$$

For each row take $`\min(e_j,e_{j+1})`$ as the lower bound on cell $`[j,j+1]/n_g`$. Take the maximum over usable rows **only after this operation**. The function `triangle.at_delta` returns only the lower bound at the left endpoint $`j=4`$.

## 4. Guarantees at both ends and all starting points

For $`z\le\delta`$ we have $`F(z)\ge F(\delta)\ge\sqrt{0.6}\,1024^b>3`$. By $`F(y)F(x+y)\le [y(x+y)]^{-b}`$ and the derivative of $`[y(x+y)]^t/t`$, the inner integral is at most $`(1-x)^t/t\le1/t`$. Hence

$$
 c_\triangle D_0(z)-N_0(z)
 \ge e_4/S+\int_z^\delta(c_\triangle k(x)-F(x)/t)\,dx
 \ge e_4/S .
$$

For the first four cells `at_grid` returns zero so this integral can be used separately. For $`z\ge3/4`$ we have $`(1-z)^t/t<1/2`$ and $`k\ge1`$, giving

$$
 c_\triangle D_0(z)-N_0(z)\ge
 (1-z)\left(0.52-\frac{(1/4)^t}{t(1+t)}\right)\ge 0.26(1-z).
$$

In the middle range we also check the earlier bound
$`E(z)=\min(0.19(z-0.065)_+,0.065,0.24(1-z))`$
At each node, use the coordinate of the right neighbor for the first component of $`E`$ and the left neighbor for the third. This gives an upper bound valid throughout the cell, including the kink. The function `at_grid` takes the larger of this cell lower bound from $`E`$ and the lower bound computed separately for each cell. The output covers all 4096 cells in units of $`10^{-6}`$.

For example, when $`\ell_0=0.825`$, $`u_2=u_3=0.830`$ and $`\bar c=0.558`$, the difference is at least $`0.023359`$ at $`\delta`$, at least $`0.039447`$ on cell $`[820,821]/4096`$ and at least $`0.089784`$ on cell $`[2048,2049]/4096`$.

## 5. Reference constants for rows without corrections

Here we assume no lower limit on $`Z(\delta)`$. For each [upper endpoint](rowref.py) satisfying $`Z(Y)\le u`$ we prove $`N_0(z)\le c_{\rm ref} D_0(z)`$ directly. Apply the [weighted sum of squares](../../ratio_next/row/README.en.md) to a continuous integral. Set $`K=8192`$, take $`p_0`$ from $`950,1000,1025`$ and define $`v(x)=\min(x,p_0/K)^b`$.

$$
 R(x,y)=
 \begin{cases}
 \max(2(x+2y)/(3(x+y)),v(y)/v(x)),& y<x,\\
 \min(3(x+y)/(2(2x+y)),v(y)/v(x)),& y\ge x.
 \end{cases}
$$

The function $`R`$ is nonincreasing in $`x`$ and nondecreasing in $`y`$, with $`R(x,y)R(y,x)=1`$ and $`R(0,y)=3/2`$. Write $`h=\sqrt Z`$. For $`x,y\ge z`$, interchanging variables allows us to use

$$
 3(x+y)h(x)h(y)
 \le \tfrac32(x+y)\{R(x,y)h(x)^2+R(y,x)h(y)^2\}
$$

For $`y<z\le x`$, the inequality $`h(y)\le h(x)`$ and the lower bound on $`R`$ give $`(x+2y)h(x)h(y)\le \frac32(x+y)R(x,y)h(x)^2`$. For the factor at $`w=x+y`$, monotonicity of $`F`$ and $`h`$ gives

$$
 w^t h(w)\le B_u(w)=\min(w^t,\sqrt u\max(w^t,w/Y^b)).
$$

Consequently,

$$
 N_0(z)\le\int_z^1 k(x)T(x)dx,\qquad
 T(x)=\tfrac32 x^b\int_0^{1-x} y^{-b}R(x,y)B_u(x+y)\,dy.
$$

Since $`k(x)=Z(x)x^{-s}`$ with $`Z`$ nonnegative and nondecreasing, it suffices to prove $`\int_e^1 x^{-s}(T(x)-c_{\rm ref})dx\le0`$ for every starting point $`e`$. Indeed, each superlevel set of $`Z`$ intersects $`[z,1]`$ in a terminal interval.

Suppose $`x`$ belongs to cell $`[(i-1)/K,i/K]`$. Cover the inner variable $`y`$ by the cells $`j=1,\ldots,K-i+1`$. Bound $`R`$ above at $`((i-1)/K,j/K)`$ and $`B_u`$ at $`\min(1,(i+j)/K)`$, and integrate the weight $`y^{-b}`$ over the full cell. Bound $`x^b`$ above at the right endpoint. This gives a cellwise constant upper bound $`\widehat T_i`$ on $`T`$.

Either branch gives an upper bound for $`B_u`$. For each $`i`$ store prefix sums over $`j`$ for both branches. Choose a switch position for each upper endpoint and combine the sums. Integrate $`x^{-s}`$ using the primitive $`x^{1-s}/(1-s)`$. The product of a cell constant and $`x^{-s}`$ has a fixed sign on each cell, so only nodes need to be compared as starting points. Use cell mass upper bounds in the numerator and lower bounds in the denominator to bound the weighted mean of $`\widehat T`$ over each suffix from above. Check every starting point for each $`p_0`$ before choosing one value per upper endpoint.

We checked the 252 cases $`1000u=749,\ldots,1000`$. Within each interval where the reference constant rounded up to a thousandth was unchanged, we listed only the largest upper endpoint. This left 42 rows. The reference constants covering $`u=0.800,0.830,0.900,1`$ are $`0.574,0.581,0.592,0.600`$ respectively.

## 6. Integer ranges and verification

- For the reference constants use scale $`D=10^9`$. Verify the floors of $`x^b`$ at the endpoints by arbitrary-precision integers and use $`x^t=x/x^b`$ and $`x^{1-s}=x/(x^b)^2`$ to bound each cell mass above and below. The sums of mass upper bounds multiplied by the denominators $`t,1-s`$ are each below $`1.001D`$. The multiplier for $`R`$ is at most $`1.5D`$, the sum of weighted masses is below $`1.6D`$ and the distance factor is at most $`1.2D`$, so the distance prefix sum is below $`1.92D^2`$. In the suffix sum the multiplier for $`\widehat T_i`$ is below $`4D`$, giving the bound $`4.004D^2<2^{63}`$. Round square roots upward using integer square roots.
- For the triangle table use the estimates of §3 of [integer ranges at exponent 0.230](../../ratio_crest/caprow/README.en.md) and the [additional terms in the previous chapter](../../ratio_peak/positive/README.en.md). We have $`4096^s<46`$ and the amplitude scale is $`50000`$. For joining signed prefix sums use $`3\cdot2176\cdot46\cdot20 S^2<2^{63}`$. Bound the maximum before multiplication by the height by $`4n_g S^2`$ and the additional part by $`21000\cdot 2S n_g`$. Even after multiplying by $`1000(u-\ell)\le400`$ the result stays in range. All stored values lie in $`[0,S)`$. For interpolation promote to signed 64-bit integers. Products of differences in thousandths are at most $`10^3 S`$, and products for the rounding margin are at most $`10^9 n_g`$.
- A [separate calculation](check_triangle.py) verifies endpoint powers by integer comparison and primitives by bisection. It computes values without convolution on 1,228 cells selected for 49 upper endpoints and checks 41,752 sets of slopes. For all 286 rows it also checks 887,172 suffix sums including both ends of each interval by a backward recurrence in arbitrary-precision integers and verifies 1,774,344 stored lower bounds at the two heights. The table and slope arrays are shared with the main check.

Run from the repository root with Python and NumPy.

~~~sh
python -B generalN/ratio_tide/positive/rowref.py
python -B generalN/ratio_tide/positive/triangle.py
python -B generalN/ratio_tide/positive/check_triangle.py
~~~

[Verification log](rows.txt). Only when regenerating the table, update the coefficients with `triangle.py --generate` and then the stored node table with `triangle.py --record`. Routine verification recomputes every node and checks agreement with the stored table.
