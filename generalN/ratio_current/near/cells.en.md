# Interval checks for cross terms and residuals

**English** · [日本語](cells.md) · [Appendix index](../../../APPENDICES.md)

[Comparison theorem](README.en.md) · [Rows for step functions](rows.cpp) · [Integer row table](rows.txt.gz) · [Interval verifier](verify.py) · [Results](results.txt)

## 1. Two residuals for each step function

Set $`N=2048,\ \Delta=1/N,\ B_i=[i/N,(i+1)/N]`$. In this appendix $i,j$ are cell indices and $r$ is the cut coordinate. Let $`h_r(x)=\mathbf1_{x>r}`$. We reuse the [initial data and row calculation](../../ratio_reef/comparison/cells.en.md) and save the two rows separately before forming $`1.84D_r-R_r`$ from $`D_r,R_r`$. The 112 cut intervals cover $[2/N,(N-3)/N]$. Each enclosure holds over the whole interval, eliminating any error from choosing a representative point. The integer table stores the two integer endpoints of the interval, the lower and upper bounds of $`c_r,d_r`$ on it, and the lower and upper bounds of $`D_r,R_r`$ in each row. Only the first and last rows also include ranges for the coefficients of $X,X^2$. Except for the cut coordinates, we scale all entries by $10^8$ and round outwards to integers.

Use $`X=x^{-b_0}`$ in the first cell and $`X=(1-x)^{-b_0}`$ in the last, with $`b_0=.22963485289499074`$. Set $`M_j=N^{jb_0}/(1-jb_0)`$. On either endpoint cell the mean of $X^j$ is $`M_j`$. We handle errors in the trial functions and in the exponent of the singular term as in [§1 of the preceding calculation](../../ratio_reef/comparison/cells.en.md). For $`\|z-v\|_2\le2\cdot10^{-9},\ \|\lambda-l\|_2\le4\cdot10^{-7}`$ we have the operator bounds

$$
 \|\mathcal L_{h_r}\|\le2.2,\qquad \|U_{h_r}\|\le1.5\cdot.715\cdot2.2.
$$

We therefore increase the norm bound for $`D_r`$ by $10^{-7}$ and the norm bound for $`R_r`$ by $`2\cdot10^{-6}`$. We widen both ends of the intervals for $`c_r,d_r`$ by $10^{-6}$. These allowances also cover the error from the exponent difference. We widen $`K_{r,t}`$ by the norm error in $`R_r`$ times $`\|w_t\|_2`$.

## 2. Trial responses and their images under the operators

The trial response $`w_r`$ consists of a constant $`w_i`$ on each cell plus $`q(X^2-M_2)`$ on the first cell only. The initial values come from a numerical solution of a linear system based on cell averages and a ratio of singular coefficients. The proof assumes no accuracy for either estimate. We round the constants and $q$ to a grid of spacing $2^{-24}$ and then subtract the mean from the constants. The check $`|w_i|<128`$ ensures that the sum of the rounded values, the individual centered values and their sum all have exact binary representations. We check that the mean is zero.

For a kernel $K$, enclose $`\int_{B_j}K(x,y)dy`$ by $`K_{ij}\pm E_{ij}`$ uniformly for every $`x\in B_i`$. The Laplacian applied to the cell constants lies in the interval

$$
 \sum_j K_{ij}(w_i-w_j)
 \ \pm\ \sqrt{\left(\sum_j E_{ij}\right)\left(\sum_j E_{ij}(w_i-w_j)^2\right)}.
$$

The diagonal error $`E_{ii}`$ can be set to zero.

* For $`\mathcal L`$, use $`K(x,y)=P_*(|x-y|)`$. Let the absolute difference between the indices of $`B_i,B_j`$ be $d$. The lower bound for the cell integral is $`\int_{B_d}P_*`$. For $`d\ge1`$ the upper bound is $`\int_{B_{d-1}}P_*`$, and for $d=0$ it is $`2\int_{B_0}P_*`$. The full row sum on the first cell lies in $`[A,A+\int_{B_0}P_*]`$. This follows because the kernel is nonincreasing in distance and the row sum is nondecreasing up to the midpoint.
* For $U$, use the [antiderivative in §2 of the preceding calculation](../../ratio_reef/comparison/cells.en.md). When $`i\le j`$, the ratio $`W/F_*`$ equals $`G(|x-y|,1-y)-G(|x-y|,x)`$. Bound it using monotonicity in each argument and the distance range $`[(d-1)_+/N,(d+1)/N]`$. The cell mean of $`F_*(|x-y|)`$ is at least its value at the maximum distance. For $d>1$ the mean is at most its value at the minimum distance. Otherwise the upper bound is $`2N\int_{B_0}F_*`$. The interval product of the two enclosures then bounds the cell mean of $W$. Sum these bounds for the full row sum on the first cell.

For the singular part, separate the full row sum on the first cell multiplied by $`q(X^2-M_2)`$ from the convolution that is subtracted. After factoring out $`|q|`$, for $`x\in B_0\cup B_1`$ the Cauchy–Schwarz inequality gives the following absolute bounds for the two convolutions, respectively.

$$
 \sqrt{9(M_4-M_2^2)/N},\qquad
 \frac{\sqrt{2(N\int_{B_0}P_*)(M_4-M_2^2)}}{(1-\beta)N}
$$

The integral $`\int_{B_0}P_*(|x-y|)^2dy`$ attains its maximum at the midpoint of the first cell, with value $`2u^{4\beta}(2N)^{-1+4\beta}/(1-4\beta)<8.59`$. The second bound uses $`|W|\le F_*(|x-y|)/(1-\beta)`$. For all other cells, multiply the width of the kernel range over $`y\in B_0`$ by $`M_2/N`$. Indeed, $`X^2-M_2`$ has mean zero and the integral of its positive part is at most $`M_2/N`$. For $U$ we have a pointwise kernel enclosure in this region.

## 3. Norms and inner products

Including the error terms, the expressions on an endpoint cell take the form $a+bX+cX^2$. Their coefficients may vary within the cell. Square the polynomial, then multiply the coefficient of each power by the corresponding moment $`M_j`$. Each monomial is nonnegative, so enclosing its coefficient by an interval allows the coefficient to vary. This gives upper bounds for $`\|D_r-\mathcal L w_r\|_2,\ \|R_r-2Uw_r\|_2`$. For the energy norm use

$$
 \|w_r\|_{\mathcal L}\le
 \sqrt{\|w_r\|_2(\|D_r\|_2+\epsilon_r)}
$$

For $`\langle R_r-Uw_r,w_t\rangle`$ use the same integration by monomials, treating the interval multiplying $`X^2-M_2`$ in two parts.

## 4. Positive mass of the three-factor terms

We compute the quantity defined in [§2 of the comparison theorem](README.en.md), $`C_r^+`$. If $[a/N,j/N]$ is not contained in $[.5,1664/N]$, use the global upper bound $2.691$. Otherwise the contribution of $B$ is at most

$$
 (j/N-.5)F_*(1-j/N)F_*(.5)
$$

The part of $W$ contributing positively to $H$ is, by the [estimate for negative rows](../../ratio_swell/stationary/prefix.en.md), at most $`1.18\int xZ(x)^2dx`$. For the first cell use $`x\le1/N`$ and $`\int Z^2\le3.24`$. Elsewhere use the positive part of the upper endpoint of $v-v(1)$. The effect of the $L^2$ error $`2\cdot10^{-9}+10^{-8}`$ is less than $10^{-6}$ by applying Cauchy–Schwarz to the difference of squares.

The contribution of $T,E$ is at most the integral over $w=d+v<1$ and $`\max(d,v)\le j/N,\ w\ge a/N`$ of

$$
 F_*(d)F_*(v)F_*(w)
 \big[(2v+d)Z(1-d)+d(2Z(v)+Z(1-w))\big]
$$

Here $v$ denotes a coordinate. The effect of replacing $Z$ by the positive part of the trial value is bounded by $`(1.45+3\cdot1.05)\cdot1.2\cdot10^{-8}<10^{-6}`$. Group four cells at a time and take upper bounds on the resulting $512^2$ boxes. If $d$ or $v$ lies in the first group of cells, use upper bounds for the corresponding averages of $`F_*`$ or $`F_*Z`$. In the first cell of $`F_*Z`$, replacing the amplitude by $`u^\beta X`$ is covered by adding $10^{-6}$. This allowance suffices even after multiplying the exponent error above by $`N\|Z\|_2`$.

Whenever $1-w$ can lie in the first group of cells, check that both $d,v$ lie outside that group and integrate $Z(1-w)$ first along one coordinate. The sum of the upper bounds for the averages over the first two groups bounds this average. Elsewhere, when $1-w$ spans two groups, we check that the trial upper bounds on $Z$ form a nonincreasing sequence after the first group. We then use the upper bound from the group with the smaller arguments.

## 5. Numerical environment and reproduction

Generate the [initial data](../../ratio_reef/comparison/meshprep.py) using Arb at 140-bit precision. The C++ row calculation uses IEEE 754 binary64 with rounding to nearest, as in [§4 of the preceding calculation](../../ratio_reef/comparison/cells.en.md). The Python code also uses binary64 and widens the result of each elementary operation by $`10^{-14}|x|+10^{-250}`$ on each side. For the upper endpoint of a square root, the code verifies the inequality after squaring. For sums and matrix products, widen by the sum of absolute values multiplied by $10^{-10}$ plus $10^{-240}$. Dot products have length at most 2048 and sums have length at most $2^{18}$. These allowances exceed the standard double-precision bound $n2^{-53}/(1-n2^{-53})$ applied to the absolute sum, including rounding in the computation of that sum itself. Multiply nonnegative cumulative sums for left-endpoint quadrature by $1-10^{-10}$ to round them down. When combining decimal constants in the formulas, supplement interval arithmetic with margins in the expressions for $`\eta_i,A_i`$ of $10^{-6}$ and in each loss in (3) of $10^{-8}$.

Run from the repository root with Python, NumPy and `python-flint`. By default the verifier reads the stored row table, rebuilds the trial responses on each run and performs the interval checks.

~~~sh
python -B generalN/ratio_current/near/verify.py
~~~

To regenerate the row table as well, compile [rows.cpp](rows.cpp) using C++17 and ordinary double precision. Pass the executable path as an extra argument. Disable optimizations that reassociate arithmetic operations.

~~~sh
g++ -std=c++17 -O2 -ffp-contract=off generalN/ratio_current/near/rows.cpp -o rows
python -B generalN/ratio_current/near/verify.py ./rows
~~~

The archived row table was generated with MSVC using `/O2 /fp:precise /std:c++17`.
