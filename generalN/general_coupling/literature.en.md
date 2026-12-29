# Prior work on general couplings and its scope

**English** · [日本語](literature.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

## 1. Scope of the search

The search covered public information on English-language papers and monographs, author manuscripts and arXiv. Terms included weighted graph Laplacian, inverse-positive matrix, Robinson similarity, Toeplitz, Hausdorff moment sequence, total positivity, regular variation and nonlocal graph limit. Further queries covered long-range coupling, transport, interference and sign changes. The review did not examine every chapter of each monograph or exhaust citation databases behind paywalls. We distinguish the underlying methods from claims about the sign of this particular finite sum.

## 2. Directly applicable results

### Matrix analysis, graph Laplacians and discrete inequalities

For weights $`w_{ij}=f(|i-j|)^2`$ the identity $`x^TLx=\sum_{i<j}w_{ij}(x_i-x_j)^2`$ and positive definiteness on the mean-zero subspace under connectivity are standard. D. A. Spielman discusses weighted quadratic forms in [Spectral and Algebraic Graph Theory, chapter 3](https://cs-www.cs.yale.edu/homes/spielman/sagt/sagt.pdf#page=53). Here $`w_{ij}\ge w_{\min}>0`$ immediately implies $`L\ge n w_{\min}I`$ on the mean-zero subspace. This ensures existence and stability of the solution. The sign of $`c_N`$ still depends on triangle weights of both signs.

A strictly row-diagonally dominant difference system with positive diagonal and nonpositive off-diagonal entries has a nonnegative inverse. N. J. Higham discusses nonsingular M-matrices and the sign of their inverses in [What Is an M-Matrix?](https://nhigham.com/2021/03/16/what-is-an-m-matrix/). The [adjacent-difference formula](experiments/README.en.md) here has positive row sums, so assuming a negative minimum component directly proves the comparison principle by contradiction. The constant zero mode of the original $`L`$ prevents direct inversion.

### Toeplitz structure and nonlocal operators

For nonincreasing $`f`$, filling the diagonal of $`f(|i-j|)^2`$ with a sufficiently large value gives a Toeplitz matrix and a Robinson similarity, whose entries decrease away from the diagonal. M. Laurent and M. Seminaroti prove permutation optimality with assumptions including a corresponding dissimilarity matrix in their [study of quadratic assignment with Robinson and Toeplitz structure](https://arxiv.org/abs/1407.2801). Here the diagonal degrees of $`L`$ vary with the boundary, so it is generally not Toeplitz. In addition $`u,v`$ itself depends on $`f`$. Permutation results for fixed matrices do not identify a power law as the worst decay profile.

G. S. Medvedev's [The nonlinear heat equation on dense graphs and graph limits](https://arxiv.org/abs/1302.5804) passes from dynamics on weighted graphs to a nonlocal continuum equation. Both approaches compare operators by embedding into step functions. Here we require the inverse of a stationary equation after removing the constant mode, and estimates involving forcing concentrated at an endpoint. Convergence of the dynamics alone does not determine the errors or signs of these terms.

### Complete monotonicity and regular variation

By the Hausdorff moment criterion, discrete complete monotonicity of $`(f_{j+1})_{j\ge0}`$ corresponds to a moment representation by a nonnegative measure on $`[0,1]`$. See the introduction to J.-G. Liu and R. L. Pego, [On generating functions of Hausdorff moment sequences](https://arxiv.org/abs/1401.8052). The implication needed here follows by taking differences of $`f_j=\int t^{j-1}\,d\mu(t)`$. The product measure and the map $`(s,t)\mapsto st`$ give a similar representation for the squared transition rates. The solutions corresponding to $`L^{-1}`$ and the triangle terms depend nonlinearly on the mixture.

For regular variation we consulted Bingham, Goldie and Teugels, [Regular Variation, chapter 1](https://www.cambridge.org/core/books/abs/regular-variation/karamata-theory/3AE606B1554DD31F5211C1FFE0F0B3C7), and Hammond and Omey, [Regular Variation and Raabe](https://arxiv.org/abs/1808.01898), which focuses on sequence ratios. Altering finitely many terms leaves $`f_{\lfloor\lambda r\rfloor}/f_r\to\lambda^{-\alpha}`$ unchanged. A telescoping product of the ratio constraints gives $`(i/j)^b\le f_j/f_i\le1`$ for all $`i<j`$. Thus regular variation also implies $`0\le\alpha\le b`$ under these constraints. The converse generally fails. A separate assumption must restrict abrupt changes at finite distances. The [counterexample](experiments/README.en.md) gives a strictly negative value even at index zero.

## 3. Pitfalls of total positivity and exact counterexamples

Here total positivity means strict positivity of every finite square minor with indices in increasing order. We use total positivity of generalized Vandermonde matrices as in Belton, Guillot, Khare and Putinar, [Totally positive kernels, Pólya frequency functions, and their transforms, Example 2.3](https://arxiv.org/pdf/2006.16213#page=7). We give separate counterexamples for two types of arrays.

**Toeplitz array.** Set $`f_r=2^{1-r^2}`$ and insert $`f_0=2`$ in the array only. For increasing $`i,j`$,

$$
 f_{|i-j|}=2\,2^{-i^2} (2^{2i})^j 2^{-j^2}
$$

is a generalized Vandermonde matrix with positive row and column factors. Thus it is totally positive, as is its entrywise square by the same argument. Yet $`c_7\approx -0.15958067<0`$. The inserted diagonal does not enter the finite sum. We make no claim of total positivity for the zero-diagonal matrix or the Laplacian.

**Hankel array.** For $`f_r=r^{-4}`$,

$$
 f_{i+j+1}=\int_0^1 t^{i+j}\frac{(-\log t)^3}{6}\,dt,\qquad i,j\ge0.
$$

Expanding a product of determinants and integrating gives every minor of order $`k`$
as the integral of $`\det(t_\ell^{i_a})_{a,\ell}\det(t_\ell^{j_a})_{a,\ell}`$ over $`0<t_1<\cdots<t_k<1`$ with the product measure above. Each term occurs $`k!`$ times on the full cube, canceling this factor on the ordered region. Both determinants and the measure density are positive, giving strict total positivity. Yet $`c_6\approx-0.00143159<0`$.

The [rational verification record](experiments/total_positivity.csv) gives the signs of the displayed numbers. To reproduce them, run the following from the repository root.

~~~sh
python -B generalN/general_coupling/experiments/total_positivity.py
~~~

These examples disprove sufficiency of total positivity of either array alone. They use different $`f`$. Neither example refutes the local ratio hypothesis for small $`b`$.

## 4. Problem-specific arguments and novelty

The quadratic forms, M-matrices, moment representations and signs of generalized Vandermonde determinants are established results. Reduction to a cubic, the admissible interval for a monotone prefix, the coefficient checks for $`N\le5`$, the smallest counterexample $`N=6`$ and the two array counterexamples require calculations specific to $`c_N[f]`$. The sources examined did not yield these conclusions for the same finite sum, boundary conditions and order of limits. Priority and exhaustive novelty remain unverified.
