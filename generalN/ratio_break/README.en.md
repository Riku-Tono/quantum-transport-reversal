# Positivity at every size and the location of the breakpoint

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

> This chapter records the bounds available at the time. See the [subsequent bounds and open questions](../ratio_wave/README.en.md).

**At $`b=0.224`$ positivity holds for every $`N\ge3`$. Moving the breakpoint away from $`2/3`$ can lower the threshold.** We improve both ends of the [previous enclosure](../ratio_next/README.en.md), $`0.223\le b_{\rm sup}<0.22963486`$.

$$
 \boxed{\frac{37}{165}=0.22424242\ldots\ \le\ b_{\rm sup}\ <\ 0.2296348528951 .}
$$

The remaining interval has width about $`0.00539243`$, a reduction of about $`18.7\%`$ from the previous chapter. See the [typeset report](report.en.html) and [verification log](verification.txt). These computer-assisted proofs have not undergone formal verification in a proof assistant.

## 1. What holds at every size?

Let $`N\ge3`$ be an integer and set $`n=N-1`$. The [transport coefficient defined in the first chapter](../general_coupling/audit/README.en.md), $`c_N[f]`$, takes the strong-dephasing limit at fixed exit ratio and then sends that ratio to infinity. For positive coupling amplitudes define

$$
 \mathcal F_b=\left\{f:\mathbb N_{\ge1}\to(0,\infty):
 \left(\frac j{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1\quad(j\ge1)\right\},
 \quad
 b_{\rm sup}=\sup\{b\ge0:\ \forall f\in\mathcal F_b,\ \forall N\ge3,\ c_N[f]>0\}.
$$

**Theorem.** For every $`0\le b\le37/165`$ and $`f\in\mathcal F_b`$,

$$
 \boxed{c_N[f]>\frac{(1-2b)^2}{500}\frac{N-1}{f(N-1)}.}
$$

At $`b=0.224`$ the constant is $`0.000609408`$. The proof assumes neither convexity nor any specific functional form. In fact, setting $`\rho=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$, the following two arguments give $`H=\rho^2 f(n)c_N[f]/(2n)>1/1000`$.

| $`n=N-1`$ | Certified exponent | Main argument |
|---|---|---|
| $`2\le n\le2^{24}`$ | $`b\le0.230`$ | The [finite-size proof](finite/README.en.md) uses a lower bound on the lattice spacing to control the integral of the singular term at zero and the loss at the first cut. |
| $`n\ge2^{24}`$ | $`b\le37/165`$ | The [large-size proof](large/README.en.md) bounds the aggregate error at the first cut and uses monotonicity to relate amplitudes at different distances. |

Increasing $`b`$ enlarges $`\mathcal F_b`$. For a fixed sequence $`H`$ is independent of the admissible exponent chosen. Since $`\rho\le\int_0^1 x^{-2b}dx=1/(1-2b)`$, the theorem follows. Any negative example at $`b\le0.230`$ must have $`N\ge16\,777\,218`$.

## 2. Why is the breakpoint close to two thirds but slightly displaced?

Let $`u`$ be the dimensionless breakpoint and fix $`m=2^{1500}`$. All sequences under comparison have the form

$$
 f_{u,b}(j)=\min(j,um)^{-b},\qquad N=m+1.
$$

Each decays as a power and then stays constant. We do not round $`um`$. Each sequence is positive, nonincreasing and log-convex, with $`f_{u,b}(1)=1`$.

**A counterexample at the same exponent and chain length.** The [four certified signs](upper/README.en.md) and the [extension in the exponent](narrow.en.md) give opposite signs throughout the following closed interval.

$$
 \begin{gathered}
 0.2296348528951\le b\le0.229634853628,\\
 \boxed{c_{m+1}[f_{0.6661973,b}]<0<c_{m+1}[f_{2/3,b}].}
 \end{gathered}
$$

Negativity holds even at the left endpoint. For fixed $`m`$ the finite coefficient depends continuously on $`b`$, so it stays negative at a slightly smaller exponent. This yields a strict upper bound on $`b_{\rm sup}`$. The given $`m`$ suffices for sign certification. The smallest counterexample size remains unknown.

![Four signs at the same exponent and a local minimum of the continuum quantity](breakpoint.en.svg)

**Cancellation determines the location.** For the counterexample use $`F(x)=\min(x,u)^{-b}`$ and denote the associated continuum quantity by $`H(b,u)`$. Its normalization differs from that of $`H`$ in the positivity proof. The [variation calculation](variation/README.en.md) multiplies only the plateau height by $`e^t`$, giving $`\partial_u H=-(b/u)\partial_t H`$. The profile values agree on either side of the breakpoint, so the moving boundary makes no first-order contribution.

At $`b_0=0.229634852896`$ and $`u=2/3`$ the changes in the constant and quadratic terms sum to about $`+1.62015`$, while the changes in the two linear terms sum to about $`-1.62145`$. The net change is slightly negative, giving $`\partial_u H`$ of about $`+0.0004496`$. Moving left decreases $`H`$, and at $`0.66619`$ the slope has reversed. At two thirds the three integration intervals have equal widths, yet the derivative is nonzero.

|Quantity|Open interval containing at least one local minimum|
|---|---|
|$`H(b_0,u)`$ | $`(0.66619,\,0.66620)`$ |
|Local critical exponent solving $`H(b(u),u)=0`$, denoted by $`b(u)`$ | $`(0.666179,\,0.666216)`$ |
|Finite coefficient $`c_{m+1}[f_{u,b_0}]`$ | $`(0.666179,\,0.666216)`$ |

See the [interval derivative calculation](variation/certificate.en.md) and [bounds on the root branch](variation/branch.en.md). Numerical exploration suggests $`u\simeq0.666197305`$. At this stage we have not established whether the minima coincide, are unique or give the global optimum over all one-breakpoint profiles or over all admissible sequences. The exact value of $`b_{\rm sup}`$ for general couplings also remains open here.

## 3. Reproduction

From the repository root use Python 3.10 or later in normal mode, NumPy and python-flint 0.9.0. Reproduction commands appear at the beginning or end of each chapter. Preserve earlier directories because the scripts refer to them.

- The [finite range](finite/results.txt), [row constants](large/rows.txt) and [large sizes](large/results.txt) use floating point to propose certificates and integer and rational comparisons for acceptance. The cross-checks share some inputs and functions.
- The [counterexample](upper/results.txt) and [derivatives](variation/verification.txt) bound trial-solution residuals and quadrature errors and enclose finite sums using Arb ball arithmetic. The [final exponent check](narrow.py) uses rational comparisons based on these logs and previous results.
- The [typeset report build](build.py) uses Pandoc and the build code from the first chapter.
