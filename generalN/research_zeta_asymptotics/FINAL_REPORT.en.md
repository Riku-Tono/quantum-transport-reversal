# Conclusions. The zeta correction that survives at criticality

**English** · [日本語](FINAL_REPORT.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Let the coupling amplitude be $`j^{-\beta}`$. We study $`c_N(\infty,\beta)`$ with limits taken in the order specified in [definitions and audit](00_definition_audit.en.md).
Write $`n=N-1\ge2,\ C_n=c_N(\infty,\beta)/n^{1+\beta}`$ throughout. Individual chapters also denote the exponent $`\beta`$ by $`b`$.
The [adjacent-ratio problem](../general_coupling/README.en.md) for general couplings is a separate theorem.

## PROVED

### 1. Positivity of every finite chain at the exact zero

The function $`K(\beta)=\lim_{n\to\infty}C_n(\beta)`$ is real analytic on $`0\le\beta<1/4`$ and **has a unique simple zero**.

$$
 0.2298032773285294<\beta_*<0.2298032773285295,\qquad
 -84.4063100<K'(\beta_*)<-84.4063096 .
$$

The sign of $`K`$ is positive to the left of the zero and negative to the right. There is a simple pole at $`1/4`$. The [proof in 04](04_critical_sign.en.md) extends $`(1-4\beta)K`$ holomorphically and uses [interval arithmetic](results/pole.txt) to cover the gap between the right endpoint $`0.23`$ of the [existing check](../beta_positivity/root/README.en.md) and the pole.
At the true zero,

$$
 c_N(\infty,\beta_*)>\frac{n^{5\beta_*}}{32}\quad(N\ge3),
 \qquad c_N(\infty,\beta_*)\sim A_1(\beta_*) n^{5\beta_*},
 \qquad 2.117515282630<A_1(\beta_*)<2.117515282631 .
$$

The bound for all sizes uses the [earlier proof, rerun here](../beta_positivity/proof.md).
The asymptotic equivalence holds because the right-endpoint sum error for the square near the exit remains positive even when the continuum term vanishes.
The value $`0.2298`$ lies below the zero and $`0.2298033`$ above it. For the latter, sufficiently large finite chains give a negative sign.

### 2. The first three orders and cancellations

Uniformly on every compact subinterval of $`0<\beta<1/4`$,

$$
 C_n=K+A_1 n^{-(1-4\beta)}+A_2 n^{-(1-3\beta)}
       +A_3 n^{-(1-2\beta)}+o(n^{-(1-2\beta)}).
$$

Setting $`A=(1-2\beta)^{-1},\ t=1-\beta,\ w_0=\mathrm B(t+1,t)/t`$ gives

$$
 A_1=\frac{2w_0[-\zeta(4\beta)]}{A^4}>0,\qquad
 A_2=\frac{2\zeta(3\beta)}{tA^3}<0 .
$$

The [finite-sum and zeta identities](01_exact_representation.en.md) distinguish analytically continued values from convergent series.
The [formula and proof for the third coefficient](02_asymptotic_expansion.en.md) involve a [correction to the solution itself](03_operator_correction.en.md). Some contributions cancel when the one-site entrance shift and normalization are included.
$`1.9494856899<A_3(\beta_*)<1.9494856902`$.
On $`0<\beta\le0.23`$, however, $`A_3`$ vanishes exactly once. Its [simple root](08_numerical_verification.en.md) satisfies

$$
 0.1756465071294765<\beta_3<0.1756465071294767 .
$$

Thus the three orders need not yield three nonzero terms.
On $`0<\beta\le0.23,\ n\ge2^{34}`$ the [remainder through the second correction](07_remainder_bounds.en.md) is at most $`25000n^{-(1-2\beta)}`$.
At $`\beta=0`$ we have exactly $`c_N=N-2`$. For $`\beta=1/4`$ the leading term of $`C_n`$ is a negative constant times $`\log n`$, and for $`1/4<\beta<1/2`$ a negative constant times $`\zeta(4\beta)n^{4\beta-1}`$.

[04 §5](04_critical_sign.en.md) gives $`C_n=-D(\beta)n^{4\beta-1}H_n^{(4\beta)}+R(\beta)+o(1)`$ uniformly on $`0.23\le\beta\le0.26`$ across the pole. Here $`D=2w_0/A^4`$ and $`R`$ is the regular part after subtracting the pole. The window near the pole has width $`1/\log n`$. In particular,

$$
 C_n(1/4)=-D(1/4)\log n+c_0+o(1),\qquad
 2.144413<c_0<2.144415,\quad D(1/4)=0.1412021807989965\ldots .
$$

### 3. Finite-size critical value and double scaling

Let $`\beta_c(N)`$ be the first exponent satisfying $`c_N\le0`$, or $`+\infty`$ if none exists. For sufficiently large $`N`$ the first zero exists and is the unique root in a fixed neighborhood of $`\beta_*`$. It is simple.
Setting $`p=1-4\beta_*=0.08078689068588\ldots,\ X=n^{-p},\ c=-A_1(\beta_*)/K'(\beta_*)=0.0250871681\ldots`$ gives

$$
 \boxed{\beta_c(N)-\beta_*=cX+4c^2X^2\log n+O(X^2).}
$$

The [revised derivation in 05](../ratio_threshold/review/05_revised.en.md) also gives the constant term at $`X^2`$ and a recursion through the order of the third correction.
The logarithm arises because the exponent itself moves. No monotonicity in $`N`$ is assumed.

$$
 \boxed{\displaystyle n^p C_n(\beta_*+xX)\to A_1(\beta_*)+K'(\beta_*)x .}
$$

Convergence is uniform for bounded $`x`$. The sign is eventually positive for fixed $`x<c`$ and negative for $`x>c`$.
At $`x=c`$ the limit vanishes and the next term $`4A_1(\beta_*)cX^2\log n`$ is positive.
The [proof in 06](06_double_scaling.en.md) treats the finer scale and order of limits.

## CONDITIONALLY PROVED — Assumptions and computational environment

The main results above use no unproved mathematical conjecture. The computer-assisted parts rely on the stated finite inequality checks and arithmetic specifications. The numerical root intervals use Arb enclosures, and the earlier intermediate-size checks assume IEEE 754 binary64 rounding. No formal proof assistant was used.
Read independently, the local convergence law of [05](../ratio_threshold/review/05_revised.en.md) is also an implication assuming a simple zero of $`K`$ and the sign of its derivative. For this coefficient [04](04_critical_sign.en.md) verifies those hypotheses.

## NUMERICALLY SUPPORTED

The [independent finite-system computation](08_numerical_verification.en.md) covered 64 cases at 55 digits, including 30 recomputed at 90 digits. A separate dense solver and triple sum provided a cross-check in 16 cases.
The [comparison CSV](results/comparison.csv) and [error plot](figures/errors.en.svg) record errors after each correction and convergence trends.
Near criticality $`2-6\beta`$ may enter the order following the third correction. The tables alone do not determine logarithmic factors or coefficients.

## DISPROVED

- Global monotonicity of $`K`$. We have $`K(0)=1<K(0.1)`$, followed by a negative value.
- The conjecture that all corrections vanish at criticality. In fact $`A_1(\beta_*)>0`$.
- The conjecture that each additional correction improves the approximation at finite size. At the midpoint of the certified interval the absolute error for $`n=2048`$ is about $`0.00753`$ after the second correction and $`0.02413`$ after the third. This is consistent with the asymptotic expansion.

## OPEN

The [prioritized questions](OPEN_PROBLEMS.en.md) cover the next order, monotonicity of the critical value, degeneracy and the neighborhood of the pole.
The [literature comparison](09_literature_review.en.md) distinguishes Euler–Maclaurin formulas and established quadrature methods from propagation to the signed quadratic form studied here. Novelty remains unconfirmed.

## Reproduction

From the repository root use Python 3.13 in normal mode with python-flint 0.9.0 and mpmath 1.3.0. The earlier checks also use NumPy.
The first two lines check the earlier all-chain proof and the sign up to the pole. The rest correspond to [details in 08](08_numerical_verification.en.md). Use the last line to check only the saved numerical tables.

~~~sh
python -B generalN/beta_positivity/verify.py
python -B generalN/research_zeta_asymptotics/src/pole.py
python -B generalN/research_zeta_asymptotics/src/pole_lattice.py
python -B generalN/research_zeta_asymptotics/src/sample.py
python -B generalN/research_zeta_asymptotics/src/compare.py
python -B generalN/research_zeta_asymptotics/src/third_zero.py
python -B generalN/research_zeta_asymptotics/src/third_unique.py
python -B generalN/research_zeta_asymptotics/tests/test_numerics.py
~~~

Use Pandoc with the [English report builder](../build_appendices.py) or the [Japanese report builder](../general_coupling/build_reports.py) to combine chapters into one HTML volume.
