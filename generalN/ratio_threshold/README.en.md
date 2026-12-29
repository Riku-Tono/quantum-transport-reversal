# Critical exponent for general couplings and response to the review

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

> This chapter records the estimates at the time. See the [later bounds and open questions](../ratio_wave/README.en.md).

**At $`b=0.22`$ we obtain positivity for every size.** We extend this to $`b=0.221`$ and lower the upper bound by a counterexample.

$$
 \boxed{\displaystyle 0.221\ \le b_{\rm sup}<0.229637.}
$$

## 1. Scope of the guarantee

Let $`N\ge3,\ n=N-1`$. Write $`f_j=f(j)>0`$ for the coupling amplitude at distance $`j`$. We consider $`c_N[f]`$ with the [definitions and sign convention of the first chapter](../general_coupling/audit/README.en.md). Take the strong-dephasing limit at fixed exit ratio, then send that ratio to infinity in the coefficient. Scaling the amplitude by a constant multiplies $`c_N`$ by its reciprocal, allowing the normalization $`f_1=1`$.

For $`b\ge0`$ define the admissible set by

$$
 \mathcal F_b=\left\{ f>0:
   \left(\frac j{j+1}\right)^b\le\frac{f_{j+1}}{f_j}\le1
     \ \ (j\ge1)\right\},
 \qquad
 b_{\rm sup}=\sup\{b\ge0:\forall f\in\mathcal F_b,\ \forall N\ge3,\ c_N[f]>0\}
$$

The local exponent may vary with distance. An admissible sequence of length $`n`$ can be extended constantly and $`c_{n+1}`$ depends only on the first $`n`$ terms. Since the admissible class expands with $`b`$, a result at a larger exponent proves positivity at smaller exponents.

**Quantitative lower bound.** For $`0\le b\le0.221`$ and every $`f\in\mathcal F_b`$,

$$
 \boxed{\displaystyle c_N[f]>\frac{(1-2b)^2}{500}\frac{N-1}{f(N-1)}
 \ \ge\ 0.000622728\,\frac{N-1}{f(N-1)}.}
$$

At $`b=0.22`$ the constant on the right can be $`0.0006272`$. With $`a_j=f_j/f_n,\ k_j=a_j^2,\ \rho=n^{-1}\sum_{j=1}^n k_j`$ we prove

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000}
$$

By $`k_j\le(j/n)^{-2b}`$ the integral bounds the right-endpoint sum, giving $`\rho\le1/(1-2b)`$ and the stated bound. Here $`H`$ is a finite-grid quantity. The counterexample chapter reuses this letter for the continuum quantity and states its normalization.

## 2. Strategy for the lower bound

Start with the [finite sum and reflection identity of the first chapter](../general_coupling/ratio/README.en.md). The mean-zero solution of $`LF=k-\rho`$ is nonincreasing. Here $`L`$ is the graph Laplacian with weights $`k_{|p-q|}/n`$.

1. The [row bounds](finite/row.en.md) exploit that within each row the squared solution difference increases with distance. Comparing all suffix sums bounds the signed quadratic form by a constant times the energy.
2. In the [finite range](finite/README.en.md) we bound the deduction from completing the square and the positive exit term jointly using amplitude intervals at the same distances. We cover $`2\le n\le589824`$ for a range including $`b=0.221`$. Even the smallest guarantee gives $`10^6 H>1054`$.
3. For the [cut sums](alternative/README.en.md) we sum the equations at the first $`i`$ points to obtain the identity $`M_h\nu=H_{\rm cut}`$ for nonnegative adjacent differences $`\nu_i=F_i-F_{i+1}`$. Here $`H_{\rm cut}`$ is the vector of normalized partial sums of $`k-\rho`$.
4. For [large sizes](large/README.en.md) we bound the coefficients of adjacent differences from below by nonnegative combinations of cut sums, then eliminate the unknown differences using the identity. Squared normalized amplitudes at two distances cover all possible sequences. We bound the singular integral near the origin analytically.

| Check | Last finite $`n`$ | First large $`n`$ | Large-size regions | Guaranteed large-size lower bound for $`10^6 H`$ |
|---|---:|---:|---:|---:|
|$`b=0.220`$ [Comparison certificate](large/witness.csv)|1,048,576|1,048,576|103|1809|
|$`b=0.221`$ [Main certificate](large/witness221.csv)|589,824|524,288|493 including 7 empty|1019|

Neither range has gaps. The region counts refer to subdivisions of the admissible class. Each region covers a family of sequences. At $`b=0.222`$, for instance, the result extended through $`n\le393216`$, insufficient on its own for all sizes.

## 3. Upper bound and sign reversals

The [finite counterexample](upper/README.en.md) at $`b=0.229637`$ uses a coupling close to a power at short distances whose decay stops at long distances. In $`F(x)=x^{-b}P(x)`$, choose $`P`$ as a degree-112 polynomial with rational coefficients. Its logarithmic derivative ensures the adjacent ratios, nonincrease and log-convexity. Extend constantly for $`x\ge1`$.

$$
 m=2^{790},\qquad f(r)=F(r/m)/F(1/m),\qquad
 \boxed{c_{m+1}[f]<0.}
$$

The solution residual and interval integration bound the continuum quantity above by $`-0.000090`$. The finite-grid error is bounded by $`427704\,m^{-0.040726}<0.000090`$. This determines the finite-size sign without constructing the enormous matrix. At fixed $`m`$ the polynomial construction and finite sum depend continuously on the exponent, so a slightly smaller exponent also admits a counterexample. This gives a strict upper bound.

**Corollary on realizing arbitrary signs along a subsequence.** At the same $`b=0.229637`$, for any $`\sigma_j\in\{+,-\}`$ we can choose a single strictly decreasing log-convex $`f\in\mathcal F_b`$ and a strictly increasing integer sequence $`n_j`$ satisfying $`f(1)=1,\ f(r)\to0,\ \operatorname{sgn}c_{n_j+1}[f]=\sigma_j`$.

Replace the negative branch of the [first chapter's joining argument](../general_coupling/oscillation.en.md) by the present $`F`$. Take $`G(x)=x^{-1/5}`$ for a positive sign and $`G(x)=F(x)`$ for a negative sign. Both satisfy $`G(0+)=\infty`$, are log-convex on $`0<x<1`$ and obey $`0<-xG'/G\le b`$. The negative branch has strictly positive logarithmic decay because the remainder in the integral defining the polynomial is positive for $`x^2<1`$. The continuum signs follow from the uniform lower bound above on the positive branch and the interval proof on the negative branch.

Let the left logarithmic derivative at the last fixed point $`R`$ equal $`-\kappa<0`$ and fix $`D\ge0`$ satisfying $`b/(R+D)\le\kappa`$. Start with $`R=1,D=0`$. Extend through the next candidate $`n>R`$ by

$$
 f(r)=f(R)\frac{G((r+D)/(n+1+D))}{G((R+D)/(n+1+D))}
$$

The logarithmic derivative does not decrease at the junction and remains strictly negative at the endpoint. As $`n\to\infty`$, rescaling distances by $`n`$ gives convergence at every positive point to $`G/G(1)`$. Since $`4b<1`$, the convergence lemma of §1 of that proof applies. Increase $`n`$ until both the desired sign and $`f(n)\le f(R)/2`$ hold, then fix the segment. Later extensions preserve these signs. The prescribed signs apply along the selected subsequence.

## 4. Assessment of the review

| Issue | Recalculation |
|---|---|
| Lower bound at $`b=0.2008`$ | The [independent check](review/README.en.md) confirms it. The small-size denominator in the review code needs correction from $`8n^3 S^4`$ to $`8n^2 S^4`$. The deducted term vanishes at the minimizing $`n=2`$, so the conclusion holds. |
| Earlier counterexample at $`b=0.2297`$ | The total error constant $`427704`$ and $`N=2^{780}+1`$ are correct. Using the unrounded exponent gives negativity even at $`N=2^{768}+1`$. Construct a coupling for each size. |
| Finite examples | [Rational calculations](review/samples.py) confirm the constant sequence, the cases $`N=13,14`$ for $`1/r`$ and the two examples at $`N=6`$. |
| Volume 2, chapter 05, §1 | The uniform row bound for $`E_h`$ fails. The [revision](review/05_revised.en.md) separates the full two-variable norm from one endpoint row. |
| Volume 2, chapter 05, §2 | The review correctly notes that displayed values alone widen the interval. The [original certificate](../beta_positivity/root/critical.py) and [replication](review/critical_check.py) check the quotient before display rounding and support the original conclusion. |

We recomputed $`A_1\simeq2.117515282630`$ and $`A_2\simeq-1.092301857084`$ near the critical point. At the midpoint $`0.22980327732852945`$ of the root interval, [recomputing eight sizes at different precision](review/midpoint.py) for $`n=16,32,\ldots,2048`$ gave overlap with every saved interval. Tests of existing numerical tables confirmed [the second volume's results](../research_zeta_asymptotics/FINAL_REPORT.en.md) $`1.9494856899<A_3(\beta_*)<1.9494856902`$ and $`0.1756465071294765<\beta_3<0.1756465071294767`$. This check did not independently reconstruct the derivation of the third coefficient or the complete uniqueness proof.

Combining the [all-chain power-law theorem](../beta_positivity/proof.md) with the [signs on either side of criticality](../research_zeta_asymptotics/04_critical_sign.en.md) gives the endpoint $`\beta_*=0.2298032773\ldots`$ of the uniform guarantee restricted to power laws. The proofs of the general-coupling bounds are independent of this value and the zeta corrections.

The review cited [Lawrence, Wang and Segal on site-dependent noise](https://arxiv.org/abs/2604.23005), who study optimization of one-dimensional transport with long-range tunneling and dephasing. [Related work on energy configurations](https://arxiv.org/abs/2508.09371) also considers long-range tunneling. The abstracts alone do not establish priority for the universal adjacent-ratio result or subsequence realization. Novelty remains undetermined.

## 5. Reproduction and open questions

The [output of all checks](verification.txt) is included. This computer-assisted proof supplements analytical inequalities with finitely many rigorous computations. It has not undergone formal proof-assistant verification. Run from the repository root with Python 3.10 or later in normal mode. The large-size certificates use NumPy, the counterexample and zeta interval calculations use python-flint 0.9.0, and the earlier numerical tests use mpmath. Earlier code also checks the local `.codex_math_dependencies` directory.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_threshold/alternative/check.py
python -B generalN/ratio_threshold/large/verify.py --base
python -B generalN/ratio_threshold/large/verify.py
python -B generalN/ratio_threshold/upper/certify.py
python -B generalN/ratio_threshold/review/check.py
python -B generalN/ratio_threshold/review/samples.py
python -B generalN/ratio_threshold/review/critical_check.py
python -B generalN/ratio_threshold/review/midpoint.py
python -B generalN/research_zeta_asymptotics/tests/test_numerics.py
~~~

[Building the companion report](build.py) uses Pandoc and the first volume’s existing build code. Only this directory is rebuilt.

**Open at this stage.** The interval width was $`0.008637`$. The exact value of $`b_{\rm sup}`$, positivity at that point for all sizes and the smallest counterexample size remained undetermined. The next lower-bound target was a large-size estimate at $`b=0.222`$. For the upper bound the [piecewise decay search](upper/plateau.csv) produced a negative candidate at $`b=0.229635`$. Some examples changed sign under coarser quadrature, requiring high-precision residual certification.
