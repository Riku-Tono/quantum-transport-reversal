# Positivity for all chain lengths and finite counterexamples for general couplings

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

> This chapter records the bounds available at the time. See the [subsequent bounds and open questions](../ratio_wave/README.en.md).

**Both claims hold.** At $`b=0.222`$ the coefficient is positive for every size. At $`b=0.229635`$ a finite counterexample exists. We also narrow the interval from both sides.

$$
 \boxed{0.223\ \le\ b_{\rm sup}\ <\ 0.22963486.}
$$

The width of the [previous interval](../ratio_threshold/README.en.md) decreased from $`0.008637`$ to $`0.00663486`$. The exact supremum, positivity at the supremum itself and the smallest counterexample size remained undetermined at this stage.

## 1. Problem and quantitative results

Let $`N\ge3`$ be an integer and set $`n=N-1`$. We use $`c_N[f]`$ as [defined in the first chapter](../general_coupling/audit/README.en.md). Take the coefficient in the strong-dephasing limit with the exit ratio fixed, then let that ratio tend to infinity. Here $`f`$ is the coupling amplitude. Multiplying $`f`$ by a positive constant scales $`c_N`$ by its reciprocal, so we may choose $`f(1)=1`$.

$$
 \mathcal F_b=\left\{ f:\mathbb N_{\ge1}\to(0,\infty):
  \left(\frac j{j+1}\right)^b\le \frac{f(j+1)}{f(j)}\le1
    \quad(j\ge1)\right\},\qquad
 b_{\rm sup}=\sup\{b\ge0:\ \forall f\in\mathcal F_b,\ \forall N\ge3,\ c_N[f]>0\}.
$$

Larger exponents enlarge the admissible class. The exponent can vary with distance. We assume neither convexity nor regular decay.

**Positivity.** For all $`0\le b\le0.223`$ and $`f\in\mathcal F_b`$,

$$
 \boxed{\displaystyle c_N[f]>\frac{(1-2b)^2}{500}\,\frac{N-1}{f(N-1)}.}
$$

In particular, the constant is $`0.000618272`$ at $`b=0.222`$ and $`0.000613832`$ at $`b=0.223`$. Indeed, putting $`k_j=(f(j)/f(n))^2,\ \rho=n^{-1}\sum k_j`$, we can prove $`H=\rho^2 f(n)c_N[f]/(2n)>1/1000`$ for every admissible sequence at $`b=0.223`$. The quantity $`H`$ depends only on the sequence and size. The same lower bound therefore applies at smaller $`b`$. For each sequence, comparing the bound $`k_j\le(j/n)^{-2b}`$ with the integral gives $`\rho\le1/(1-2b)`$, proving the claim.

**Counterexamples.** Both examples use the following simple infinite sequence.

$$
 \boxed{\displaystyle f(j)=\min(j,2m/3)^{-b}\quad(j\ge1),\qquad N=m+1.}
$$

It decays as a power law up to distance $`2m/3`$ and remains constant thereafter. The breakpoint is left unrounded. The sequence is positive, nonincreasing and log-convex. Since $`j^b f(j)`$ is also nondecreasing, both adjacent-ratio constraints hold.

| $`b`$ | $`m`$ | Upper bound on continuum $`H`$ | Upper bound on transfer error | Finite-size result |
|---|---|---:|---:|---|
| $`0.229635`$ | $`2^{850}`$ | $`-2.058\cdot10^{-5}`$ | $`1.620\cdot10^{-5}`$ | $`c_{2^{850}+1}[f]<0`$ |
| $`0.22963486`$ | $`2^{1024}`$ | $`-6.908\cdot10^{-7}`$ | $`1.191\cdot10^{-7}`$ | $`c_{2^{1024}+1}[f]<0`$ |

The table rounds the upper endpoints in the [verification record](verification.txt) outward. In the counterexample chapter $`H`$ denotes a continuum quantity. With $`F(x)=\min(x,2/3)^{-b}`$ and $`A_m=m^{-1}\sum_{j=1}^m F(j/m)^2`$, its grid counterpart is $`A_m^2 c_{m+1}[f]/(2mF(1/m))`$. The normalization differs from the positivity argument but preserves the sign. At fixed $`m`$ the coefficient is continuous in $`b`$, so the second example remains negative at slightly smaller exponents. This gives a strict upper bound for $`b_{\rm sup}`$.

## 2. Structure of the proof

1. In the [finite range](finite/README.en.md) we restore two previously discarded positive contributions to lower-bound central cuts. Together with the [previous finite proof](../ratio_threshold/finite/README.en.md) this covers $`n\le2^{19}`$ at $`b=0.225`$, $`n\le2^{20}`$ at $`b=0.223`$ and $`n\le2^{21}`$ at $`b=0.222`$.
2. The [row bounds](row/README.en.md) assign reciprocal weights to paired triangles. The quadratic-form estimate depends on the normalized amplitude at distance $`3/8`$.
3. The [large-size proof](large/README.en.md) handles $`b=0.223,\ n\ge2^{20}`$ uniformly. We sharpen the upper bounds on cut sums in 21 distance bands. Assuming $`H\le1/1000`$ then gives a lower bound on the variance term that forces $`H>1/1000`$, a contradiction. We split the amplitude domain into 658 regions, verified that three were empty and checked the remaining 655. The overlap at the boundary with the finite proof covers all sizes.
4. The [finite counterexample](upper/README.en.md) uses a function capped exactly at $`2/3`$. Dividing the domain into thirds fixes the branches in the integrals. We bound the integral equation residual for a trial solution and the quadrature error separately. Certification is independent of the earlier double-precision search values.
5. We recompute the residual at [a still smaller exponent](upper/extra.en.md). The same chapter shows that even at this exponent, a single strictly decreasing log-convex sequence can realize any prescribed sequence of signs along a subsequence.

## 3. Reproduction and verification scope

Use Python 3.10 or later in normal mode with NumPy and python-flint 0.9.0. Run from the repository root with the existing directories in place because some checks share functions with earlier proofs. The [execution record](verification.txt) includes the exit status and output of each command.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_next/finite/check.py
python -B generalN/ratio_next/row/weighted.py
python -B generalN/ratio_next/large/verify.py
python -B generalN/ratio_next/large/crosscheck.py
python -B generalN/ratio_next/upper/certify.py
python -B generalN/ratio_next/upper/certify.py --sharp
~~~

Numerical calculations select weights for the positivity proof and trial solutions for the counterexamples. For each fixed candidate, acceptance depends on integer or rational comparisons or on Arb ball arithmetic with analytical error bounds. The [additional check](large/crosscheck.py) shares the amplitude and cut-coefficient inputs with the main check and uses a separate procedure to verify coverage, integrals and integer sums of products. This is a computer-assisted proof without formal verification in a proof assistant.

[Building the companion report](build.py) uses Pandoc and the first chapter's build code. The earlier reports remain unchanged. The next task for positivity was to connect the finite and large-size ranges at $`b=0.224`$. For the counterexample, we had no justification at this stage for restricting the search to one breakpoint and made no claim that this coupling was the worst possible.
