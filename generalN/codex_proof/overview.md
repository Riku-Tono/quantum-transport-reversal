# When can we rule out a finite cutoff for reversals?

**English** · [日本語](../../ja/generalN/codex_proof/overview.md) · [Project overview](../../README.md) · [HTML](report.html)

**Partial proof.** Assume $`\beta=1`$ and positive $`J,d,\kappa`$. Let $N$ count all sites, including the entrance and exit. Set $n=N-1$, $a=d/J$, $`g=\Gamma/J`$ and $`k=\kappa/J`$. Only the exit has dephasing rate $`r\Gamma`$. We call it a reversal when the uphill and downhill fluxes exchange order as we vary $g$ at fixed $r$.

| Range studied | Gradient $a$ | Exit noise ratios guaranteeing at least one reversal |
|:---|:---|:---|
| $`25\le N\le30`$ | $`0<a<2`$ | Every finite $`r\ge0`$ |
| $`31\le N\le33`$ | $`0<a<2`$ | Every sufficiently large finite $r$ |
| $`N\ge34`$ | $`0.3\le a<2`$ | Every sufficiently large finite $r$ |
| $`N\ge34`$ | $`0<a\le1/(20n^3)`$ | Every sufficiently large finite $r$ |

In these ranges there is no finite cutoff in $r$ above which reversals disappear. In rows 2–4 the threshold for “sufficiently large” may depend on $N,a,k$. We make no claim about the number of reversals.

**The remaining range for a uniform proof** is

$$
\boxed{N\ge34,\qquad \frac{1}{20(N-1)^3}<\frac dJ<0.3.}
$$

We found no counterexample in this range. Some particular gradients are already covered. For example, the [preceding supplement](../beta1_threshold_proof.html#part6) proves the result for $a=10/N$ at $`25\le N\le100`$. The range above marks where coverage by continuous intervals remains incomplete.

## Structure of the proof

Write $`\phi_-`$ for the downhill flux and $`\phi_+`$ for the uphill flux. For positive fluxes, $`\phi_+^{-1}-\phi_-^{-1}>0`$ means that downhill transport dominates. At fixed $r$, if downhill transport dominates at the first of two points $`0<g_1<g_2`$ and uphill transport at the second, continuity guarantees at least one sign change.

- **Strong dephasing.** We use $`c_N(\infty)<0`$ from [§2 of the preceding supplement](../beta1_threshold_proof.html#part2). It implies that for $`N\ge14`$ and every sufficiently large finite $r$, uphill transport dominates at sufficiently large $`g_2`$. We reran the original integer and rational checks. For 25–33 sites we also computed the polynomial in $r$ separately, extending the result to every finite $`r\ge0`$.
- **First route to downhill dominance.** Compare $B$ as in [§3 of that supplement](../beta1_threshold_proof.html#part3). Number the exit 0 and the entrance $n$. Let $K(a)$ have diagonal $ai$ and off-diagonal entries $`1/|i-j|`$, and set $`t_i=1/i`$. With real orthonormal internal eigenvectors $`v_j`$, define $`B(a)=\sum_j[v_j(n)/(t^\mathsf T v_j)]^2`$. For $H(a)$ including the exit, denote the analogous sum of squared ratios of entrance and exit components by $A(a)$. For uphill transport use $-a$.
- There are no downhill dark states. If the uphill system has a dark state, an eigenvector with zero exit component, then at fixed $r$ downhill transport dominates as $`g\downarrow0`$. In the absence of dark states take $`s>k`$ and choose $`g_1=(s-k)/r`$. As $`r\to\infty`$ the inverse flux difference tends to $`[A(-a)-A(a)]/s+s[B(-a)-B(a)]/4`$. Thus **$`B(-a)>B(a)`$ suffices**. First fix a sufficiently large $s$, then increase $r$.
- **Second route.** Choose $`g_1=r^{-1/4}`$, so internal noise weakens while exit noise grows. The new finite-matrix comparison $`F(-a)>F(a)`$ gives the same conclusion and avoids division by components associated with dark states. We used this method for 31–33 sites.

## Estimates with no upper bound on the number of sites

For $`0.3\le a\le0.9`$ we sharpened the downhill upper bound using symmetry and commutation of the downhill matrix with $K$. Enclosing four uphill eigenvectors gave a lower bound. The quantity compared was $`a^2(B(\pm a)/n^2-1)`$.

| $n=N-1$ | Maximum downhill upper bound (approx.) | Exact separating value | Minimum uphill lower bound (approx.) |
|---:|---:|---:|---:|
| 24–63 | 5.17972 | 5.80 | 5.98809 |
| 64–127 | 4.24119 | 4.55 | 4.60012 |
| 128 or more | 3.60940 | 3.86 | 3.88906 |

The two bounds are rounded for display. In each row we verified “downhill upper bound $`<`$ separating value $`<`$ uphill lower bound” using rational arithmetic. For long chains we bounded the contribution beyond the truncation uniformly over all finite $n$ in the range.

A shorter argument for $`0.9\le a\le2`$ gives $`a^2[B(-a)-B(a)]/n^2>1/50`$. For $`n\ge30,\ 0<an^3\le1/20`$ the term corresponding to the smallest eigenvalue outweighs all contributions of the opposite sign combined, giving $`[B(-a)-B(a)]/(2a)>0.04n^3`$.

## Open range at this stage

For the remaining range we already have a point of uphill dominance at sufficiently large $r$. We still need a general proof of downhill dominance at one point. The new quantity $`F_c`$ connects to the present $F$ at $c=0$ and to the earlier $B$ as $`c\to\infty`$. For each $N,a$ it suffices to find one $`c\ge0`$ satisfying $`F_c(-a)>F_c(a)`$. Proving this condition throughout the range remains open at this stage.

This report combines analytical and computer-assisted proofs for the stated model. It assumes the general theorems cited from the previous report and has not undergone independent peer review or formal verification.
