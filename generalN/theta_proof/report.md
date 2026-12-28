---
title: "A criterion for quantum transport reversal and uniform bounds at the ends of a chain"
subtitle: "β = 1 · Weighted norms, nearest-neighbor corrections and coverage of all positive gradients"
lang: en
---

**English** · [日本語](../../ja/generalN/theta_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

# Main result

Let $N$ be the total number of sites, including the entrance and exit, and set $`n=N-1,\ a=d/J>0`$. For inverse-distance coupling ($`\beta=1`$), we cover the band left open in the [previous report](../delta_proof/report.md). Combining the earlier analytical lemmas and computer-assisted proofs with the estimates below gives

$$
 \boxed{\qquad N\ge14,\quad a>0\qquad\Longrightarrow\qquad
 \frac{F(-a)-F(a)}{a}\ge 0.01 .\qquad}
$$

**Physical consequence.** Fix $`J,d,\kappa>0`$. For each $`N\ge14`$ and every sufficiently large finite exit noise ratio $r$, varying the noise strength at fixed $r$ changes which direction carries the larger flux at least once. Thus there is no finite cutoff above which reversals disappear. The required lower bound on $r$ may depend on $`N,d/J,\kappa/J`$. The result leaves open whether reversals occur at arbitrarily small $r$ and whether the crossing is unique.

## The criterion and its sign

Following the orientation of the [joint-limit criterion](../codex_proof/F_criterion.md), number the exit $0$ and the entrance $n$. Set $`C_{ij}=1/|i-j|`$ with zero diagonal, and let $`X=\operatorname{diag}(1,\ldots,n),\ t_i=1/i`$. Let the columns of $V$ be real orthonormal eigenvectors of $C+h X$. With $`P_{ij}=V_{ij}^2,\ f_j=(t^{\mathsf T}V_{\cdot j})^2/(t^{\mathsf T}t),\ b_j=P_{nj}`$, define

$$
 F(h)=f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b),\qquad
 \Delta F=F(-a)-F(a)
$$

Here $+$ denotes the inverse on the orthogonal complement of the constant vector, extended by zero on its span. Distinguish $F(h),P$ in this criterion from the matrices $`F,P_s`$ of width $m$ below.

Let $`g=\Gamma/J`$ and $`\phi_\pm=\Phi_\pm/J`$. By the criterion above, as $`g\downarrow0,\ rg^2\to\infty`$ we have $`(g/n)(\phi_+^{-1}-\phi_-^{-1})\to\Delta F`$. Thus choosing $`g=r^{-1/4}`$ makes downhill transport dominant for sufficiently large finite $r$. By the [earlier strong-dephasing result](../codex_proof/overview.md), at the same $r$, increasing $g$ sufficiently makes uphill transport dominant. Continuity of the flux gives the stated consequence.

## Which range does this report add?

| Conditions | Bound on $`\Delta F/a`$ | Argument |
|---|---:|---|
| $`13\le n\le14033,\ a>0`$ | $`\ge .01`$ | [Combining earlier bounds](../delta_proof/coverage.md) |
| $`n\ge14034,\ 0<an\le6.75`$ | $`>.024`$ | [Small-gradient estimate](../delta_proof/small675.md) |
| $`n\ge14034,\ a\ge.000481`$ | $`\ge .01`$ | [Earlier table](../residual_proof/report.md) and [revised width-1024 estimate](../delta_proof/coverage.md) |
| $`n\ge14034,\ an>6.75,\ 0<a<.000481`$ | **$`>.33`$** | [Combining both ends in this report](finish.md) |

In the last row we take $`m=\lfloor3.2/a\rfloor\ge6652`$. We impose no upper bound on the integer $m$ and include every real gradient corresponding to each width. We leave the earlier sufficient conditions $`P_n\le2.58`$ and $`Q_m\le2.18`$ unproved in general. The polarization identity for orthogonal projections gives a direct lower bound on the residual contribution.

## Weighted norms and diagonal corrections

For a chain of width $m$, let $`R_m=t^{\mathsf T}t,\ H_b=e_1e_1^{\mathsf T},\ H_d=tt^{\mathsf T}/R_m`$. A prime denotes reflection, and $`[A,B]=AB-BA`$. Use the skew-symmetric solution of $`[C,U_s]=H_s-H_s'`$ and write $`G=[X,C],\ J_{ij}=\operatorname{sgn}(i-j)/(2R_m(i-j)^2)`$ with zero diagonal, and $`W_s=U_s-J`$. Here $J$ is a matrix used in tapering. Set $`K_b=-GU_b,\ K_d=\mathbf1(t+t')^{\mathsf T}/R_m-GU_d`$ and let $S$ be the Toeplitz matrix in [§2 on tapering](../residual_proof/taper.md).

$$
\begin{aligned}
 \delta_b&=U_b^{\mathsf T}\mathbf1,\qquad
 \delta_d=U_d^{\mathsf T}\mathbf1-(t-t')/R_m,\\
 (P_s)_{ij}&=\operatorname{sgn}(j-i)\delta_{s,j},\qquad
 \Theta_s=S-K_s+P_s \quad(s=b,d).
\end{aligned}
$$

For $v$, combine the matrices as $d+b/2$ before taking the norm. With $`m\ge6652,\ F_{ii}=(m-i)/(m-1)`$, set $`d(M)=\sqrt{3/m}\|MF+FM^{\mathsf T}\|_F/2`$. The sequence $h$ includes the factor $`\alpha_m=1/(2R_m)`$, and $Y(h)$ is the skew-symmetric matrix with first superdiagonal $h$. The following upper bounds hold for every such width.

| Quantity | $b$ | $d$ | $v=d+b/2$ |
|---|---:|---:|---:|
| [Separating the column sums](theta.md) $`d(\Theta)`$ | 1.522 | .697 | .631 |
| [Bound used for tapering](theta.md) $d(S-K)$ | 1.611 | .714 | .635 |
| [Linear term](weighted_v.md) $`\lVert F[X,W]F\rVert_F/\sqrt m`$ | .642 | .172 | .314 |
| [Constant-term correction](correction.md) $`\sqrt m\,\lVert\operatorname{off}[C,Y(h)]\rVert_F`$ | .158 | .0882 | .116 |
| [Linear-term correction](correction.md) $`\lVert [X,Y(h)]_0\rVert_F/\sqrt m`$ | .0078 | .002 | .0036 |

**Column sums.** In $`\Theta=S-K+P`$, approximate $`P_{ij}=\operatorname{sgn}(j-i)\delta_j`$ by a [matrix with identical rows](alt.md). For $b,d,v$ the weighted errors are below $.0092,.0070,.0111$, respectively. This approximation lets us quantify cancellation with contributions to $K$ from widely separated eigenvalue pairs. When returning to the residuals, we bound $S-K$ directly to avoid counting the column sums twice.

**Where signs matter.** In the polarized inner products, the combination $v=d+b/2$ eliminates the cross terms between $b,d$. The [final check](finish.txt) bounds the sum of norm products by less than $3.054$ and the loss from the remaining mixed inner products by less than $.718$. Both carry a factor of $1/2$. Subtracting these losses from the lower bound of $2.219$ on the leading coefficient leaves a margin greater than $.33$.

## Verification and dependencies

This computer-assisted proof combines analytical derivations with finitely many interval checks. In addition to the new computations, we reran [11 earlier checks](previous.txt) and compared the outputs line by line with the saved records. The work, including the earlier analytical arguments, has not undergone external peer review or verification in a proof assistant.

We used Python 3.13, python-flint 0.9.0, NumPy 2.5.5 and Pandoc. Run these commands in this directory with Python optimization disabled. Keep the earlier report directories under the same parent directory.

~~~text
python -X utf8 -B check.py
python -X utf8 -B previous.py
python -X utf8 -B build_report.py
~~~

- [check.py](check.py) recomputes the [column-sum approximation](alt.py), [linear term](weighted_v.py), [nearest-neighbor correction](correction.py), [interior estimates](theta.py) and [combined bound](finish.py) and compares them with the saved records. [Results](checks.txt)
- The [small-matrix check](sanity.py) uses floating-point arithmetic to check signs and coefficients in the identities. The uniform estimates do not rely on its [results](sanity.txt).
- [previous.py](previous.py) reruns seven earlier checks and four from the preceding report in a temporary directory. We cite the independent strong-dephasing result from the earlier work.
- [build_report.py](build_report.py) converts the formulas in the [combined report](report.html) to MathML and checks the links.
