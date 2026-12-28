---
title: "Can the residual cancel the leading term?"
subtitle: "The reversal criterion at β = 1 | Uniform small-gradient bounds, corrections at both ends and the joint limit"
lang: en
---

**English** · [日本語](../../ja/generalN/residual_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

# Conclusions

Let $`a=d/J>0,\ n=N-1,\ \beta=1`$. We study

$$
 \Delta F=F(-a)-F(a)=m_1(n)a+\rho,\qquad
 m_1(n)\longrightarrow\frac{6\zeta(3)}{\zeta(2)^2}=2.6655\ldots .
$$

**The proof for every pair of values $`n\ge13`$ and $`a>0`$ remains incomplete at this stage.** In the joint limit, where the residual might have become large, we obtain the following bounds without restricting the path to the limit.

$$
 \boxed{\quad\limsup_{\substack{n\to\infty\\a\downarrow0}}\frac{|\rho|}{a}<0.833,
 \qquad
 \liminf_{\substack{n\to\infty\\a\downarrow0}}\frac{\Delta F}{a}>1.832.\quad}
$$

The [joint limit theorem](joint.md) gives the proof, including the case $`an\to\infty`$. Removing the growth in the [previous report’s](../toeplitz_proof/report.md) bound $O(a(1+an))$ due to $an$ allows direct comparison with the leading term.

## Theorem with explicit endpoints

Under any one of the conditions below, **$`\Delta F/a\ge0.01`$** and hence $`\rho\ge-(m_1(n)-0.01)a`$. The gradient intervals include both rational and irrational values.

| Total sites $N$ | Gradient $a=d/J$ |
|---|---|
| $`14\le N\le3516`$ | All $`a>0`$ |
| $`N\ge14`$ | $`0<a\le 9/[4(N-1)]`$ |
| $`N\ge14`$ | $`a\ge0.00064`$ |
| $`N\ge4097`$ | $`a\ge0.00062`$ |
| $`N\ge8193`$ | $`a\ge0.00055`$ |
| $`N\ge16385`$ | $`a\ge0.00050`$ |

Combining the table with the joint limit gives **a size-independent $`\epsilon>0`$ such that, for all $`N\ge14,\ 0<a<\epsilon`$, we have $`\Delta F>0`$**. Indeed, the joint limit gives a common neighborhood of zero for $`n\ge n_0`$, and the second row covers the finitely many smaller values of $n$. We have no explicit lower bound for this $`\epsilon`$.

## Range left open

For $`n\ge3516`$, define $b(n)$ as follows. For $`3516\le n<4096`$ use $.00064$, for $`4096\le n<8192`$ use $.00062$, for $`8192\le n<16384`$ use $.00055$ and thereafter use $.00050$. Any counterexample must satisfy

$$
 \boxed{\qquad n\ge3516,\qquad 9/(4n)<a<b(n),\qquad a\ge\epsilon .\qquad}
$$

The first possibility occurs at $N=3517$ with $`9/14064<a<0.00064`$. These intervals describe the reach of the present proof and need not correspond to physical thresholds. The remaining task is to bound the finite-size errors of the edge corrections with explicit constants and close the gap between the explicit intervals and the joint limit. For instance, fixing $a=.0003$ and increasing only $n$ fails to meet the hypotheses of the joint limit.

The [reduction to two sequences](reduction.md) shows that it suffices to prove $`P_n\le2.58`$ for $`n\ge3516`$ and $`Q_m\le2.18`$ for $`m\ge5000`$ to cover the remaining band. The respective upper limits of the sequences are strictly below $`1.63,\ 1.62`$. Only finitely many indices can violate the bounds, but we have no upper bound on those indices. Both conditions are sufficient.

# 1  The criterion and two decompositions

Let $`X=\operatorname{diag}(1,\ldots,n),\ x=X-(n+1)I/2`$. The matrix $C$ has zero diagonal and off-diagonal entries $`C_{ij}=1/|i-j|`$. Set $K=C+ax$. Write $`t_i=1/i,\ R=t^{\mathsf T}t,\ T=tt^{\mathsf T}/R,\ E_i=e_i e_i^{\mathsf T}`$ and use a prime to denote reversal of the site order.

Let $V$ be a real orthonormal eigenbasis of $K$ and put $`P_{ij}=V_{ij}^2,\ f_j=(t^{\mathsf T}V_{\cdot j})^2/R,\ b_j=P_{nj}`$. We have

$$
 F(a)= f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b)
$$

where $+$ denotes the inverse on the orthogonal complement of the constant vector. Centering $K$ leaves this value unchanged. For a real symmetric matrix $S$, write $`\bar S`$ for its traceless part. Choose a skew-symmetric matrix $`A_S`$ so that

$$
 M_S=\bar S+[K,A_S],\qquad \operatorname{diag}M_S=0
$$

Such a flow can always be constructed by placing cumulative sums on the adjacent diagonals. Let $`\Pi`$ denote the orthogonal projection onto the space of off-diagonal parts of real symmetric matrices commuting with $K$. Every such commuting matrix is orthogonal to $`[K,A_S]`$, so $`\Pi M_S`$ is independent of the choice of flow. Define

$$
 s_f=T+T',\quad s_e=E_1+E_n,\quad s_b=E_n-E_1,\quad
 s_d=T'-T,\quad s_v=s_d+s_b/2 .
$$

With $`G(S,W)=\langle\Pi M_S,\Pi M_W\rangle_F`$, the [earlier variational formulation](../claude_final_proof/report.md), §§2–4, gives

$$
 \Delta F=G(s_f,s_v)-G(s_e,s_d)/2 .
$$

To see this directly, take the linear map $`\mathcal B q=\operatorname{off}(V\operatorname{diag}(q)V^{\mathsf T})`$. Then

$$
 \mathcal B^*\mathcal B=I-P^{\mathsf T}P,\qquad
 \mathcal B^*M_S=\operatorname{diag}(V^{\mathsf T}\bar S V).
$$

The second identity follows because $`M_S`$ has zero diagonal and, in the eigenbasis of $K$, so does $`[K,A_S]`$. Since $K$ has simple spectrum, the projection onto the range of $`\mathcal B`$ is $`\Pi=\mathcal B(\mathcal B^*\mathcal B)^+\mathcal B^*`$. Hence $`F(a)=G(T,T-E_n)`$. Reversing the order gives $`F(-a)=G(T',T'-E_1)`$. Expanding the difference proves the formula above. We abbreviate the sources by the subscripts $e,f,b,d,v$ below.

**The $C$ direction.** We have $`C=\operatorname{off}K`$. Denote the projection obtained by removing from the range of $`\Pi`$ the direction $C$ by $`\Pi_\perp`$. With $`u=t^{\mathsf T}Ct/R,\ H_n=\sum_{j=1}^n1/j`$ we obtain

$$
 \begin{aligned}
 m_1(n)&=\frac{u(3n+1-4H_n/R)}{\|C\|_F^2},\\
 \rho&=\langle\Pi_\perp M_f,\Pi_\perp M_v\rangle
          -\tfrac12\langle\Pi_\perp M_e,\Pi_\perp M_d\rangle .
 \end{aligned}
$$

Indeed, $`\langle C,M_S\rangle=\langle K,\bar S\rangle`$, and for $`S=s_f,s_e,s_v`$ the respective values are

$$
 2u,\quad 0,\quad a\left(n+1-2H_n/R+(n-1)/2\right)
$$

Substitution into the orthogonal projection onto $C$ gives $`m_1(n)`$. We use this decomposition for small gradients.

**The two directions $C$ and $`\operatorname{off}(K^2)`$.** Set $`\alpha=1/(2R)`$ and define

$$
 Q_b=Q_d=\alpha a C,\quad Q_v=3\alpha a C/2,\qquad
 Q_e=Q_f=\frac{\alpha}{n-1}\operatorname{off}(K^2),\qquad R_s=M_s-Q_s .
$$

Each $`Q_s`$ lies in the range of the projection. Expansion using [equations (1) and (2) of the previous report](../toeplitz_proof/finite.md) gives

$$
 \begin{aligned}
 \Delta F&= M(n)a+\langle\Pi R_f,\Pi R_v\rangle
                      -\tfrac12\langle\Pi R_e,\Pi R_d\rangle,\\
 M(n)&=\frac{5n-4}{(n-1)R^2}\sum_{j\le n}\frac{H_{j-1}}{j^2}
        \longrightarrow \frac{5\zeta(3)}{\zeta(2)^2}.
 \end{aligned}\tag{1}
$$

The coefficients $M(n)$ and $`m_1(n)`$ differ. To recover the original residual, include $`(M(n)-m_1(n))a`$.

# 2  Small-gradient bounds

For the range specified in the [small-gradient proof](small.md), namely $`n\ge500`$, we obtain

$$
 -\rho/a\le
 \frac{(2.634+1.3\cdot .86)^2+(.906an)^2}{11.2}
 +\frac{(3.625+2.5\cdot .70)^2+(1.585an)^2}{44}
$$

For $`an\le9/4`$ the right-hand side is less than $2.574$ and $`m_1(n)>2.60`$. Two observations are crucial. In the eigenbasis of $C$ the off-diagonal entries of the two position commutators have opposite signs, and a common variable controls the diagonal entries. We give separate bounds for the [diagonal entries](diagonal.md) and for the [off-diagonal entries and diagonal correction](Z_bounds.md).

For $`13\le n\le540`$ we also carried out the [finite-size proof](finite_sizes.md). A lower bound on the gap between eigenvalues of opposite reflection parity allows us to correct approximate skew-symmetric matrices to exact solutions. This covers all of $`0<an\le32`$. The smallest recorded lower bound on $`\Delta F/a`$ is $0.19943$.

# 3  Removing the upper cutoff on the gradient

For $`R_s=R_{s,0}+aR_{s,1}`$ in (1), suppose $`\|R_{s,0}\|\le X_s,\ \|R_{s,1}\|\le Y_s`$. We use either the flows from the previous report or those in the finite-size appendix with the third argument set to true. The term $`R_{s,0}`$ has the same reflection parity as the source and $`R_{s,1}`$ has the opposite parity.

**Projection lemma.** In the space of real symmetric matrices with zero diagonal, consider the subspace

$$
 \mathcal H_\infty=\left\{\left(\frac{h_i-h_j}{(i-j)|i-j|}\right)_{i\ne j}
                                  :h\in\mathbb R^n\right\}
$$

Denote the orthogonal projection onto it by $`\Pi_\infty`$. For every $`a>0`$,

$$
 \|\Pi-\Pi_\infty\|_{\rm op}\le 4\zeta(2)/a < 6.58/a . \tag{2}
$$

Indeed, if $`[K,\operatorname{diag}(h)+U]=0`$ and $U$ has zero diagonal, then

$$
 a U_{ij}=\frac{h_i-h_j}{(i-j)|i-j|}-\frac{[C,U]_{ij}}{i-j}\quad(i\ne j).
$$

The sum of squares in each row of $C$ is at most $`2\zeta(2)`$. Hence
$`\sum_{i\ne j}|(CU)_{ij}/(i-j)|^2\le (2\zeta(2))^2\|U\|_F^2`$.
The same bound holds for $UC$, so the operator norm of $`(I-\Pi_\infty)\Pi`$ is at most $`4\zeta(2)/a`$. The matrix $K$ has simple spectrum by [§2 of the earlier report](../codex_proof/F_criterion.md). Only scalar diagonal matrices commute with it, so both spaces have dimension $n-1$. If $`\sigma`$ is the smallest singular value of the matrix of inner products between two orthonormal bases, the projection errors in the two directions both equal $`\sqrt{1-\sigma^2}`$. The square of the difference of the projections is block diagonal with respect to the range and kernel of $`\Pi`$, giving (2).

Since $`\mathcal H_\infty`$ is reflection invariant, for a pair $s,t$ of opposite parity we have $`\langle R_{s,1},\Pi_\infty R_{t,1}\rangle=0`$. Apply (2) here. Also, $`R_{s,0},R_{t,0}`$ are orthogonal, so the isometry $`2\Pi-I`$ gives a factor of $1/2$ in the bound on their projected inner product. Thus for $`a\ge4`$,

$$
 \frac{|\langle\Pi R_s,\Pi R_t\rangle|}{a}
 \le X_sX_t/8+X_sY_t+Y_sX_t+6.58\,Y_sY_t . \tag{3}
$$

This upper bound is independent of the gradient.

For $`n\ge212`$ we used the previous report’s bounds, in the order $f,v,e,d$, namely $`(X_s,Y_s)=(.469,.314),(.422,.131),(1.406,.470),(.259,.250)`$ and $`M(n)>2.16`$, obtaining $`\Delta F/a>1.02`$. For $`13\le n\le211`$ the coefficients for each $n$ give $`\Delta F/a>1.17`$. In the intermediate range $`0.10\le a\le4`$, for $`n\ge212`$ we reran the previous interval proof, and for $`13\le n\le211`$ we used the coefficients in the finite-size appendix.

# 4  Finite-width corrections and interval coverage

For small positive gradients, we add skew-symmetric matrices of width $m$ at both ends. The [proof for the edge matrices](edge.md) computes finitely many entries and applies summation by parts to the remaining infinite sums. The width $m$ imposes no upper bound on the chain length. Each row below applies to all $n$ at or above its lower bound. Each right endpoint meets the interval in the row above.

| Lower bound on $n$ | Width $m$ | Left gradient endpoint | Right gradient endpoint |
|---:|---:|---:|---:|
| 320 | 160 | .01 | .10 |
| 540 | 270 | .0035 | .01 |
| 630 | 315 | .00292 | .0035 |
| 760 | 380 | .0024 | .00292 |
| 920 | 460 | .00191 | .0024 |
| 1140 | 570 | .0015 | .00191 |
| 1480 | 740 | .00115 | .0015 |
| 1920 | 960 | .0009 | .00115 |
| 2048 | 1024 | .0008 | .0009 |
| 2750 | 1024 | .00074 | .0008 |
| 3000 | 1024 | .00067 | .00074 |
| 3300 | 1024 | .00065 | .00067 |
| 3450 | 1024 | .00064 | .00065 |
| 4096 | 1024 | .00062 | .00064 |
| 8192 | 1024 | .00055 | .00062 |
| 16384 | 1024 | .00050 | .00055 |

On each interval, the lower bound for the right-hand side of (1) divided by $a$ is at least $.01$. To overlap the small-gradient range, the upper endpoint for $`n\le540`$, namely $32/n$, or for $`n>540`$, namely $9/(4n)$, must reach the smallest applicable left endpoint. The [coverage check](check.py) verifies all $`13\le n\le3515`$. The last case gives $`3515\times.00064=2.2496\le2.25`$, whereas the next gives $`3516\times.00064=2.25024>2.25`$.

# 5  A bound independent of gradient and size

Suppose $`1/n\le a\le1/2`$. Taking the edge width to be $`\lfloor1/a\rfloor`$, the [analysis of the edge taper](taper.md) gives $`O(\sqrt a)`$ for each residual norm in (1). Hence $`\rho=O(a)`$ in this region. For $`an\le1`$ we use the bound $O(a(1+an))$ from Part I of the previous report. For $`a\ge1/2`$ the argument in §3 works with $`X_sX_t/8`$ replaced by $`X_sX_t`$. The difference of the leading coefficients is also bounded, so

$$
 \sup_{n\ge13,\ a>0}|\rho|/a<\infty .
$$

Finiteness alone does not determine the sign. To estimate the constant in the joint limit, for $`an\le6.4`$ we use a flow on the whole chain and the $C$ direction. For $`an>6.4`$ we use a flow of width $`\lfloor3.2/a\rfloor`$ and the two directions $`C,\operatorname{off}(K^2)`$. The [joint limit proof](joint.md) combines the [limiting Toeplitz approximation](symbols.md) and the [interval bounds for the integrals](limit.md) to obtain the constants $0.833$ and $1.832$ stated at the outset.

# 6  Physical implications and scope of verification

By the [earlier result on the exit-site Zeno limit](../codex_proof/F_criterion.md), if $`\Delta F>0`$ then choosing $`g=\Gamma/J=r^{-1/4}`$ makes downhill transport dominant for all sufficiently large finite exit noise ratios $r$. By [§2 of the strong-noise analysis](../beta1_threshold_proof.html), at the same $r$ we can increase the internal noise until uphill transport dominates. Thus throughout the ranges proved at the outset, for any $`J,d,\kappa>0`$ with $a=d/J$ satisfying the relevant conditions, there is no finite cutoff for reversals. This inference assumes the two earlier results. We do not rederive them here from the original steady-state equations. The condition $`\Delta F>0`$ is sufficient. We make no claim that reversals disappear in the unresolved band.

The proof combines analysis with interval arithmetic. It has not undergone verification in a proof assistant or external peer review. The [reproduction guide](README.md) lists the procedure and outputs of each check.
