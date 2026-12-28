---
title: "Investigating the last two inequalities P_n ≤ 2.58 and Q_m ≤ 2.18"
subtitle: "Numerical evidence, proved lemmas and open steps · β = 1, n = N − 1, a = d/J"
lang: en
---

**English** · [日本語](../../ja/generalN/claude_residual_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

# 0 Conclusions

This report examines the conditions in the [reduction to two sequences](../residual_proof/reduction.md),

$$
 \text{Condition I}\ P_n\le 2.58\ (n\ge 3516),\qquad
 \text{Condition II}\ Q_m\le 2.18\ (m\ge 5000)
$$

using the notation of the [previous report](../residual_proof/report.md).

**The proof for all indices remains incomplete.** I could neither establish both inequalities for every index nor give an explicit starting index. For arbitrary $`N\ge14,\ a>0`$ the claim $`\Delta F>0`$ remains unproved.

The results fall into three categories according to the strength of the evidence.

| Evidence | Result | Section |
|---|---|---|
| Proof using existing lemmas and rational checks | For $`n\ge3516,\ 0<an\le2.37`$ we have $`\Delta F/a>0.0103`$. The range of chain lengths covered for every $`a>0`$ extends from $`N\le3516`$ to $`N\le3704`$ | §3.1 |
| Proof by identities and inequalities | A polarization inequality that weakens Condition I, exact first and second moments of the weights $`\omega_{ik}`$, and an identity separating the column sums $`\delta`$ from the interior residual | §§3.2, 3.4, 4.2 |
| Numerical experiments (floating-point evidence only) | $`P_n`$ for $`n\le8192`$ stays below $1.62$. The sequence $`Q_m`$ for $`256\le m\le8192`$ stays at or below $2.05$ and decreases monotonically. Inside the open band, direct evaluation of $`\Delta F/a`$ gives at least $2.53$ | §2 |

The original inequalities and an alternative proof for $`\Delta F`$ give distinct questions.

- **Do the original inequalities hold?** They hold numerically at the tested indices with margins of at least $0.96$ for Condition I and $0.44$ for Condition II in their respective ranges. The universal statements remain unproved. I found no violating index.
- **What new range does the alternative proof for $`\Delta F`$ cover?** Only Corollary C in §3.1 extends the proved range. The left edge of the band moves from $`an>9/4`$ to $`an>2.37`$, closing the gap for $`3516\le n\le3703`$.

Section 4 identifies the main obstacle to an explicit starting index. Most of the finite-size correction comes from the column sums $`\delta`$ of the exact solution. With width $m$ their magnitude decays only as $`\|\delta\|_2\approx0.75/\sqrt{\log m}`$. That slow decay explains why adding an $o(1)$ term to the limit does not give a starting index. Numerically, the remainder converges quickly once this contribution is isolated. A uniform bound on the remainder is still missing. Section 5 lists the necessary estimates and target values.

# 1 Definitions and consistency checks

All numerical quantities follow the definitions in reduction.md.

- For $`P_n`$ I used the even flows from §7 of the [lemmas on the even component](../residual_proof/Z_bounds.md) and the exact solutions $`A,\ B/R`$, evaluated at $z=6.4/n$. Below I write $`|M|_*=\|M\|_F/\sqrt n`$ and set

$$
\begin{gathered}
 V_v^\circ=|V_v-1.5\alpha_nC|_*,\quad V_d^\circ=|V_d-\alpha_nC|_*,\quad
 f_0=|nR_{f,0}|_*,\quad e_0=|nR_{e,0}|_*,\quad f_1=|R_{f,1}|_*,\quad e_1=|R_{e,1}|_*,\\
 P_n(\tau)=V_v^\circ\sqrt{f_0^2+\tau^2f_1^2}+\tfrac12V_d^\circ\sqrt{e_0^2+\tau^2e_1^2}
\end{gathered}
$$

The quantity $`P_n`$ in reduction.md is $`P_n(6.4)`$. Here $`R_{s,0},R_{s,1}`$ denote the constant and linear terms of $`R_s`$, where $`R_f=M_f-1.778C/n,\ R_e=M_e`$.
- For $`Q_m`$ I used the candidate $`H_s`$ from §3 of reduction.md (apply a linear taper to the exact solution of width $m$ and correct the diagonal once) and $`K_0=2m`$ from §4. The candidate in [edge.py](../residual_proof/edge.py) differs slightly because it also corrects the diagonal in the interior.

**Consistency check** ([check_framework.py](check_framework.py), [output](results/check_framework.txt)). For the 16 combinations of $n=13,24,40,64$ and $an=0.5,2.25,6.4,15$, three calculations agreed to eight digits. First I used the definition $`F(a)=f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b)`$ to evaluate $`\Delta F/a`$ directly. Next I explicitly constructed the flows and the projection $`\Pi`$ to obtain $`G(s_f,s_v)-G(s_e,s_d)/2`$. Finally I evaluated $`m_1(n)+\rho/a`$. In the same cases $`|\rho|/a`$ stayed below both $`P_n(an)`$ and the polarization bound in §3.2. This checks my interpretation of the flow construction but does not prove the estimates.

# 2 Numerical experiments

These calculations use double precision without rigorous control of rounding. I approximated the candidate matrices by eigendecomposition without bounding their deviations from the exact solutions. **These results cannot prove the inequalities.**

## 2.1 The sequence $`P_n`$

See [explore_P.py](explore_P.py) and the [output](results/explore_P.txt). The last row bounds the limit using the table in §1 of the [joint limit proof](../residual_proof/joint.md).

| $n$ | $`V_v^\circ`$ | $`V_d^\circ`$ | $`f_0`$ | $`e_0`$ | $`f_1`$ | $`e_1`$ | $`P_n(6.4)`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | .47586 | .20617 | .55924 | 1.25974 | .31524 | .73754 | 1.49988 |
| 256 | .47793 | .21071 | .56527 | 1.25677 | .32613 | .74230 | 1.55121 |
| 512 | .47899 | .21344 | .56786 | 1.25080 | .33280 | .74459 | 1.58165 |
| 1024 | .47954 | .21504 | .56857 | 1.24379 | .33678 | .74568 | 1.59920 |
| 2048 | .47982 | .21594 | .56828 | 1.23676 | .33910 | .74619 | 1.60905 |
| 3516 | .47993 | .21636 | .56772 | 1.23159 | .34019 | .74638 | 1.61352 |
| 6000 | .48000 | .21662 | .56704 | 1.22684 | .34089 | .74649 | 1.61624 |
| 8192 | .48002 | .21672 | .56661 | 1.22426 | .34117 | .74652 | 1.61729 |
| Bound on limit | .481 | .218 | .555 | 1.155 | .3430 | .7471 | 1.63 |

The sequence $`P_n`$ increases toward its limit. The terms $`V_v^\circ,V_d^\circ,f_1,e_1`$ converge rapidly from below. Both $`e_0`$ and $`f_0`$ exceed their limiting values. In particular, $`e_0`$ falls only slightly as $n$ increases by a factor of 64, from $1.260$ to $1.224$. In $`P_n(6.4)`$ the contribution of $`e_0,f_0`$ is small, so $`P_n`$ stays below $2.58$ by at least $0.96$.

## 2.2 The sequence $`Q_m`$

See [explore_Q.py](explore_Q.py) and the [output](results/explore_Q.txt). The last row gives the bounds from §5 of reduction.md.

| $m$ | $`Z_f`$ | $`Z_v`$ | $`Z_e`$ | $`Z_d`$ | $`Q_m`$ |
|---:|---:|---:|---:|---:|---:|
| 128 | 3.2026 | 1.2725 | 5.3211 | 1.1227 | 2.2076 |
| 256 | 3.0371 | 1.2383 | 5.1158 | 1.0868 | 2.0446 |
| 512 | 2.9145 | 1.2152 | 4.9664 | 1.0603 | 1.9302 |
| 1024 | 2.8236 | 1.1992 | 4.8572 | 1.0408 | 1.8487 |
| 2048 | 2.7564 | 1.1879 | 4.7768 | 1.0264 | 1.7899 |
| 4096 | 2.7066 | 1.1798 | 4.7173 | 1.0158 | 1.7471 |
| 5000 | 2.6948 | 1.1779 | 4.7033 | 1.0133 | 1.7371 |
| 8192 | 2.6697 | 1.1738 | 4.6731 | 1.0079 | 1.7158 |
| Bound on limit | 2.558 | 1.147 | 4.493 | .978 | 1.62 |

The sequence $`Q_m`$ decreases. At $m=128$ it exceeds $2.18$ but falls below this threshold at the tested widths $`m\ge256`$. At the starting index $m=5000$ the margin is $0.44$. Doubling $m$ decreases the value by only about $0.04$. Section 4 explains this slow decrease.

## 2.3 Direct calculations inside the open band

The script [direct.py](direct.py) evaluates the definition directly ([output](results/direct.txt)), with $`\rho/a=\Delta F/a-m_1(n)`$. The “Band” column indicates whether the point lies in the band left open by the previous report, $`9/(4n)<a<b(n)`$.

| $n$ | $an$ | $a$ | Band | $`\Delta F/a`$ | $`m_1(n)`$ | $`\rho/a`$ |
|---:|---:|---:|:---:|---:|---:|---:|
| 3517 | 2.2501 | $`6.398\times10^{-4}`$ | Inside | 2.57643 | 2.65919 | −0.0828 |
| 4096 | 2.3 | $`5.615\times10^{-4}`$ | Inside | 2.57615 | 2.65998 | −0.0838 |
| 4096 | 2.6 | $`6.348\times10^{-4}`$ | Outside | 2.56964 | 2.65998 | −0.0903 |
| 4096 | 6.4 | $`1.563\times10^{-3}`$ | Outside | 2.49830 | 2.65998 | −0.1617 |
| 8192 | 2.3 | $`2.808\times10^{-4}`$ | Inside | 2.57879 | 2.66251 | −0.0837 |
| 8192 | 3.4 | $`4.150\times10^{-4}`$ | Inside | 2.55573 | 2.66251 | −0.1068 |
| 8192 | 4.5 | $`5.493\times10^{-4}`$ | Inside | 2.53442 | 2.66251 | −0.1281 |
| 8192 | 6.4 | $`7.813\times10^{-4}`$ | Outside | 2.50094 | 2.66251 | −0.1616 |
| 8192 | 12.8 | $`1.563\times10^{-3}`$ | Outside | 2.42502 | 2.66251 | −0.2375 |

Three points marked “Inside” satisfy $`an\le2.37`$ and now fall within Corollary C of §3.1. The residual is small and negative. The ratio $`\rho/a`$ depends almost entirely on $an$. From $n=64$ to $8192$, fixing $an=6.4$ gives values between $-0.16$ and $-0.19$. The actual residual is about one tenth of the bound of type $`P_n`$ (roughly $1.6$). There is no sign of $`\Delta F\le0`$ inside the band.

# 3 Proved results

## 3.1 Corollary C. Moving the left edge using existing constants

**Claim.** If $`n\ge3516`$ and $`0<an\le2.37`$, then $`\Delta F/a>0.0103`$.

**Proof.** The polarization argument in §3 of the [small-gradient proof](../residual_proof/small.md) still works when the weights $`2.8,\ 5.5`$ are replaced by arbitrary $`w_1,w_2>0`$. Indeed,

$$
 -\frac{\rho}{a}\le
 \frac{|\Pi_\perp(nM_f-w_1V_v)|_*^2}{4w_1}+\frac{|\Pi_\perp(nM_e+w_2V_d)|_*^2}{8w_2}
$$

follows simply by applying $`\langle\Pi u,\Pi v\rangle\ge-\|\Pi(u-wv)\|^2/(4w)`$ to the pairs $`(nM_f,V_v)`$ and $`(nM_e,-V_d)`$. Since $`\Pi_\perp C=0`$, we can write

$$
 nM_f-w_1V_v\equiv(B_f-1.5V_v-1.105C)-(w_1-1.5)(V_v-.45C)+an\,W_f
$$

where the first two terms are even under reflection and $`W_f`$ is odd. Equations (3) and (4) and the bounds in §3 of that appendix ($`n\ge500`$) give

$$
 -\frac{\rho}{a}\le
 \frac{(2.634+.86|w_1-1.5|)^2+(.906\,an)^2}{4w_1}
 +\frac{(3.625+.70|w_2-3|)^2+(1.585\,an)^2}{8w_2}.
$$

With $`(w_1,w_2)=(2.95,5.8)`$ and $an=2.37$ the right side is less than $2.64355$. It increases with $an$.

For the leading coefficient, the same rearrangement as in §1 of small.md gives, for $`n\ge n_0`$,

$$
 m_1(n)\ge\frac{2}{\zeta(2)^2}\left(3-\frac{4H_{n_0}}{n_0R_{n_0}}\right)\sum_{i\le n_0}\frac{H_{i-1}}{i^2}
$$

With $`n_0=3516`$ and $`\zeta(2)\le R_{n_0}+1/(n_0+\tfrac12)`$ the right side exceeds $2.6539$. The difference exceeds $0.0103$. $`\square`$

[corollary.py](corollary.py) checks this with rational arithmetic alone ([output](results/corollary.txt)). No new interval or matrix calculations are involved. For $`n\ge3450`$ the previous table already covers $`a\ge0.00064`$, and $`2.37/n\ge0.00064`$ holds for $`n\le3703`$. Thus

- **The range covered for all $`a>0`$ extends to $`14\le N\le3704`$.**
- Any counterexample must lie in the band $`n\ge3704,\ 2.37/n<a<b(n)`$.

This corollary depends on the results in small.md, [diagonal.md](../residual_proof/diagonal.md) and Z_bounds.md. I did not recheck their proofs or rerun the interval calculations. Recomputing the same interval constants specifically for $`n\ge3516`$ should extend the range a little further, but I have not tried it.

## 3.2 Lemma A. Polarization weakens Condition I

This is equation (2) in joint.md at finite $n$.

**Lemma A.** For $`n\ge2`$ and $`a>0`$, put $`C_{*,n}=\langle R_{f,0},R_{v,1}\rangle-\tfrac12\langle R_{e,0},R_{d,1}\rangle`$, where $`R_{v,1}=V_v-1.5\alpha_nC,\ R_{d,1}=V_d-\alpha_nC`$. Then

$$
 \left|\frac{\rho}{a}-\frac{C_{*,n}}2\right|\le
 \frac12\Big(\|R_f(a)\|\,\|R_{v,1}\|+\tfrac12\|R_e(a)\|\,\|R_{d,1}\|\Big).
$$

Consequently, if $`0<an\le\tau`$,

$$
 \frac{|\rho|}{a}\le\widetilde P_n(\tau):=\frac{P_n(\tau)+|C_{*,n}|}{2}
 \le\widehat P_n(\tau):=\frac{P_n(\tau)+P_n(0)}2\le P_n(\tau).
$$

**Proof.** Using the exact solutions for the odd sources gives $`M_v=aV_v,\ M_d=aV_d`$, with no constant term. Since $`\Pi_\perp C=0`$,
$`\rho=a\big(\langle\Pi_\perp R_f,\Pi_\perp R_{v,1}\rangle-\tfrac12\langle\Pi_\perp R_e,\Pi_\perp R_{d,1}\rangle\big)`$.
For the orthogonal projection $`\Pi_\perp`$ we have $`\langle\Pi_\perp u,\Pi_\perp v\rangle=\tfrac12\langle u,v\rangle+\tfrac12\langle u,(2\Pi_\perp-I)v\rangle`$, and $`2\Pi_\perp-I`$ is an isometry. Under reflection $`R_{f,0},R_{e,0},R_{v,1},R_{d,1}`$ are even and $`R_{f,1},R_{e,1}`$ are odd. Thus $`\langle R_f(a),R_{v,1}\rangle=\langle R_{f,0},R_{v,1}\rangle`$ is independent of $a$. To check parity, the exact solution satisfies $U'=-U$ and the position satisfies $x'=-x$, making $`V_s=[X,U]`$ and $`\{x,U\}`$ even. The diagonal $`z_i`$ in §7 of Z_bounds.md is reflection invariant, so its cumulative sum satisfies $`y_{n-k}=-y_k`$ and the correction matrix $Y$ is even as well. The commutator of an even flow with $X$ is odd. The last chain of inequalities follows from Cauchy–Schwarz and $`\|R_s(a)\|^2=\|R_{s,0}\|^2+a^2\|R_{s,1}\|^2`$. $`\square`$

The numerical results below use floating point as in §2.

| $n$ | $`C_{*,n}`$ | $`P_n(0)`$ | $`\widetilde P_n(6.4)`$ | $`\widehat P_n(6.4)`$ | $`\widetilde P_n(12.8)`$ |
|---:|---:|---:|---:|---:|---:|
| 128 | −.0373 | .3960 | .7686 | .9479 | 1.4788 |
| 1024 | −.0359 | .4064 | .8176 | 1.0028 | 1.5779 |
| 3516 | −.0359 | .4057 | .8247 | 1.0096 | 1.5928 |
| 6000 | −.0360 | .4051 | .8261 | 1.0107 | 1.5957 |
| 8192 | −.0360 | .4047 | .8267 | 1.0110 | 1.5969 |

The values of $`C_{*,n}`$ agree with the limiting interval $(-.039,-.035)$ in joint.md. **Condition I can be replaced by $`\widetilde P_n(6.4)\le2.58`$.** The quantity on the left is about $0.83$. The ratio of the threshold to the bound increases from $1.6$ to $3.1$. Up to roughly $`an\le20`$, the same expression stays below $2.58$ (numerical values at $n=3516$). This improves the reduction but supplies no uniform bound in $n$.

## 3.3 A sharper version of Condition II

Equation (4) in the [edge correction](../residual_proof/edge.md) uses polarization under sign conditions (2). The quantity $`Q_m`$ in reduction.md uses only the triangle inequality. Applying (4) over the same range $`n\ge2m,\ 3.199<am\le3.2`$ substantially relaxes the accuracy requirements. The floating-point results from [edge_sharp.py](edge_sharp.py) ([output](results/edge_sharp.txt)) give the margin obtained by subtracting the upper bound from $M=2.19$.

| $m$ | $`\langle A_b,Q\rangle`$ | $`\langle A_d,Q\rangle`$ | (2) line 2 | (2) line 3 $/m$ | Margin in (4), $am=3.2$ | Margin for $Q$, $am=3.2$ | Margin in (4), $am=1.18$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | −4.194 | 7.363 | 1.529 | 3.581 | +1.394 | +0.357 | +0.708 |
| 4096 | −4.481 | 7.651 | 1.578 | 3.590 | +1.471 | +0.448 | +0.854 |
| 5000 | −4.503 | 7.674 | 1.581 | 3.590 | +1.478 | +0.457 | +0.869 |

All margins use $n=2m$. The respective sign requirements are $`\ge-6,\ \ge5.5,\ \ge0,\ \ge0`$, and all hold in these tests. Matching leading terms suggests that the first two limits are $`\langle Q_0,D_b\rangle/\alpha^2,\ \langle Q_0,D_d\rangle/\alpha^2`$, which the table in joint.md bounds from below by $-4.81$ and $7.65$ respectively. I have not proved this correspondence.

Even at $n=2m$, equation (4) keeps a positive margin down to $`am\approx0.8`$. In the band $`n\ge3704,\ a>2.37/n`$, taking $`m=\min(\lfloor n/2\rfloor,\lfloor3.2/a\rfloor)`$ gives $`n\ge2m,\ m\ge1852,\ 1.18<am\le3.2`$. The right side of (4) is convex in $a$ and nonincreasing in $n$. Thus the following condition would suffice.

> **For every $`m\ge1852`$, equation (2) of edge.md holds, and at $n=2m$ and $`am\in\{1.18,\ 3.2\}`$ the upper bound in (4) is at most $2.18$.**

This would cover the whole band without Condition I. Numerically $am=1.18$ is the more restrictive endpoint (rightmost column). This too is a reduction. I have not shown the condition for all $m$.

## 3.4 Lemma B. Moments of the weights

Section 3 of [matrix limits](../residual_proof/symbols.md) writes the quantity $`b_i`$ determining the diagonal entries as an average of divided differences with nonnegative weights $`\omega_{ik}=2w_{ik}p_k/((n-1)p_i)`$ whose row sums equal 1. Equation (6) gives only the sum weighted by $`p_i^2`$. Here are formulas for each $i$. Write $`u_i=v_i^{\mathsf T}\mathbf1`$, $`b_i^\eta=v_i^{\mathsf T}\eta`$ and $`\delta_{ik}=\lambda_i-\lambda_k`$.

**Lemma B.** For every $i$,

$$
 \sum_k\omega_{ik}\delta_{ik}=\frac{2(u_i-p_i)}{(n-1)p_i},\qquad
 \sum_k\omega_{ik}\delta_{ik}^2=\frac{2(H_{n-1}u_i+b_i^\eta)}{(n-1)p_i}.
$$

**Proof.** Equation (13) of [Part I](../toeplitz_proof/report.md) gives $`G_{ik}=\delta_{ik}w_{ik}`$ and $`\delta_{ik}^2w_{ik}=u_ib_k^\eta+b_i^\eta u_k`$ in the eigenbasis. Substitute $Gp=u-p$, $`\sum_kb_k^\eta p_k=\eta_1=H_{n-1}`$ and $`\sum_ku_kp_k=1`$. $`\square`$

Multiplying the second equation by $`p_i^2`$ and summing recovers (6) of symbols.md. I tested the identities with [identities.py](identities.py) for $n=50,200,800$ to accuracy $`10^{-12}`$ ([output](results/identities.txt)). The same record gives the first absolute moment. For the central mode at $n=800$ this moment is small, $`\sum_k\omega_{ik}|\delta_{ik}|\approx0.012`$, yet the square root of the second moment is $0.07$, indicating heavy tails. The second moment alone gives a loose bound on the difference between $`b_i`$ and its limit $`\beta(\lambda_i)`$. A pointwise bound on the first absolute moment $`2(|G|p)_i/((n-1)p_i)`$ would sharpen it. Equation (18) in Part I only estimates the sum of squares, with no explicit constant.

# 4 Structure of finite-size corrections

I measured the three requested ingredients separately, namely the weighted norm, edge leakage and the diagonal correction.

| Ingredient | Measurement ($`m=1024\to4096`$) | Assessment |
|---|---|---|
| Weight in the weighted norm | $`\sqrt5\,\lvert F[X,W]F\rvert_*/\lvert[X,W]\rvert_*`$ for $b$ gives $`0.9991\to0.9997`$ | The weight $1/5$ is nearly exact even at finite $m$ |
| Diagonal correction | $`\sqrt m\,\lVert\operatorname{off}[C,Y]\rVert`$ for $b$ gives $`0.053\to0.038`$ ($m=2048$), versus a leading term of $5.11$ | A relative error of order $`1/\sqrt m`$ poses no difficulty |
| Interior constant term | $`\sqrt m\,\lVert A_{b,0}\rVert=5.114\to5.104`$, limiting value at most $5.017$ | 2% above the limit and decreasing slowly |
| Edge leakage | $`\sqrt m\,t_b=1.137\to0.973`$, limit $0$ | Slowest decay |

The two slowly decaying terms have the same origin.

## 4.1 Column sums δ

In §3 of [tapering at the edge](../residual_proof/taper.md), $`\delta=W^{\mathsf T}\mathbf1-\ell+\ell_\mathrm{rev}`$ for $U=A$ is the vector of column sums of the exact solution, $`A^{\mathsf T}\mathbf1`$. Its semi-infinite limit is $0$. At finite $m$ we find

| $m$ | 256 | 1024 | 2048 | 4096 |
|---|---:|---:|---:|---:|
| $`\lVert\delta_b\rVert_2`$ | .3150 | .2875 | .2761 | .2659 |
| $`\lVert\delta_b\rVert_2\sqrt{\log m}`$ | .742 | .757 | .762 | .767 |
| $`\lVert\delta_d\rVert_2`$ | .0994 | .0898 | .0859 | .0825 |

so the decay rate is only $`1/\sqrt{\log m}`$ ([leak.py](leak.py), [output](results/leak.txt)). The vector $`\delta`$ is odd under reflection and concentrated at the ends. In fact $`\|F\delta\|_2^2\le\|\delta\|_2^2/2`$ is nearly an equality to three digits ([output](results/delta_part.txt)).

## 4.2 Column sums explain the excess in the interior

Splitting $`GW=S-K+\mathbf1(\ell+\ell_\mathrm{rev})^{\mathsf T}`$ from §2 of taper.md into partial sums from above and below for each row gives the following identity.

$$
 (S-K)_{ij}=\Theta_{ij}-\operatorname{sgn}(j-i)\,\delta_j,\qquad
 \Theta_{ij}=\begin{cases}
 2\sum_{k<i}W_{kj}+W_{ij}-2\ell_j& i<j,\\
 -2\sum_{k>i}W_{kj}-W_{ij}-2\ell_{m+1-j}& i>j,
 \end{cases}
$$

The diagonal satisfies $`\Theta_{jj}=(S-K)_{jj}`$. Since the term $`-\operatorname{sgn}(j-i)\delta_j`$ has constant magnitude throughout column $j$, its contribution to $`\|S-K\|_F^2`$ is of order $`m\|\delta\|_2^2`$. In $`\Theta`$, far from the diagonal, only distant entries of $W$ and a term of size $1/j$, namely $`\ell_j`$, remain.

To compare the two forms, consider the quantity with limit $`\|D_U\|_2`$ given by $`d(M)=\sqrt{3/m}\,\|MF+FM^{\mathsf T}\|_F/2`$ ([delta_part.py](delta_part.py), [output](results/delta_part.txt)).

| $m$ | $d(S-K)$, $b$ | $`d(\Theta)`$, $b$ | $d(S-K)$, $d$ | $`d(\Theta)`$, $d$ |
|---:|---:|---:|---:|---:|
| 256 | 1.35601 | 1.31411 | .52844 | .51338 |
| 1024 | 1.34958 | 1.31796 | .53262 | .52351 |
| 2048 | 1.34688 | 1.31864 | .53331 | .52568 |
| 4096 | 1.34449 | 1.31896 | .53351 | .52691 |
| Upper bound on $`\lVert D_U\rVert_2`$ | 1.32070 | 1.32070 | .53148 | .53148 |

Using $S-K$ directly gives values above the limit. For $b$ the excess at $m=4096$ is still 1.8%. For $d$ the values at $`m\ge1024`$ exceed the upper bound on the limit. Removing the $`\delta`$ term gives $`\Theta`$, which approaches the limit **from below**. At $m=4096$ the discrepancy for $b$ is only 0.13% and for $d$ only 0.9%. The identity is exact. The table is numerical.

## 4.3 Column sums also dominate edge leakage

I measured the three terms in (2) of taper.md separately. The table gives the norms multiplied by $`\sqrt m`$.

| $m$ | Second term ($`\delta`$), $b$ | Upper bound $`\lVert\delta\rVert/\sqrt2`$ | Third term, $b$ | Bound in taper.md (3) |
|---:|---:|---:|---:|---:|
| 256 | .2083 | .2228 | .0714 | .5878 |
| 1024 | .1902 | .2033 | .0455 | .5856 |
| 2048 | .1826 | .1952 | .0358 | .5853 |
| 4096 | .1759 | .1881 | .0280 | .5851 |

The second term almost attains its bound and accounts for most of the leakage. The third term decays as $`\log m/\sqrt m`$, whereas its bound in (3) of taper.md is independent of $m$. At $m=4096$ the bound is 21 times the actual value. Using (3) directly, for $s=b$ the leakage $`t_b`$ reaches about 70% of the interior term $`u_b`$, increasing $`x_b`$ by a factor of about 1.3. The effect is even larger for $v$ and pushes $`Q_m`$ above $2.18$.

## 4.4 An explicit but insufficient bound on the column sums

Section 3 of taper.md gives the components in the eigenbasis of $`C_m`$. For $`\delta_b`$ these are $`2p_i^2/x_i`$ on odd modes and $0$ on even modes. Equations (7), (4) and (5) of Z_bounds.md give

$$
 \|\delta_b\|_2^2=\sum_{\sigma_i=-1}4p_i^2P_i^2\le
 \frac1m\sum_{\sigma_i=-1}\Big(2-\frac{z_i}2\Big)z_i\,r_*(z_i)^2\,d_-(z_i)
$$

for $`m\ge500`$. The right side is finite and independent of $m$. Converting it to an angular integral gives approximately $0.29$ (floating-point estimate). Thus the earlier lemmas yield a uniform bound of about $`\|\delta_b\|_2\lesssim0.54`$. This is twice the observed $0.27$ and does not decrease with $m$. In the definition of $`d_-`$ in §4 of Z_bounds.md, the minimum row sum $`M_b`$ at fixed $z$ grows like $`\log m`$. This route should give decay of order $`1/\log m`$, but I have not worked out the constants.

# 5 Open steps

Both approaches require new estimates uniform in $n$ or $m$. Below I compare the measurements, existing rigorous bounds and sufficient targets.

## 5.1 Small gradients (alternative to Condition I)

By Lemma A and $`\widehat P_n`$, proving the six bounds below for every $`n\ge3516`$ would give, for $`0<an\le6.4`$, the estimate $`|\rho|/a<2.29`$ and hence $`\Delta F/a>0.36`$ ([targets.py](targets.py) checks this in rational arithmetic, [output](results/targets.txt)).

| Quantity | Measured ($n=3516$) | Rigorous bound ($`n\ge500`$) | Sufficient target |
|---|---:|---:|---:|
| $`V_v^\circ=\lvert V_v-1.5\alpha_nC\rvert_*`$ | .480 | .86 (coefficient $.45$) | .60 |
| $`V_d^\circ=\lvert V_d-\alpha_nC\rvert_*`$ | .216 | .70 (coefficient $.30$) | .32 |
| $`f_1=\lvert R_{f,1}\rvert_*`$ | .340 | .906 | .45 |
| $`e_1=\lvert R_{e,1}\rvert_*`$ | .746 | 1.585 | .95 |
| $`f_0=\lvert nR_{f,0}\rvert_*`$ | .568 | 1.82 | 1.82 |
| $`e_0=\lvert nR_{e,0}\rvert_*`$ | 1.232 | 2.41 | 2.41 |

The last two follow from existing lemmas. For $`nR_{f,0}=D_f+n[C,Y_f]`$ and $`D_f=L_f-1.778C`$, applying $`\|D+n[C,Y]\|_F\le\sqrt{1+\pi^2/8}\,\|D\|_F`$ from §3 of small.md and (1) of Z_bounds.md gives $`f_0\le1.495\,(\sqrt{1.45}+0.013)<1.82`$. Similarly $`e_0\le1.495\,(1.6+3.6/499)<2.41`$. The first four are still missing.

1. **$`V_v^\circ,V_d^\circ`$.** We need to bound the mean squares of diagonal entries such as $`d_i-\alpha\lambda_i`$ in the eigenbasis by factors of 1.25 to 1.5 times their limiting values. The bound in diagonal.md is loose because the interval (8) for $`b_i`$ is wide. Keeping $`b_i`$ close to $`\beta(\lambda_i)`$ requires two ingredients. At finite $m$ we need two-sided bounds on $`q'_{m,\sigma}/q_{m,\sigma}`$ using trial polynomials of higher degree than the degree-one choice in diagonal.md. We also need the pointwise estimate on the first absolute moment discussed after Lemma B.
2. **Position weights for $`f_1,e_1`$.** The mean square of the weights tends to $1/3$. To use this at finite $n$ we need an effective bound showing that the second position moment of the eigenvector, $`v_i^{\mathsf T}x^2v_i`$, lies close to $`n^2/12`$. Dropping the weights gives $`f_1\le.68,\ e_1\le1.45`$ (essentially using $`|V_d|_*,|V_b|_*`$ unchanged). Even tightening the other estimates to $`V_v^\circ\le.56,\ V_d^\circ\le.28`$ would then cover only $`an\le5.5`$, as the same script shows.

## 5.2 Edges (Condition II or the alternative in §3.3)

For the exact solution of width $m$ we need the following estimates for every $`m\ge m_0`$. The starting index $`m_0`$ is $5000$ for Condition II and $1852$ for §3.3.

1. **Weighted norm of $`\Theta`$.** We need $`d(\Theta)\le(1+\varepsilon)\|D_U\|_2`$. Numerical convergence from below suggests this may hold even for $`\varepsilon=0`$, but there is no proof.
2. **Constant for $`\delta`$.** Reduce the bound $0.54$ in §4.4 to a value near the measurements.
3. **Third leakage term.** Replace (3) in taper.md with a tighter bound. The measurements are between $1/8$ and $1/21$ of (3).
4. **Weight $1/5$ of the linear term and global norm $`|[X,W]|_*`$.** The latter is of the same type as $`V_d^\circ`$ in §5.1.
5. **Sign conditions in edge.md (2)** for the sharper form. The limiting inner products are known, but lower bounds at finite $m$ are missing.

To gauge the allowable error, I computed how much we can multiply all of $`x_s,\ y_s,\ t_s`$ by the same factor while keeping the upper bound at most $2.18$ for $n=2m$ (last line of edge_sharp.py). At $m=5000$ the triangle inequality alone permits a factor of $1.16$. With (4) of edge.md, at $am=3.2$ the factor is $1.98$ and at $am=1.18$ it is $1.39$. At $m=1024$ the respective factors are $`1.12,\ 1.88,\ 1.30`$.

## 5.3 Work outside this investigation

- Extending the finite range. Integer arithmetic in edge.py is restricted to $`m\le1024`$. Increasing $m$ would add rows to the table while leaving an infinite band as $`a\to0`$, so I gave it lower priority. In the output of edge_sharp.py, estimate (4) at width $m$ keeps a positive margin for $`n\ge2m`$ down to $`am\approx0.8`$ and for $`n\ge16m`$ down to $`am\approx0.5`$.
- Rechecking existing proofs in residual_proof and toeplitz_proof or rerunning interval calculations.
- Verification with a proof assistant.

# 6 Reproduction

I used Python 3.13 and NumPy 2.5. [corollary.py](corollary.py) and [targets.py](targets.py) use only the standard library and check the inequalities in rational arithmetic. All other calculations are floating-point experiments.

~~~text
python -X utf8 -B corollary.py
python -X utf8 -B targets.py
python -X utf8 -B check_framework.py
python -X utf8 -B identities.py 50 200 800
python -X utf8 -B explore_P.py 128 256 512 1024 2048 3516 6000 8192
python -X utf8 -B explore_Q.py 128 256 512 1024 2048 4096 5000 8192
python -X utf8 -B edge_sharp.py 5000
python -X utf8 -B leak.py 256 1024 2048 4096
python -X utf8 -B delta_part.py 256 1024 2048 4096
python -X utf8 -B diag_corr.py 256 1024 2048
python -X utf8 -B direct.py 8192 2.3 3.4 4.5 6.4 12.8
~~~

A run with $n$ or $m$ equal to $8192$ takes a few minutes and uses about 10 GB of memory. See [results](results/) for the saved output.
