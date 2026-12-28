---
title: "Review of the proof for all chain lengths and gradients (theta_proof)"
subtitle: "Checking the argument, rerunning the calculations and testing the bounds against the matrices · β = 1, n = N − 1, a = d/J"
lang: en
---

**English** · [日本語](../../ja/generalN/claude_theta_review/report.md) · [Project overview](../../README.md) · [HTML](report.html)

# 0 Conclusions

I reviewed the claim in [theta_proof/report.md](../theta_proof/report.md) that

$$
 N\ge14,\quad a>0\quad\Longrightarrow\quad \frac{F(-a)-F(a)}{a}\ge0.01
$$

with particular attention to the proof for the newly covered band

$$
 n\ge14034,\qquad an>6.75,\qquad 0<a<0.000481\qquad\Longrightarrow\qquad \Delta F/a>0.33
$$

in [finish.md](../theta_proof/finish.md), [theta.md](../theta_proof/theta.md), [weighted_v.md](../theta_proof/weighted_v.md), [correction.md](../theta_proof/correction.md) and [alt.md](../theta_proof/alt.md).

**Within the scope of this review I found no error, logical gap or counterexample that would invalidate the proof.** I followed the equations in the five new documents line by line, checked that the verification scripts matched the equations in the text and compared every tabulated upper bound with a value computed from the matrices themselves. No measured value exceeded its bound.

The checks fall into three categories, with different levels of assurance.

| Type of check | Scope | Section |
|---|---|---|
| Traced the argument | Coverage of all cases, all sections of finish.md and theta.md, alt.md, correction.md, §§1 and 3–5 of weighted_v.md, correspondence of the five verification scripts with the text, and why the upper bounds do not worsen as the width $m$ increases | §3 |
| Reran and matched saved output | Six new checks (check.py) and eleven earlier ones (previous.py) | §2 |
| Compared with the matrices and found no discrepancy (floating-point evidence only) | All table entries for widths $m=6652$ and $8192$, residual formulas and signs on the full chain, integral constants for the limiting symbols, the small-gradient formulas and $`\Delta F/a`$ inside the band | §4 |

Three limitations preclude an unqualified claim that the problem is settled. All concern the scope of verification.

1. **I have yet to recheck all the proofs of the earlier analytical lemmas.** I tested the statements used here numerically (§4.4). Proofs still to review include those in [Z_bounds.md](../residual_proof/Z_bounds.md), [diagonal.md](../residual_proof/diagonal.md) and §2 of [Part I](../toeplitz_proof/report.md). See §7 for the list.
2. **The uniform result for all $`m\ge6652`$ relies on an argument in the text that the upper bounds do not increase with $m$.** The formulas I examined support that statement (§3.6). It would be safer to check it in the code as well.
3. **There has been no verification in a proof assistant or external peer review.** The report itself makes this explicit.

The numerical evidence suggests a considerable margin. Inside the band, direct evaluation of $`\Delta F/a`$ gives values between $2.48$ and $2.50$, roughly seven times the proved lower bound of $0.33$.

# 1 Review method

The question was whether the proof had any gaps. I therefore looked for ways in which the argument might fail.

- **Reconstruct the objects independently.** I built the residuals, candidate matrices and limiting symbols from their definitions without using the proof scripts. In some cases I also checked that two definitions of the same quantity agreed, namely $`D^s+[C,H_s]`$ from §3 of [reduction.md](../residual_proof/reduction.md) and $`\operatorname{off}(E+[C,\mathcal T_s]+[C,Y(h)])`$ from finish.md.
- **Compare bounds with measured values.** I tested bounds claimed for every $`m\ge6652`$ against values obtained from the exact solutions at $m=6652$ and $8192$. One violation would invalidate the table. An absence of violations does not prove it.
- **Check signs and coefficients on the full chain.** For the inner products whose signs survive polarization (finish.md §4), I constructed the full residuals and tested both the leading expression and the error bounds.
- **Compare the scripts with the text.** I read the interval arithmetic code to check that it actually tests the formulas given in the text.

I did not reimplement the internals of the interval and rational arithmetic, including rounding in Arb and the error estimates for conversion to integers. I only verified that reruns matched the saved records. The line-by-line review reflects my own reading, which may have missed something.

# 2 Rerunning the checks

| Command | Result |
|---|---|
| `python -X utf8 -B check.py` (theta_proof) | All six checks (alt, weighted_v, correction, theta, finish, sanity) passed and matched the saved output line by line |
| `python -X utf8 -B previous.py` (theta_proof) | Seven checks in residual_proof and four in delta_proof matched the saved output and passed |

I reimplemented the combination of bounds in [finish.py](../theta_proof/finish.py) using mpmath at 50 digits without interval arithmetic ([assemble.py](assemble.py), [output](results/assemble.txt)). The same inputs give

$$
 \text{sum of products of norms}=3.05325,\qquad \text{loss from mixed terms}=0.71720,\qquad
 2.219-\frac{3.05325+0.71720}{2}=0.33378
$$

in agreement with finish.txt. I verified the lower bound on the leading coefficient, $`M(n)>2.219`$ for $`n\ge10000`$, using rational arithmetic. The value is $2.21908$, so the bound holds by a margin of only $`8\times10^{-5}`$.

# 3 Checking the argument

## 3.1 Do the cases cover all parameter pairs?

I checked that the gradient intervals in the four rows of the table in [theta_proof/report.md](../theta_proof/report.md) join without gaps.

- For $`n\ge14034`$ the three ranges $`a\le6.75/n`$ (small gradients), $`6.75/n<a<0.000481`$ (the present proof) and $`a\ge0.000481`$ (width-1024 certificate) cover all $`a>0`$. For the third range, the first five rows of the table in [coverage.md](../delta_proof/coverage.md), with lower endpoints from $12000$ to $14000$, cover $`[0.000481,0.00055]`$. The rows for $`N\ge8193`$ and $`N\ge16385`$ in the [earlier table](../residual_proof/report.md) cover everything above it.
- For $`13\le n\le14033`$, §2 of [coverage.md](../delta_proof/coverage.md) leaves no gap. At the left endpoint $u$ of each row, $`\lfloor6.75/u\rfloor`$ is at least the lower limit of the next row.
- Inside the new band, $`m=\lfloor3.2/a\rfloor`$ implies $`m\ge6652`$, $`3.199<am\le3.2`$, $`n>(135/64)m`$ and $`m/(n-1)<0.475`$. I checked all four inequalities.

## 3.2 Combining the two ends in finish.md

The final inequality is

$$
 \frac{\Delta F}{a}\ \ge\ M(n)+\frac{C_*}{2}-\frac{\|R_f\|\|R_v\|+\|R_e\|\|R_d\|/2}{2a}
$$

and uses only the fact that for an orthogonal projection $`\Pi`$, the operator $`2\Pi-I`$ is an isometry. I checked the following steps individually.

- **Polarization and parity.** Under reflection $`R_{s,0}`$ has the same parity as the source and $`R_{s,1}`$ has the opposite parity. Hence $`\|R_s\|^2=\|R_{s,0}\|^2+a^2\|R_{s,1}\|^2`$, and only cross terms between the constant and linear parts contribute to $`C_*`$.
- **Normalization.** I checked $`\widehat A_s=m\alpha_mA_{s,0}`$ and $`\widehat B_s=\alpha_mB_{s,0}`$, how the full-chain coefficient $`\alpha_n`$ enters the ratios $`\xi=\alpha_n/\alpha_m\le1`$ and $`\theta=\alpha_n/\alpha_\infty<1.0001`$, and how the even cross term becomes $`-4r_*\xi\theta\langle Q,\widehat A\rangle_*`$.
- **Equation (1).** The truncation identity reduces $`\widehat A_s`$ to $`\operatorname{off}\big((m/L)\{\mathcal L(M_s)+2D_1-(D_2-D_2')/L\}+m[C,Y(h)]_0\big)`$.
- **Finite-width error $`d_s^*`$ in the divided difference.** I rederived $`|(D_1)_{ij}|\le2\tau_s\alpha_m/(ij)`$ and $`|(D_2)_{ij}-c|\le4\tau_s\alpha_m/j`$ for each of $b,d,v$ from forward differences and the derivative on the diagonal.
- **Three inner products in §2.** I checked $`\langle Q,\mathcal L(T_s)\rangle_*=\langle Q,T_s\rangle_*`$, the bound on the weights $`\nu_j`$ given by $`0\le\mu_2-\nu_j\le(m/2L)\min(j/m,1)`$ and the coefficient range implied by $`f_if_j(f_i+f_j)\le f_i^3+f_j^3`$, namely $`[0,2\mu_3]`$. I also rederived the expression for $`z_*`$ by integral comparison.
- **$`X,Y^*,E,J^*`$ in §3.** The two squares do not overlap. Only $`D^s`$ enters from the other end and its norm is at most $`c_s/m`$. The triangle inequality applies outside the squares.
- **Cancellation in §4.** Substituting $v=d+b/2$ reduces four inner products to $`-4\langle\widehat A_d,\widehat B_d\rangle_*`$ alone. I verified that the other factor in the pairing becomes $`\widehat B_b+\widehat B_d`$ and that the upper bounds go in the right direction when $`q_A<0`$ and $`a_B>0`$.

All these steps agreed with the text. Section 4.2 also checks them numerically on the full chain.

## 3.3 The interior constant term in theta.md

This document has the most intricate argument. I followed it section by section.

- **§1.** I checked the off-diagonal expression in the eigenbasis of $`K_s`$, namely $`O_{s,ij}=\epsilon_s2x_ih_j(H_j-H_i)/\Delta`$, the bound $`N_s`$ for nearby pairs, the remainder after replacing the distant pairs by the one-sided sum $J$ (the remainder is $`B_s`$), and the representation of the odd block in terms of column sums $`\delta_s`$. The constant $0.501$ follows because the same-sign sum $`\sum h_i^2`$ equals $`1/2\pm H_m/((m+1)R_m)`$.
- **§2.** To improve the increment bound $`D\le a_*t`$, the argument obtains a constant for $`z\ge1/4`$ of $3.08$. In $c(b)$ it uses the minimum row sum for the first $`\lceil b/8\rceil`$ terms and column-sum estimate (1) for the rest. Substitution at $m=6652$ gave $3.0724$. The cancellation by averaging in (2) requires the quadratic, even for $`\Delta\le G`$, to be at least $1$. This follows under the condition $`d\ge2G`$. It also requires $`D\ge d`$, which follows from $u=d+2$ and (1). I checked both. Monotonicity in $D$ justifies the substitution $`D=a_*t`$.
- **§3.** For $b,d$ the rank-one term and the nearby pairs have the same sign, so the cross term is nonpositive.
- **§4.** I checked the diagonal error $`\gamma_s`$, both bounds on $`k_s'`$ and the compression error. The bounds on the means of the second and fourth powers of $q$, namely $`13,\ 633`$, agree with the values of $`\int_0^1(1-2\log x)^jdx`$.
- **§5.** I rederived $`F^2=I/4+W+W^2`$, $`\|[C,W^2]\|_F^2=m(m-2)(m+1)/(6L^3)`$ and $`x_+^{\mathsf T}(I/4+W^2)p_+=1/2`$.

**Of the numerical columns in the table in theta.md, only the second column $`d(M_s)`$ and the third column enter the final inequality.** The $`d(\Theta_s)`$ column and [alt.md](../theta_proof/alt.md) (the rank-one approximation to the column sums, $`J'_+`$ and $`o'_s`$) play no role in finish.md. These results stand on their own. Even an error here would leave the final conclusion intact. I found no error in either.

## 3.4 alt.md, correction.md and weighted_v.md

- **alt.md.** I rederived $`\mathcal E=\|\delta\|^2+\|\widetilde\eta\|^2-2\langle\eta,\widetilde\eta\rangle`$ and $`|P-\mathbf1\widetilde\eta^{\mathsf T}|_*^2=(L/m)\mathcal E+\|\widetilde\eta\|^2/m`$ and the bounds on the divided differences, $`a_ia_j+(a_i-a_j)^2/12`$ and $`\mathcal E\le(2/L)\{(5/6)A+(M/12)(1+H_LA)\}`$.
- **correction.md.** I checked $`-2\|d\|^2=\langle\mathcal OV,[C_m,Y(y)]\rangle`$ and $`\|d\|\le\sqrt{1+\pi^2/8}\,\|\mathcal OV\|`$, the coefficients $`a_i,\beta_i`$ in the difference decomposition (2), the bounds $`A_s=(0.83,0.208,0.35)`$ and $`B_s=(1.916,0.70,0.78)`$, the expansion $`f_if_j=g_k^2+g_k(2t-p)/L-t(p-t)/L^2`$ of the combined sequence and the sum of its coefficients. To bring $`A_v`$ within the bound one must use the opposite signs of $b$ and $d$. The text does so and obtains $0.35$.
- **weighted_v.md.** I rederived the nearby-pair estimates in §1 (for $d$ the concavity of $`\log\Phi`$ improves the slope bound) and the inequalities $`q_-\le Q\le1/r\le q_+`$ and $`|q_\sigma-Q|\le2sQ^2/(1-2sQ)`$ in §3. I checked that the fifth derivative is the first derivative multiplied by $`1-30v+120v^2\in[-0.875,1]`$ with $v=u(1-u)$, then rederived the central-difference error, the second-moment formula, the diagonal error in §4 and the bound $`\sum_i\|(z_i-x)\widehat v_i\|^2\le6`$ in §5. Independent quadrature confirmed the numerical constants in §2 ($`q'<1.1`$, $`|q''|<0.18`$ and $`|Y_s'|\le A_s+B_se^{-\lambda}`$, [output](results/slopes.txt)).

## 3.5 Do the verification scripts match the text?

I read [finish.py](../theta_proof/finish.py), [theta.py](../theta_proof/theta.py), [alt.py](../theta_proof/alt.py), [correction.py](../theta_proof/correction.py) and [weighted_v.py](../theta_proof/weighted_v.py). I verified that the formulas matched the text and that each choice of interval endpoint gave an upper bound. I found no discrepancies.

## 3.6 Monotonicity in the width $m$

Each script evaluates the bounds only at $m=6652$ ($`t=\log6652`$). The text states that the upper bounds do not increase with $m$. I listed and checked the relevant expressions.

| Document | Expressions depending on $m$ | Reason for monotonicity |
|---|---|---|
| theta.md §2 | Upper bound on $D/t$, $`a_*t[\cdots]/d_0^2`$ and upper bound on $I'$ | $`t/(2t-c)^2`$ decreases when $`2t+c>0`$. The expression $I'$ increases with $D$ and $`R_*`$ is at most $`\max(a_*/2,\,a_*t_0/d_0(t_0))`$ |
| theta.md §§4–5 | $`\gamma_s`$, compression error, $`M_s^*/\sqrt m`$, $`M_s^*/m`$ | $1/m$, $`\sqrt{t/m}`$ and $`t/\sqrt m`$ decrease in this range |
| alt.md | $h(x)$, $`(1+H_LA)/L`$ | $u$ increases with $t$. The ratio $`\log m/m`$ decreases |
| weighted_v.md | $`M_2,e_1,e_2,\eta`$, diagonal error | Each is a sum of terms proportional to $1/m$ or $t/m$, evaluated in each cell at the smallest width satisfying $`m\ge\max(6652,e^{\lambda/2})`$ |
| correction.md | $`(m/L)o_s`$, $`mB_s/L^2`$ and related terms | $m/L$ decreases |
| finish.md | $`d^*_s,z_*,g,\ell,j,W`$ | Terms such as $`(\log m)^2/m`$ decrease in this range. Both $`q_A,q_B`$ increase with $m$ |

I combined the estimates at larger values of $m$ as well ([assemble.py](assemble.py)). The lower bound increases from $m=6652$ giving $0.334$, to $`10^4`$ giving $0.369$, $`10^6`$ giving $0.522$ and $`10^{15}`$ giving $0.543$. **I found no error in the monotonicity argument.** The verification scripts do not test this point (§6, item 1).

# 4 Comparisons with the matrices

The calculations in this section use double precision without rigorous control of rounding. They can reveal violations of the claimed bounds but cannot serve as proof.

## 4.1 Every table entry at width $m=6652$

I used eigendecomposition to construct the exact solutions for the chain of width $m$, namely $`A,\ B/R_m`$, and evaluated the tabulated quantities from their definitions ([width.py](width.py), [output](results/width_6652.txt), [comparison with symbols](results/width_6652_sym.txt)). Each cell shows “measured value / upper bound”, in the order $b,d,v$.

| Document | Quantity | $b$ | $d$ | $v$ |
|---|---|---:|---:|---:|
| theta.md | $`d(M_s)`$ | 1.343 / 1.611 | .5335 / .714 | .3729 / .635 |
| theta.md | $`d(\Theta_s)`$ | 1.319 / 1.522 | .5274 / .697 | .3629 / .631 |
| theta.md | $`\lvert\mathcal L(M_s-T_s)\rvert_*`$ | .2963 / .738 | .0927 / .327 | .1003 / .384 |
| theta.md | $`\lvert O_s\rvert_*`$ | .2965 / .427 | .0930 / .170 | .1005 / .182 |
| theta.md | $`J_+`$ | .2940 / .377 | .0922 / .139 | .0995 / .143 |
| theta.md | $`J'_+`$ | .0408 / .174 | .0143 / .075 | .0144 / .074 |
| theta.md | $`\lvert O_s-U_s\rvert_*`$ | .0563 / .262 | .0187 / .122 | .0202 / .181 |
| alt.md | $`\lVert\delta_s\rVert_2`$ | .2594 / .265 | .0803 / .083 | .0875 / .090 |
| alt.md | $`\lVert\eta-\widetilde\eta\rVert_2`$ | .0001 / .0067 | .0002 / .0056 | .0001 / .0089 |
| alt.md | $`\lvert P-\mathbf1\widetilde\eta^{\mathsf T}\rvert_*`$ | .0045 / .0075 | .0012 / .0057 | .0023 / .0090 |
| alt.md | $`d(P-\mathbf1\widetilde\eta^{\mathsf T})`$ | .0047 / .0092 | .0014 / .0070 | .0022 / .0111 |
| weighted_v.md | $`\lvert\mathcal OV_s\rvert_*`$ | .0269 / .057 | .0087 / .035 | .0100 / .045 |
| weighted_v.md | $`\lvert F(V_s-T_m(Y_s))F\rvert_*`$ | .0117 / .118 | .0038 / .074 | .0042 / .099 |
| weighted_v.md | $`\lvert FV_sF\rvert_*`$ | .5230 / .642 | .0967 / .172 | .2146 / .314 |
| weighted_v.md | $`\lvert V_s\rvert_*`$ | 1.170 / 1.338 | .2167 / .323 | .4800 / .620 |
| weighted_v.md | Diagonal error $`\lVert D_s\rVert_2/\sqrt m`$ | .0002 / .019 | .0001 / .059 | .0001 / .062 |
| correction.md | $`\sqrt m\,\lVert q\rVert`$ | .0040 / .071 | .0009 / .0397 | .0016 / .0521 |
| correction.md | $`\sqrt m\,\lVert\operatorname{off}D\rVert`$ | .0066 / .158 | .0013 / .0882 | .0026 / .116 |
| correction.md | $`\lvert[X,Y(h)]_0\rvert_*`$ | .0001 / .0078 | .00003 / .002 | .00001 / .0036 |
| finish.md (2) | $`\lvert\widehat A_s\rvert_*`$ | 1.550 / 2.044 | .6153 / .938 | .4304 / .887 |
| finish.md (2) | $`\lvert\widehat B_s\rvert_*`$ | .5230 / .6498 | .0967 / .174 | .2146 / .3176 |
| finish.md (2) | $`\sqrt m\,\alpha_m\lVert A-A_0\rVert_F`$ | .2916 / .402 | .0988 / .210 | .0983 / .213 |
| finish.md (2) | $`\lvert\widehat A_s-\mathcal L(T_s)\rvert_*`$ | .2939 / .922 | .0910 / .441 | .0994 / .538 |

The $b+d$ column of weighted_v.md also satisfies the bounds, with $.0221/.067$, $.0094/.145$, $.4686/.766$ and $1.048/1.593$ respectively. The next table gives the inner products for which the sign matters.

| Quantity | Measured | One-sided bound used in the proof |
|---|---:|---:|
| $`\langle Q,\widehat A_b\rangle_*`$ | $-0.4186$ | Lower bound $-2.919$ |
| $`\langle Q,\widehat A_d\rangle_*`$ | $+0.7115$ | Lower bound $-0.447$ |
| $`\langle Q,\widehat B_b+\widehat B_d\rangle_*`$ | $+0.3318$ | Lower bound $-0.227$ |
| $`\langle\widehat A_d,\widehat B_d\rangle_*`$ | $-0.0366$ | Upper bound $0.135$ |

**No measured value exceeded its upper bound.** The tightest margins occur for $`\|\delta_s\|_2`$ from the earlier proof (97–98% of the bound) and the related quantities in alt.md, $`\|\widetilde\eta\|_2`$ and $`\sup|g_b|`$ (95–97%). This is to be expected for $`\|\delta_s\|_2`$ because the coefficient in its upper bound $`0.828/\sqrt{\log m+1}`$ is close to the limiting coefficient $0.8167$. Every other quantity used in the final inequality has at least 12% to spare.

The same script confirmed the identities used in the proof to machine precision. These include the diagonal and off-diagonal formulas in the eigenbasis of $`K_s`$, the column-sum formula $`v_i^{\mathsf T}\delta=\mathbf1_{\mathrm{odd}}\,p_ig_i`$, the identity $`\operatorname{diag}[C,H_s]=0`$, agreement between two constructions of $`\widehat A_s`$ and cancellation of mixed products via $v=d+b/2$. To evaluate the odd-sign functions $`P_-,q_-`$ at the eigenvalues of even modes, I inverted the Toeplitz matrix $W(z)$ using the Levinson algorithm. The relative discrepancy with $`q_\sigma,P_\sigma`$ computed from the eigenvectors was at most $`10^{-9}`$.

I repeated the measurements at width $m=8192$ ([output](results/width_8192_sym.txt)). Every entry stayed within its bound. Relative to $m=6652$, the values either decreased or increased by at most $`10^{-4}`$.

| Quantity | $m=6652$ | $m=8192$ | Upper bound |
|---|---:|---:|---:|
| $`d(M_b),\ d(M_d),\ d(M_v)`$ | 1.3430, .5335, .3729 | 1.3424, .5335, .3726 | 1.611, .714, .635 |
| $`\lVert\delta_b\rVert_2,\ \lVert\delta_d\rVert_2,\ \lVert\delta_v\rVert_2`$ | .2594, .0803, .0875 | .2568, .0795, .0865 | .265, .083, .090 |
| $`\lvert FV_bF\rvert_*,\ \lvert FV_dF\rvert_*,\ \lvert FV_vF\rvert_*`$ | .52297, .09667, .21463 | .52300, .09673, .21464 | .642, .172, .314 |
| $`\lvert\widehat A_b\rvert_*,\ \lvert\widehat A_d\rvert_*,\ \lvert\widehat A_v\rvert_*`$ | 1.5502, .6153, .4304 | 1.5496, .6154, .4301 | 2.044, .938, .887 |
| $`\sqrt m\,\alpha_m\lVert A-A_0\rVert_F`$ ($b,d,v$) | .2916, .0988, .0983 | .2876, .0964, .0969 | .402, .210, .213 |
| $`\lvert\mathcal L(M_s-T_s)\rvert_*`$ ($b,d,v$) | .2963, .0927, .1003 | .2922, .0913, .0989 | .738, .327, .384 |

## 4.2 Residual formulas and signs on the full chain

I inserted the candidate into a chain of length $n$ at width $m$ and constructed the residuals $`R_{s,0},R_{s,1}`$ of the five sources and the projection $`\Pi`$ ([chain_check.py](chain_check.py), [output](results/chain_check.txt)).

| $n$ | $m$ | $am$ | $`\Delta F/a`$ (definition) | Difference from decomposition | Sum of products of norms $/a$ | $`C_*`$ | Difference from leading formula | Polarization lower bound |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 280 | 128 | 3.2 | 2.43514 | $`9\times10^{-15}`$ | 0.956 | $+0.2581$ | .0047 | 1.836 |
| 1081 | 512 | 3.1995 | 2.47979 | $`1\times10^{-14}`$ | 1.030 | $+0.2911$ | .0017 | 1.840 |
| 1100 | 512 | 3.2 | 2.47813 | $`1\times10^{-14}`$ | 1.028 | $+0.2884$ | .0017 | 1.840 |
| 4096 | 512 | 3.2 | 2.36793 | $`5\times10^{-14}`$ | 0.907 | $+0.1771$ | .0003 | 1.853 |
| 2200 | 1024 | 3.2 | 2.48644 | $`7\times10^{-15}`$ | 1.045 | $+0.2946$ | .0009 | 1.840 |

All five cases passed the following checks.

- Starting from the definition $`F(h)=f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b)`$, direct evaluation of $`\Delta F/a`$ agrees to at least 13 digits with the decomposition after removing two directions, $`M(n)+(\langle\Pi R_f,\Pi R_v\rangle-\langle\Pi R_e,\Pi R_d\rangle/2)/a`$. This also tests the formula for $M(n)$.
- After subtracting the leading term in [edge.md](../residual_proof/edge.md) (1) with its sign, the remainder stays within the bound $`l_s,\ g,\ j_s`$ from that appendix.
- Substituting the measured $`u,w,y,\langle Q,\widehat A\rangle_*`$ into (3) in finish.md gives values of $`X_s,Y_s^*`$ that bound the actual $`\sqrt m\|R_{s,0}\|_F`$ and $`\|R_{s,1}\|_F/\sqrt m`$ from above.
- The value of $`C_*`$ agrees in sign with the leading expression $`-4\xi^2\langle\widehat A_d,\widehat B_d\rangle_*+r_*\xi\theta\langle Q,\widehat B_b+\widehat B_d\rangle_*`$ and the discrepancy is at most $`L_{fv}+L_{ed}/2`$.

The measured $`C_*`$ is positive and thus raises the polarization lower bound. The proof allows for a loss of $`-C_*<0.718`$.

## 4.3 Integral constants for the limiting symbols

I independently reproduced the table in §1 of [joint.md](../residual_proof/joint.md) (Codex's interval calculation) using Gaussian quadrature on a geometric mesh and the FFT ([symbols.py](symbols.py), [output](results/symbols.txt)).

| Quantity | Independent calculation | Tabulated upper bound or interval |
|---|---:|---:|
| $`\lVert D_b\rVert_2,\lVert D_d\rVert_2,\lVert D_v\rVert_2`$ | 1.3188, .5283, .3630 | 1.321, .532, .366 |
| $`\lVert Y_b\rVert_2,\lVert Y_d\rVert_2,\lVert Y_v\rVert_2`$ | 1.1696, .2170, .4801 | 1.171, .218, .481 |
| $`\lVert Q_0\rVert_2`$ | 2.2492 | 2.26 |
| $`\langle D_d,Y_d\rangle`$ | $-0.0734$ | $(-.076,-.071)$ |
| $`\langle Q_0,Y_v-Y_d/2\rangle`$ | 0.4979 | $(.494,.502)$ |
| $`\langle Q_0,D_b\rangle,\ \langle Q_0,D_d\rangle`$ | $`-0.4280,\ 0.7210`$ | Lower bound $`-.444,\ .707`$ |

All results agree with the table. Measurements at width $6652$ (§4.1) also lie close to these limiting values, giving $`|V_b|_*=1.1696`$ and $`d(\Theta_b)=1.3191`$.

## 4.4 Small gradients and earlier auxiliary lemmas

The final result also relies on [small675.md](../delta_proof/small675.md), which for $`n\ge3516,\ an\le6.75`$ gives $`\Delta F/a>0.024`$. I had not yet checked this part, so I tested the formulas at $`n=600,\ 3516`$ ([small_check.py](small_check.py), [output](results/small_check.txt)).

- Identity (2), $`\langle V_s,G_j\rangle_*=-\frac{n+\varepsilon_s}{2n}\langle D_\ell,D_j\rangle_*`$, agreed to eight digits in four cases.
- Equations (3) and (4), the table in §4 and $`\mathbb E\mathcal I<2.711`$ all held (at $n=3516$ the result was $`\mathbb E\mathcal I=1.684`$).
- Evaluating the right side of (1) with the actual matrices gives $0.885$, above the measured $`-\rho/a=0.167`$ and below the proved upper bound $2.629$.

I also tested the statements of the earlier lemmas cited in this proof numerically ([auxiliary lemmas](results/aux_lemmas.txt), [formula (7)](results/formula7.txt)).

| Lemma | Check | Result |
|---|---|---|
| [symbols.md](../residual_proof/symbols.md) (7) | Same-sign off-diagonal entries of $`[X,U]`$ and their signs, logarithmic slope of $H$ in $`[0,1]`$ | Agreement to machine precision |
| [Z_bounds.md](../residual_proof/Z_bounds.md) (3), (4), (5) | Representation of $`P_\pm,L_\pm`$, $`mq_ip_i^2\le2-z/2`$, $`\Phi/1.147\le q_i\le\Phi+.277`$ | Passed |
| Z_bounds.md §§3, 5 | Angle bounds, mean and variance of the even weights ($`0.7076<0.72`$) | Passed |
| Z_bounds.md §4 | Monotonicity of the increment $`z/D_b`$, $`c(b)\ge bz/(2\log b+1.16)`$ | Passed |
| Z_bounds.md (13) | $`\lVert\operatorname{off}[C,Y]\rVert_F\le(\pi/\sqrt2)\lVert z\rVert_2`$ | Maximum ratio $2.206$ (bound $2.221$) |
| [Column-sum estimates](../delta_proof/report.md) (1) | $`1/D_k\le1/u+3.29/u^3`$ | Maximum ratio $0.982$ |
| Column-sum estimates (3) | Even modes satisfy $`q_i\ge Q`$, odd modes satisfy $`q_i\le Q`$ | Passed |
| theta.md and leak.md | $`D\le a_*t`$ | Maximum ratio $0.75$ |

## 4.5 Direct calculations inside the band

I evaluated $`\Delta F/a`$ directly from its definition inside the newly covered band ([output](results/direct_band.txt)).

| $n$ | $an$ | $a$ | $`m=\lfloor3.2/a\rfloor`$ | $`\Delta F/a`$ |
|---:|---:|---:|---:|---:|
| 14034 | 6.7501 | $`4.8098\times10^{-4}`$ | 6653 | 2.49647 |
| 16384 | 6.76 | $`4.1260\times10^{-4}`$ | 7755 | 2.49656 |
| 16384 | 7.3 | $`4.4556\times10^{-4}`$ | 7182 | 2.48819 |
| 16384 | 7.88 | $`4.8096\times10^{-4}`$ | 6653 | 2.47969 |

All four points satisfy $`an>6.75`$ and $`a<0.000481`$. The residuals of the linear systems were at most $`10^{-17}`$.

The proved lower bound is $0.333$. The calculations give no indication of $`\Delta F\le0`$ inside the band.

# 5 How much margin is there?

The final margin of $0.333$ comes from the leading coefficient $2.219$ minus the upper bound on the loss, $1.886$. I computed the decrease in the lower bound when each tabulated input in turn worsens by 1% ([assemble.py](assemble.py)).

| Input | Decrease for a 1% deterioration |
|---|---:|
| $`\lVert Q_0\rVert_2\le2.26`$ | 0.0068 |
| $`d(M_d)\le0.714`$ | 0.0059 |
| $`\lvert FV_vF\rvert_*\le0.314`$ | 0.0047 |
| $`\lvert FV_dF\rvert_*\le0.172`$ | 0.0039 |
| $`d(M_v)\le0.635`$ | 0.0029 |
| Remaining 28 inputs combined | 0.0170 |

If all inputs worsen by 1% simultaneously, the lower bound drops by $0.041$. Thus **loosening all bounds by about 8% at once would erase the margin.** Conversely, errors of a few percent in individual bounds would leave the conclusion intact.

The measured values leave considerably more room. Substituting the measurements at $m=6652$ into the combined formula in finish.md gives the following results ([output](results/assemble_measured.txt)).

| | Sum of products of norms | Upper bound on $`-C_*`$ | Lower bound on $`\Delta F/a`$ |
|---|---:|---:|---:|
| Proof (uniform bounds) | 3.054 | $+0.718$ | 0.333 |
| Measured values in the same formula | 1.259 | $-0.257$ | 1.718 |
| Actual $`\Delta F/a`$ | | | 2.48–2.50 |

Two effects account for most of the loss. The uniform upper bounds on the interior constant term $`d(M_s)`$ and linear term $`|FV_sF|_*`$ exceed measurements by 20–80%, and the estimates discard the sign information in three inner products. The proof strategy leaves ample room relative to the measurements.

# 6 Recommendations

I found no errors. These suggestions for strengthening the proof appear in order of importance.

1. **Include monotonicity in the verification scripts.** As §3.6 explains, the scripts evaluate the bounds only at $m=6652$. A sentence in the text covers monotonicity in $m$. It appears correct, but the claim for every $m$ depends critically on it. Pass $`t\in[\log6652,\infty)`$ as an interval to the code or state and check a separate monotonicity lemma.
2. **Review the earlier lemmas on which the proof depends.** Section 7 lists those used in the final inequality. I tested their statements numerically without tracing the proofs. In particular, theta.md and weighted_v.md rely repeatedly on Z_bounds.md §2.1 (logarithmic slope) and §4 (increments), and on diagonal.md (3) and (4).
3. **Resolve conflicts in notation.** The same letter sometimes means several things in one document. In finish.md, $h$ denotes both the combined sequence and $`\log m+0.58`$, while $J$ denotes both the truncation matrix and $`J^*`$. In theta.md, $D$ appears as the reciprocal of the increment, the symbol $`D_s`$ and the function $`d(\cdot)`$. The notation $`U_s`$ refers both to an antisymmetric solution and to a rank-one matrix, and $J$ denotes both a one-sided sum and $`\sqrt{m(m+1)/(6L^2)}`$. The text explains each change, which prevented misreadings here. It would be worth revising before external review.
4. **Separate the results needed for the conclusion from the ancillary results.** Neither alt.md nor the $`d(\Theta_s)`$ column of theta.md enters the final inequality (§3.3). Saying so in the combined version would reduce the material requiring review by about 20%.
5. **The margin in $`M(n)>2.219`$ is $`8\times10^{-5}`$.** The bound holds. Replacing the rounded-up value $1.645$ by an interval for $`\zeta(2)`$ would raise the bound to $2.2192$. Using $`n\ge14034`$ as well would raise it to $2.2197$. This has little effect on the final margin and is a low priority.

# 7 What remains unchecked

| Material | Checks performed | Outside this review |
|---|---|---|
| [Z_bounds.md](../residual_proof/Z_bounds.md), [diagonal.md](../residual_proof/diagonal.md), [symbols.md](../residual_proof/symbols.md) | Numerical tests of the formulas and inequalities used (§4.4) | Rechecking the proofs |
| [Part I](../toeplitz_proof/report.md) §2 (sign structure of $`W^{-1}`$), [finite.md](../toeplitz_proof/finite.md) | Tested [edge.md](../residual_proof/edge.md) (1) on the full chain (§4.2) | Rechecking the proofs |
| [leak.md](../delta_proof/leak.md), [column-sum estimates](../delta_proof/report.md) §§2–4 | Compared upper bounds with measurements and tested (1) and (3) numerically | Line-by-line proof review |
| [small675.md](../delta_proof/small675.md) | Tested the formulas at $n=600,3516$ (§4.4) | Internals of the interval calculation $`\mathbb E\mathcal I<2.711`$ |
| Width-1024 and finite-size certificates ($`13\le n\le540`$) | Reran and matched the saved records | Rechecking error estimates in integer arithmetic |
| Interval arithmetic scripts (limit.py, delta.py, leak.py, diagonal.py, Z_bounds.py) | Reran the scripts and independently computed the integral constants (§4.3) | Rechecking rounding |
| [Exit Zeno limit criterion](../codex_proof/F_criterion.md), [strong-dephasing analysis](../codex_proof/overview.md) | None | The link to the physical conclusion still rests on the cited earlier results |

The physical conclusion, a reversal at every sufficiently large finite exit noise ratio, follows by combining $`\Delta F>0`$ with the two earlier reports in the last row. This review addressed only the proof of $`\Delta F>0`$.

# 8 Reproduction

I used Python 3.13, NumPy 2.5 and mpmath 1.3. Run these commands in this directory. The saved output is in [results](results/).

~~~text
python -X utf8 -B assemble.py
python -X utf8 -B symbols.py
python -X utf8 -B chain_check.py 1100 512 3.2
python -X utf8 -B small_check.py 600 3516
python -X utf8 -B width.py 6652 --lev
python -X utf8 -B width.py 6652 --sym
python -X utf8 -B width.py 8192 --sym
~~~

`width.py 6652 --lev` takes about 20 minutes and uses about 15 GB of memory. Omitting `--lev` cuts the runtime to six minutes. The direct calculations inside the band used [direct.py](../claude_residual_proof/direct.py). This review left existing files unchanged.
