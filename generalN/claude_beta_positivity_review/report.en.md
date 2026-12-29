---
title: "Review of extended Lemma A (positivity at all sizes including β*)"
subtitle: "Attempts at falsification, rederivation of estimates, comparisons with the lattice and independent computations | n = N − 1, s = 2β, b = β"
lang: en
---

**English** · [日本語](../../ja/generalN/claude_beta_positivity_review/report.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

> The verification files are in [generalN/claude_beta_positivity_review/](.) at the repository root. References to “this folder” below mean that directory.

# 0. Conclusions

This review examines the following claim in the [proof of extended Lemma A](../beta_positivity/proof.md) (Codex, 2026-12-28, hereafter the main text),

$$
 0\le\beta\le\beta_*,\quad N\ge3\quad\Longrightarrow\quad c_N(\infty,\beta)>\frac{(N-1)^{5\beta}}{32}>0,
 \qquad 0.2298032773285294<\beta_*<0.2298032773285295
$$

together with the three supporting appendices ([small chains](../beta_positivity/small/README.en.md), [intermediate chains](../beta_positivity/blocks/README.en.md) and [continuum coefficient](../beta_positivity/root/README.en.md)) and the verification code. Here $`\beta_*`$ is the first zero of the continuum coefficient $`K`$ and $`c_N(\infty,\beta)`$ is the finite sum in §1 of the [earlier report](../claude_beta_star/report.en.md).

**I could not refute the claim. Within the scope examined, I found no error invalidating the proof, logical gap or counterexample.**

I carried out four checks.

1. I rederived the bounds in §§2–9 of the main text and the appendices line by line. All constants were within the stated values (§3.1 and §6).
2. I matched the verification code to the appendix formulas and reran the [combined check](../beta_positivity/verify.py). Every output line matched the [saved record](../beta_positivity/verification.txt) (97 seconds).
3. I compared intermediate quantities asserted by the certificates, including subsolutions, supersolutions, weight bounds, five partial sums and residual norms, with independently computed lattice solutions and numerical quadrature. One violation would have provided a counterexample. There were none (§§3–6).
4. I tested the theorem directly by computations independent of the proof (§7).

| Part | Scope | Checks | Result |
|---|---|---|---|
| Rewriting the starting formula | Main text (2), Appendix A (1), Appendix B §3 | 48 rational checks at integer β, 63 double-precision cases | Exact rational agreement. Relative differences at most $`4\times10^{-15}`$ in double precision |
| Large chains | $`n\ge2^{34}`$, main text §§3–7 | Rederived all bounds. Measured lattice quantities for $`n\le4096`$ and (13) for $`n\le32768`$ | Constants within those stated. Observed (13) at most 1/350 of the bound |
| Intermediate chains | $`2^{10}\le n\le2^{34}`$, Appendix B | Matched formulas and code. Compared subsolutions, supersolutions and bounds on five partial sums with the lattice (48 cases at $`n\le5000`$, also $`n=2^{18}`$, plus 80 solution-only checks at $`n\le2^{22}`$) | No violation |
| Small chains | $`2\le n\le1024`$, Appendix A | Matched formulas and code. Compared integer certificate with lattice (108 cases) | No violation |
| Continuum coefficient $`K`$ | Appendix C | Rederived error estimates and complex-disk bounds. Independently computed closed forms, residuals and $`K`$ | All consistent |
| Critical constants and corollaries | Main text §§8–9 | Recomputed constants. Compared coarse-grained lattice through $`n=10^{40}`$ | Consistent |

**Strength of the checks.** In the table, I examined the rederivations and formula-to-code correspondence as proofs. Double-precision lattice comparisons can expose logical errors such as wrong formulas, index shifts or reversed inequalities. They give no rounding guarantee. Rigor depends on integer arithmetic in Appendix A, ball arithmetic (Arb) in Appendix C and the outward rounding in double precision described below for Appendix B.

**Findings** (§8). None changes the conclusion.

- Appendix B implements interval bounds by widening each double-precision result outward by a relative $`2^{-50}`$ without an interval library. I checked that every operation includes widening and that the only transcendental operation (one-sided powers) rounds in the correct direction. The test still passes with $`2^{16}`$ times the widening. It assumes IEEE 754 arithmetic.
- The constants 6500 and 100 in (13) are at least 350 times the observed values. The cutoff $`2^{34}`$ reflects loose constants and has no intrinsic mathematical significance. This is valid.
- [certify.py](../beta_positivity/root/certify.py) stops with an exception for rational β where trial exponents differ by an integer, such as β = 1/5 at level 3 or β = 1/10 at level 4. It returns no incorrect value, and the proof nodes avoid these cases. Appendix C could document this.
- The main theorem uses only $`K>0.54`$ on $`[0,0.21]`$ and $`K(0.23)<0`$ from Appendix C. The 16-digit bracket and critical constants are unnecessary for it (§6.4).
- For the rounded value 0.2298033 the two-term expansion predicts the first negative size at $`n\approx6.5\times10^{74}\approx2^{248.5}`$. The counterexample $`N=2^{400}+1`$ in the main text lies well beyond this and is valid (§7).

**Outside the checks** (§9). Formal verification with a proof assistant, correctness of Arb and NumPy themselves, direct lattice comparisons at $`2^{22}<n\le2^{34}`$, independent confirmation of $`\beta_*`$ from the eleventh digit onward and the correspondence between the starting formula and the physical quantity.

# 1. Scope and methods

## 1.1. Structure of the proof

The main text divides $`n=N-1`$ into three ranges and establishes positive lower bounds for $`c_N/n^{1+\beta}`$ or $`c_N/n^{5\beta}`$.

| Range | Range of β | Method | Lower bound |
|---|---|---|---|
| $`2\le n\le1024`$ | $`0\le\beta\le0.23`$ | Integer checks of subsolutions and supersolutions for the adjacent-difference equation (Appendix A) | $`c_N/n^{1+\beta}>1/32`$ |
| $`2^{10}\le n\le2^{34}`$ | $`0\le2\beta\le236/512`$ | Piecewise constant subsolutions and supersolutions checked on 17 rectangles (Appendix B) | $`c_N/n^{1+\beta}>1/32`$ |
| $`n\ge2^{34}`$ | $`0\le\beta\le\beta_*`$ | Uniform lattice versus integral operator estimates (main text §§3–7) and sign of $`K`$ (Appendix C) | $`c_N>0.085\,n^{5\beta}`$ |

The key to the third range is to isolate the positive term surviving even at $`K(\beta_*)=0`$,

$$
 \frac{w_0}{A^2}D_s(h),\qquad D_s(h)=\frac1{1-2s}-h\sum_{p=1}^{n}(ph)^{-2s}\ \ge\ \frac{2s}{1-2s}\,h^{1-2s},\qquad h=\frac1n
$$

before estimating the error.

## 1.2. Strategy for falsification

For each part I identified intermediate assertions whose failure would invalidate the proof and tried to violate them using independent calculations.

- Lattice reference values came from the earlier [cinf.py](../claude_beta_star/cinf.py) (direct evaluation of the starting formula) and a dense solver written in this folder from the appendix definitions. I used verification functions only to extract the certificates themselves.
- For each inequality claimed throughout a rectangle (range of $`n`$ × range of β), I computed the left side at specific values of $`n`$ and β inside it. The choices of $`n`$ included nonpowers of two (1025, 1531, $`3\cdot2^{18}+7`$ and others) so that lattice and certificate intervals could be misaligned.
- For the continuum equation I compared the earlier piecewise constant Galerkin method ([continuum.py](../claude_beta_star/continuum.py)), an independent ChatGPT computation (log30) and mpmath quadrature.

Four problems arose in my tests during the review. Floating-point values entered rational arithmetic, quadrature diverged at an endpoint, conjugate gradients stopped for a zero right-hand side, and I used excessive widening. All four arose in my tests. I corrected them and reran the calculations. All saved results are from the corrected runs.

# 2. Rewriting the starting formula

Each of the three parts rewrites the finite sum of §1 of the earlier report differently. An incorrect transformation would make the subsequent proof apply to a different quantity, so I checked these first.

| Label | Formula | Used for |
|---|---|---|
| (A) | Main text (2), $`A_h^2c_N/(2n^{1+b})=B_h+\mathcal T_h(z_h)+\mathcal E_h(2z_h-\mathcal Rz_h)-Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h)`$ | Large chains |
| (B) | Appendix A (1), $`\rho^2c_N/(2n^{\beta-1})=\sum_{p<q}\{\omega_{pq}X_{pq}(X_{pq}+Y_{pq})+D_{pq}(2X_{pq}+Y_{pq})\}`$ | Small chains |
| (C) | Double integral and two jump terms of Appendix B §3 | Intermediate chains |

All three are algebraic identities in the couplings $`t_d=d^{-\beta}`$, so integer β allows checks without rounding.

- **Rational arithmetic** ([identity_exact.py](identity_exact.py), [results](results/identity_exact.txt)). For β = 1, 2 and $`n=2,\dots,9`$, the left side came from the earlier `c_exact_fraction` and I implemented the right side from the main text and appendices. All 48 comparisons (16 cases × 3 formulas) agreed as rationals.
- **Double precision** ([identity_float.py](identity_float.py), [results](results/identity_float.txt)). The 63 cases used β = 0, 0.05, 0.125, 0.21, 0.2298, 0.23, 0.3 and $`n=2,3,4,5,7,12,33,100,257`$. The maximum relative difference was $`4.2\times10^{-15}`$.

In (A) a one-step shift in the distance index at the entrance introduces the term $`d_h`$. The main text warns that omitting it destroys the finite-lattice identity. These checks include it.

On the continuum side I matched $`H=A^2K/2=B+\mathcal T(z)+\mathcal E(2z-\mathcal Rz)-Q(z,z)`$ term by term by substituting $`\varphi=-z/A`$ into $`F_1,F_2,F_3`$ and the constant term in §3.3 of the earlier report. For $`F_2`$ the weight changes sign and reflection cancels the cross term. For $`F_3`$ interchange the variables in the ordered double integral. The quantity $`K[f]=2r(F_1+F_3+r\mathrm B(q+1,q))+F_2`$ enclosed in Appendix C is the same.

# 3. Large chains, $`n\ge2^{34}`$ (main text §§3–7)

## 3.1. Rederiving the estimates

I derived each estimate independently and maximized the resulting expressions over $`0\le b\le0.23`$ (restricting to $`h\le2^{-34}`$ where the main text does). All fit within the stated constants ([constants_check.py](constants_check.py), [results](results/constants.txt)). Here are the main ones.

| Estimate | Rederived expression | Maximum | Stated constant |
|---|---|---:|---:|
| Row integral $`\int\lvert k-k_h\rvert/h^a`$ | $`(2+2^s)A`$ | 6.25 | 8 |
| (4) $`\lVert r\rVert_2/h^a`$ | $`5+16A+1`$ | 35.6 | 40 |
| (5) $`\lvert z_h\rvert`$ ($`x\ge1/2`$) | $`\max(2^s-1,A-1)+24`$ | 24.9 | 28 |
| (5) $`\lvert z_h-f_h/m\rvert`$ | $`(2+2^s)Ah^{a-s}+A+24`$ | 26.8 | 34 |
| (6) $`\lvert Q(g,j)\rvert/(\lVert g\rVert \lVert j\rVert)`$ | $`2\cdot2^b/t^2`$ | 3.96 | 4 |
| (7) $`\lVert W-W_h\rVert_{\mathrm{row}}/h^t`$ | $`(4+6/t)2^b/t+(2+2^b)/t^2`$ | 23.3 | 25 |
| (8) | $`(2\cdot2^b+2(2^b-1)+1)/t^2+4`$ | 10.2 | 12 |
| (10) | $`1920+30+136+24/A+800`$ | 2910 | 3000 |
| §6 $`\lvert Q(z_h,d_h)\rvert/h^a`$ | $`192+128+20`$ | 340 | 340 |
| §6 endpoint value $`A\lvert z(1)-z_h(1)\rvert/h^a`$ | $`A+(A+160)+64+112`$ | 339.7 | 340 |
| Coefficient of $`h^a`$ in (11) | $`1/t^2+80+680`$ | 761.7 | 800 |
| Coefficient of $`h^{1-3b}`$ in (12) | $`3/(t(1-3b))+18`$ | 30.6 | 31 |
| (13) | $`3+800+240+3000+400+1600`$, $`50+31`$ | 6043, 81 | 6500, 100 |

The tightest bound is $`\|W\|_{\mathrm{row}}\le2^b/t^2<2`$, reaching 1.978 at $`b=0.23`$. Raising the upper limit of $`b`$ above 0.23 would require revisiting this constant first.

I also checked the following arguments.

- **Decomposition in (4).** Setting $`z=z_h+P+r`$ and $`P=(f-f_h)/m`$ gives $`Lr=\int k(\cdot,y)P(y)\,dy-(A-A_h)-(L-L_h)z_h`$. The first two terms on the right sum to a mean-zero function, while $`r`$ itself has mean $`-\int P`$. Since $`z_h`$ is constant on each interval, $`(L-L_h)z_h`$ contains no kernel difference from within the same interval. The main text handles these correctly.
- **Maximum principle in (5).** Adding the mean projection to $`L_h`$ gives the identity plus a Laplacian with nonnegative weights $`k_h-1`$. The inverse is entrywise nonnegative, symmetric and has row sums 1. This gives contractivity in $`L^1`$ and $`L^\infty`$.
- **Sum versus integral in (7).** The estimate splitting the summand in $`G_D`$ into an increasing part $`2u^t(u+D)^{-b}\le2`$ and a decreasing part $`D[u(u+D)]^{-b}\le u^{-b}`$ is correct.
- **Leading term in (10).** Replacing $`z_h`$ by $`f_h/m`$ in the diagonal part of $`Q(P,2z_h+P)`$ gives the equality $`P(2f_h/m+P)=(f^2-f_h^2)/m^2`$. This leaves $`\int(w/m^2)(f^2-f_h^2)`$, replaced by $`(w_0/A^2)D_s(h)`$ in (8). The sign is positive.
- **Products of oppositely monotone functions.** The right side of $`\delta(y)\le y^{-s}-(y+h)^{-s}`$ decreases and its integral is at most $`Ah^a`$. All three applications bounding the integral of its product with an increasing weight by the product of the integrals are correct.
- **Cases in §7.** For $`0\le b\le0.21`$ we have $`H>0.27`$ and error $`<0.04`$. For $`0.21\le b\le\beta_*`$ we have $`H\ge0`$, first-interval gain $`>1.35`$ and error $`<1.18`$ (in units of $`h^{1-2s}`$). The rederived gain $`\ge1.585`$ and error $`\le1.033`$ show that the stated numbers are conservative.

## 3.2. Inequalities measurable on the lattice

I measured the lattice inequalities asserted for every $`h`$ at β = 0, 0.05, 0.125, 0.21, 0.2298, 0.23 and $`n=64,256,1024,4096`$ ([attack_tail.py](attack_tail.py), [results](results/attack_tail_lattice.txt)).

| Quantity | Stated upper bound | Observed maximum |
|---|---:|---:|
| $`\lVert z_h\rVert_\infty/h^{-s}`$ | 1 | 0.64 |
| $`\lvert z_h\rvert`$ ($`x\ge1/2`$) | 28 | 0.71 |
| $`\lvert z_h-f_h/m\rvert`$ | 34 | 1.25 |
| $`\lVert z_h\rVert_2`$ | 4 | 1.11 |
| $`\lVert d_h\rVert_1/h^a`$ | 2 | 1.31 |
| $`\lVert v_0\rVert_2/h^a`$ | 12 | 0.15 |
| $`\lvert Q_h(z_h,d_h)\rvert/(340h^a+1600h^t)`$ | 1 | $`8\times10^{-5}`$ |
| $`\lvert \mathcal E_h(d_h)\rvert/h^a`$ | 34 | 0.12 |
| $`\sup_x\int\lvert W-W_h\rvert \,dy/h^t`$ ($`n\le1024`$, 33 rows sampled) | 25 | 2.82 |
| $`\lVert T-T_h\rVert_1/h^t`$ | 25 | 2.61 |

Both $`\|d_h\|_1/h^a`$ and $`\|z_h\|_\infty/h^{-s}`$ increase with $`n`$, but contractivity rigorously bounds them by 2 and 1 respectively.

## 3.3. Measuring (13)

The central estimate of the main text is

$$
 \Bigl|H_h-H-\frac{w_0}{A^2}D_s(h)\Bigr|\le6500\,h^a+100\,h^{1-3b}\qquad(13)
$$

I measured the left side using $`H_h`$ from direct evaluation of the starting formula and $`H=A^2K/2`$ from the earlier Galerkin method ([results](results/attack_tail_boxed.txt), 10 choices from $`n=64`$ to $`32768`$).

| β | Residual / $`h^{1-3b}`$ at $`n=64`$ | $`n=1024`$ | $`n=32768`$ | Limit from earlier formula | Maximum residual / bound |
|---|---:|---:|---:|---:|---:|
| 0.05 | −1.066 | −1.104 | −1.096 | −0.629 | $`2.8\times10^{-4}`$ |
| 0.125 | −1.796 | −1.593 | −1.363 | −0.917 | $`7.3\times10^{-4}`$ |
| 0.21 | −2.694 | −2.114 | −1.774 | −1.581 | $`2.1\times10^{-3}`$ |
| 0.22 | −2.817 | −2.189 | −1.853 | −1.715 | $`2.4\times10^{-3}`$ |
| $`\beta_*`$ | −2.942 | −2.268 | −1.939 | −1.870 | $`2.8\times10^{-3}`$ |

The residual is at most 1/350 of the bound. The limit column gives $`\frac{1-2\beta}{1-\beta}\zeta(3\beta)`$, the third term of the three-term expansion in §3.5 of the earlier report in the normalization of $`H_h`$. The residual moves toward this value (the correction is of order $`h^{\beta}`$, hence slower at smaller β). Even as $`n\to\infty`$ the residual should remain around twice $`h^{1-3b}`$, leaving a factor of about 50 relative to the coefficient 100. This also supports the earlier third-term coefficient $`a_3`$.

## 3.4. Margin in §7

At $`\beta=\beta_*`$, $`H=0`$, so positivity depends on the ratio of gain to residual. In units of $`h^{1-2s}`$ the measured gain is 3.62 (the proof uses the lower bound 1.35). The residual magnitude is 1.13 at $`n=64`$ and 0.18 at $`n=32768`$. Thus the structure of the argument, isolating the singular term before bounding the rest by a faster decay, already holds for small $`n`$. The cutoff $`2^{34}`$ results solely from conservative constants.

# 4. Intermediate chains, $`2^{10}\le n\le2^{34}`$ (Appendix B)

## 4.1. Matching the argument to the code

I rederived each step of Appendix B and compared it with the corresponding lines of [check_blocks.py](../beta_positivity/blocks/check_blocks.py).

- Monotonicity of both lattice solutions $`f,z`$. The adjacent-difference matrix $`M`$ has nonpositive off-diagonal entries and row sums $`ia_i+(n-i)a_{n-i}>0`$. Its eigenvalues are those of $`\mathcal L_n`$ on the mean-zero subspace. Hence $`M^{-1}\ge0`$.
- Bounds on coefficients and right-hand sides ($`r_\pm`$, $`t_+`$, $`A_p`$, $`B_p`$). These are correct, including the trapezoidal lower bound on $`r`$.
- The maximum principle for $`T`$ and the sufficiency of checking supersolutions at right endpoints and subsolutions at left endpoints for the entire interval. The kernel bounds $`K_\pm`$ are nonincreasing in distance and remain valid within one lattice cell.
- Bounds on weights. For expressions of the form $`(a^B-c^B)/B`$ it is correct to choose the divisor $`e`$ or $`E`$ after checking the sign. Some divisors appear reversed at first, but are used only for nonnegative numerators.
- Pairs in the same lattice cell in diagonal ($`i=j`$) and adjacent blocks. Positive terms use a zero lower bound for the difference. Negative terms integrate over the triangle. There are no omissions or double counts.
- Rounding in the code. Every operation affecting certification carries `lo` or `hi`. Additions and subtractions of endpoints, widths and distances are exact operations on integer multiples of $`2^{-52}`$.

## 4.2. Lattice comparisons

I compared the certificate subsolutions and supersolutions $`f^\pm,z^\pm`$, coefficient bounds and bounds on the five partial sums (`neg`, `pos`, `ex`, `ij`, `ej`) against lattice values in the same rectangle ([attack_blocks.py](attack_blocks.py), [results](results/attack_blocks.txt)). Each case tests 14 inequalities.

| Rectangle ($`\log_2n`$, $`512s`$) | Tested $`n`$ | Certificate lower bound | Lattice $`c_N/n^{1+\beta}`$ | Inequality with least slack |
|---|---|---:|---:|---|
| 10..34, 0..64 | 1024, 1025, 1531, 3000 | 0.6224 | 0.999 to 1.117 | `pos` at $`s=0`$ (both sides 0) |
| 10..34, 192..208 | 1024, 1777, 4096 | 0.0681 | 1.131 to 1.197 | Lower bound on $`r`$, $`8.8\times10^{-4}`$ |
| 10..34, 220..224 | 1024, 1025, 2047, 4096 | 0.0648 | 1.067 to 1.142 | Lower bound on $`r`$, $`1.1\times10^{-3}`$ |
| 10..18, 232..236 | 1024, 1025, 1300, 2048, 5000 | 0.0602 | 0.988 to 1.104 | Lower bound on $`r`$, $`1.3\times10^{-3}`$ |

There were no violations in 48 cases (672 inequalities).

The rectangle with the smallest lower bound (18..34, 235..236, certified value 0.0368) starts at $`n=2^{18}`$. I therefore computed the five partial sums directly at $`n=2^{18}`$ and $`s=236/512`$ ([attack_blocks_big.py](attack_blocks_big.py), [results](results/attack_blocks_big.txt), about $`3.4\times10^{10}`$ terms in the pair sum).

| | `neg` (upper bound) | `pos` | `ex` | `ij` | `ej` | Twice the sum |
|---|---:|---:|---:|---:|---:|---:|
| Lattice | 0.4637 | 0.0267 | 0.4836 | 0.0880 | 0.2359 | 0.7411 |
| Certificate | 0.7575 | 0.0215 | 0.4449 | 0.0770 | 0.2325 | 0.0368 |

All five inequalities point in the correct direction. The certified lower bound is small because the upper bound on the negative part exceeds its lattice value by 0.29.

A matrix-free solver allows checking solution and coefficient bounds alone at larger $`n`$. For all five rectangles spanning $`2^{18}\le n\le2^{34}`$ and three starting at $`2^{10}`$, I tested $`n=2^{18},\,2^{18}+1,\,3\cdot2^{18}+7,\,2^{20},\,2^{22}`$ at both endpoints of β ([attack_blocks_cg.py](attack_blocks_cg.py), [results](results/attack_blocks_cg.txt)). There were no violations in 80 cases. The smallest margin occurs for $`r\le1/(1-S)`$, as expected since equality is approached as $`n\to\infty`$ (margin $`9\times10^{-7}`$ at $`n=2^{22}`$).

## 4.3. Rounding

Appendix B widens each double-precision result outward by a relative $`2^{-50}`$ and multiplies nonnegative sums by $`1\pm2^{-30}`$ without using an interval library. I checked three aspects of this method ([sensitivity.py](sensitivity.py), [results](results/sensitivity.txt)).

- **One-sided power `power`.** This is the only function beyond arithmetic and square roots in the certificate. Since the exponent is rational with a power-of-two denominator, the condition $`y^m\le x^k`$ (or its reverse) on the returned value $`y`$ can be checked exactly by rational comparison. No violation occurred in 14,592 cases with 24 positive and negative exponents and 608 choices of $`x`$ (including $`2^{-34}`$ and $`1-2^{-52}`$).
- **Sensitivity to widening.** Even multiplying the widening by 16 or 256 changed the lower bounds on four rectangles by at most $`1.4\times10^{-5}`$. The smallest decision margin is $`0.0368-1/32=0.0055`$.
- **Margin in the solution checks.** The absolute slack is about $`10^{-4}`$ (candidates shifted by $`10^{-4}`$), while the intervals near the exit require subtracting sums of order $`10^4`$. On the tightest rectangle the check still passed at widening $`2^{-34}`$ (a factor of $`2^{16}`$) and failed at $`2^{-32}`$. Actual rounding error per operation is $`2^{-53}`$, leaving a factor of about $`2^{19}`$.

I conclude that a small oversight in counting rounding errors would not affect the result. This assumes IEEE 754 rounding to nearest and corresponding NumPy arithmetic and square roots. A rerun with ball arithmetic could remove this assumption (§8).

# 5. Small chains, $`2\le n\le1024`$ (Appendix A)

## 5.1. Matching the argument to the code

- The sign of the derivative of $`\psi(u)=(2u+z)[u(u+z)]^{-\beta}`$ is determined by $`2(1-2\beta)u(u+z)-\beta z^2`$, and $`\psi`$ decreases then increases. Assigning each node to the left interval on the decreasing side and the right interval on the increasing side gives $`-\omega_{pq}\le t_dw_pw_q/(1-\beta)`$.
- The diagonal and absolute off-diagonal entries of the adjacent-difference matrix and both right-hand sides are nondecreasing in $`s`$. To check an upper candidate use the left-endpoint lower diagonal bound and right-endpoint upper off-diagonal and right-hand-side bounds. Reverse the choices for a lower candidate. This covers every $`s`$ in the interval.
- Monotonicity of loss $`L`$ and gain $`J`$. All of $`t_d`$, $`w_p`$, $`1/(1-\beta)`$ and $`D_{pq}`$ are nondecreasing in β.
- Code. Integer power comparisons determine $`\lfloor Qj^\beta\rfloor`$. The bounds for $`Qt_j`$ and $`Qk_j`$, Toeplitz product indices, scaling of the test (both sides $`Q^2`$), scaling of `loss` and `gain` ($`n^2Q^5(1-b/200)L`$ and $`nQ^4J`$) and final rational inequality agree with Appendix A.

## 5.2. Lattice comparisons

For $`n=2,3,4,7,16,61,200,512,1024`$ and four intervals with $`s`$ at both endpoints and the midpoint (108 cases), I compared the certificate bounds on adjacent differences, upper bound on $`L`$, lower bound on $`J`$ and final lower bound against lattice values ([attack_small.py](attack_small.py), [results](results/attack_small.txt)). There were no violations.

| Interval of $`s`$ | Minimum certified lower bound (all $`n`$) | Lattice $`c_N/n^{1+\beta}`$ at tested $`n`$ |
|---|---:|---:|
| $`[0,0.25]`$ | 0.156 | 0.50  to  1.20 |
| $`[0.25,0.35]`$ | 0.315 | 0.54  to  1.22 |
| $`[0.35,0.40]`$ | 0.347 | 0.55  to  1.22 |
| $`[0.40,0.46]`$ | 0.077 | 0.55  to  1.22 |

# 6. Continuum coefficient $`K`$ (Appendix C)

## 6.1. Rederiving the error estimates

I checked the derivation of $`|K-K[f]|\le2r(d_1+d_3)+d_2`$ from the residual $`D=Lf-g`$ of the trial function $`f`$.

- $`\|e\|_2\le\|e\|_L\le\|D\|_2`$, $`\|\varphi\|_L\le\|g\|_2=s/\sqrt{1-2s}`$ and $`|e(1)|\le r(|D(1)|+\epsilon/\sqrt{1-2s})`$. The last follows from row $`x=1`$ of the equation and $`(T_s1)(1)=1/r`$.
- Both $`F_1`$ and $`F_3`$ are linear in $`f`$, with weight $`L^2`$ norms at most $`1/(q\sqrt r)`$. Write $`F_2`$ as $`q^{-1}\iint[(xy)^q-((1-x)(1-y))^q]\,|x-y|^{-\beta}(\Delta f)^2`$. The absolute weight is at most $`|x-y|^{-s}/q`$, giving $`|\delta F_2|\le(2\epsilon/q)(2\|\varphi\|_L+\epsilon)`$.
- Series truncation (the condition for a term ratio below 3/4 and the remainder $`4|b_N|`$), product error factor $`e_1(M_2+e_2)+e_2M_1`$ and the check of $`\lambda>-1`$ in integration agree with the code.

## 6.2. $`|K|<1200`$ on a complex disk

The enclosures of $`K`$ and $`K'`$ between nodes use a Cauchy integral bound for the interpolation remainder. They require holomorphy on the disk $`|\beta-c|\le4h`$ and the bound $`|K|<1200`$. I retraced the Appendix C estimates.

- Coercivity. The difference between $`\mathrm{Re}\langle f,Lf\rangle`$ and its value at real exponent σ is $`16\eta^2/(1-\sigma)^3\le0.434`$. For $`\sigma<0`$ the kernel falls below 1, so subtract $`4|\sigma|/(1+|\sigma|)\le0.33`$ as well. In both cases $`\mathrm{Re}\langle f,Lf\rangle\ge\frac12\|f\|^2`$.
- The equality $`\|g\|_2^2=|s|^2/(1-2\sigma)`$ holds even for complex $`s`$, giving $`\|\varphi\|_2<7`$ and $`|\varphi(1)|<57`$.
- $`|F_1|\le113`$, $`|F_3|\le39`$ and $`|F_2|\le688`$ (using $`\sqrt{xy}+\sqrt{(1-x)(1-y)}\le1`$). Together they give $`|K|\le1023`$. Even using the intermediate values in Appendix C (128 and 42) gives 1062, below 1200.

The function $`K`$ has a pole at β = 1/4 (earlier report §3.5). The right edge of the last disk is 0.245, short of the pole. The divergence of the bound through $`\sqrt{1-2\sigma}`$ as β → 1/4 is consistent with this.

## 6.3. Comparisons with independent calculations

([attack_root.py](attack_root.py), [results](results/attack_root.txt), [sensitivity and overlap](results/sensitivity.txt))

| Quantity | Comparison | Outcome |
|---|---|---|
| Closed form for $`T_t[x^p(1-x)^u]`$ (`conv`) | mpmath quadrature, 9 exponent pairs × 3 points | Relative difference at most $`2.3\times10^{-24}`$ (quadrature accuracy) |
| Endpoint residual $`D(1)`$ | mpmath quadrature of the same trial function | Level 2 gives $`3.01425\times10^{-6}`$ and $`3.0143\times10^{-6}`$. Level 4 gives $`1.30336\times10^{-16}`$ and $`1.3034\times10^{-16}`$ |
| Residual norm $`\lVert D\rVert_2`$ | Same, trapezoidal rule on points spaced geometrically toward both ends | Level 2 gives $`4.97\times10^{-7}`$ versus certificate $`5.105\times10^{-7}`$. Level 4 gives $`6.42\times10^{-19}`$ versus $`6.488\times10^{-19}`$ |
| Values of $`K`$ at 8 points | Earlier Galerkin method | Differences at most $`1.2\times10^{-7}`$ (Galerkin accuracy) |
| $`K(0.1)`$, $`K(0.23)`$ | Independent ChatGPT computation (log30, 1.1736481 and −0.0167725) | Differences $`2\times10^{-8}`$ and $`1\times10^{-7}`$ |
| Enclosing balls at the same β | Three trial spaces (levels 2, 3, 4) at 9 points | All pairs overlap |
| $`K`$ between nodes | Difference from interpolating polynomial, 5 points | At most $`3\times10^{-10}`$ (allowed remainder at most $`1.8\times10^{-3}`$) |

Overlap of the three balls tests whether the error bounds are too small. The center at level 2 differs from the level 4 value by up to $`2.5\times10^{-6}`$. Its radius is 2 to 7 times that difference. A bound smaller by one order of magnitude would miss the level 4 ball (radius at most $`10^{-16}`$). All available pairs overlapped at nine points including both endpoints of $`\beta_*`$ and 0.2298033. At β = 1/10 level 4 stops with an exception, so I compared the other two.

The upper bound on the residual norm varies smoothly with β (at level 4, $`5.8\times10^{-19}`$ at β = 0.2255, $`6.5\times10^{-19}`$ at 0.2298 and $`6.6\times10^{-19}`$ at 0.2305). Its small size extends beyond the vicinity of $`\beta_*`$.

## 6.4. Dependence of the main theorem on Appendix C

Defining $`\beta_*`$ as the first zero of $`K`$ gives $`K\ge0`$ on $`[0,\beta_*]`$ by definition. The main theorem (positivity at every $`N`$) uses just two facts from Appendix C.

- $`K>0.54`$ on $`[0,0.21]`$ (first half of §7 in the main text).
- $`K(0.23)<0`$ ($`\beta_*<0.23`$, needed to put $`\beta_*`$ within the coverage of Appendices A and B).

Both quantities agree with independent computations to $`10^{-7}`$. Deciding their signs requires fewer than 16 digits. The bound $`K'<-28`$ on $`[0.22,0.23]`$ and the 16-digit bracket are used for root uniqueness, sharpness (negativity for $`\beta>\beta_*`$ at sufficiently large $`N`$), critical constants and the divergence law.

# 7. Critical constants, rounded values and divergence law

([theorem_scan.py](theorem_scan.py), [results](results/theorem_scan.txt))

**Direct scan of the theorem.** I evaluated the starting formula at 13 choices of β from 0 to $`\beta_*`$, taking all $`n`$ from 2 to 600 and 17 more up to 24000. For every β the minimum of $`32\,c_N/n^{5\beta}`$ occurred at $`n=2`$, with 18.75 at $`\beta=\beta_*`$ and 32 at β = 0 (values above 1 agree with the claim).

**Critical constants.** Values computed with mpmath at the midpoint of the bracket lie within the stated intervals.

| Quantity | Computed in this folder | Stated interval |
|---|---|---|
| $`C_*=-a(\beta_*)\zeta(4\beta_*)`$ | 2.11751528263036 | 2.117515282630  to  2.117515282631 |
| $`\gamma=1/(1-4\beta_*)`$ | 12.3782459197276 | 12.378245919727  to  12.378245919728 |
| $`C_*/(-K'(\beta_*))`$ | 0.0250871681 | 0.02508716808  to  0.02508716814 |

The expression for $`C_*=2w_0Z(4\beta)/A^4`$ in the main text also follows from $`a(\beta)=2(1-2\beta)^4\mathrm B(2-\beta,1-\beta)/(1-\beta)`$ and $`Z(u)=-\zeta(u)`$ in the earlier report. I rederived the series remainder in Appendix C (the trapezoidal rule with a fourth-derivative term).

**Check from the lattice.** Using the coarse-grained lattice of the earlier report ([cgl.py](../claude_beta_star/cgl.py), without taking a continuum limit), I computed $`c_N/n^{5\beta_*}`$ for $`\beta=\beta_*`$.

| $`n`$ | Coarse-grained lattice | $`C_*+a_3\zeta(3\beta_*)\,n^{-\beta_*}`$ | Difference |
|---|---:|---:|---:|
| $`10^{6}`$ | 2.073768 | 2.071857 | $`+1.9\times10^{-3}`$ |
| $`10^{10}`$ | 2.112038 | 2.112016 | $`+2.3\times10^{-5}`$ |
| $`10^{12}`$ | 2.115607 | 2.115607 | $`+1\times10^{-8}`$ |
| $`10^{20}`$ | 2.117427 | 2.117488 | $`-6\times10^{-5}`$ |
| $`10^{30}`$ | 2.117289 | 2.117515 | $`-2\times10^{-4}`$ |
| $`10^{40}`$ | 2.116593 | 2.117515 | $`-9\times10^{-4}`$ |

For $`n\le10^{6}`$ the discrepancy is the next correction (order $`n^{-2\beta}`$). For $`n\ge10^{20}`$ it reflects coarse-graining accuracy (relative $`10^{-5}`$ to $`10^{-4}`$). Values remain positive beyond $`2^{34}\approx1.7\times10^{10}`$ and converge to $`C_*`$. Only the starting formula is shared with the proof.

**Rounded value.** At β = 0.2298033, $`K=-1.9136\times10^{-6}`$ (Appendix C). The difference $`7\times10^{-7}`$ from the earlier value $`-2.6\times10^{-6}`$ is comparable to the earlier estimated uncertainty $`6\times10^{-7}`$ in $`K`$. The two-term expansion $`K+C\,n^{-(1-4\beta)}`$ changes sign at $`n\approx6.5\times10^{74}\approx2^{248.5}`$. The counterexample $`n=2^{400}`$ lies beyond this point. I also checked the inequality in §8 of the main text ($`-9.5\times10^{-7}+25\cdot2^{-32}+\cdots<0`$). The earlier finding of positivity throughout $`N\le10^{40}`$ is consistent because the sign change was near $`10^{75}`$.

**Divergence law.** The argument in §9 is correct. Finitely many sizes are simultaneously positive near $`\beta_*`$, the uniform expansion applies to the first negative $`m`$ and its predecessor, and the exponent difference disappears by $`(\beta-\beta_*)\log(\beta-\beta_*)\to0`$. No monotonicity in $`N`$ is used. The asymptotic equivalence does not determine $`N_c`$ at finite distance from criticality (the earlier result $`N_c(0.22985)\approx7.8\times10^{33}`$ versus $`6.2\times10^{33}`$ from this formula).

# 8. Findings

None changes the conclusion. I list them in decreasing order of importance.

1. **Basis of rigor in Appendix B.** Appendix A uses integers and Appendix C uses balls (neither requires an extra rounding assumption). Only Appendix B assumes IEEE 754 rounding for double-precision arithmetic and square roots. The margin of at least a factor $`2^{16}`$ in §4.3 makes practical trouble unlikely. This remains the weakest link in the proof. Since python-flint is available, rewriting the verification of the 17 rectangles in Arb would remove this assumption without changing candidate generation.
2. **Constants in (13).** The constants 6500 and 100 are at least 350 times the measurements. They are valid, but interpreting $`2^{34}`$ as the onset of the asymptotic regime would be misleading. The earlier third term describes the residual well (§3.3).
3. **Exception in certify.py.** When β produces trial exponents differing by an integer (β = 1/5 at level 3 or β = 1/10 at level 4, for example), the program stops with `ValueError("resonant exponent")`. It never silently returns an incorrect value, and the proof nodes avoid these cases. It would help to document the restriction checked by the code in Appendix C, namely $`a\notin\mathbb Z`$ for every conv.
4. **Analyticity in Appendix C.** Interpolation enclosures depend on holomorphy of $`K`$ in complex β. Appendix C gives the key points only, integrability of logarithmic kernel derivatives and coercivity. The argument is standard and I reproduced the numerical bound $`|K|<1200`$ (§6.2). It has not been formalized.
5. **Margin for $`\|W\|_{\mathrm{row}}<2`$.** The value is 1.978 at $`b=0.23`$. This would become binding first in an extension of the range.
6. **Scope of the theorem.** The proof establishes the sign of the finite sum $`c_N(\infty,\beta)`$ of §1 of the earlier report. Its correspondence to the physical quantity (a coefficient in the strong-dephasing expansion in the limit of infinite exit noise ratio) was checked numerically in the earlier report and lies outside this proof. The disclaimer in §1 of the main text about the sign of flux at finite dephasing rates is accurate.
7. **Wording of the summary.** The interval evaluation of 17 regions in log31 is more precisely an evaluation using outward-rounded double precision.

# 9. What I did not check

- I used no proof assistant for formal verification. My rederivations were manual and numerical.
- I trusted Arb, python-flint, NumPy and Python integer arithmetic.
- Comparisons of the five partial sums of Appendix B against the lattice covered $`n\le5000`$ and $`n=2^{18}`$. The solution comparisons reached $`n\le2^{22}`$. For $`2^{22}<n\le2^{34}`$ I rely on the same formulas being evaluated by the same code and the comparison toward $`n\to\infty`$ (coarse-grained lattice in §7, $`\beta=\beta_*`$ only).
- Direct measurements of (13) covered $`n\le32768`$.
- I reran the Appendix A certificate for all $`n=2,\dots,1024`$, but compared lattice values at nine choices of $`n`$.
- Of the 16 digits of $`\beta_*`$, I independently confirmed 10 (ChatGPT's 0.2298032774). The remaining digits and the nine digits of $`K'(\beta_*)`$ depend solely on level 4 of certify.py. Separate quadrature reproduced the residual norm and endpoint values (§6.3), supporting the trial function and residual. I did not independently reproduce the functional $`K[f]`$ itself to 15 digits.
- My comparisons use double precision. Absence of violations does not prove correct rounding of a certificate.

# 10. Reproduction

I used Python 3.13.17, NumPy 2.5.5, mpmath 1.3.0 and python-flint 0.9.0 (.codex_math_dependencies at the repository root). Run each script from this folder with `python -B <filename>`. Existing files were left unchanged.

| File | Purpose | Output (results/) | Estimated time |
|---|---|---|---|
| [identity_exact.py](identity_exact.py) | Rational check of three transformations | identity_exact.txt | 10 seconds |
| [identity_float.py](identity_float.py) | Same checks for noninteger β | identity_float.txt | 10 seconds |
| [constants_check.py](constants_check.py) | Recompute constants in §§3–7 | constants.txt | 1 second |
| [attack_tail.py](attack_tail.py) | Lattice inequalities (argument lattice) and measurement of (13) (argument boxed) | attack_tail_lattice.txt, attack_tail_boxed.txt | 2 and 4 minutes |
| [attack_blocks.py](attack_blocks.py) | Compare Appendix B certificate with lattice ($`n\le5000`$) | attack_blocks.txt | 4 minutes |
| [attack_blocks_big.py](attack_blocks_big.py) | Tightest rectangle at $`n=2^{18}`$ (4 processes) | attack_blocks_big.txt | 7 minutes |
| [attack_blocks_cg.py](attack_blocks_cg.py) | Compare subsolutions and supersolutions ($`n\le2^{22}`$) | attack_blocks_cg.txt | 6 minutes |
| [attack_small.py](attack_small.py) | Compare Appendix A certificate with lattice | attack_small.txt | 2 minutes |
| [attack_root.py](attack_root.py) | Compare closed forms, residuals, values and interpolation in Appendix C | attack_root.txt | 20 minutes |
| [sensitivity.py](sensitivity.py) | Exact power tests, effect of widening, enclosure overlap | sensitivity.txt | 5 minutes |
| [theorem_scan.py](theorem_scan.py) | Direct scan, critical constants, coarse-grained lattice | theorem_scan.txt | 12 minutes |
| [build_report.py](build_report.py) | HTML for the original report | [report.html](../../ja/generalN/claude_beta_positivity_review/report.html) | 1 second |

Running three or more heavy computations concurrently slows them down. Limit concurrency to two.
