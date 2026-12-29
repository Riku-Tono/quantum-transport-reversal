# Positivity at all sizes using short-distance differences and intermediate-distance amplitudes

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`n=N-1\ge2`$, $`a_j=f(j)/f(n)`$, $`k_j=a_j^2`$, and $`h=1/n,\ \rho=h\sum k_j`$. We verify the assertion

$$
 H_n=\frac{\rho^2 f(n)c_N[f]}{2n}>\frac1{1000}
$$

For the exponents considered here, including $`b=113/500=0.226`$, assume that $`f`$ is positive with adjacent ratios between $`(j/(j+1))^b`$ and $`1`$.

The [existing finite-size proof](../../ratio_break/finite/README.en.md) covers $`n\le 2^{24}`$ for $`b\le0.230`$. In what follows assume $`n\ge2^{24}`$. We add three lower bounds to the [main proof in the previous volume](../../ratio_wave/positive/README.en.md). When short-distance couplings are large, differences in the solution are also large, leaving room to improve both the linear exit term and the quadratic form estimate. When intermediate-distance couplings are small, both the row coefficient and the cut kernel decrease. Since all these effects come from the same couplings, we ultimately estimate them together using the same variable.

[Main check](verify.py) · [Computation of additional terms](refine.py) · [Reference row check](rowref.py) · [Triangle estimates](triangle.en.md)

## 1. Notation and results used from the previous volume

Set $`s=2b,\ \alpha=1-s,\ r=1-2s,\ h_0=2^{-24},\ L=1024,\ \delta=1/L,\ Y=17/32`$. Construct the amplitude $`a(x)`$ by log–log linear interpolation of $`a_j`$ at $`x=jh`$, extending it by a constant to the left of the first grid point. Put $`k=a^2`$, $`k_h(x)=k_{\lceil nx\rceil}`$, and $`Z(x)=x^s k(x)`$. Then $`a`$ is nonincreasing and $`Z`$ is nondecreasing. Partition the domain according to the two intervals

$$
 \ell\le Z(\delta)\le u_1,\qquad \ell_2\le Z(Y)\le u
$$

With $`U(x)=\min(x^{-s},u\min(x,Y)^{-s})`$ we have $`k_h\le k\le U`$. Write the coarse cells as $`C_i=(i/L,(i+1)/L]`$, $`0\le i<L`$. The coarse-cell amplitude lower bound $`f'_i`$ from the previous volume is the value of

$$
 \sqrt{\max(1,\ell\max(x,\delta)^{-s},\ell_2\max(x,Y)^{-s})}
$$

at the right endpoint, rounded down in units of $`1/1280`$. For $`x\in C_i`$ we have $`a_{\lceil nx\rceil}\ge(1-1/30000)f'_i`$. Let $`w`$ be the lower bound on $`k_h`$ obtained by rounding $`\max(1,0.9999(f'_i)^2)`$ down in units of $`10^{-5}`$. Let $`A`$ be its integral rounded down in the same units.

In [(1) of the previous volume](../../ratio_wave/positive/README.en.md) the mean-zero solution $`F`$ satisfies

$$
 (L_hF)_p=h\sum_{q\ne p}k_{|p-q|}(F_p-F_q)=k_p-\rho,\qquad
 \nu_i=F_i-F_{i+1}\ge0
$$

In this chapter $`F`$ denotes a finite-dimensional solution. Let $`c`$ be the reference row constant. For each exponent we recheck the [weighted row lemma](../../ratio_next/row/README.en.md) with $`Y=17/32`$ and weight location $`1000/8192`$ after adding $`2/1000`$ to every coefficient in the [table from two volumes earlier](../../ratio_break/large/rows.py). Section 3 describes how to select a smaller coefficient $`c_{\ast}\le c`$.

We use the cut kernel, the three positive terms, and the error estimates in §§1–3 [two volumes earlier](../../ratio_break/large/README.en.md) together with the [moving average in the previous volume](../../ratio_wave/positive/shift.en.md). The revised constants are $`h_0^\alpha<1/8500`$ and $`e_0=1/900`$. We check $`6h_0^\alpha+(2h_0^\alpha+2h_0)/(1-b)^2<e_0`$, $`h_0^\alpha+2/30000\le0.0002`$, and related bounds by comparing integer powers for rational exponents. We can retain the common multiplier $`0.9998-Lh_0`$ for the three positive terms. For an upper bound on $`c_{\ast} A_i`$, multiply a nonnegative upper bound by the reference constant $`c`$. Use the same $`c`$ as in the previous volume for the deduction at the origin.

Denote the dual weights from the previous volume by $`v_y\ge0`$. Set $`V^{\ast}(x)=\sum_y v_y(\mathbf1_{x\le y}-y)`$ and let $`V`$ be its value rounded down in units of $`10^{-5}`$. The dual check at all coarse nodes using the cut-kernel upper bound $`\overline M`$ gives

$$
 H_n\ge B_0-e_0+\int_0^1 V k_h
      -c_{\ast}\operatorname{Var}(k)/\rho,\qquad
 \operatorname{Var}(k)=\int_0^1(k_h-\rho)^2
 \tag{1}
$$

Here $`B_0`$ is a lower bound on $`\lambda B`$ less the deduction at the origin. We now recover quantities discarded at three separate steps leading to (1).

## 2. Lower bounds from the difference equation

Set $`\eta_i=k_i-k_{i+1}`$. Subtract two adjacent rows and expand $`F_p-F_q`$ in adjacent differences to obtain

$$
 \eta_i\le D_i\nu_i,\qquad
 D_i=h\left(\sum_{d=1}^i k_d+\sum_{d=1}^{n-i} k_d\right)\le\frac{2(1/2)^\alpha}{\alpha}<\frac52 .
 \tag{2}
$$

Indeed, the coefficient of $`\nu_i`$ is as displayed, and for $`j<i`$ the coefficient of $`\nu_j`$ is $`h\sum_{p\le j}(k_{i+1-p}-k_{i-p})\le0`$. Reflection gives the same result for $`j>i`$. For the sum we used a right-endpoint sum for $`x^{-s}`$ and concavity.

Let $`\rho_U`$ be an upper bound on $`\int U`$. If $`ih\le e\le Y`$, then

$$
 D_i\le D(e)=\rho_U+u e^\alpha/\alpha .
$$

Put $`z=\min(1,Yu^{-1/s})`$. Then $`U`$ equals $`u x^{-s}`$ up to $`Y`$, equals $`uY^{-s}`$ from $`Y`$ to $`z`$, and equals $`x^{-s}`$ farther right. Thus we can use rational powers to compute $`\rho_U`$ and $`M`$ satisfying

$$
 \rho_U\ge\int_0^1 U,\qquad M\ge\int_0^1 2xU(x)\,dx+2h_0\rho_U
$$

If we cannot verify $`u\ge Y^s`$, set the additional contributions from §§4–5 to zero.

## 3. Combining intermediate- and long-distance contributions with the variance

Set $`X=5/32,\ \phi(x)=(x-X)_+\mathbf1_{x<Y}/2,\ \gamma=8/25`$. Among the rows in the [triangle tail-sum lemma](triangle.en.md) with upper endpoint at least $`u`$ and lower endpoint at most $`\ell`$, choose the one with the smallest $`C`$. The upper bound remains valid if we decrease $`\Psi`$ in the lemma. We therefore construct $`U`$ with **the upper endpoint $`u`$ of the region** and set

$$
 \begin{aligned}
 \bar c&=\lceil 1000(C+10^{-6})\rceil/1000,\qquad
 \Psi_h=\int_X^Y \phi(x)\big(u(h\lceil x/h\rceil)^{-s}-k_h(x)\big)_+\,dx,\\
 d_h&=\int_Y^1(k_h-w),\qquad
 c_{\ast}=\min(c,\bar c+\gamma d_h-\Psi_h)
 \end{aligned}
$$

Indeed, as in the previous volume $`\Delta\le d_h+2h_0`$. Also, $`\Psi_h\le\Psi+\|\phi\|_\infty h_0 k(X)`$ follows because $`U`$ is nonincreasing and the integrals of $`k`$ and $`k_h`$ differ by at most $`h_0 k(X)`$. Since $`2\gamma h_0+(3/16)h_0 X^{-s}<10^{-6}`$, the coefficient $`c_{\ast}`$ works for every tail sum.

We use this choice only when a table entry is available and $`\bar c<c,\ \gamma A\le\bar c`$. Otherwise set $`\bar c=c_{\ast}=c,\ d_h=\Psi_h=0`$. Assume $`H_n\le\tau=1/1000`$. Let $`D`$ be a lower bound on $`B_0-e_0+\int V k_h-\tau`$ and set $`P_0=\max(0,D)/c`$. Then (1) gives $`\operatorname{Var}(k)/\rho\ge P_0`$. Since $`\rho-A\ge d_h`$, for $`0\le g\le\bar c P_0/A`$ we have

$$
 \frac{c_{\ast}\operatorname{Var}(k)}{\rho}
 \le\frac{\bar c}A\int(k_h-A)^2-g(\rho-A-d_h)-P_0\Psi_h .
 \tag{3}
$$

This follows from $`c_{\ast}\le\bar c(1+d_h/A)-\Psi_h`$. We can round $`P_0\phi`$ down at the left endpoint of each coarse cell. Even when $`t=h\lceil x/h\rceil`$ slightly exceeds $`Y`$, we have $`u t^{-s}\le U(t)`$. Section 6 uses a common lower bound for the expression inside the positive part and the cut-kernel difference.

## 4. Increase in the exit contribution on the first cell

Take $`x\in(0,\delta]`$ and $`p=\lceil nx\rceil`$. Restrict the integration variable on the $`q`$ side to coarse cells whose left endpoints are at least $`1/16`$. Thus $`qh>1/16`$. Define five numbers by

$$
 (e_j)_{j=1}^5=(\delta,1/512,1/128,1/32,1/16)
$$

Let $`d_j`$ be nondecreasing upward roundings of $`D(e_j)`$ and set $`r_j=1/d_j,\ r_6=0`$. Choose

$$
 K_0\ge\frac1{r_1}\sum_{j=1}^5 (r_j-r_{j+1})u e_j^{-s}.
$$

Sum the right side of $`\nu_i\ge\eta_i/D_i`$ from (2) over $`p\le i<q`$. Each $`r_j-r_{j+1}`$ can be used through $`i\le\lfloor ne_j\rfloor`$. Monotonicity gives $`k_{\lfloor ne_j\rfloor+1}\le u e_j^{-s}`$. Thus

$$
 F_p-F_q\ge r_1(k_p-K_0)_+ .
$$

In particular, even if the sum for the first $`e_j`$ is empty, the corresponding lower bound on the difference is nonpositive.

Beyond the amplitude on the $`p`$ side used in §3 of the [exit cell-pair bound](../../ratio_threshold/large/README.en.md), we can retain an additional $`(a_p-f'_0)_+`$. Indeed $`a_p\ge(1-1/30000)f'_0+(a_p-f'_0)_+`$. If the $`q`$ side is in $`C_i`$, then $`(q-p)h\ge(i-2)/L`$ and $`a_{q-p}\ge a_q\ge(1-1/30000)f'_i`$. Therefore, choosing

$$
 0<\kappa\le 2\cdot0.9997\,r_1
     \sum_{i=L/16}^{L-1}\frac{(i-2)(f'_i)^2}{L^2}
$$

allows us to add $`\int_0^\delta\kappa(\sqrt{k_h}-f'_0)_+(k_h-K_0)_+`$ to the previous lower bound on $`2\mathcal E(F)`$. The term $`\lambda B`$ has the same remainder for $`a_p`$ on the first cell. Since $`a_{n-p}\ge1,\ \lambda/2>0.49`$, we can add $`0.49\int_0^\delta(\sqrt{k_h}-f'_0)_+`$. Here $`p<n`$.

Combine these two contributions and take $`K\ge K_0-0.49/\kappa,\ B_1\ge f'_0`$. If $`0\le K\le w(0+)`$ is verified, we may add the integral of the following function over the first cell to the right side of (1).

$$
 R_J(k_h)=\kappa(\sqrt{k_h}-B_1)(k_h-K) .
 \tag{4}
$$

When $`\sqrt{k_h}<B_1`$, a negative value of the right side is harmless.

## 5. Recovering the remainder in the short-distance quadratic form

We have $`\Psi_h\le (u-\ell)\int_X^Y\phi(x)x^{-s}dx\le0.065(u-\ell)`$. Indeed, for $`t=h\lceil x/h\rceil`$ use $`Z(t)\ge\ell`$ and evaluate the integral by an antiderivative. Set $`c_0=\bar c-0.065(u-\ell)`$ when applying the improvement of §3 and $`c_0=c`$ otherwise. Then $`c_0\le c_{\ast}`$.

For $`z=dh\le1/16`$ the [original definition](../../general_coupling/ratio/README.en.md) gives

$$
 W_{p,p+d}\le a_d h\sum_{j=1}^{n-d}(2jh+z)k_j\le a_d M .
$$

Indeed, $`a_{j+d}\le a_j`$. Summing the terms with $`2jh`$ over all $`j`$ gives at most $`\int_0^1 2xU(x)\,dx+2h_0\rho_U`$. Removing the last $`d`$ terms lowers the sum by at least $`z(2-z)`$, enough to absorb the additional $`z\rho`$. We used $`\rho\le 1/\alpha<2-1/16`$.

Divide each dyadic band of $`[2^{-16},2^{-4}]`$ into 64 equal parts. Denote each distance interval by $`(x,y]`$. For $`z\in(x,y]`$ put

$$
 w_d^- \le\ell\max(y,\delta)^{-s}\le k_d,\quad
 K_d^+\ge u x^{-s}\ge k_d,\qquad
 r_d=(c_0 w_d^- -M\sqrt{w_d^-})_+ .
$$

If $`r_d>0`$ then $`c_{\ast} k_d-W_{p,p+d}\ge r_d`$, because the function $`c_0 w-M\sqrt w`$ is increasing once it becomes positive. The bound $`w_d^-`$ is nonincreasing in distance. Up to the right endpoint of the last interval where we use a positive lower bound, the remainder is nonnegative at **every** distance, including distances below the partition. Beyond that endpoint apply the tail-sum comparison of §3. Since $`(F_p-F_{p+d})^2`$ is nondecreasing, the total remaining contribution is nonnegative. The same holds if rounding reduces some $`r_d`$ to zero.

Set $`x_p=ph`$. For $`p<d`$ sum (2) over $`p\le i<d`$ to obtain

$$
 (F_p-F_{p+d})^2\ge (k_p-K_d^+)_+^2 /D(y)^2.
$$

For $`p\ge d`$ the right side vanishes. We use only $`p`$ in the first coarse cell, so $`p+d\le n`$. The number of grid points in each distance interval times $`h`$ is at least $`y-x-h_0`$. Hence

$$
 c_{\ast}\langle F,L_h F\rangle-Q(F,F)
 \ \ge\ \int_0^\delta \sum_{(x,y]} W_{xy}(k_h-K_d^+)_+^2,\qquad
 W_{xy}=(y-x-h_0)\frac{r_d}{D(y)^2}
$$

The integration variable is on the $`p`$ side. The interval coefficient $`W_{xy}`$ is local to this section. Round it down, then use the tangent to $`v\mapsto(1-K_d^+ v)_+^2`$ at $`v=1/120`$. With $`z_d=(1-K_d^+/120)_+`$,

$$
 (k-K_d^+)_+^2\ge (2-z_d)z_d\,k^2-2K_d^+ z_d\,k .
$$

Summing the terms, rounding the quadratic coefficient down and the coefficient of the linear deduction up, we obtain

$$
 R_Q(k)=\zeta k^2-\eta k
 \tag{5}
$$

Integrate this expression on the same first cell as in (4) and add it to (1). The symbol $`\eta`$ is distinct from the adjacent difference $`\eta_i`$.

## 6. Excess of the cut kernel over the actual amplitude

Put $`U_d=U(dh)`$. Section 3 of the [proof of the cut-kernel upper bound](../../ratio_break/large/README.en.md) applies directly to the grid kernel with $`k_d`$ replaced by $`U_d`$. The comparison with continuous kernel cell averages and the interpolation use only this upper bound. Thus in (1), derived from the dual conditions at all nodes, even after extracting $`\int V^{\ast} k_h`$ via the main equation we can add

$$
 h^2\sum_{p<q}(U_{q-p}-k_{q-p})(F_p-F_q)
     (\overline V_p-\overline V_q)
 \tag{6}
$$

Here $`\overline V_p`$ is the average of $`V^{\ast}`$ on grid cell $`p`$. Indeed, the linearly interpolated weight for the second cut argument equals the fraction of the cell lying to the left of the cut. Every term is nonnegative.

For each $`d=q-p`$ take $`z\in((d-1)h,dh]`$ and partition $`z`$ into bands $`[\xi,\xi+1/32]`$ with $`\xi=j/32`$ and $`1\le j\le30`$. Restrict the real variable $`x`$ on the $`p`$ side to $`x\le1-\xi-1/32-\delta`$. Then $`x+dh\le1`$ and $`x+dh\ge x+\xi`$. Using the nonincreasing property of $`V^{\ast}`$ and (2), choose nonnegative band coefficients satisfying

$$
 T_j\le\frac25\int_0^{1-\xi-1/32-\delta}
 [V(x)-V(x+\xi)-10^{-5}]_+
 [w(x)-U(x+\xi)]_+\,dx
$$

Indeed, $`k_p-k_q\le(5/2)(F_p-F_q)`$ and $`\overline V_p-\overline V_q`$ is the grid-cell average of $`V^{\ast}(x)-V^{\ast}(x+dh)`$. Since $`V`$ was rounded down, subtract one further unit from the difference. On each coarse cell use the left-endpoint upper bound on $`U(x+\xi)`$ and round the integral down. This bounds (6) below by $`\int T(z)(U(h\lceil z/h\rceil)-k_h(z))\,dz`$. Set $`T=0`$ on unused bands.

For $`z\in C_i`$ with $`z\ge1/32`$,

$$
 M_i^-=(1-32h_0)U((i+1)/L)\le U(h\lceil z/h\rceil).
$$

Indeed, $`x^sU(x)`$ is nondecreasing. For $`X\le z<Y`$ we also have $`M_i^-\le u(h\lceil z/h\rceil)^{-s}`$. Thus combining $`P_0\Psi_h`$ from §3 with (6), and denoting a coarse-cell lower bound on $`P_0\phi`$ by $`P_i`$, we may add

$$
 \int (T+P_i)(M_i^--k_h)
 \tag{7}
$$

This remains valid even on cells where it is negative. Round $`M_i^-`$ down further.

## 7. Combining the estimates into a one-dimensional integral

Take $`J=[Y,1]`$ when using the table of §3 and $`J=\varnothing`$ otherwise. Also set $`P_i`$ to zero when the table is unused. Define

$$
 \begin{aligned}
 V'&=V-T-P_i,\qquad
 C_{\rm add}=\int_0^1 (T+P_i)M_i^-+g\int_J(w-A),\\
 \Phi_x(v)&=\frac{\bar c}{A}(v-A)^2-V'(x)v
       -g\mathbf1_{x\notin J}(v-A)
       -\mathbf1_{x\le\delta}\{R_J(v)+R_Q(v)\}.
 \end{aligned}
$$

Here $`V'`$ denotes a modified weight, with the prime indicating the modification. In (3) we can write $`\rho-A-d_h`$ as $`\int_{J^c}(k_h-A)+\int_J(w-A)`$. Combining (1) and (3)–(7) under the assumption $`H_n\le\tau`$ gives

$$
 H_n\ge B_0-e_0+C_{\rm add}-\int_0^1\Phi_x(k_h(x))\,dx.
 \tag{8}
$$

We use §§4–5 only when $`\ell\ge0.300,\ u\ge Y^s,\ 0\le K\le w(0+),\ w(0+)\ge4`$ and the other checks pass. Then on the first coarse cell

$$
 \begin{aligned}
 e&=\bar c/A-\zeta,\quad
 m=2\bar c+V'(0+)+g-\kappa B_1-\eta,\quad d=(\bar c+g)A-\kappa B_1 K,\\
 \Phi_x(v)&=e v^2-\kappa v^{3/2}-m v+\kappa K\sqrt v+d,\\
 \Phi_x''(v)&=2e-\kappa(3v+K)/(4v^{3/2})\ge 2e-\kappa/2>0 .
 \end{aligned}
$$

The last line uses $`v\ge w(0+)`$. On the other cells the expressions are convex quadratics.

For the integral near the origin up to $`\xi=2^{-20}`$ verify $`m\ge0`$ and $`e u_1\xi^{-s}\ge\kappa\sqrt{u_1}\xi^{-b}+m`$. Put $`M=u_1x^{-s}`$. For $`0<x<\xi`$ we have $`eM-\kappa\sqrt M-m\ge0`$. The function $`v\mapsto ev-\kappa\sqrt v-m`$ is convex with nonpositive value at zero, so on $`0\le v\le M`$ it attains its maximum at $`v=M`$. Since this maximum is nonnegative, the same holds after multiplication by $`v`$. Hence the integral is at most

$$
 \frac{e u_1^2\xi^r}{r}
 -\frac{\kappa u_1^{3/2}\xi^{1-3b}}{1-3b}
 -\frac{m u_1\xi^\alpha}{\alpha}
 +\frac{\kappa K\sqrt{u_1}\xi^{1-b}}{1-b}+d\xi .
$$

If the checks fail, discard both extra terms and use §4 of the [earlier integral estimate near the origin](../../ratio_break/large/README.en.md).

For the remainder, divide each of 20 dyadic bands into 2048 equal parts and integrate the maximum of the values at the lower and upper bounds on $`k_h`$. On $`[\delta,1/8]`$ also apply the [monotonicity estimate from two volumes earlier](../../ratio_break/large/README.en.md) and take the smaller of the two upper bounds. On this interval, even with $`T`$ present, $`V'`$ is constant on each coarse cell, $`P_i=0`$, and convexity in $`v`$ is preserved. Evaluating the two extremes of the monotone $`Z`$ with just one switch is valid only for the secant upper bound constructed here. We make no assumption on the worst profile for the original $`H_n`$.

## 8. Verification of the computer-assisted proof

| Exponent | Closed regions | Classified as empty | Minimum conditional lower bound, rounded down | Certificate and cross-check |
|---|---:|---:|---:|---|
| $`113/500`$ | 452 | 7 | $`0.00104750`$ | [Weights](witness226.csv) · [Cross-check](crosscheck.txt) |
| $`31/137`$ | 1046 | 7 | $`0.00106476`$ | [Weights](witness_plus.csv) · [Cross-check](crosscheck_plus.txt) |

In both cases (8) exceeds $`\tau`$, contradicting the assumption. The minima in the table are the quantities used in this contradiction. The unconditional lower bound we claim is $`1/1000`$. Smaller $`b`$ restricts the admissible set, so the proof holds throughout $`0\le b\le31/137`$.

**Rounding and product ranges.** As in the [integer checks of the previous volume](../../ratio_wave/positive/README.en.md), we determine rounding of rational powers by integer-power comparisons. Use scale $`S=10^5`$ for the final integral and $`T_s=10^6`$ for coefficients of additional terms. Bracket square-root candidates by adjacent integer squares. For $`R_J`$, first round $`\kappa(\sqrt v-B_1)`$ down, then multiply by the nonnegative $`v-K`$. For $`R_Q`$ also round the linear coefficient up before subtracting it.

- $`|V|\le2000,\ w\le24`$. The integer sum in §6 is at most $`2L\cdot4000\cdot24 S^2<2^{63}`$. We use $`T<100,\ P_i\le1.5,\ g\le5`$.
- On the finite mesh $`v<550,\ |V'|\le2102`$. The numerator of the quadratic term is at most $`601(550S)^2`$. Before summing we check an absolute bound for each block.
- In §5, $`X'=T_s K_d^+\le160T_s`$. The quantity $`2X'(120T_s-X')_+`$ fits in a signed 64-bit integer. The weight density is at most $`14T_s`$, the linear coefficient at most $`61T_s`$, and the integer sum of widths at most $`2^{20}`$. The final test uses arbitrary-precision rational arithmetic.

The [region and dual-weight cross-check](crosscheck.py) verifies coverage of the 500,500 ordered elementary cells, integration over the distance bands, the conditions at all coarse nodes, and related properties. We also used the [short-distance cross-check](check_bonus.py) and the [tail-sum cross-check](check_triangle.py). The checks share some settings and procedures. Run the following commands for each exponent. For the second run, append `--plus` to every line. Checking the saved coefficient tables and weights requires no candidate regeneration.

~~~sh
python -B generalN/ratio_surf/positive/rowref.py
python -B generalN/ratio_surf/positive/triangle.py
python -B generalN/ratio_surf/positive/check_triangle.py
python -B generalN/ratio_surf/positive/verify.py
python -B generalN/ratio_surf/positive/crosscheck.py
python -B generalN/ratio_surf/positive/check_bonus.py
~~~

[Main log including the finite range](results.txt) · [Main log for the additional exponent](results_plus.txt) · [Short-distance cross-check](check_bonus_plus.txt) · [Triangle cross-check](check_triangle_plus.txt)
