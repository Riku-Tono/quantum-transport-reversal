---
title: "Where does N_c(β) diverge? Identifying the critical exponent β* = 0.2298"
subtitle: "Large-N asymptotics of the strong-dephasing coefficient c_N(∞, β), the continuum integral equation, and numerical calculations for β < 0.4 | n = N − 1, s = 2β"
lang: en
---

**English** · [日本語](../../ja/generalN/claude_beta_star/report.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

> **Historical numerical study.** The later [certified bracket](../beta_positivity/README.en.md) places the true zero strictly below the rounded estimate 0.2298033.

> The code and output are in [generalN/claude_beta_star/](.) at the repository root. References to “this folder” in the text refer to that directory.

# 0. Conclusions

**Question.** With couplings $`J/|i-j|^{\beta}`$, let

$$
 N_c(\beta)=\min\{N\ge3:\ c_N(\infty,\beta)<0\}
$$

be the first number of sites at which the large-noise-ratio limit $`c_N(\infty,\beta)`$ of the strong-dephasing coefficient becomes negative. As β decreases below 0.4, where does this number diverge? At a positive critical exponent or as β → 0? This was an open problem in §§5.3 and 12 of the [initial report](../report.md) and at the end of log28.

**Answer.** The divergence occurs before β reaches zero, at a **positive critical exponent**

$$
 \boxed{\ \beta^*=0.2298033\ }\qquad(\text{numerical, uncertainty about }1\times10^{-8})
$$

For $`\beta>\beta^*`$, $`N_c`$ is finite. For $`\beta\le\beta^*`$, we found $`c_N(\infty,\beta)>0`$ at every size tested.

Four results support this conclusion.

1. **Large-N behavior** (derivation and numerical checks). For $`0\le\beta<1/4`$ we obtain $`c_N(\infty,\beta)\simeq K(\beta)\,n^{1+\beta}`$. The coefficient $`K`$ can be expressed using the solution of an integral equation on $`[0,1]`$ (§3). The value $`K(0)=1`$ reproduces the exact all-to-all result $`c_N=N-2`$, and $`K'(0)=2`$ can also be calculated by hand. As β → 1/4, on the other hand, $`K\simeq-a(\beta)/(1-4\beta)\to-\infty`$. Thus $`K`$ changes sign in $`(0,1/4)`$.
2. **Location of the zero** (numerical). Solving the integral equation numerically yields a single zero of $`K`$ at $`\beta^*=0.2298033`$ (§4).
3. **Form of the divergence** (derivation and numerical checks). At finite N there is a positive correction $`K_5\,n^{-(1-4\beta)}`$, so for $`\beta^*<\beta<1/4`$ we obtain

$$
 N_c(\beta)\simeq\Bigl[\frac{K_5(\beta)}{-K(\beta)}\Bigr]^{1/(1-4\beta)}\ \xrightarrow[\ \beta\downarrow\beta^*\ ]{}\ \Bigl[\frac{A}{\beta-\beta^*}\Bigr]^{\gamma},\qquad
 \gamma=\frac{1}{1-4\beta^*}=12.378,\qquad A=0.0251 .
$$

   The limiting power law has an exponent greater than 12 because $`\beta^*`$ lies just below 1/4. However, the simple power law on the right applies only once $`\beta-\beta^*\lesssim10^{-5}`$. Over the accessible numerical range we need the expression on the left, or its extension to the next correction (§§5 and 6.3).

4. **Lattice calculation** (numerical). Direct calculation on the lattice gives an increase in $`N_c`$ from 246 at β = 0.40 to 66,299 at β = 0.27, resolved to the individual integer (§6.1). A method that retains the sites at the ends individually and groups the interior sites (§6.2) follows the growth to $`3.3\times10^{6}`$ at β = 0.25, $`1.0\times10^{30}`$ at β = 0.2299, and approximately $`8\times10^{33}`$ at β = 0.22985. The values agree with the asymptotic formula above (Figure 1 and §6.3).

![Figure 1. N_c(β) on a logarithmic vertical axis. Blue shows the direct lattice computation, orange the coarse-grained lattice, green the zero of the three-term asymptotic formula, and the dashed line marks β*.](fig_Nc.en.svg)

A further result is the growth of $`|c_N(\infty,\beta)|`$ for β < 1/2, including the amplitude (§§3.6 and 6.6). The signed leading terms are $`K(\beta)\,n^{1+\beta}`$ for β < 1/4 and $`-a(\beta)\zeta(4\beta)\,n^{5\beta}`$ for 1/4 < β < 1/2. The exponent reaches 5/2 at β = 1/2. For β > 1/2 we have order-of-magnitude estimates and partial numerical results (table in §3.6).

**Strength of the evidence.** Section 8 classifies the claims. The main distinctions are as follows.

- The continuum formulas in §3 come from formal asymptotic analysis. A rigorous proof is missing here. We checked the formulas by comparing $`K`$ from the integral equation with computations on the lattice itself up to N = $`10^{40}`$, finding agreement to five or six digits (§6.5).
- We obtained $`\beta^*`$ numerically. A closed form is unknown.
- Positivity at every N for $`\beta\le\beta^*`$ is supported by direct computations at all N ≤ 3000, the coarse-grained lattice up to N = $`10^{40}`$, and the asymptotic formulas. These do not prove the claim for all N.
- The sign of the coefficient $`c_N(\infty,\beta)`$ defines $`N_c`$. The sign of the flux at finite dephasing is a separate issue. Section 7 discusses the limits of applicability.

# 1. Setup and starting formulas

Our notation follows the independent verification notes (ChatGPT, log28 and page 4 of transport-13-14-ja.pdf, outside this repository) and §§1–2 of the [proof for β = 1](../beta1_threshold_proof.html). Site 1 is the entrance and site $`N`$ the exit. Write $`n=N-1`$ for the number of internal sites. Set

$$
 t_d=d^{-\beta},\qquad b_i=t_{N-i},\qquad R=\sum_{i=1}^{n}b_i^2,\qquad w_i=\frac{b_i^2}{R},\qquad
 (Lu)_i=\sum_{j\ne i}t_{|i-j|}^{2}\,(u_i-u_j)\quad(1\le i,j\le n)
$$

Use the solutions of the two equations on the internal sites,

$$
 Lu=e_1-w,\qquad Lv=\mathbf 1-n\,w
$$

where additive constants disappear upon taking differences. Then

$$
 c_N(\infty,\beta)=C_{\mathrm{int}}+C_{\mathrm{exit}},
$$

$$
 C_{\mathrm{int}}=2\sum_{1\le i<j\le n}W_{ij}\,(u_i-u_j)(v_i-v_j),\qquad
 W_{ij}=t_{ij}\sum_{\ell\le n,\ \ell\ne i,j}(2\ell-i-j)\,t_{i\ell}\,t_{\ell j},
$$

$$
 C_{\mathrm{exit}}=\frac{2}{R}\sum_{1\le i<j\le n}(j-i)\,t_{ij}\,b_i\,b_j\,\bigl[(v_i-v_j)+n\,(u_i-u_j)\bigr].
$$

The term $`C_{\mathrm{int}}`$ comes from triangles excluding the exit, and $`C_{\mathrm{exit}}`$ from triangles including it. The relation to the physical quantity is $`\lim_{\Gamma\to\infty}\Gamma^3\Delta\Phi/(dJ^3)=-c_N(r)/t_0(r)^2`$. When $`c_N<0`$, uphill transport dominates in the strong-dephasing regime.

**Checking the formula** (exact and multiprecision calculations). The expression was reported previously. We checked it against Theorem 3 of the [initial report](../report.md), the triangle sum at finite exit-noise ratio ([check_formula.py](check_formula.py) and [log](results/check_formula.txt)).

| Check | Result |
|---|---|
| For β = 1, N = 3–13, calculate in rational arithmetic and compare with the published exact values of $`c_N(\infty)`$ | Exact agreement as rationals in all 11 cases |
| For β = 0.1, 0.3, 0.45, 0.75, 1.7, evaluate the sum in Theorem 3 to 60 digits at exit ratios $`q=10^{6},10^{12},10^{24}`$ and compare with the formula above | The difference falls in proportion to $`1/q`$ to about $`10^{-5},10^{-11},10^{-23}`$, respectively |
| For β = 0, check $`c_N=N-2`$ | Agreement for N = 3, 10, 57 |
| Known thresholds for β = 1, 0.75, 0.6, 0.5, 0.45, 0.4 | The first negative N values are 14, 23, 40, 76, 124, 246, in agreement with the table in log28 |

We use three computational methods below. Section 6 describes their roles and accuracy.

# 2. A closed form for triangle weights

**Lemma 1** (proved). Let $`i<j`$ and $`d=j-i`$. Setting $`G_d(M)=\sum_{m=1}^{M}(2m+d)\,[m(m+d)]^{-\beta}`$ gives

$$
 W_{ij}=t_d\,\bigl[\,G_d(n-j)-G_d(i-1)\,\bigr].
$$

*Proof.* Split the sum over $`\ell`$ into three parts. For $`\ell>j`$ put $`m=\ell-j`$. Then $`2\ell-i-j=2m+d`$ and $`t_{i\ell}t_{\ell j}=[m(m+d)]^{-\beta}`$, so the sum is $`G_d(n-j)`$. For $`\ell<i`$ put $`m=i-\ell`$. Only the sign changes, giving $`-G_d(i-1)`$. For $`i<\ell<j`$ the reflection $`\ell\mapsto i+j-\ell`$ preserves $`t_{i\ell}t_{\ell j}`$ and reverses the sign of $`2\ell-i-j`$, so the sum vanishes. ∎

Two consequences follow. Since $`G_d`$ increases with $`M`$, **the sign of $`W_{ij}`$ equals the sign of $`n+1-i-j`$**. It is positive for pairs nearer the entrance and negative for pairs nearer the exit, as in the reflection argument of the independent verification notes. Also,

$$
 \frac{d}{dm}\,\frac{[m(m+d)]^{1-\beta}}{1-\beta}=(2m+d)\,[m(m+d)]^{-\beta}
$$

so replacing the sum $`G_d(M)`$ with an integral gives the closed form $`[M(M+d)]^{1-\beta}/(1-\beta)`$. This is why the weights in the continuum limit in §3 are elementary functions. In numerical calculations the lemma allows us to compute $`C_{\mathrm{int}}`$ in $`O(n^2)`$ operations and $`O(n)`$ memory without building the entire matrix $`W`$ (§6.1).

# 3. Large-N asymptotic analysis

This section is a formal asymptotic analysis. We have not justified the intermediate limiting operations of replacing sums by integrals and retaining only leading terms. Sections 4 and 6 check the results numerically. Below write $`s=2\beta`$.

## 3.1. For β < 1/2, transitions from a single site span the chain

When $`s<1`$, the sum $`H_M^{(s)}=\sum_{k=1}^{M}k^{-s}=\dfrac{M^{1-s}}{1-s}+\zeta(s)+O(M^{-s})`$ grows without bound as $`M`$ increases. Thus the diagonal entries of $`L`$ and the quantity $`R`$ satisfy

$$
 D_i=\sum_{j\ne i}t_{|i-j|}^{2}=H^{(s)}_{i-1}+H^{(s)}_{n-i}\simeq n^{1-s}\,m(x),\qquad
 m(x)=\frac{x^{1-s}+(1-x)^{1-s}}{1-s},\qquad R=H^{(s)}_{n}\simeq\frac{n^{1-s}}{1-s}
$$

where $`x=i/n`$. Distant sites determine the sum of transition rates. For a smooth $`f`$, the operator $`L`$ therefore takes the integral form

$$
 (Lf)_i\simeq n^{1-s}\,(\mathcal Lf)(x),\qquad (\mathcal Lf)(x)=\int_0^1|x-y|^{-s}\,\bigl(f(x)-f(y)\bigr)\,dy
$$

This differs from the differential-operator behavior for β > 1/2.

## 3.2. Continuum equations

**$`v`$.** The right side $`\mathbf 1-n\,w`$ is smooth, with $`n\,w_i\simeq(1-s)(1-x)^{-s}`$. Setting $`v_i=n^{-(1-s)}\,\tilde v(x_i)`$ gives

$$
 \mathcal L\tilde v=1-(1-s)(1-x)^{-s}.
$$

**$`u`$.** The right side $`e_1-w`$ has a unit source at site 1. The row for site 1 gives a value of $`u_1`$ exceeding the others by $`J=1/D_1\simeq(1-s)\,n^{-(1-s)}`$, a jump confined to a single site. This jump appears in the other rows as a source $`t_{i1}^{2}J`$. Setting $`u_i=J\,\delta_{i1}+n^{-(2-s)}\,\tilde u(x_i)`$ gives

$$
 \mathcal L\tilde u=(1-s)\,\bigl[x^{-s}-(1-x)^{-s}\bigr].
$$

Both right sides integrate to zero. The solutions are determined up to additive constants. The reflection $`x\mapsto1-x`$ relates the right sides, so a single unknown function suffices.

$$
 \mathcal L\varphi=1-(1-s)\,x^{-s},\qquad \tilde v(x)=\varphi(1-x),\qquad \tilde u(x)=\varphi(1-x)-\varphi(x).
$$

**Weights.** Lemma 1 gives $`W_{ij}\simeq n^{2-3\beta}\,\mathcal W(x,y)`$ with

$$
 \mathcal W(x,y)=\frac{|x-y|^{-\beta}}{1-\beta}\Bigl\{[(1-x)(1-y)]^{1-\beta}-(xy)^{1-\beta}\Bigr\}.
$$

## 3.3. The coefficient K(β)

Split the sum for $`c_N`$ into four parts. Each is of order $`n^{1+\beta}`$.

| Label | Origin | Value |
|---|---|---|
| (a) | Internal pairs including site 1, from the jump of $`u`$ times the difference in $`v`$ | $`2(1-s)\,F_1`$ |
| (b) | All other internal pairs | $`F_2`$ |
| (c) | Smooth part of the exit triangles | $`2(1-s)\,F_3`$ |
| (d) | Part of the exit triangles involving the jump of $`u`$ | $`2(1-s)^2\,B(2-\beta,1-\beta)`$ |

$$
 F_1=\int_0^1\frac{y^{-\beta}(1-y)^{1-\beta}}{1-\beta}\,\bigl[\tilde v(0)-\tilde v(y)\bigr]\,dy,\qquad
 F_2=\int_0^1\!\!\int_0^1\mathcal W(x,y)\,\bigl[\tilde u(x)-\tilde u(y)\bigr]\bigl[\tilde v(x)-\tilde v(y)\bigr]\,dx\,dy,
$$

$$
 F_3=\iint_{x<y}(y-x)^{1-\beta}\,[(1-x)(1-y)]^{-\beta}\,\bigl[(\tilde u+\tilde v)(x)-(\tilde u+\tilde v)(y)\bigr]\,dx\,dy .
$$

Here $`B`$ is the beta function. For example, (a) is $`2\sum_jW_{1j}\,J\,(v_1-v_j)`$, of order $`n\cdot n^{2-3\beta}\cdot n^{-(1-s)}\cdot n^{-(1-s)}=n^{1+\beta}`$. The other terms can be counted similarly. Combining them gives

$$
 \boxed{\ c_N(\infty,\beta)\simeq K(\beta)\,n^{1+\beta},\qquad
 K=2(1-s)F_1+F_2+2(1-s)\bigl[F_3+(1-s)B(2-\beta,1-\beta)\bigr]\ }\qquad(0\le\beta<1/4).
$$

## 3.4. Endpoint checks

**β = 0.** Since $`\varphi`$ is constant, $`F_1=F_2=F_3=0`$ and $`K(0)=2B(2,1)=1`$. On the lattice all $`t`$ are 1, $`v`$ is constant, and $`u_1-u_j=1/n`$. Hence $`C_{\mathrm{exit}}=n-1=N-2`$ holds exactly, in agreement with the continuum result.

**First order in β.** We have $`1-(1-s)x^{-s}=s(1+\ln x)+O(s^2)`$, and at β = 0, $`\mathcal Lf=f-\int f`$. Thus $`\varphi=s(1+\ln x)+O(s^2)`$. Substitution gives (a) $`=\beta`$, (b) $`=O(\beta^2)`$, and (c)+(d) $`=1+\beta`$, yielding

$$
 K(\beta)=1+2\beta+O(\beta^2).
$$

The numerical solution gives $`[K(0.02)-1]/0.02=1.977`$ and $`[K(0.05)-1]/0.05=1.922`$, approaching slope 2. **Since $`K>0`$ for small β, the divergence cannot occur at β = 0.** This answers half of our question.

## 3.5. The layer near the exit, the pole at β = 1/4, and the lattice correction

As $`x\to0`$ we have $`m(x)\to1/(1-s)`$, so $`\varphi(x)=-(1-s)^2x^{-s}+O(1)`$. Writing the distance from the exit as $`\xi=1-x`$ gives

$$
 \tilde u,\ \tilde v=-(1-s)^2\,\xi^{-s}+O(1)\qquad(\xi\to0).
$$

In lattice terms, the outflow $`w_j`$ to the exit creates a local dip $`-w_j/D_j`$. At the site $`p`$ steps from the exit, both $`u`$ and $`v`$ have dips proportional to $`p^{-2\beta}`$.

The product of these two quantities enters $`F_2`$. The weights near the exit are negative, with $`\int_0^1\mathcal W(1,y)\,dy=-B(2-\beta,1-\beta)/(1-\beta)`$. Thus $`F_2`$ contains the term

$$
 -a(\beta)\int_0\xi^{-4\beta}\,d\xi,\qquad a(\beta)=\frac{2\,(1-2\beta)^4\,B(2-\beta,1-\beta)}{1-\beta}
$$

which diverges as β → 1/4. The other terms remain finite at β = 1/4, so

$$
 K(\beta)=K_{\mathrm{reg}}(\beta)-\frac{a(\beta)}{1-4\beta},\qquad K_{\mathrm{reg}}\ \text{is finite for}\ \beta<1/3.
$$

On the lattice the sum $`\sum_{p\ge1}p^{-4\beta}`$ replaces the integral $`\int\xi^{-4\beta}d\xi`$. The constant term in $`\sum_{p\le P}p^{-4\beta}=P^{1-4\beta}/(1-4\beta)+\zeta(4\beta)+\cdots`$ gives the largest finite-N correction. The same mechanism applies to $`b_j\times(\text{dip})\propto p^{-3\beta}`$ in the exit triangles. Combining the results gives

$$
 \boxed{\ \frac{c_N(\infty,\beta)}{n^{1+\beta}}=K_{\mathrm{reg}}(\beta)-a(\beta)\Bigl[\frac{1}{1-4\beta}+\zeta(4\beta)\,n^{-(1-4\beta)}\Bigr]
 +a_3(\beta)\,\zeta(3\beta)\,n^{-(1-3\beta)}+\cdots\ },\qquad a_3(\beta)=\frac{2(1-2\beta)^3}{1-\beta}.
$$

The square bracket becomes $`\ln n+\gamma_E`$ at β = 1/4, making this formula applicable across β = 1/4. We call it the “three-term asymptotic formula.” Dropping the last term involving $`a_3`$ gives the “two-term asymptotic formula,” $`K+K_5\,n^{-(1-4\beta)}`$. The remaining corrections decay faster, as checked numerically in §6.5. We have not calculated their coefficients.

For $`\beta<1/4`$ we have $`\zeta(4\beta)<0`$, so the first correction $`K_5\,n^{-(1-4\beta)}`$ with $`K_5=-a\,\zeta(4\beta)>0`$ is positive. **A finite chain lies on the more positive side of the limiting value.**

## 3.6. Growth exponents for β > 1/4

For $`\beta>1/4`$, the sum $`\sum_pp^{-4\beta}`$ converges on the lattice scale, and a few sites near the exit dominate $`C_{\mathrm{int}}`$. The formula of §3.5 gives

$$
 c_N(\infty,\beta)\simeq-a(\beta)\,\zeta(4\beta)\,n^{5\beta}\qquad(1/4<\beta<1/2),
$$

The sign is negative, so the asymptotic prediction is $`c_N<0`$ for sufficiently large N. We checked this numerically, including the amplitude (§6.6).

For β > 1/2, $`R`$ and $`D_j`$ become independent of N and $`L`$ becomes a fractional Laplacian, with ordinary diffusion for β > 3/2. The same power counting gives contributions from pairs in the bulk of order $`n^{1+\beta}`$ for β < 3/2 and $`n^{7-3\beta}`$ for β > 3/2. The exit layer contributes at order $`n^{4-3\beta}`$ for 1/2 < β < 3/4 and $`n`$ for β > 1. Near the exit the dips of $`u`$ and $`v`$ decay as $`p^{2\beta-2}`$, and the sum of their products $`\sum_pp^{4\beta-4}`$ converges only for β < 3/4. Taking the larger contribution gives the table below. **The rows for β > 1/2 are power-counting estimates only.** We have derived neither the amplitude nor the sign in that range.

| Range of β | Leading term | Evidence |
|---|---|---|
| $`0\le\beta<1/4`$ | $`K(\beta)\,n^{1+\beta}`$, positive for $`\beta<\beta^*`$ | Derivation and numerical checks |
| $`\beta=1/4`$ | $`-a\,n^{5/4}\ln n`$ | Same |
| $`1/4<\beta<1/2`$ | $`-a(\beta)\zeta(4\beta)\,n^{5\beta}`$ | Same, including amplitude |
| $`1/2<\beta<3/4`$ | $`\propto n^{4-3\beta}`$, layer near the exit | Estimate with numerical check of the exponent up to N = $`10^{40}`$ |
| $`3/4<\beta<3/2`$ | $`\propto n^{1+\beta}`$, bulk | Estimate and numerics at N ≈ $`10^{4}`$, with convergence still in progress |
| $`3/2<\beta<2`$ | $`\propto n^{7-3\beta}`$, diffusive bulk | Estimate only |
| $`\beta>2`$ | $`\propto n`$, layers at both endpoints | Estimate consistent with the β → ∞ expansion $`-2(N-6)2^{-\beta}`$ |

The exponent is continuous and piecewise linear, reaching 5/2 at β = 1/2. If the estimates hold, it decreases to 7/4 at β = 3/4 and reaches 5/2 again at β = 3/2. Logarithms appear at transition points.

# 4. Numerical calculation of K(β) and β*

## 4.1. Method

We solve $`\mathcal L\varphi=1-(1-s)x^{-s}`$ by a piecewise-constant Galerkin method ([continuum.py](continuum.py)). The solution has singularities of type $`x^{-s}`$ at the endpoints, so we divide the domain uniformly in the logarithm of the distance to the nearer endpoint, with ratio $`e^{\delta}`$ and first interval $`[0,10^{-24}]`$. The integral of $`|x-y|^{-\sigma}`$ over a pair of intervals has a closed form, which we include exactly in a form that avoids cancellation. For $`F_2`$ we subtract the singular product $`\xi^{-4\beta}`$ on the exit side using the same interval averages, then add it back analytically to compute $`K_{\mathrm{reg}}`$ directly. The error is $`O(\delta^2)`$, and we remove the leading error by Richardson extrapolation from the three levels $`\delta,\delta/2,\delta/4`$.

## 4.2. Convergence and agreement with the lattice

Values of $`K_{\mathrm{reg}}`$ at $`\beta=\beta^*`$ are shown below.

| Mesh sequence | Three levels | Extrapolation |
|---|---|---|
| $`\delta=0.08,0.04,0.02`$, first interval $`10^{-24}`$ | 2.2197197, 2.2199106, 2.2199590 | 2.2199752 |
| $`\delta=0.16,0.08,0.04`$, $`10^{-24}`$ | — | 2.2199746 |
| $`\delta=0.16,0.08,0.04`$, $`10^{-32}`$ | — | 2.2199747 |
| $`\delta=0.12,0.06,0.03`$, $`10^{-18}`$ | — | 2.2199750 |

The spread is $`6\times10^{-7}`$. Dividing by the magnitude of the slope $`dK/d\beta=-84.4`$ at the zero gives an uncertainty of $`7\times10^{-9}`$ in $`\beta^*`$.

We tested the continuum formula itself by comparing with the lattice computation. At β = 0.1, the integral equation gives $`K=1.1736480`$. The values of $`c_N/n^{1+\beta}`$ computed by coarse-graining the actual lattice (§6.2) lie within $`1.17365\pm1\times10^{-5}`$ for N from $`10^{10}`$ to $`10^{40}`$ (table in §6.5). The two separate programs share only the formulas in §1.

## 4.3. Table and zero of K(β)

![Figure 2. K(β) starts at 1 for β = 0, peaks near β = 0.14, vanishes at β* = 0.22980, and tends to −∞ as β approaches 1/4.](fig_K.en.svg)

| β | $`K_{\mathrm{reg}}`$ | $`a(\beta)`$ | $`K=K_{\mathrm{reg}}-a/(1-4\beta)`$ |
|---:|---:|---:|---:|
| 0 | 2.0000000 | 1.0000000 | +1.0000000 |
| 0.05 | 2.0510419 | 0.7639699 | +1.0960796 |
| 0.10 | 2.1036657 | 0.5580106 | +1.1736480 |
| 0.15 | 2.1557063 | 0.3847418 | +1.1938519 |
| 0.20 | 2.2012554 | 0.2457482 | +0.9725144 |
| 0.21 | 2.2085541 | 0.2221072 | +0.8203843 |
| 0.22 | 2.2148929 | 0.1998433 | +0.5495322 |
| 0.225 | 2.2176385 | 0.1892249 | +0.3253896 |
| **0.2298033** | **2.2199746** | **0.1793449** | **0** |
| 0.23 | 2.2200636 | 0.1789469 | −0.0167731 |
| 0.235 | 2.2221373 | 0.1690077 | −0.5946578 |
| 0.24 | 2.2238269 | 0.1594053 | −1.7613053 |
| 0.245 | 2.2250985 | 0.1501376 | −5.2817796 |
| 0.25 | 2.2259175 | 0.1412022 | (pole) |
| 0.28 | 2.2199228 | 0.0944099 | — |

See [all 22 points and the values at each level](results/beta_star_quick.txt). At β ≥ 0.27 the accuracy of $`K_{\mathrm{reg}}`$ decreases as we approach the pole at β = 1/3. The error is about $`10^{-5}`$ at 0.28 and $`6\times10^{-4}`$ at 0.30.

The computed $`K`$ increases up to β ≈ 0.14 and then decreases, crossing zero only once. At $`\beta^*`$ the breakdown is

$$
 \underbrace{0.1757}_{\text{(a) internal pairs including site 1}}+\underbrace{1.4579}_{\text{(c)+(d) exit triangles}}
 +\underbrace{0.5863-\frac{0.1793}{0.0808}}_{\text{(b) other internal pairs}\ =\ -1.6336}=0 .
$$

As at the boundary between 13 and 14 sites for β = 1, the negative internal contribution overtakes the positive contribution of the exit triangles. Here, for β < 1/2, both contributions grow with the same power $`n^{1+\beta}`$ in the comparison, so β determines the crossover. Only the coefficient of the negative contribution grows as $`1/(1-4\beta)`$, producing a balance just below 1/4.

$$
 \beta^*=0.2298033,\qquad 1-4\beta^*=0.0807869,\qquad \frac{dK}{d\beta}\Big|_{\beta^*}=-84.41,\qquad K_5(\beta^*)=-a\,\zeta(4\beta^*)=2.1175 .
$$

# 5. How N_c diverges

For $`\beta^*<\beta<1/4`$ we have $`K<0`$ and $`K_5>0`$. At $`N_c`$ the leading term and the first correction cancel, so §3.5 gives

$$
 K(\beta)+K_5(\beta)\,n_c^{-(1-4\beta)}\simeq0\quad\Longrightarrow\quad
 N_c(\beta)\simeq\Bigl[\frac{K_5(\beta)}{-K(\beta)}\Bigr]^{1/(1-4\beta)} .
$$

As $`\beta\downarrow\beta^*`$ we have $`-K\simeq84.41\,(\beta-\beta^*)`$. Thus

$$
 \boxed{\ N_c(\beta)\simeq\Bigl[\frac{A}{\beta-\beta^*}\Bigr]^{\gamma},\qquad
 \gamma=\frac{1}{1-4\beta^*}=12.378,\qquad A=\frac{K_5(\beta^*)}{|K'(\beta^*)|}=0.02509\ }
$$

The growth in $`N_c`$ is steep. Decreasing β by just 0.02 from 0.27 to 0.25 increases it by a factor of 50, and at 0.24 it has increased by another factor of more than 100 (§6.3).

**Convergence to the power law is very slow.** The exponent $`1/(1-4\beta)`$ itself varies with β. The ratio between the boxed formula and the preceding formula is of order $`\exp\bigl[4(\beta-\beta^*)\ln(A/(\beta-\beta^*))/(1-4\beta^*)^2\bigr]`$. It approaches 1 only for $`\beta-\beta^*\lesssim10^{-5}`$, by which point $`N_c`$ exceeds $`10^{40}`$. Over the computationally accessible range ($`\beta-\beta^*\ge5\times10^{-5}`$) the boxed expression gives only an order-of-magnitude estimate. There we use the preceding two-term formula or the zero of the three-term formula of §3.5, which includes the $`n^{-(1-3\beta)}`$ correction. As §6.3 shows, the three-term formula reproduces the coarse-grained lattice results within 0.1% for β = 0.24–0.23.

**There is no divergence at β = 1/4.** There $`c_N/n^{5/4}\simeq K_{\mathrm{reg}}-a(\ln n+\gamma_E)+\cdots`$ and $`N_c`$ remains finite. The divergence occurs only at $`\beta^*`$.

# 6. Numerical calculations on the lattice

We used three methods implemented in separate programs that share only the formulas of §1.

| Method | Approximation | Accessible sizes | Role |
|---|---|---|---|
| Direct computation (§6.1) | Only double-precision rounding | N ≈ $`10^{5}`$ | Resolves $`N_c`$ to the integer and benchmarks the other methods |
| Coarse-grained lattice (§6.2) | Treat $`u,v`$ as constant on interior intervals, with error about $`10^{-5}`$ after extrapolation | N ≈ $`10^{60}`$, β ≤ 0.6 | Very large N near $`\beta^*`$ |
| Continuum limit (§4) | Only the leading term as N → ∞ | — | $`K(\beta)`$ and $`\beta^*`$ |

## 6.1. Direct computation

[cinf.py](cinf.py) evaluates the formulas in §1 directly. Since $`L`$ is a difference of Toeplitz and diagonal matrices, we solve the linear systems by conjugate gradients using FFT matrix–vector products. For β < 1/2 the residual reaches $`10^{-16}`$ in 10–30 iterations. For $`C_{\mathrm{int}}`$ we use Lemma 1, constructing $`W_{i,i+d}`$ by cumulative sums for each distance $`d`$ and adding the results. This requires $`O(n)`$ memory and $`O(n^2)`$ operations, taking about a minute for N = $`10^{5}`$.

In the [cross-checks](results/check_formula.txt), for N ≤ 1500 each term agrees with a dense matrix solution to relative error within $`10^{-12}`$, and within $`10^{-14}`$ when β ≤ 0.45. For N ≤ 30 the results agree with a 40-digit mpmath calculation.

The [scan_Nc.py](scan_Nc.py) search for $`N_c`$ evaluates every N from 3 to 1500, then uses a geometric grid with ratio 1.25 to locate a sign change. It narrows the resulting bracket down to adjacent integers.

| β | $`N_c`$ | $`c_{N_c-1}`$ | $`c_{N_c}`$ | Range checked at every N |
|---:|---:|---:|---:|---|
| 1.00 | 14 | +1.2106 | −4.8960 | 3–14 |
| 0.75 | 23 | +0.3884 | −7.0441 | 3–23 |
| 0.60 | 40 | +2.6204 | −4.7627 | 3–40 |
| 0.50 | 76 | +5.0778 | −2.0268 | 3–76 |
| 0.45 | 124 | +2.3608 | −4.5782 | 3–124 |
| 0.40 | 246 | +1.8761 | −4.6716 | 3–246 |
| 0.39 | 292 | +5.6161 | −0.8048 | 3–292 |
| 0.38 | 354 | +0.5505 | −5.8029 | 3–354 |
| 0.37 | 436 | +2.6858 | −3.5449 | 3–436 |
| 0.36 | 550 | +1.7904 | −4.3282 | 3–550 |
| 0.35 | 712 | +5.5189 | −0.4666 | 3–712 |
| 0.34 | 954 | +2.2395 | −3.6287 | 3–954 |
| 0.33 | 1 330 | +0.7536 | −4.9862 | 3–1330 |
| 0.32 | 1 949 | +4.4499 | −1.1526 | 3–1500, then a geometric grid |
| 0.31 | 3 049 | +2.0457 | −3.4271 | Same |
| 0.30 | 5 195 | +0.0828 | −5.2642 | Same |
| 0.29 | 9 951 | +1.9020 | −3.3320 | Same |
| 0.28 | 22 564 | +0.1344 | −5.0173 | Same |
| 0.27 | 66 299 | +4.1391 | −0.9922 | Same |

For β ≥ 0.4 the values match the log28 table (14, 23, 40, 76, 124, 246). The values for β ≤ 0.39 are new here.

**Reliability of the sign.** Near the boundary, $`c_N`$ can be as small as $`10^{-7}`$ times the sum of the magnitudes of its terms. The smallest ratio is $`9.5\times10^{-8}`$ at β = 0.28 and N = 22,563. Relative rounding errors are about $`10^{-12}`$, leaving a margin of five digits. At the particularly close pair N = 5194 and 5195 for β = 0.30, a separate dense matrix solver gave the same signs, with $`c=+0.082842`$ and $`-5.264159`$ agreeing in all six digits ([log](results/dense_check.txt)). For β ≥ 0.33 we computed every N through $`N_c`$ and hence identified the first negative value. For β ≤ 0.32 we sampled N > 1500 on a geometric grid, which could miss a narrow negative interval between grid points. This seems unlikely because $`c_N/n^{1+\beta}`$ varies smoothly with N and decreases monotonically after its maximum in the calculations, but we have not ruled it out.

## 6.2. Coarse-grained lattice

Near $`\beta^*`$, $`N_c`$ exceeds $`10^{7}`$, beyond direct computation. Section 3 indicates that the solutions vary on the lattice scale only near the ends. We therefore **keep the first 64 sites at each end individually, group the remaining sites into intervals of width $`\lfloor\delta p\rfloor`$ proportional to distance $`p`$ from the end, and take $`u`$ and $`v`$ to be constant within each interval** ([cgl.py](cgl.py)). This projects the lattice equations onto the space of piecewise-constant functions while retaining the lattice.

- The sum $`\sum_{i\in I,\,j\in I'}|i-j|^{-\sigma}`$ between intervals can be expressed exactly using generalized harmonic numbers. For large arguments we use Euler–Maclaurin summation, and for small, widely separated intervals we use a form that avoids cancellation.
- To compute the weights $`W_{ij}`$, evaluate $`G_d(M)`$ from Lemma 1 by exact summation within 40 sites of an end and by the Euler–Maclaurin expansion through the fifth-derivative term elsewhere.
- The only modeling approximation is constancy within each interval, with error $`O(\delta^2)`$. Richardson extrapolation from $`\delta`$ and $`\delta/2`$ removes the leading error. Even at N = $`10^{30}`$ there are only a few thousand unknowns.

**Comparison with direct computation.** The errors below are divided by the sum of absolute values of the terms ([check_cgl.py](check_cgl.py) and [log](results/check_cgl.txt)).

| N | β | Extrapolated from $`\delta=0.08,0.04`$ | Extrapolated from $`\delta=0.04,0.02`$ |
|---:|---:|---:|---:|
| 1 001 | 0.05 | $`-9\times10^{-7}`$ | $`+3\times10^{-7}`$ |
| 5 001 | 0.20 | $`-3\times10^{-6}`$ | $`-9\times10^{-7}`$ |
| 20 001 | 0.25 | $`-4\times10^{-6}`$ | $`-5\times10^{-7}`$ |
| 20 001 | 0.40 | $`-8\times10^{-7}`$ | $`-9\times10^{-7}`$ |
| 100 001 | 0.30 | $`-2\times10^{-6}`$ | $`-6\times10^{-7}`$ |
| 5 001 | 0.50 | $`+6\times10^{-7}`$ | $`-3\times10^{-6}`$ |
| 20 001 | 0.55 | $`+8\times10^{-6}`$ | $`-1\times10^{-6}`$ |
| 5 001 | 0.60 | $`+2\times10^{-5}`$ | $`-4\times10^{-6}`$ |
| 20 001 | 0.70 | $`+2\times10^{-4}`$ | $`+3\times10^{-5}`$ |
| 3 001 | 0.90 | $`+4\times10^{-3}`$ | $`+7\times10^{-4}`$ |
| 3 001 | 1.50 | 0.4 | 0.3 |

For β ≤ 0.6 the finer extrapolation agrees within $`10^{-5}`$. At larger β short-range couplings become important, and variation within each interval can no longer be neglected. The method fails at β = 1.5. We restricted its use to β ≤ 0.6.

**An error in the first run.** Results jumped discontinuously when N exceeded $`2^{53}\approx9\times10^{15}`$. At β = 0.2295, $`c_N/n^{1+\beta}`$ changed from $`+0.174`$ at N = $`10^{14}`$ to $`-0.014`$ at N = $`10^{16}`$. We had computed the contribution of a single site on the side far from the exit by subtracting the sum through $`(n-1)`$ from the sum through $`n`$. Double precision could no longer distinguish $`n`$ from $`n-1`$, producing a zero difference. We fixed the code to pass the number of sites directly and compared against the closed form (second half of `check_cgl.txt`). After the correction the results approach the continuum value smoothly up to N = $`10^{40}`$ (§6.5). We retained the incorrect output in `results/discarded/`. The correction leaves all results for N < $`10^{15}`$ unchanged.

## 6.3. Values of N_c

On the coarse-grained lattice we solved for the zero of $`c_N/n^{1+\beta}`$ as a function of $`\ln n`$ ([scan_cgl.py](scan_cgl.py), [log](results/scan_cgl_nc_log.txt), and [table generation](tables.py)). “Three terms” and “two terms” refer to zeros of the asymptotic formulas in §3.5. The power law is $`[A/(\beta-\beta^*)]^{\gamma}`$ from §5. We convert real roots to $`N`$ by adding 1, without rounding them to an integer.

| β | Direct | Coarse lattice | Three terms | Two terms | Lattice / three terms | Lattice / power law |
|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 5 195 | 5 194 | 1 828 | 12 399 | 2.841 | $`2\times10^{9}`$ |
| 0.29 | 9 951 | 9 950 | 6 114 | 20 472 | 1.628 | $`5\times10^{8}`$ |
| 0.28 | 22 564 | 22 563 | 17 832 | 40 381 | 1.265 | $`1\times10^{8}`$ |
| 0.27 | 66 299 | 66 299 | 59 540 | 103 554 | 1.114 | $`2\times10^{7}`$ |
| 0.26 | — | 302 189 | 289 723 | 412 518 | 1.043 | $`3\times10^{6}`$ |
| 0.255 | — | 852 689 | 832 811 | 1 089 151 | 1.024 | $`9\times10^{5}`$ |
| 0.25 | — | 3 292 494 | 3 254 549 | 3 940 544 | 1.012 | $`2\times10^{5}`$ |
| 0.245 | — | $`2.145\times10^{7}`$ | $`2.135\times10^{7}`$ | $`2.412\times10^{7}`$ | 1.005 | $`4\times10^{4}`$ |
| 0.24 | — | $`3.857\times10^{8}`$ | $`3.853\times10^{8}`$ | $`4.101\times10^{8}`$ | 1.001 | $`6\times10^{3}`$ |
| 0.2375 | — | $`3.541\times10^{9}`$ | $`3.539\times10^{9}`$ | $`3.675\times10^{9}`$ | 1.000 | $`2\times10^{3}`$ |
| 0.235 | — | $`9.940\times10^{10}`$ | $`9.939\times10^{10}`$ | $`1.012\times10^{11}`$ | 1.000 | 342 |
| 0.2325 | — | $`4.600\times10^{13}`$ | $`4.600\times10^{13}`$ | $`4.620\times10^{13}`$ | 1.000 | 47.1 |
| 0.231 | — | $`2.075\times10^{17}`$ | $`2.075\times10^{17}`$ | $`2.076\times10^{17}`$ | 1.000 | 9.11 |
| 0.2305 | — | $`8.197\times10^{19}`$ | $`8.199\times10^{19}`$ | $`8.200\times10^{19}`$ | 1.000 | 4.45 |
| 0.2302 | — | $`5.213\times10^{22}`$ | $`5.212\times10^{22}`$ | $`5.212\times10^{22}`$ | 1.000 | 2.66 |
| 0.23 | — | $`2.038\times10^{26}`$ | $`2.036\times10^{26}`$ | $`2.036\times10^{26}`$ | 1.001 | 1.76 |
| 0.2299 | — | $`9.905\times10^{29}`$ | $`1.043\times10^{30}`$ | $`1.043\times10^{30}`$ | 0.950 | 1.30 |
| 0.22985 | — | $`7.813\times10^{33}`$ | $`7.353\times10^{33}`$ | $`7.353\times10^{33}`$ | 1.063 | 1.25 |

- At the **four points overlapping with direct computation** (β = 0.30–0.27), the coarse-lattice zero agrees with the directly computed $`N_c`$ to within 1.
- The zero of the **three-term asymptotic formula** agrees with the coarse lattice to about 2% at β = 0.255, 1% at 0.25, and within 0.1% over β = 0.24–0.23. Agreement breaks down for β ≥ 0.28, where $`N_c`$ is small enough for omitted corrections to matter.
- The **two-term asymptotic formula** starts to agree a little later, with errors of 6% at β = 0.24 and 0.4% at 0.2325.
- The **power law** $`[A/(\beta-\beta^*)]^{\gamma}`$ gives only an order-of-magnitude guide over the accessible range. The lattice-to-power-law ratio approaches 1 slowly, taking values of 5600 at β = 0.24, 47 at 0.2325, 4.5 at 0.2305, 1.8 at 0.23, and 1.25 at 0.22985.
- The **local exponent** $`-d\ln N_c/d\ln(\beta-\beta^*)`$ estimated from adjacent points increases through 4.2 (β = 0.30–0.29), 6.1 (0.255–0.25), 9.4 (0.235–0.2325), 11.5 (0.2305–0.2302), 12.0 (0.23–0.2299), and 12.3 (0.2299–0.22985), approaching the limiting $`\gamma=12.378`$ from below.

**Uncertainty of the coarse-lattice values.** On mesh refinement the shift in $`\ln N_c`$ is at most $`2\times10^{-4}`$ for β ≥ 0.2325 and at most $`3\times10^{-3}`$ for β = 0.231–0.23. Near $`\beta^*`$ the slope of $`c_N/n^{1+\beta}`$ drops to $`10^{-3}`$ or less, so the error from §6.2, about $`10^{-5}`$, has a large effect on N. The values at β = 0.2299 and 0.22985 have uncertainties of roughly 5%, comparable to the 5–6% discrepancy from the three-term formula. We expect the asymptotic formula to be more accurate at these two points because the correction omitted at N = $`10^{30}`$ is at most $`10^{-10}`$.

## 6.4. No observed sign change for β ≤ β*

- **Direct computation** ([positivity.py](positivity.py) and [log](results/positivity.txt)). For each β = 0.2298033, 0.2295, 0.2, and 0.1, we computed all N from 3 to 3000 and N = 5000, $`10^{4}`$, $`2\times10^{4}`$, $`5\times10^{4}`$, and $`10^{5}`$. No value was negative or zero. The minimum of $`c_N/n^{1+\beta}`$ occurred at N = 3 for each β, with values of 0.554, 0.554, 0.550, and 0.530, respectively.
- **Coarse-grained lattice.** At β = 0.2295 and $`\beta=\beta^*`$ the values remain positive from N = $`10^{2}`$ to $`10^{40}`$ (table in the next section and Figure 3). For β = 0.2295 they approach $`K=+0.0252`$ from above. At $`\beta^*`$ they approach zero from above along $`K_5\,n^{-(1-4\beta^*)}`$.
- **Asymptotic formula.** For $`\beta\le\beta^*`$ the leading term satisfies $`K\ge0`$, and the largest correction has $`K_5>0`$.

On this evidence we conclude that $`N_c`$ does not exist for $`\beta\le\beta^*`$. A proof for all N is still needed in this analysis.

![Figure 3. Coarse-lattice c_N / n^(1+β) near β*. It approaches a positive K for β below β*, approaches zero from above at β = β*, and crosses zero only for β above β*.](fig_approach.en.svg)

## 6.5. Comparing the lattice and asymptotic results

We compare $`c_N/n^{1+\beta}`$ from the coarse-grained lattice and from the formula of §3.5 ([log](results/scan_cgl_table_log.txt)).

**β = 0.1** ($`K=1.1736480`$)

| N | Lattice | Three-term formula | Difference |
|---:|---:|---:|---:|
| $`10^{2}`$ | 1.1567760 | 1.1726294 | $`-1.6\times10^{-2}`$ |
| $`10^{4}`$ | 1.1741883 | 1.1745378 | $`-3.5\times10^{-4}`$ |
| $`10^{6}`$ | 1.1737429 | 1.1737422 | $`+8\times10^{-7}`$ |
| $`10^{8}`$ | 1.1736575 | 1.1736555 | $`+2.0\times10^{-6}`$ |
| $`10^{12}`$ | 1.1736463 | 1.1736481 | $`-1.8\times10^{-6}`$ |
| $`10^{20}`$ | 1.1736530 | 1.1736480 | $`+5.0\times10^{-6}`$ |
| $`10^{40}`$ | 1.1736453 | 1.1736480 | $`-2.8\times10^{-6}`$ |

**β = β\* = 0.2298033** ($`K=0`$)

| N | Lattice | Three-term formula | Difference |
|---:|---:|---:|---:|
| $`10^{2}`$ | 1.1979856 | 1.1983490 | $`-3.6\times10^{-4}`$ |
| $`10^{4}`$ | 0.9482265 | 0.9436721 | $`+4.6\times10^{-3}`$ |
| $`10^{6}`$ | 0.6792871 | 0.6786372 | $`+6.5\times10^{-4}`$ |
| $`10^{8}`$ | 0.4746066 | 0.4745347 | $`+7.2\times10^{-5}`$ |
| $`10^{12}`$ | 0.2269785 | 0.2269806 | $`-2.1\times10^{-6}`$ |
| $`10^{16}`$ | 0.1079347 | 0.1079395 | $`-4.8\times10^{-6}`$ |
| $`10^{24}`$ | 0.0243573 | 0.0243723 | $`-1.5\times10^{-5}`$ |
| $`10^{32}`$ | 0.0055115 | 0.0055010 | $`+1.1\times10^{-5}`$ |
| $`10^{36}`$ | 0.0026120 | 0.0026126 | $`-6\times10^{-7}`$ |
| $`10^{40}`$ | 0.0012358 | 0.0012401 | $`-4.3\times10^{-6}`$ |

At N ≥ $`10^{12}`$ the difference is on the order of $`10^{-5}`$, the size of the coarse-lattice error. At N ≤ $`10^{8}`$ it comes from corrections omitted in the asymptotic formula and falls by roughly a factor of 8 for each hundredfold increase in N. Using only $`K_{\mathrm{reg}}`$ from the integral equation, the analytically derived $`a`$ and $`a_3`$, and values of the zeta function, we reproduce the lattice calculations from N = $`10^{12}`$ to $`10^{40}`$ to an accuracy of order $`10^{-5}`$.

## 6.6. Growth exponents

**Coarse-grained lattice for β ≤ 0.7** (N = $`10^{20}`$, $`10^{30}`$, $`10^{40}`$, [log](results/exponents.txt)). The slope is $`d\ln|c_N|/d\ln n`$.

| β | Predicted exponent $`p`$ | Slope ($`10^{20}`$–$`10^{30}`$) | Slope ($`10^{30}`$–$`10^{40}`$) | $`c_N/n^{p}`$ at N = $`10^{40}`$ | Predicted amplitude |
|---:|---:|---:|---:|---:|---:|
| 0.10 | $`1+\beta=1.10`$ | 1.1000 | 1.1000 | +1.1736453 | $`K=+1.1736480`$ |
| 0.20 | 1.20 | 1.2000 | 1.2000 | +0.9725090 | $`K=+0.9725144`$ |
| 0.30 | $`5\beta=1.50`$ | 1.5000 | 1.5000 | −0.3883382 | $`-a\zeta(4\beta)=-0.3883384`$ |
| 0.35 | 1.75 | 1.7500 | 1.7500 | −0.08269145 | −0.08269144 |
| 0.40 | 2.00 | 2.0000 | 2.0000 | −0.01472243 | −0.01472243 |
| 0.45 | 2.25 | 2.2483 | 2.2498 | −0.00093996 | −0.00093955 |
| 0.55 | $`4-3\beta=2.35`$ | 2.3483 | 2.3498 | −0.0015051 | Undetermined |
| 0.60 | 2.20 | 2.2000 | 2.2000 | −0.039053 | Undetermined |
| 0.70 | 1.90 | 1.9000 | 1.8999 | −3.2877 | Undetermined |

For β = 0.30–0.40 the amplitude $`-a(\beta)\zeta(4\beta)`$ derived in §3.5 agrees with lattice values to six to eight digits. Since $`a(\beta)`$ is also the pole coefficient determining $`\beta^*`$, this independently checks the calculation in §4. At β = 0.45 and 0.55, near the boundary of 1/2, deviations of about 0.002 remain in the slopes. The β = 0.7 case lies outside the validated coarse-lattice range of β ≤ 0.6. At N = 20,001 the discrepancy from direct computation is $`2\times10^{-4}`$, small enough to examine the slope.

**Direct computation for β ≥ 0.7.** For β ≤ 1 we used N = 10,001, 20,001, and 40,001. For β > 1 we used N = 2001, 4001, and 8001.

| β | Estimated exponent | Slope over smaller two sizes | Slope over larger two sizes |
|---:|---:|---:|---:|
| 0.70 | $`4-3\beta=1.90`$ | 1.997 | 1.981 |
| 0.80 | $`1+\beta=1.80`$ | 1.931 | 1.911 |
| 0.90 | 1.90 | 1.947 | 1.934 |
| 1.00 | 2.00 | 2.015 | 2.010 |
| 1.25 | 2.25 | 2.226 | 2.231 |
| 1.50 | 2.50 | 2.223 | 2.244 |
| 2.00 | 1.00 | 1.254 | 1.232 |

All slopes move toward the estimates. For β = 1 and 1.25 the differences are within 0.02. At β = 0.7 the slope is 1.98 at N ≈ $`10^{4}`$ but reaches 1.9000 at N = $`10^{40}`$ (preceding table). Thus convergence is still in progress at N ≈ $`10^{4}`$. Two powers compete near the boundaries β = 3/4, 3/2, and 2, so the values at β = 0.8, 1.5, and 2 differ from the estimates by 0.1–0.25. These values neither refute nor confirm the estimates. For all tested β ≥ 0.3, the sign at large N was negative.

![Figure 4. Exponent in |c_N| ∝ N^p. The thick line shows the derived and numerically checked part and the thin line the power-counting estimate. Orange shows the coarse lattice at N = 10³⁰–10⁴⁰ and blue the direct calculation near N = 10⁴, still converging.](fig_exponent.en.svg)

# 7. Physical interpretation and limits of applicability

**Interpretation.** The condition $`c_N(\infty,\beta)>0`$ means that making exit dephasing sufficiently strong relative to internal dephasing favors downhill transport in the strong-dephasing regime. At $`r=0`$, uphill transport dominates ($`c_N(0)<0`$ in all cases examined in §5 of the initial report). Thus if $`c_N(\infty,\beta)>0`$, the strong-dephasing coefficient changes sign at a finite exit-noise ratio $`r_c(N,\beta)`$. This suggests the following interpretation of our findings.

- For $`\beta\le\beta^*=0.2298`$, a boundary $`r_c`$ at which the strong-dephasing coefficient vanishes exists for chains of any length, as in the all-to-all case (β = 0, $`r_c\simeq2N-2`$).
- For $`\beta>\beta^*`$ the boundary disappears at $`N\ge N_c(\beta)`$. The threshold of 14 sites or more for β = 1 is one example.

The immediate vicinity of the exit determines the transition. At the site $`p`$ steps from the exit, both the stationary occupation $`u`$ and the mean arrival time $`v`$ have dips proportional to $`p^{-2\beta}`$. Internal triangles pick up their product, giving a contribution proportional to $`\sum_pp^{-4\beta}`$. For β < 1/4 this sum extends over the entire chain and grows with the same power as the other contributions. Only its coefficient grows as $`1/(1-4\beta)`$. At $`\beta^*`$ this term overtakes the positive contribution of the exit triangles.

**Limits of applicability**

1. We defined $`N_c`$ by the sign of $`c_N(\infty,\beta)`$. This is the limit, as the exit-noise ratio tends to infinity, of the first coefficient in the strong-dephasing expansion. It alone determines neither the number of roots at finite $`r`$ nor the sign of the flux difference at finite dephasing. The same caveat appears on page 2 of the independent verification notes.
2. For β < 1 the sum $`\sum_jt_{ij}`$ of the couplings from one site grows as $`n^{1-\beta}`$. We expect the minimum dephasing strength needed for the strong-dephasing expansion to rise with N as well. This estimate remains unverified. Values of $`N_c`$ beyond N = $`10^{6}`$ describe the mathematical structure of the coefficient and cannot be read directly as experimental conditions.
3. We have not studied the magnitude of the flux difference itself here.

# 8. Status of the claims

| Claim | Status | Section |
|---|---|---|
| The formula in §1 equals the $`r\to\infty`$ limit of Theorem 3 | Previously reported formula. Exact rational agreement at β = 1, checked at 60-digit precision for other cases | §1 |
| Lemma 1, $`W_{ij}=t_d[G_d(n-j)-G_d(i-1)]`$ and its sign | Proved | §2 |
| At β = 0, $`c_N=N-2`$ | Proved by substitution | §3.4 |
| For β < 1/4, $`c_N\simeq K(\beta)n^{1+\beta}`$ and the formula for $`K`$ | Formal derivation. Agreement with the lattice to five or six digits | §§3, 6.5 |
| $`K(\beta)=1+2\beta+O(\beta^2)`$ | Calculated by hand from the derived expression | §3.4 |
| Pole at β = 1/4 and coefficient $`a(\beta)`$, corrections $`\zeta(4\beta)`$ and $`\zeta(3\beta)`$ | Formal derivation with lattice agreement | §§3.5, 6.5 |
| $`\beta^*=0.2298033`$ | Numerical solution of the integral equation, uncertainty of order $`10^{-8}`$ | §4 |
| $`N_c\simeq[K_5/(-K)]^{1/(1-4\beta)}`$, with limiting form $`[A/(\beta-\beta^*)]^{\gamma}`$ ($`\gamma=12.378`$) | Derived. Three-term formula agrees with the lattice within 0.1% in the indicated range, with the local exponent from the lattice reaching 12.3 | §§5, 6.3 |
| $`N_c`$ for β = 0.27–1.00 (19 points) | Double-precision numerics. Exhaustive N scan for β ≥ 0.33, geometric grid beyond the initial range otherwise | §6.1 |
| $`N_c`$ for β = 0.22985–0.26 (14 points) | Coarse-lattice numerics. Uncertainty at most 0.3% for β ≥ 0.23 and about 5% for the last two points | §6.3 |
| For $`\beta\le\beta^*`$, $`c_N>0`$ at all N | Numerical and asymptotic evidence only | §6.4 |
| Exponents $`1+\beta`$ and $`5\beta`$ for β < 1/2 and amplitude $`-a\zeta(4\beta)`$ | Derivation and numerical checks | §§3.6, 6.6 |
| Exponents for β > 1/2, with $`4-3\beta`$ over 1/2–3/4, $`1+\beta`$ over 3/4–3/2, $`7-3\beta`$ over 3/2–2, and 1 from 2 onward | Power-counting estimates. Numerical check at N = $`10^{40}`$ over 1/2–3/4, elsewhere only N ≈ $`10^{4}`$ with convergence still in progress | §§3.6, 6.6 |

This work has undergone neither formal verification in a proof assistant nor independent peer review. I worked through the derivations alone, so oversights remain possible.

# 9. Open problems at the time of this report

1. **Proof of the continuum limit.** Prove $`c_N/n^{1+\beta}\to K(\beta)`$ for $`0\le\beta<1/4`$ with an error bound. Since $`\mathcal L`$ is the difference of a multiplication operator and a compact operator, it may be possible to bound the discrepancy from the lattice equations. Such a proof would establish $`c_N>0`$ for all sufficiently large N when β is small.
2. **Positivity for every N.** Prove $`c_N>0`$ for $`\beta\le\beta^*`$ and all $`N\ge3`$. One possible approach is interval arithmetic for small N and the error bound in item 1 for large N.
3. **Closed form for $`\beta^*`$.** The solution of an integral equation determines $`\beta^*`$. No elementary expression has been found. Uniqueness of the zero of $`K`$ has also been checked only numerically here.
4. **Next correction.** Finding the coefficient of $`n^{-(1-2\beta)}`$ should extend the useful range of the asymptotic formula to β = 0.28–0.30, where $`N_c`$ is of order $`10^{4}`$.
5. **Amplitude and sign for β > 1/2.** Derive the estimates in §3.6. The coefficient for 1/2 < β < 3/4 should involve a semi-infinite lattice near the exit. The one for 3/4 < β < 3/2 should involve the continuum limit of the fractional Laplacian. This may also clarify the connection to the threshold of 14 at β = 1.
6. **Finite dephasing.** For β < 1/2, how does the sign of the actual flux difference change around $`N_c`$? This includes checking the estimate in item 2 of §7.

# 10. Reproduction

Run the commands in this folder. The only dependencies are NumPy and mpmath.

| Command | Purpose | Approximate time |
|---|---|---|
| `python check_formula.py` | Check formulas and numerical methods | A few seconds |
| `python scan_Nc.py 0.40 0.39 … 0.27` | Direct computation of $`N_c`$ | About 5 minutes total, including 80 seconds for 0.27, when run alone |
| `python beta_star.py quick` | Table of $`K(\beta)`$ and $`\beta^*`$ | 8 minutes |
| `python check_cgl.py` | Check coarse-lattice accuracy | 3 minutes |
| `python scan_cgl.py nc 0.30 … 0.22985` | Coarse-lattice $`N_c`$ | 1–10 minutes per point |
| `python scan_cgl.py table 0.2295 0.2298033 0.2301 0.1 0.2 0.25` | Table from N = $`10^{2}`$ to $`10^{40}`$ | 5–10 minutes per point |
| `python positivity.py` | Sign for $`\beta\le\beta^*`$ | 15–35 minutes |
| `python exponents.py` | Growth exponents | 25 minutes |
| `python tables.py`, `python figures.py`, `python build_report.py` | Tables, figures, and HTML | A few seconds |

Running several heavy calculations at once causes severe slowdowns from contention among BLAS threads. For concurrent runs, limit the thread count with a setting such as `OPENBLAS_NUM_THREADS=2`.
