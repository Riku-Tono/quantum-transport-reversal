# Positivity at every size even at exponent 0.230 for amplitude ratios up to 180

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Set $`0\le b\le23/100`$ and $`n=N-1\ge2`$. For a positive sequence $`f`$ satisfying the adjacent-ratio constraint and $`\tau=f(1)/f(n)\le180`$,

$$
 H_n=\frac{\rho^2 f(n)c_{n+1}[f]}{2n}>\frac1{1000},\qquad
 \rho=\frac1n\sum_{j=1}^n(f(j)/f(n))^2 .
$$

This constant works for all lattice sizes. Taking the limit of samples also gives, for admissible continuum profiles with $`F(1)=1,\ F(0+)\le180`$, the bound $`H[F]\ge1/1000`$.

## 1. Constants at the higher exponent

By nesting it suffices to examine $`b=23/100`$. For $`n\le2^{24}`$ use the [finite-size proof](../../ratio_break/finite/README.en.md) and [replay](../positive/finite.txt). For the remaining sizes we describe the changes to the [unrestricted proof](../positive/README.en.md), §§1–5.

Set $`s=0.46,\ \alpha=0.54,\ r=0.08,\ h_0=2^{-24},\ L=1024,\ \delta=1/L`$. The [main verifier](verify.py) takes $`\mu`$ as the smallest multiple of $`10^{-9}`$ strictly exceeding $`h_0^\alpha`$ and checks

$$
 \mu<1/7000,\quad \mu+2/30000<0.0002,\quad
 \frac{2^b s}{(1-b)^2\alpha\sqrt r}<7,\quad
 7\mu+\frac{2\mu+2h_0}{(1-b)^2}<e_0=\frac1{700}
$$

The norm estimates in the [previous amplitude-ratio proof](../../ratio_wave/cap/README.en.md) apply, retaining the common factor $`0.9998-Lh_0`$ for the three positive terms. We rechecked interpolation and the [moving-average conditions](shift.py). The range check for storing the moving-average upper bound allows a factor up to $`6`$.

Use the reference constants and triangle table from the [row lemma at 0.230](../caprow/README.en.md). Since $`2-3b=1.31`$, the [quadratic remainder and tangent estimates](../positive/README.en.md) apply unchanged. From $`1/2\le c_0\le0.62`$ and $`D_i\le2(1/2)^\alpha/\alpha<64/25`$ take the cut-kernel remainder factor $`25/64`$. Since $`Y^{-b}<1.2`$ the reflected product has the same lower bound.

## 2. Amplitude cap for the first cell

Set $`\xi=2^{-20}`$ and $`Z(\delta)\le u_1`$. For $`0<x\le\xi`$,

$$
 k_h(x)\le U(x)=\min(180^2,u_1x^{-s}),\qquad
 x_0=(u_1/180^2)^{1/s}<\xi .
$$

Indeed the right-end sample lies to the left of $`\delta`$ and $`Z`$ is nondecreasing. The inequality $`x_0<\xi`$ follows from $`u_1\le1,\ \xi^{-s}<600`$. Integrating over the two intervals gives

$$
 J_t=\int_0^\xi U(x)^t dx
 =u_1^t\frac{\xi^{1-st}-st x_0^{1-st}}{1-st},
 \qquad t\in\{1/2,1,3/2,2\}.
$$

In the notation of the [preceding chapter, §7](../../ratio_surf/positive/README.en.md), the integrand with the short-distance correction is

$$
 \Phi(v)=v(ev-\kappa\sqrt v-m)+\kappa K\sqrt v+d .
$$

Check $`2e>\kappa/2,\ e>0,\ m\ge0`$ and $`eU(\xi)\ge\kappa\sqrt{U(\xi)}+m`$. The convex function in parentheses is nonpositive at $`v=0`$ and nonnegative at $`v=U(\xi)`$. On $`[0,U(x)]`$ it therefore attains a nonnegative maximum at $`U(x)`$. For the first integral we may use the upper bound

$$
 eJ_2-\kappa J_{3/2}-mJ_1+
 \kappa K\sqrt{u_1}\frac{\xi^{1-b}}{1-b}+d\xi
$$

Only for the positive square-root term do we revert to the original power bound. The [calculation](refine.py) rounds differences of powers outwards according to the sign of each term.

Without the correction return to the quadratic with $`e=\bar c/A,\ m=2\bar c+V'(0+)+g,\ \kappa=0,\ d=(\bar c+g)A`$. Given $`m\ge0`$, if $`eU(\xi)\ge m`$ use $`eJ_2-mJ_1+d\xi`$. Otherwise omit $`-mJ_1`$. The remaining integral does not use the amplitude cap.

## 3. Verification ranges and results

We have $`w\le25,\ f'\le5,\ |V|\le2000`$. The cut-kernel sum is at most $`2L\cdot4000\cdot25\cdot(10^5)^2<2^{63}`$. Allow upper bounds up to $`165`$ for negative powers of distance in each short-distance band and up to $`600`$ for $`k_h`$ on the finite mesh. The quadratic numerator is bounded by $`620(600\cdot10^5)^2<2^{63}`$. The other [unrestricted range checks](../positive/README.en.md) are unchanged.

The [dual weights](witness.csv) cover 500,500 ordered unit boxes with 215 closed regions. Excluding nine empty regions, 200 used the first-cell correction. All lower bounds under the assumption $`H_n\le1/1000`$ exceeded $`0.00121978`$, a contradiction. The [verification log](results.txt) includes the [cross-check](crosscheck.py) and [short-distance check](check_bonus.py). After the [row check](../caprow/README.en.md) run

~~~sh
python -B generalN/ratio_crest/cap/verify.py
python -B generalN/ratio_crest/cap/crosscheck.py
python -B generalN/ratio_crest/cap/check_bonus.py
~~~
