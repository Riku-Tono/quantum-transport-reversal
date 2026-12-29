# Independent check of the review calculations for volume 1

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**The all-size lower bound at $`b=0.2008`$ in §2 of the review note holds.** The attached checking code applies an extra factor $`1/n`$ to the small-size loss. Correcting the error leaves the minimum lower bound unchanged. The counterexample at $`b=0.2297`$ in §3 also holds. The same error constant allows a reduction from $`m=2^{780}`$ to $`2^{768}`$.

Here $`n=N-1`$. The following argument uses the first volume's [adjacent-ratio proof](../../general_coupling/ratio/README.en.md), [supplement](../../general_coupling/ratio/sharpen.en.md), [interval proof of the counterexample](../../general_coupling/extremal/README.en.md) and [finite-grid transfer](../../general_coupling/finite_negative.en.md). It is independent of the other improvements in this chapter and of the power-law zero. We address the second-volume review separately.

## 1. Correcting the small-size denominator

In [§5 of the adjacent-ratio proof](../../general_coupling/ratio/README.en.md) take $`b_0=1/5`$ and $`y=q/n`$. The subtracted loss is

$$
 \frac58\frac1n\sum_{q=1}^n y^{3/5}
 \left((1-y)R_q(0)+yR_q(1)\right).
$$

Use scale $`S=10^9`$ and round upward with $`Y_q/S^3\ge y^{3/5}`$ and $`r_{q,t}/S\ge R_q(t)`$. The upper bound is then

$$
 \boxed{\frac{5\sum_qY_q\big((n-q)r_{q,0}+q r_{q,1}\big)}{8 n^2 S^4}} .
$$

One factor $`n`$ comes from the mean and another from linear interpolation. The denominator $`8n^3S^4`$ in line 61 of the supplied `audit_transport.py` makes the deduction too small. The denominator in the [original code](../../general_coupling/ratio/check.py) of volume 1 is already correct. Integer scaling of $`R_q`$ itself introduces a separate $`q^3`$, which needs no change.

The [independent check](check.py) brackets fifth roots by integer Newton iteration and calculates the interpolation and mean as separate rational operations. Table decimals are display approximations.

| $`n`$ | Review code | Corrected lower bound |
|---:|---:|---:|
| 2 | 0.17595249995969 | 0.17595249995969 |
| 3 | 0.21601599300470 | 0.21369186106403 |

At $`n=2`$, $`R_1(0)=R_1(1)=0`$ and $`R_2(1)=0`$. The latter follows from $`\tfrac{28}{25}(2^{2/5}-1)-2^{1/5}<0`$. These values remain zero after upward rounding, so the loss is zero in both formulas. The corrected minimum for $`3\le n\le512`$ occurs at $`n=512`$ and is approximately $`0.207184717599`$. Thus the smallest lower bound over $`2\le n\le512`$ exceeds $`0.17595249`$, validating the review's $`0.17`$.

## 2. Checking the all-size lower bound

Take $`b`$ equal to $`0.2008=251/1250`$. Set $`s=2b,\ a=1-s,\ t=1-b`$ with subscript $`0`$ denoting values at $`b_0=1/5`$. Reduce $`d`$ in (S1) of the old supplement. For $`0<x\le1`$ and $`u=a\log(1/x)`$,

$$
 x^a-x^{a_0}
 =e^{-u}\big(1-e^{-u(s-s_0)/a}\big)
 \le\frac{s-s_0}{a}ue^{-u}
 <\frac{3(s-s_0)}{8a}=d.
$$

The last step uses $`\max_{u\ge0}u e^{-u}=1/e<3/8`$. This also bounds $`M-M_0`$. Clearing the exponent denominators in comparisons verifies the constants of the supplement, including $`C<2.74`$, an increase in standard deviation $`<0.027`$, the trapezoidal sum and the first-cell absorption condition. Specifically, for $`n\ge512`$,

$$
 (2.74+1/[t(1+t)])n^{1/5-a} < 0.9 \cdot 63/128.
$$

Thus the first-cell improvement at the original $`b_0`$ absorbs the loss from the reflection term at $`b`$.

### Separate computation of the integral bound

Divide the integral of [§6.1 of the basic proof](../../general_coupling/ratio/README.en.md) into $`k`$ parts. In subinterval $`\ell`$ of $`\Pi(j/k)`$ write the upper bound inside the positive part as $`(A_\ell-j D_\ell)/(25k^7)`$, where

$$
 A_\ell=28k^5(k^2-\ell^2),\quad D_\ell=50\ell(k^5-(\ell+1)^5).
$$

For $`0\le j\le k`$ this expression is positive everywhere if $`D_\ell=0`$ and otherwise for $`j<\lceil A_\ell/D_\ell\rceil`$. Add the three coefficients of the quadratic $`(A_\ell-j D_\ell)^2`$ over the active interval and subtract them on leaving it. A single pass gives sums for all $`j`$. Divide by $`125k^{15}`$ and round up at scale $`S`$. In each subsequent two-variable cell round down the positive and negative contributions separately to obtain the integral $`I`$ and downward variation $`V`$ of the original step function.

| $`m,k`$ | $`I`$ | $`V`$ | $`I-V/512`$ |
|---|---:|---:|---:|
| 512, 1024 | 0.033216821623 | 1.622993777 | 0.030046911903 |
| 2048, 4096 | 0.040092442953 | 1.617961675 | 0.036932361557 |

Here $`m`$ is the number of quadrature subdivisions. Use the second row and let $`P_0=\Pi_{b_0}(0)`$ and $`\Delta=\Pi_b(0)-P_0`$. From §3 of the supplement,

$$
\begin{aligned}
 2\le n\le512:\quad
 H&\ge 0.17-\tfrac58(dP_0+\Delta)-4d-\tfrac95(0.027)>0.05854,\\
 n\ge512:\quad
 H&\ge I-V/512-\tfrac{25}{42}
 \left(dP_0+\big(\tfrac1{1+a}+\tfrac1{512}\big)\Delta\right)>0.0010154.
\end{aligned}
$$

By $`\rho\le1/a`$ we have $`f(n)c_N[f]/n=2H/\rho^2>0.000727>1/2000`$. By inclusion of admissible sequences, **for every $`0\le b\le0.2008`$ and every positive sequence satisfying $`(j/(j+1))^b\le f(j+1)/f(j)\le1`$**,

$$
 \boxed{c_N[f]>\frac{N-1}{2000 f(N-1)}\qquad (N\ge3).}
$$

We also checked the review's intermediate cases $`0.2005,0.2006`$ on a coarse grid. We make no optimality claim for these exponents.

## 3. Constructing the earlier counterexample on a smaller grid

Use $`b=2297/10000`$ and degree-12 $`F`$ from [§1 of the old counterexample](../../general_coupling/extremal/README.en.md). For each positive integer $`m`$ define

$$
 f_m(r)=F(\min(r/m,1))/F(1/m),\qquad N=m+1
$$

In this section $`H`$ is the continuum quantity of the counterexample, with a different normalization from the grid quantity in §2. The [earlier residual record](../../general_coupling/extremal/results.txt), including the displayed interval radii, gives

$$
 H\le -0.0001766928701+4.31\cdot10^{-14}
 =-\delta,\qquad \delta=0.0001766928700569>0.000176.
$$

Adding the upper endpoints of the trial value and error gives at most the same bound. The displayed intervals give more information than the pass criterion $`H<-10^{-5}`$ alone.

The five constants in [§2 of the finite transfer](../../general_coupling/finite_negative.en.md) are $`100,166080,14700,245760,1064`$ in order, totaling $`C=427704`$. With $`h=1/m`$ even the coarse exponent $`1/25`$ gives

$$
 427704\,2^{-780/25}<0.000173384<0.000176.
$$

Now keep the constants and take $`\gamma=1/2-2b=203/5000`$. The starting estimates for the kernel and right-endpoint sampling errors are

$$
 \int_0^h F^4\le\frac{1.1^4}{1-4b}h^{2\gamma},\qquad
 \int_0^h F^2\le\frac{1.1^2}{1-2b}h^{1-2b}.
$$

Both square roots are at most $`8h^\gamma`$. Even quadrupling the integrals in each row comparison gives a bound of $`20h^\gamma`$. The endpoint correction satisfies $`2\sqrt h\,F(h)^2\le 2(1.1)^2 h^\gamma`$. Both the coordinate shift $`h`$ and the factor $`h^{1-b}`$ in the shift of $`uF(u)`$ are at most $`h^\gamma`$. The remaining error terms are linear combinations of these, so substitute $`h^\gamma`$ for $`\epsilon`$ in the previous proof. Thus

$$
 |H_h-H|\le427704\,m^{-203/5000},
 \qquad 427704\,2^{-768\cdot203/5000}<0.000175707.
$$

This alone suffices for $`m=2^{768}`$. Restricting to $`m=2^j`$, the smallest integers passing this error test are $`j=780`$ for $`1/25`$ and $`j=768`$ for $`203/5000`$. This remains true after rounding $`\delta`$ down to $`0.000176`$.

Using $`\delta`$ from the interval upper endpoint without requiring powers of two, **even $`m=7\cdot 2^{765}`$ gives $`c_{m+1}[f_m]<0`$**. The smallest integer passing this error test is

$$
 m_{\rm cert}=\left\lfloor(427704/\delta)^{5000/203}\right\rfloor+1 .
$$

For the integer in the [record](results.txt) we checked $`(m_{\rm cert}-1)^{203}\le(427704/\delta)^{5000}<m_{\rm cert}^{203}`$. These sizes suffice under the stated error bound. The argument leaves open the true minimum counterexample size and whether the original fixed sequence reverses at a smaller size.

## 4. Finite examples and reproduction

The [finite checks](samples.py) use the finite sum in equation (1) of the adjacent-ratio proof for comparison with the commutator representation in the review. We added the projection onto the mean to $`L`$, solved two linear systems in rational arithmetic and confirmed zero residual in every row. The identity requires no small-exponent condition on adjacent ratios.

- For the constant sequence $`f=1`$ with $`3\le N\le14`$, $`c_N=N-2`$.
- For $`f(r)=1/r`$ we find $`c_{13}\simeq1.210647479654`$ and $`c_{14}\simeq-4.896004871468`$. The latter agrees exactly with the fraction in the review.
- For the first four entries $`(1,1/12,1/36,1/108)`$, taking $`f(5)=1/324`$ gives $`c_6<0`$ and taking $`f(5)=1/108`$ gives $`c_6>0`$. Both fall outside the adjacent-ratio constraint of §2.

Run from the repository root. The first two scripts use only the Python 3.9 or later standard library, with integer and rational decisions and floating point only for display. The third reruns the earlier interval calculation and requires python-flint.

~~~sh
python -B generalN/ratio_threshold/review/check.py
python -B generalN/ratio_threshold/review/samples.py
python -B generalN/general_coupling/extremal/certify_profile.py
~~~

See the [verification record](results.txt) and [rerun of the earlier interval calculation](profile.txt). This excludes formal verification of the analytical lemmas.
