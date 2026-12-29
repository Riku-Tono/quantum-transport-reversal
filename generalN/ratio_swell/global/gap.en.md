# Extracting a margin at exponent 0.229 by integration at the left endpoint

**English** · [日本語](gap.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

For $`t=0.002`$ the [separate tests for the left and right sides](../short/sides.en.md) certify a wider range.

[First-order estimate near the single-breakpoint profile](../short/near.en.md) · [Derivative at the origin](prefix.en.md) · [Computation](verify.py) · [Output](results.txt)

As in the [first-order estimate](../short/near.en.md), take $`b=0.229,\ \beta=b_*,\ u=u_*,\ a=0.998`$ in this chapter. For any $`0\le\alpha\le b`$ define

$$
 d_c(t)=\int_t^a|\alpha-c\mathbf1_{r<u}|\frac{dr}r
 = c\log(u/t)-\log F(t)+2\log F(u)-\log F(a)
 \quad(c=b,\beta).
$$

Assume $`F(1)=1`$.

**Result.** The condition on $`d_b`$ in any one row below implies $`H[F]>0.0005`$. The condition on $`d_\beta`$ alone in the same row also suffices. The $`d_b`$ column is rounded slightly downward. In each row, on lengths shorter than the left endpoint and longer than $`a`$ the only exponent restriction is $`0\le\alpha\le b`$. The five-stage condition of the [main text](README.en.md) is unnecessary.

|Left endpoint $`t`$|Upper bound on $`d_b(t)`$|Upper bound on $`d_\beta(t)`$|Lower bound on $`H[F]`$|Lower bound $`J_t`$ on the sensitivity integral|
|---|---:|---:|---:|---:|
|$`2^{-16}`$|0.0114|0.0182|0.000820|44|
|$`2^{-12}`$|0.0127|0.0178|0.000646|34|
|0.002|0.0131|0.0168|0.000665|23|

Moreover, in every row $`d_\beta(t)\le0.015`$ implies $`H[F]>0.009`$ and $`d_\beta(t)\le0.010`$ implies $`H[F]>0.028`$. These are lower bounds for the continuous quantity. At finite size, impose the table conditions on the profile obtained by [log–log interpolation and a pure-power extension of the initial segment](../../ratio_crest/upper/cutoff.en.md). For amplitude ratios of at least 180, (3) there gives $`H_h>H[F]`$. For ratios at most 180 apply the [theorem for bounded amplitude ratios](../../ratio_crest/cap/README.en.md). In either case $`H_h>0.0005`$.

## 1. Sensitivity during replacement of the initial segment

First apply [right-end replacement](../../ratio_peak/stationary/tail.en.md), making $`[a,1]`$ constant and restoring the terminal value to 1. This preserves $`d_b,d_\beta`$, and a positive lower bound for the new $`H`$ also applies to the original $`H`$. Hereafter denote the resulting profile by $`F`$.

Set $`\Delta=\beta-b>0`$. Since $`d_\beta(t)=d_b(t)+\Delta\log(u/t)`$, the second column of the table implies the third. Below assume $`d_\beta(t)\le d\le0.020`$. Restore the exponent to $`\beta`$ on $`(0,r)`$ alone to obtain $`F_r`$ for $`0<r\le t`$. Setting $`M=F(r)=F_r(r)`$ gives

$$
 M\ge F(t)\ge m_t(d):=e^{-d}(u/t)^\beta>3.72,\qquad
 A=\int F_r^2\le e^{0.04}\left(1+\frac{2\beta u}{1-2\beta}\right)<1.64 .
$$

Extend §§2–3 of the [variation calculation at the origin](prefix.en.md) to $`k=A-1\le0.64`$. The bound $`2p_3+1.01kp_1<1`$ remains valid. Increase only $`2.35`$ in the direct term to $`2.5`$. Even for $`X=1/M\le1/3.72`$, the coefficient of $`I`$ is negative and the upper bound is nondecreasing in $`k`$. Thus set

$$
 \begin{gathered}
 k_+=0.64,\qquad D=1+k_++0.065,\qquad I_+=0.5+0.525 k_+,\\
 c_4=\frac{4(I_+-0.044)}{D^2}\left(\frac1{0.0816}-\frac1{0.54}\right),\qquad
 c_3=-\frac{6\cdot0.65}{0.31},\\
 c_2=-\frac{4I_++4.72[0.065+k_+(1-1/D)]}{0.54},\qquad
 c_1=-\frac{2.5}{0.77}.
 \end{gathered}
$$

Here $`I_+`$ is the lower bound $`0.5+0.525k`$ for $`I`$ evaluated at $`k=k_+`$. This gives

$$
 -S_{F_r}(r)/r\ge G(r,M):=\sum_{j=1}^4 c_j M^j-139\sqrt r M^4,\qquad
 G(r,M)>M^4
$$

For the last inequality, bound the ratio from below at $`r=0.002,\ M=3.72`$.

## 2. Integrating the change needed to restore the exponent

By the [left-to-right replacement formula](../../ratio_peak/stationary/README.en.md),

$$
 H[F]-H[F_t]\ge\int_0^t(\beta-\alpha(r))G(r,F(r))\,dr .
$$

Replacing only $`\beta-\alpha`$ by the lower bound $`\Delta`$ weakens the estimate when $`F`$ is small near the left endpoint. Define

$$
 V(r,M)=\Delta\left[\sum_{j=1}^4\frac{c_j M^j}{1-jb}
 -\frac{139\sqrt r M^4}{1.5-4b}\right]
$$

The only positive term of $`G`$ is $`c_4 M^4`$. Computing $`MV_M`$ multiplies the terms by $`\Delta j/(1-jb)`$, with multiplier $`4\Delta/(1.5-4b)`$ on the last term. The positive term has the largest multiplier and all multipliers are positive, so

$$
 0< M V_M(r,M)\le \frac{4\Delta c_4}{1-4b}M^4<0.35M^4<G(r,M).
$$

From $`F'(r)=-\alpha(r)F(r)/r`$,

$$
 \frac{d}{dr}\big[rV(r,F(r))\big]
 =\Delta G(r,F(r))+(b-\alpha(r))F(r)V_M(r,F(r))
 \le(\beta-\alpha(r))G(r,F(r)).
$$

Since $`rF(r)^4\le r^{1-4b}\to0`$, integration gives

$$
 \boxed{\displaystyle H[F]-H[F_t]\ge tV(t,F(t))\ge tV(t,m_t(d)).}
$$

In this integral comparison, for fixed $`F(t)`$ the weighted integral of $`G`$ is minimized when the exponent on $`(0,t)`$ is constant at $`b`$.

## 3. Combining the estimate with the middle-region remainder

The profile $`F_t`$ has exponent $`\beta`$ again on the left and is constant on the right. Write $`\widetilde G`$ for the profile after the same normalization as in §§2–3 of the [first-order estimate](../short/near.en.md). With $`J_t`$ from that analysis,

$$
 H[\widetilde G]\ge h=\Delta J_t-145d^2,\qquad
 H[F_t]=e^{3n/2}H[\widetilde G],\qquad |n|\le d .
$$

The lower bound in the middle region may be negative. Hence

$$
 H[F]\ge t V(t,m_t(d))+\min(e^{-1.5d}h,e^{1.5d}h).
$$

In the gap function of the [cross-check](verify.py), substitute the third column and then $`0.015,\ 0.010`$ for $`d`$ in each row. To check the sensitivity integral $`J_t`$ and the remainder coefficient 145, use the [code for the first-order estimate](../short/near.py). Substitution of the third column gives $`h<0`$ for all three rows, so the multiplier is $`e^{1.5d}`$.
