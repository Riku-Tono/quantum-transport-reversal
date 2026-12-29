# Testing exponent deviations separately on either side of the breakpoint

**English** · [日本語](sides.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Gain at the origin](../global/gap.en.md) · [First-order estimate in the middle region](near.en.md) · [Numerical check](../global/verify.py) · [Output](../global/results.txt)

Set $`b=0.229,\ \beta=b_*,\ u=u_*,\ t=0.002,\ a=0.998`$. Beyond $`0\le\alpha\le b`$ impose no further conditions on the two ends $`(0,t),(a,1)`$. Define the exponent deficit on the left, the remaining exponent on the right and the short-distance part of the left deficit, respectively, by

$$
\begin{aligned}
 L&=\int_t^u(\beta-\alpha)\frac{dr}r
   =\beta\log(u/t)-\log(F(t)/F(u)),\\
 P&=\int_u^a\alpha\frac{dr}r=\log(F(u)/F(a)),\\
 q&=\int_t^{0.10}(b-\alpha)\frac{dr}r
   =b\log(0.10/t)-\log(F(t)/F(0.10))
\end{aligned}
$$

Measure $`L`$ relative to the critical exponent and $`q`$ relative to the admissible cap.

**Theorem.** If $`P\le0.0172`$ and any one row of the following table holds, then $`H[F]>0.0005`$. Under the same conditions on the [normalized interpolant](../../ratio_crest/upper/cutoff.en.md) we obtain $`H_n>0.0005`$ for all sizes without restricting the amplitude ratio.

|Upper bound on $`L`$|Upper bound on $`L-q`$|
|---:|---:|
|0.0168|Unrestricted|
|0.0200|0.0150|
|0.0250|0.0108|

By the first row alone a left deficit relative to $`b`$ of at most $`0.0131`$ and right exponent integral of at most $`0.0172`$ suffice. Indeed, $`(\beta-b)\log(u/t)<0.00369`$. The first row can be tested using the three values $`F(t),F(u),F(a)`$.

## 1. Choosing the multiplier

As in the [proof of the gain at the origin](../global/gap.en.md) make the right end constant and normalize. Denote by $`F_t`$ the profile with the exponent restored to $`\beta`$ on $`(0,t)`$ alone. The three quantities above are unchanged. Relative to $`F_*=(u/\min(x,u))^\beta`$ the log ratio $`\log(F_t/F_*)`$ equals $`P-L`$ at the left endpoint, $`P`$ at the breakpoint and 0 at the right endpoint. It is nondecreasing up to the breakpoint and nonincreasing thereafter. Thus

$$
 m=\max(L,P),\qquad c=P-m/2,\qquad
 \|\log(F_t/F_*)-c\|_\infty\le m/2,\qquad |c|\le m/2.
$$

Only this uniform norm is needed in the remainder calculation of §2 of the [first-order estimate](near.en.md). Since $`H[F_*]=0`$ and the functional is cubic homogeneous, subtracting the constant $`c`$ does not change the first-order term. Under $`m\le0.025`$ apply the [sensitivity lower bound](../global/README.en.md) $`-S_*\ge3.6`$ on $`[t,0.10]`$ to the extra deficit $`b-\alpha`$. For the sensitivity integral multiplying $`\Delta=\beta-b`$ use 23 as in §3 of the [first-order estimate](near.en.md). This gives

$$
 H[F_t]\ge e^{3c}\big(23\Delta+3.6 q-145m^2\big).
$$

## 2. Combining with the gain at the origin

During restoration of a pure power on $`(0,r)`$, we have $`F_r/F_*\le e^P`$. Thus $`A\le e^{0.04}\int F_*^2<1.64`$. Also $`M=F(r)\ge F(t)=e^{P-L} F_*(t)\ge e^{-0.025}F_*(t)>3.70`$. Even at this $`M`$, in the [comparison at the origin](../global/gap.en.md) the coefficient of $`I`$ is negative and $`G(r,M)>0.99M^4>MV_M`$. Thus the same polynomial $`V`$ as in that chapter gives

$$
 H[F]-H[F_t]\ \ge\ t V(t,e^{P-L}F_*(t)).
$$

When $`P\ge L`$ we have $`m=P`$ and may use $`F_*(t)`$ as the second argument of $`V`$. When $`L\ge P`$ use $`m=L`$ and $`e^{-m}F_*(t)`$. In each case substitute the upper bound $`d`$ for $`m`$. If the lower bound $`h`$ inside the parentheses is negative, then $`e^{3c}h\ge e^{1.5d}h`$. This lower bound is negative in every row below.

|Case|$`d`$|$`h`$|Total lower bound|
|---|---:|---|---:|
|$`P\ge L`$|0.0172|$`23\Delta-145d^2`$|0.000606|
|$`L\ge P,\ L\le0.0168`$|0.0168|$`23\Delta-145d^2`$|0.000665|
|$`L\ge P,\ L>0.0168`$ and second row|0.020|$`23\Delta+3.6(d-0.015)-145d^2`$|0.001126|
|$`L\ge P,\ L>0.0168`$ and third row|0.025|$`23\Delta+3.6(d-0.0108)-145d^2`$|0.000886|

In the last two rows the quadratic obtained by substituting $`q\ge m-(L-q)_{\max}`$ decreases for $`m\ge0.0168`$. The positive lower bound also holds before flattening the right end. Transfer to the grid is as in the [proof of the gain at the origin](../global/gap.en.md).
