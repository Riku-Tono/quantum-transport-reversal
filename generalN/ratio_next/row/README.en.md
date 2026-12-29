# Adjusting the weights of paired triangle sums

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Verification code](weighted.py) · [Record](results.txt) · [Earlier row lemma](../../ratio_threshold/finite/row.en.md) · [Original finite sum](../../general_coupling/ratio/README.en.md)

## Result

Let $`n=N-1\ge65536`$ and take $`b=0.222`$ or $`0.223`$. Assume $`a_d=f(d)/f(n)>0`$ satisfies $`(d/(d+1))^b\le a_{d+1}/a_d\le1`$. Write $`k_d=a_d^2`$, $`z_d=(d/n)^b a_d`$ and $`t=1-b`$. The sequence $`z_d`$ is nondecreasing and $`0<z_d\le1`$.

Define $`a(x)`$ by its values $`a_d`$ at $`x=d/n`$, interpolating linearly in $`\log x,\log a`$ and extending by a constant for $`x<1/n`$. Then $`a(x)`$ is nonincreasing and $`Z(x)=x^{2b}a(x)^2`$ is nondecreasing. If $`Z(3/8)\le u`$ is known, use the corresponding constant $`c`$ below. The choice $`u=1`$ applies to every sequence.

Take $`1\le p<n,\ m=n-p+1`$ and a nonnegative nondecreasing sequence $`X_d`$. Then

$$
 \boxed{\displaystyle \sum_{d=1}^{m-1} W_{p,p+d}X_d^2
 \le c\sum_{d=1}^{m-1} k_d X_d^2 .}
$$

In particular, taking differences $`X_d=F_p-F_{p+d}`$ of the nonincreasing solution and summing all rows gives $`Q(F,F)\le c\langle F,LF\rangle`$.

|$`1000u`$|$`1000c`$ ($`b=0.222`$)|$`1000c`$ ($`b=0.223`$)|
|---:|---:|---:|
|700|571|570|
|720|—|575|
|735|—|578|
|740|—|578|
|750|581|580|
|760|—|582|
|770|—|583|
|780|—|584|
|790|—|586|
|800|587|587|
|810|—|588|
|820|589|589|
|830|—|590|
|840|—|590|
|850|591|591|
|900|594|594|
|950|596|596|
|1000|597|598|

The weight parameter $`p_0`$ equals $`1000`$ for $`b=0.223`$ and $`u\le0.850`$, and $`901`$ otherwise. A dash indicates a combination with no separate check. We can relax the condition by taking a larger $`u`$. For example, at $`b=0.222`$ with $`Z(3/8)\le0.770`$ we may use the row $`u=0.800`$.

## 1. Using triangle symmetry

Set $`M_0=16384`$. If $`m<M_0`$, [the original equation (2)](../../general_coupling/ratio/README.en.md) gives $`W_{p,p+d}\le a_d(m/n)^{2t}/t\le k_d M_0/(nt)<c k_d`$, which suffices. Assume $`m\ge M_0`$ below. Since $`X_d^2`$ is nondecreasing, it suffices to compare sums of weights on every suffix $`D_1\le d<m`$. Write $`x=d/m,\ y=j/m`$ and drop the nonnegative term subtracted by reflection to obtain

$$
 \sum_{d=D_1}^{m-1}W_{p,p+d}
 \le (m/n)^{2-3b}
 \sum_{d=D_1}^{m-1}\frac1m\sum_{j=1}^{m-1-d}
 \frac{(x+2y)z_d z_j z_{d+j}}{[xy(x+y)]^b}.
$$

With $`K=8192`$ and the integer $`p_0`$ specified above, define $`v(x)=\min(x,p_0/K)^b`$. Use the positive two-point weight

$$
 R(x,y)=
 \begin{cases}
 \displaystyle\max\left(\frac{2(x+2y)}{3(x+y)},\,\frac{v(y)}{v(x)}\right)&(y<x),\\
 \displaystyle\min\left(\frac{3(x+y)}{2(2x+y)},\,\frac{v(y)}{v(x)}\right)&(y\ge x)
 \end{cases}
$$

Then $`R(x,y)R(y,x)=1`$ and $`R(x,x)=1`$. Both fractions and $`v(y)/v(x)`$ are nonincreasing in $`x`$ and nondecreasing in $`y`$. The branches agree at their common boundary, so $`R`$ has the same properties. For $`x=0<y`$ use the right limit $`3/2`$.

The triangle with $`d,j\ge D_1`$ is invariant under interchanging $`d,j`$. Pair $`d>j`$ with $`j>d`$ and, writing $`R=R(x,y)`$, apply

$$
 3(x+y)z_dz_j\le \tfrac32(x+y)(R z_d^2+R^{-1}z_j^2)
$$

The difference is $`\tfrac32(x+y)(\sqrt R z_d-z_j/\sqrt R)^2`$. For $`d=j`$ we have $`\tfrac32(x+y)R=x+2y`$. Even for unpaired terms $`j<D_1\le d`$, both $`z_j\le z_d`$ and $`\tfrac32(x+y)R\ge x+2y`$ hold. This explains the maximum in the definition of $`R`$. Thus replacing $`(x+2y)z_d z_j`$ throughout by $`\tfrac32(x+y)R(x,y)z_d^2`$ bounds the whole sum from above.

## 2. The amplitude condition and a one-variable bound

Put $`Y=3/8`$ and $`w=x+y`$. Since $`(d+j)/n\le w`$, monotonicity of $`a`$ and $`Z`$ together with $`Z(Y)\le u`$ gives

$$
 z_{d+j}\le\min\left(1,\sqrt u\max(1,(w/Y)^b)\right).
$$

Use the nondecreasing function $`B_u(w)=\min(w^t,\sqrt u\max(w^t,w/Y^b))`$. Then $`z_{d+j}(x+y)^t\le B_u(x+y)`$. From $`k_d=(m/n)^{-2b}x^{-2b}z_d^2`$ we obtain

$$
 \sum_{d=D_1}^{m-1}W_{p,p+d}
 \le (m/n)^{2-b}\sum_{d=D_1}^{m-1} k_d T_m(d/m),\qquad
 T_m(x)=\frac{3x^b}{2m}\sum_{j=1}^{m-1-d} y^{-b} R(x,y) B_u(x+y).
$$

Here $`T_m`$ is nonnegative and independent of $`D_1`$. Since $`z_d^2`$ is nondecreasing, another suffix comparison reduces the claim to proving the following for every $`1\le E<m`$.

$$
 \sum_{d=E}^{m-1} (d/m)^{-2b}\big(T_m(d/m)-c\big)\le0 \tag{1}
$$

Let $`x`$ lie in $`((i-1)/K,i/K]`$. Associate each term at $`y=j/m`$ with the integration interval $`y-1/m<r\le y`$. If $`r`$ lies in $`((l-1)/K,l/K]`$, then $`y^{-b}\le r^{-b}`$ and $`y\le(l+1)/K`$, the latter because $`m\ge K`$. Since $`r\le1-x`$, we have $`l\le K-i+1`$. Extend the positive integrals to each entire cell and use monotonicity to get

$$
 T_m(x)\le \frac{3(i/K)^b}{2t}
 \sum_{l=1}^{K-i+1}
 R\left(\frac{i-1}K,\frac{l+1}K\right)
 B_u\left(\min\left(1,\frac{i+l+1}K\right)\right)
 \left[(l/K)^t-((l-1)/K)^t\right].
 \tag{2}
$$

This includes the integral of $`r^{-b}`$ in the first cell. The upper bound is independent of grid size $`m`$.

## 3. Checking all suffix sums together

Take $`D=10^9`$. The [checker](weighted.py) denotes the bound in (2) by $`T_i/D`$ and bounds $`x^{-2b}(T_i/D-c)`$ on the cell from above by $`U_i/D`$. Evaluate $`x^{-2b}`$ at the left endpoint for a positive coefficient and at the right endpoint otherwise. In the first cell check $`T_1/D<c`$.

Only in the first $`K/64`$ cells replace $`U_i`$ by $`\max(U_i,0)`$. Verify that all the last $`K/4`$ values are negative. If $`E/m>3/4`$, equation (1) follows immediately. Otherwise compare the right-endpoint sum of the step function with cell values $`U_i`$ to its integral over $`[(E-1)/m,1]`$. On each interval of width $`1/m`$ the excess is at most the upward variation over that interval divided by $`m`$. Omitting the last term $`d=m`$ gives the following upper bound on the left-hand side of (1) divided by $`m`$.

$$
 \frac{1}{D}\left(
 \max_{0\le l\le3K/4}\frac{1}{K}\sum_{i=l+1}^K U_i
 +\frac{\sum_{i=1}^{K-1}[U_{i+1}-U_i]_+ - U_K}{M_0}
 \right).
$$

As a function of the lower endpoint the integral is piecewise linear, so we need only maximize it at grid points. The bound is negative for every specified case.

## 4. Reproducing the checks

Run with Python 3.10 or later and NumPy at the repository root.

~~~sh
python -B generalN/ratio_next/row/weighted.py
~~~

We reuse the [original computation of floors of rational powers](../../ratio_threshold/finite/row.py), bracketing the initial floating-point estimates by integer power comparisons. Use $`x^t=x/x^b`$ and round the upper endpoint up and lower endpoint down when differencing to obtain cell masses. Add one to the integer square root to upper-bound $`\sqrt u`$. Round the fractions in $`R`$ upward. For ratios of $`v`$ take the numerator from above and denominator from below. Check that the row for $`x=0`$ equals $`3/2`$. For $`\min(1,(i+l+1)/K)=1`$ also use $`B_u(1)\le1`$.

Where NumPy signed 64-bit integers are used, scaled $`R`$ is at most $`3D/2`$ and scaled $`B_u`$ is at most $`D`$. The intermediate numerators are bounded by $`D(D+1)`$, $`3D^2/2`$ or $`10KD`$ as applicable. The checker verifies that total cell mass is less than $`2D`$, so $`3D^2<2^{63}`$ bounds the inner product of rounded products with cell masses. The remaining checks, final coefficients and suffix sums use Python arbitrary-precision integers and rationals.

The last column of the [output](results.txt) gives the suffix bound multiplied by $`10^6`$ and rounded up.
