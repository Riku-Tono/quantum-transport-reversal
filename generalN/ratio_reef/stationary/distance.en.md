# Excluding general stationary profiles near any single breakpoint

**English** · [日本語](distance.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Position derivative theorem](README.en.md) · [Constant check](distance.py) · [Output](distance.txt)

Set $`b=b_*,\ R=1/1600,\ a_0=0.998`$. Regardless of the sign of $`H`$, if $`F`$ is a nonconstant first-order stationary point with $`F\ne F_{u_*}`$ then

$$
 \boxed{\quad v=R\left(\frac{F(R)}{F(a_0)}\right)^{1/b},\qquad
 m=\log\frac{F(v)}{F(a_0)}>0.00002 .\quad}
$$

Two amplitude measurements determine $`v`$, where we evaluate one more amplitude. Stationarity is still required away from these three points.

Here $`m`$ is **the minimum oscillation in the central region over all breakpoint locations**. Denote the maximum minus minimum on $`J=[R,a_0]`$ by $`\operatorname{osc}_J`$. Then

$$
 m=\min_{0<r\le1}\operatorname{osc}_J\log(F/F_r),\qquad
 \int_R^{a_0}\left|\alpha(x)-b\mathbf1_{x<r}\right|\frac{dx}x
 \ge m \quad(0<r\le1).
$$

Indeed $`R\le v\le a_0`$. For $`r\in J`$, $`\log(F/F_r)`$ is nondecreasing up to $`r`$ and nonincreasing thereafter with oscillation $`\log(F(r)/F(a_0))+b\max(0,\log(r/v))`$. The minimum occurs at $`r=v`$. If $`r`$ lies outside $`J`$, moving it to the nearer endpoint preserves the oscillation. The integral gives total variation, which dominates oscillation. Exponent zero, giving a constant profile, also has the same result on $`J`$ as $`r=R`$.

This comparison leaves the nearby breakpoint free. The wider exclusion near the critical candidate from the [preceding chapter](../../ratio_swell/global/README.en.md) still applies.

## 1. Sensitivity comparison using oscillation

Let $`\log(G/F_r)=m(k+c)`$ and $`|k|\le1/2,\ |c|\le1/2`$ and normalize both profiles to 1 at $`x=1`$. The path $`F_t=F_r\exp(tm(k+c))`$ linearly interpolates the admissible exponents. Let $`h=\mathbf1_{x<r}-1/2`$, $`H_t=H[F_t]`$ and $`S_t=DH_{F_t}[h+1/2]`$. Cubic homogeneity gives

$$
 \frac{dH_t}{dt}-3mcH_t=m DH_{F_t}[k],\qquad
 \frac{dS_t}{dt}-3mcS_t=
 m\left(D^2H_{F_t}[h,k]+\tfrac32 DH_{F_t}[k]\right).
$$

Bound the magnitudes on the right by $`m G_0,m B_0`$ respectively. Since $`H[F_r]\ge0`$,

$$
 H[G]\ge-e^{1.5m}mG_0,\qquad
 S_G(r)=0\ \Longrightarrow\ |S_{F_r}(r)|\le e^{1.5m}m B_0 .
 \tag{1}
$$

For the second inequality integrate the change in $`e^{-3mct}S_t`$.

**Bounds used.** For $`0\le m\le 0.00002`$ use the following bounds. The central row assumes both profiles match the candidate's exponent on $`(0,R)`$ and $`(a_0,1)`$, with exponent distance over $`J`$ measured against $`dx/x`$ at most 0.01.

|Condition|$`G_0`$|$`B_0`$|
|---|---:|---:|
|Global|71|618|
|$`0<r\le0.01`$|14|95|
|Central, $`\lvert r-u_* \rvert\le0.01`$|27|276|

Use §§1, 3 and 4 of the [second variation formulas](../../ratio_swell/global/hessian.en.md). As there, $`X,E`$ bound the primal solution's $`L^2,L`$ norms and $`Y,J_1`$ bound the adjoint solution's $`L^2,L`$ norms. Put $`p=\|P\|_2,\ C=I/A`$. Let $`X_h`$ bound the first primal response in direction $`h`$ in the $`L`$ norm and let $`\gamma`$ bound $`|W|/P`$.

|Condition|$`X`$|$`E`$|$`Y`$|$`J_1`$|$`p`$|$`I`$|$`C`$|$`X_h`$|$`\gamma`$|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Global|2.332|2.332|8.04|8.04|3.54|1.122|0.605|5.872|1.30|
|Small location|0.34|0.34|4.9|4.9|1.057|1.122|0.605|1.397|1.30|
|Central|1.77|2.14|2.29|3.70|3|0.86|0.56|3|0.86|

Global values follow from the [right endpoint estimate](../../ratio_peak/stationary/tail.en.md) and $`X_h\le p+E`$. For small locations use $`p^2\le e^{4m}(1+0.01\cdot0.92/0.08)`$ and $`E^2\le p^2-1`$. The adjoint equation and mixed-term estimate give $`J_1\le1.45+3\cdot0.738+Cp+1.64X`$. For the center use the earlier table and the following estimate from its §5

$$
 X_h\le P(r)(1+2.9(1-r)X),\qquad
 P(r)\le e^{0.02}(0.667/0.656)^{0.46}
$$

to reduce the bound in one direction to 3.

Let $`P_0`$ bound the sum of absolute triple-product integrals at fixed primal solution. Globally and for small locations use $`B\le1,\ \int TZ\le0.86I`$ and the absolute integral bounds for each term to obtain $`P_0=1+0.86I+3\cdot1.05 X+0.82XE`$. In the center use $`P_0=0.3+2\cdot0.82XE`$. Thus it suffices to check the following expressions are below the respective row values of $`G_0,B_0`$.

$$
 \begin{aligned}
 G'&=1.5P_0+2I+pY+EJ_1,\qquad Z_k=p+E,\\
 M&=2.25P_0+12I+pY+EJ_1,\quad
 W_0=1.5\cdot4.6+3.5Cp+3\cdot0.82X+J_1,\\
 B'&=M+W_0(X_h+Z_k)+2\gamma X_h Z_k+1.5G'.
 \end{aligned}
$$

## 2. Moving to a sensitivity zero while preserving oscillation

Suppose $`m\le0.00002`$. By the [initial pure power interval](../../ratio_swell/stationary/window.en.md), $`F`$ on $`(0,R)`$ already has exponent $`b`$. Obtain $`F^0`$ by setting only the exponent on $`(a_0,1)`$ to zero. Since $`\log(F^0/F_v)`$ lies throughout in $`[0,m]`$, the first inequality in (1) gives

$$
 H[F^0]\ge-71 m e^{1.5m}>-2/1155 .
$$

The [terminal replacement comparison](../../ratio_peak/stationary/tail.en.md) implies $`H[F]>-2/1155`$. Thus $`S_F>0`$ holds on $`(a_0,1)`$, so stationarity forces $`F=F^0`$. If $`m=0`$ the resulting single breakpoint is determined by the [main text](README.en.md).

For $`S_F(v)=0`$ take $`r=v`$. If $`S_F(v)>0`$ move left, or if $`S_F(v)<0`$ move right, to the first position with $`S_F(r)=0`$. On the initial power interval $`S_F\le0`$ and at the right end $`S_F>0`$, so continuity gives such a position in $`R\le r\le a_0`$.

Moving left, on $`(r,v)`$ we have $`\alpha=0`$ and thus $`F(r)=F(v)`$. Moving right, on $`(v,r)`$ we have $`\alpha=b`$ and thus $`\log F(r)=m-b\log(r/v)`$. In either case

$$
 \operatorname{osc}_{(0,1]}\log(F/F_r)=m,\qquad
 \int_R^{a_0}|\alpha-b\mathbf1_{x<r}|\frac{dx}{x}\le2m .
$$

This allows the second inequality in (1). For $`|r-u_*|\le0.00275`$ the distance to the candidate is bounded by $`2m+0.23\cdot0.00275/0.663<0.001`$, allowing the [previous uniqueness theorem](../../ratio_swell/global/README.en.md). Similarly for $`|r-u_*|\le0.01`$ the bound $`2m+0.23\cdot0.01/0.656<0.01`$ permits the central value of $`B_0`$.

## 3. Preserving a strict sign margin at the remaining locations

Write $`h(r)=H[F_r]`$. Use 16 points from the [earlier interpolation](../../ratio_swell/branch/README.en.md). With $`t=(r-0.666197)/0.0395`$ subdivide $`[-0.13,0.13],[-0.70,0.70]`$ into 1,024 equal intervals each. On every closed interval reevaluate the earlier formula including error. The [output](distance.txt) gives for $`d=|r-u_*|>0`$

$$
 \frac{h'(r)}{r-u_*}>
 \begin{cases}
 0.707&d\le0.005,\\
 0.63&d\le0.0275.
 \end{cases}
$$

Use the first applicable row. For small positions the bound $`4r`$ comes from the direct inequality in the [main text](README.en.md). The next row's $`0.0146`$ comes from [the complete interval check](interpolation.en.md).

|Position|Lower bound on $`\lvert S_{F_r}(r)\rvert`$|Comparison value of $`B_0`$|
|---|---:|---:|
|$`R\le r\le0.01`$|$`4/1600`$|95|
|$`[0.01,0.626697]`$ or $`[0.705697,0.998]`$|$`0.0146`$|618|
|Otherwise, $`d>0.0275`$|$`0.626\cdot0.17\cdot0.0275/0.23`$|618|
|$`0.01<d\le0.0275`$|$`0.638\cdot0.63\cdot0.01/0.23`$|618|
|$`0.005<d\le0.01`$|$`0.656\cdot0.63\cdot0.005/0.23`$|276|
|$`0.00275<d\le0.005`$|$`0.661\cdot0.707\cdot0.00275/0.23`$|276|

Every lower bound exceeds $`e^{1.5m}mB_0`$, contradicting (1). This proves the claim. The smallest difference exceeds $`0.0000674`$.

~~~powershell
python -B generalN/ratio_reef/stationary/distance.py
~~~
