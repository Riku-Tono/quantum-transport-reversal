# Distance from a nonconstant stationary profile to any one-breakpoint profile

**English** · [日本語](distance.md) · [Appendix index](../../../APPENDICES.md)

[Local theorem](README.en.md) · [Sign check](distance.py) · [Check log](distance.txt) · [Earlier exclusion region](../../ratio_reef/stationary/distance.en.md)

Set $`b=\beta=b_*`$. This supplement concerns nonconstant first-order stationary profiles satisfying **$`H[F]\ge0`$**. The proof of $`H\ge0`$ in the local neighborhood is independent of this supplement. The [lower bound on the first switch](../far/README.en.md) and the [tail sensitivity](../../ratio_peak/stationary/tail.en.md) give $`\alpha=b`$ on $(0,.01)$ and $`\alpha=0`$ on $(.998,1)$. With $`u=u_*`$, define

$$
 v=\left(\lim_{x\downarrow0}x^b F(x)\right)^{1/b}
 =u e^{(P-L)/b},\qquad d=\log F(v),\qquad F_r(x)=\max(1,(r/x)^b)
$$

Here $L,P$ are the quantities in the [main argument](README.en.md). If $`F\ne F_*`$, then

$$
 \boxed{d>.000055,\qquad
        2d+b|\log(v/u)|>.00348,\qquad
        \int_0^1|\alpha-b\mathbf1_{x<u}|\,dx>.00055 .}
$$

## 1. Relating oscillation to breakpoint location

We have $`v\in[.01,.998]`$. The function $`\log(F/F_v)`$ rises from zero until, at $v$, it reaches $d$. It then falls to zero. Both monotonicities are weak. Thus $d$ is the [distance used previously](../../ratio_reef/stationary/distance.en.md), namely the minimum oscillation of $`\log(F/F_r)`$ over all one-breakpoint profiles. Restricting the breakpoint to $[1/1600,.998]$, $[1/1024,.998]$ or $[.01,.998]$ leaves the minimum unchanged. Total variation gives

$$
 \int_0^1|\alpha-b\mathbf1_{x<v}|\frac{dx}{x}=2d,\qquad
 \Delta:=L+P\le 2d+b|\log(v/u)|.
$$

If the right-hand side is at most $.00348$, the [local theorem](README.en.md) gives $`F=F_*`$. Also, the oscillation of $`\log(F/F_u)`$ is $`\max(L,P)`$, so $`\min(L,P)\le d\le\max(L,P)`$.

## 2. Restricting the location when the oscillation is small

Assume $`d\le .000055`$. Following the [earlier argument, §2](../../ratio_reef/stationary/distance.en.md), move left if $`S_F(v)>0`$ and right if $`S_F(v)<0`$, stopping at the first zero $r$ of the sensitivity. If $`S_F(v)=0`$, take $r=v$. The pure power at the left endpoint and the sensitivity at the right endpoint imply $`.01\le r\le.998`$. The exponent on the interval traversed is zero when moving left and $b$ when moving right. The oscillation of $`\log(F/F_r)`$ remains $d$. Consequently

$$
 \int_0^1|\alpha-b\mathbf1_{x<r}|\frac{dx}{x}\le 2d .
$$

If $`\lvert r-u\rvert \le .0094`$, then $`\Delta\le2d+.23\cdot.0094/.656<.00348`$, and the local theorem applies.

At every other location, the [sensitivity comparison (1)](../../ratio_reef/stationary/distance.en.md) gives

$$
 |S_{F_r}(r)|\le d e^{1.5d} B_0.
$$

To obtain this comparison, write $`\log(F/F_r)=d(k+c)`$ with $`|k|,|c|\le1/2`$ and interpolate linearly between the logarithms of the two profiles. The constant $`B_0`$ bounds, for $`h=\mathbf1_{x<r}-1/2`$, the quantity $`|D^2H[h,k]+1.5 DH[k]|`$ throughout the interpolation. The earlier global bound $618$ needs no distance condition. For the other bounds use the following table, with notation and estimates as in the [same section](../../ratio_reef/stationary/distance.en.md).

|Range|$X$|$E$|$Y$|$`J_1`$|$p$|$I$|$C$|$`X_h`$|$`\gamma`$|$`B_0`$|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|$`.01\le r\le.024`$|.54|.54|5.3|5.3|1.14|1.122|.605|1.68|1.3|118|
|$`.626697\le r\le.705697`$|1.8|2.2|2.47|4|3.02|.88|.58|3.15|.90|295|

For small breakpoint locations use $`p^2\le(1+.024\cdot.92/.08)e^{4d}`$, $`E^2\le p^2-1`$ and $`J_1\le1.45+3\cdot.738+.605p+1.64X`$.

In the central range, the distance between the exponent and that of the candidate in the $dx/x$ measure is at most $`2d+.23\cdot.039501/.626<.015`$ throughout the interpolation. It follows that $`A\ge1.56e^{-.03}>1.51,\ p\le2.92e^{.03},\ I\le.832e^{.045}<.875`$. We also have $`\|\mathcal L\|\le2.2e^{.03}<2.27`$ and $`\gamma\le.715e^{.075}`$. Use $`E^2\le X\sqrt{p^2-A^2},\ J_1^2\le2.27Y^2`$. Assuming $`|H|\le.5`$, bound the total mass of the three-factor terms by $`.5+2\cdot.82XE`$. As in the [continuity check](../../ratio_swell/global/hessian.en.md), start from the upper bounds for $`X,Y,|H|`$, namely $1.71,1.956,0$. The respective bounds on their rates of change are

$$
 p+E,\quad W_0+2\gamma(p+E)+Y/2,\quad G'+.75
$$

Adding each rate bound multiplied by $.015$ to the corresponding initial bound keeps all quantities within the assumed ranges. Finally, for $r>.5$ the proof of $`X_h\le P(r)(1+2.9(1-r)X)`$ is independent of the upper limit on the distance. We used $`P(r)\le e^{.03}(.667/.626)^{.46}`$.

## 3. Excluding possible locations of the zero

Write $`H[F_r]=f(r)`$. Then $`S_{F_r}(r)=r f'(r)/b`$. Reevaluate the lower bounds on the 23 intervals and two connecting intervals of the [existing interpolation](../../ratio_reef/stationary/interpolation.en.md), splitting at $.024$. In the central region use the [existing 16 nodes](../../ratio_swell/branch/README.en.md) and divide each normalized coordinate interval $[-.70,.70]$ and $[-.965,.965]$ into 2048 equal parts to check $f'(r)/(r-u)$. We also use the [previous lower bound over the entire central interval](../../ratio_swell/branch/results.txt).

|Location|Lower bound on $`\lvert S_{F_r}(r)\rvert`$|$`B_0`$|
|---|---:|---:|
|$[.01,.024]$|$.0146$|118|
|$[.024,.626697]$ or $[.705697,.998]$|$.0345$|618|
|Central region with $`\lvert r-u\rvert >.038`$|$`.626\cdot.17\cdot.038/.23`$|295|
|$`.0275<\lvert r-u\rvert \le.038`$|$`.626\cdot.46\cdot.0275/.23`$|295|
|$`.0094<\lvert r-u\rvert \le.0275`$|$`.638\cdot.63\cdot.0094/.23`$|295|

Each lower bound exceeds $`d e^{1.5d}B_0`$ by at least $.00015$. This proves $d>.000055$.

## 4. Removing the weight from the distance

Let $`D_1=\int_0^1|\alpha-b\mathbf1_{x<u}|\,dx`$. If $`F\ne F_*`$, then $`\Delta>.00348`$. For $`\Delta\le.05`$ the [necessary condition for first-order stationarity](../../ratio_reef/comparison/stationary.en.md) gives $`J_0\le C_0\Delta^2`$. The [sensitivity estimate](../../ratio_swell/global/README.en.md) holds from $.01$ to $`x_0`$ and gives $`|S_*|\ge S_0`$. Hence

$$
 D_1\ge x_0(\Delta-C_0\Delta^2/S_0).
$$

The right-hand side is concave on each range in the table. Even the smaller of its two endpoint values exceeds $.00055$.

|$`\Delta`$|$`C_0`$|$`x_0`$|$`S_0`$|
|---|---:|---:|---:|
|$[.00348,.01]$|17|.24|1.95|
|$[.01,.02]$|23|.10|3.60|
|$[.02,.05]$|53|.10|3.60|

When $`\Delta>.05`$, the bound $`|\alpha-b\mathbf1_{x<u}|\le b`$ implies that packing the mass for the measure $dx/x$ as tightly as possible from $.01$ to the right minimizes $`D_1`$. Thus $`D_1\ge .01b(e^{.05/b}-1)>.00055`$. The final inequality follows from $b<.23$ and the quadratic Taylor lower bound for the exponential.

~~~sh
python -B generalN/ratio_current/near/distance.py
~~~
