# Excluding other stationary points under breakpoint variation on an interval of width 0.079

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`b=b_*`$ and set $`F_u(x)=(u/\min(x,u))^b,\ h(u)=H[F_u]`$. Here $`u_*`$ is the [critical single-breakpoint location](../../ratio_tide/upper/README.en.md).

$$
 \boxed{\frac{h'(u)}{u-u_*}>0.17,\qquad
 0.626697\le u\le0.705697,\quad u\ne u_*.}
$$

Thus a single-breakpoint profile in this interval can satisfy the stationarity condition for general profiles only if $`u=u_*`$. Indeed, the required signs of the sensitivity on either side of the breakpoint and continuity imply $`S_F(u)=0`$, while $`u h'(u)=b S_F(u)`$. The previous chapter [certified the local derivative](../../ratio_tide/upper/wide.en.md) over a width of 0.03. We make no claim about the sign of the derivative with respect to position outside this interval. The [proof for all positions](../../ratio_tide/global/README.en.md) has already established global minimality of the candidate within the single-breakpoint family.

## Computation

Use §2 of [complex interpolation](../../ratio_tide/global/README.en.md) from the previous chapter. Set $`v=0.666197,\ l=0.0395,\ t=(u-v)/l,\ t_*=(u_*-v)/l`$. For $`g(t)=h(u)/(u-u_*)^2`$ let $`p`$ be the 16-point interpolating polynomial and $`\omega`$ the nodal polynomial. The roots of $`\omega`$ occur in opposite pairs. We do not assume that they coincide with the unrounded Chebyshev nodes. Set $`R=0.08/l`$ and $`M_0=3000/0.079^2`$. For $`|t|\le s<R`$ Cauchy's integral formula gives

$$
 g=p+\omega f,\qquad
 |f|\le K_s=\frac{M_0R}{(R-s)\prod_{t_i<0}(R^2-t_i^2)},\qquad
 |f'|\le\frac{K_s}{R-s}.
$$

Bounding the derivative solely by its absolute value would incur a large loss near the endpoints. Consider

$$
 \frac{h'(u)}{u-u_*}=2g+(t-t_*)g'
$$

and group the polynomial part by node. Writing $`p=0.36+\sum_i w_i P_i`$ and $`P_i(t)=\prod_{j\ne i}(t-t_j)`$, take

$$
 0.72+\sum_i w_i(2P_i+(t-t_*)P_i')
 -K_s\left[2|\omega|+|t-t_*|\left(|\omega'|+\frac{|\omega|}{R-s}\right)\right]
$$

as a lower bound. Compute each product and derivative pair by applying $`(p_0,d_0)\mapsto(xp_0,p_0+xd_0)`$ for each new factor $`x=t-t_j`$.

The [check](verify.py) takes the middle 16 rows of the [saved finite sums](../../ratio_tide/global/sums.txt) and reads the degrees and quadrature settings of the [original trial functions](../../ratio_tide/global/trials.txt) to incorporate the previous chapter's errors. Starting from $`[-1,0],[0,1]`$, bisect any interval where the lower bound is insufficient. For $`s`$ use the upper endpoint of the absolute value of the ball enclosing the interval under consideration. The lower bound exceeded $`0.17072`$ on all 175 intervals. [Output](results.txt)

~~~sh
python -B generalN/ratio_swell/branch/verify.py
~~~
