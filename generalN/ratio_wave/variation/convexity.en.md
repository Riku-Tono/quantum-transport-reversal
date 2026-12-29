# Strict convexity in the breakpoint and the minimizing critical exponent

**English** · [日本語](convexity.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

For the [one-breakpoint family](README.en.md) $`F(x)=\min(x,u)^{-b}`$ with $`H(\beta(u),u)=0`$ put

$$
 J=[0.666179,0.666216],\quad u_0=0.6661973,\quad
 b_0=0.229634852896,\quad b_d=0.229634852894985
$$

The [previous chapter](../../ratio_break/variation/branch.en.md) proved existence and uniqueness of the nearby zero over $`J`$. Here we further show

$$
 \boxed{0.0029<\beta''(u)<0.012\quad(u\in J)}
 \tag{1}
$$

The [rational check of constants](convexity.py) verifies the numerical estimates below.

## 1. Complex breakpoint

Take real $`0.22963\le b\le0.22964`$. For a center $`v\in[0.66617,0.66667]`$ allow the complex variable $`u`$ to satisfy $`|u-v|\le R=0.04`$. The function $`H(b,u)`$ is holomorphic in a neighborhood of this disk and satisfies

$$
 |H(b,u)|<5000 .
 \tag{2}
$$

Use the [fixed coordinates from the previous chapter](../../ratio_break/variation/README.en.md). At the real breakpoint $`v`$ the three interval widths are $`1-v,2v-1,1-v`$, each greater than $`0.33`$. Replace them by $`1-u,2u-1,1-u`$, holding local coordinates fixed. Denote each width ratio by $`j(x)`$. Hereafter $`x,y,d=|y-x|`$ are the original real coordinates. Take differences such as distances in their real-axis orientation before analytic continuation.

We have $`|j-1|\le 2R/0.33<1/4`$. The quantities $`x,y,d,1-x,1-y,u`$ and each nonzero $`(u-d)_+`$ are linear in the three widths with nonnegative coefficients. Thus each deformed-to-original ratio belongs to the same disk $`|w-1|\le1/4`$. For example, for a pair in the first and last intervals, $`u-d`$ is a difference of local coordinates times $`1-u`$. For adjacent intervals their widths sum to $`u`$. Fix the branches of $`F,G`$ on the real axis. Each ratio has absolute argument below $`0.26`$. Consequently the moduli of deformed $`P`$ and $`k=P(d)`$ are between $`1/\sqrt{1.25}`$ and $`1.155`$ times their original values, with absolute arguments below $`0.13`$.

Use the space of functions with zero mean in the real-axis measure and the energy norm $`\|w\|_L^2=\int_\triangle k_v|\Delta w|^2`$ of the original real kernel $`k_v`$. It dominates the $`L^2`$ norm and is equivalent to it by uniform boundedness of the kernel row sums. We can fix additive constants in this space even after complexification. The weak form is

$$
 \int_\triangle j(x)j(y)k_u\,\Delta z\,\overline{\Delta w}
   =\int j(P_u-A_u)\overline w,\qquad A_u=\int jP_u .
$$

Both sides vanish for a constant test function. The real part of the coefficient satisfies

$$
 \Re(j(x)j(y) k_u)\ \ge\
 \frac{0.75^2\cos(0.65)}{\sqrt{1.25}} k_v>0.4 k_v.
$$

Also $`1.8<A_v<2,\ \|P_v\|_2<3.61`$ by the same integral formulas as in the [real-axis estimates](../../ratio_break/variation/branch.en.md). Thus $`\Re A_u>1.8\cdot0.75\cos(0.39)/\sqrt{1.25}>1.1`$ and $`|A_u|<2.89`$. By $`\int w=0`$ the norm of the right-hand functional is at most $`1.25\cdot1.155\cdot3.61+2.89/4<6`$. Coercivity gives a unique solution and $`\|z\|_L<15`$. From the endpoint equation,

$$
 |z_1|<\frac{1.155\cdot1.21+2.89+1.25\cdot1.155\cdot3.61\cdot15}{1.1}<76 .
$$

Both operator and right-hand side are holomorphic. Indeed a fixed multiple of the original kernel dominates the kernel uniformly, allowing local expansions of the analytic coefficients in the form. A local Neumann series gives holomorphy of the inverse. Hence $`z,z_1`$ are holomorphic too.

After deformation $`|F(x)|\le1.19x^{-b}`$. The positive coefficients of the [three antiderivative formulas](../../ratio_next/upper/README.en.md) yield $`|G|\le3.5`$. Specifically, put $`j_*=1.25,f_*=1.19,q_*=0.77,b_*=0.23`$ and $`g_*=f_* b_* j_*^2/[q_*(1+q_*)]`$ and bound the branches respectively by

$$
 j_*^2/q_*,\qquad g_*+f_* j_*^2/q_*,\qquad
 g_*+f_*^2 j_*^2(1+b_* /(1+q_*)+b_* /q_*)
$$

For the second branch use $`p+d\le1`$ on the real axis. Including the measure factors, $`|B|<2`$, $`|T|\le6(1-x)^{-b}`$, the absolute row integral of $`E`$ is at most $`6x^{-b}`$ and $`|W|\le14 k_v`$. The respective constants can be taken as $`j_* f_*^3/(2\cdot0.54),\, j_* f_* \cdot3.5,\,j_*^3 f_*^3/q_*,\,2j_*^2 f_*\cdot3.5`$. Thus $`H`$ is holomorphic with absolute value bounded by

$$
 2+6(76/0.77+4\cdot15/0.73)+14\cdot15^2<5000 .
$$

## 2. Bounding curvature from four derivative values

Let $`g(u)=H_u(b_0,u)`$ and let $`p`$ be the cubic interpolant. Use [three previous points](../../ratio_break/variation/certificate.en.md) and [the new central value](results.txt). To shift the exponent at the center alone, apply the [mixed derivative bound](../../ratio_break/variation/branch.en.md) $`|H_{bu}|<24000`$ and add uncertainty $`24000\cdot1.015\cdot10^{-6}`$ to $`10^6g`$. Set $`t=10^6(u-u_0)`$.

| Node $`u_i`$ | Enclosure of $`10^6g(u_i)`$ | Bound on $`\lvert10^6g(u_i)-0.96t_i\rvert`$ | Bound on $`\lvert t-t_i\rvert`$ over $`J`$ |
|---|---|---:|---:|
| $`0.66619`$ | $`[-7.022,-6.974]`$ | $`0.034`$ | $`27`$ |
| $`u_0`$ | $`[0.0077,0.0081]+[-0.02436,0.02436]`$ | $`0.033`$ | $`19`$ |
| $`0.66620`$ | $`[2.575,2.623]`$ | $`0.032`$ | $`22`$ |
| $`2/3`$ | $`[449.55,449.61]`$ | $`1.1`$ | $`490`$ |

Writing $`e_i,d_i`$ for the last two columns, subtract the line $`0.96t`$ in Lagrange interpolation to obtain

$$
 |p'(u)-0.96|
 \le \sum_i e_i\frac{\sum_{j\ne i}\prod_{k\notin\{i,j\}}d_k}
                         {\prod_{j\ne i}|t_i-t_j|}<0.17.
$$

With $`\omega(u)=\prod_i(u-u_i)`$, we have $`g-p=\omega\,g[u_1,u_2,u_3,u_4,u]`$, where brackets denote a divided difference. Differentiation in its last argument gives the divided difference with that argument repeated. This follows from the defining difference quotient by taking a limit and extending continuously at repeated nodes. A divided difference of order $`k`$ is bounded by the supremum of the absolute derivative of order $`k`$ on the corresponding interval divided by $`k!`$. Hence the Cauchy estimate from (2) gives

$$
 |g'-p'|\le5000\left(\frac{5|\omega'|}{R^5}+\frac{6|\omega|}{R^6}\right)<0.19.
$$

Here $`|\omega|\le10^{-24}\prod_i d_i`$ and $`|\omega'|\le10^{-18}\sum_i\prod_{j\ne i}d_j`$. Thus over $`J`$,

$$
 0.59<H_{uu}(b_0,u)<1.33.
 \tag{3}
$$

## 3. Moving the exponent to the zero

The [central certificate](../../ratio_break/narrow.en.md) gives $`|H(b_0,u_0)|<1.452\cdot10^{-10}`$. By Taylor's theorem, the central entry of the table, (3) and $`|u-u_0|<19\cdot10^{-6}`$ imply $`|H(b_0,u)|<3.9\cdot10^{-10}`$. For $`|b-b_0|\le4\cdot10^{-12}`$ and $`u\in J`$, the bounds $`129<-H_b(b_0,u_0)<155.2`$ at the same center and $`|H_{bu}|<24000,\ |H_{bb}|<1400000`$ yield $`125<-H_b<156`$. Thus $`|\beta(u)-b_0|<4\cdot10^{-12}`$.

Take the central difference of $`H_u(b,u)`$ with respect to $`u`$ using $`h=10^{-6}`$. The mixed derivative bound still holds on $`J`$ extended by $`h`$ in both directions. Each central difference differs from the derivative by at most $`(h^2/6)\sup |H_{uuuu}|`$. Thus by (2),

$$
 |H_{uu}(\beta(u),u)-H_{uu}(b_0,u)|
 \le\frac{24000\cdot4\cdot10^{-12}}h
       +\frac{24\cdot5000h^2}{3R^4}<0.12.
$$

At the zero this gives $`0.47<H_{uu}<1.45`$. We also have $`|\beta'|=|H_u/H_b|\le(3.3\cdot10^{-8}+1.33\cdot19\cdot10^{-6}+24000\cdot4\cdot10^{-12})/125<2.05\cdot10^{-7}`$. Hence $`|2H_{bu}\beta'+H_{bb}(\beta')^2|<0.01`$. Substituting into

$$
 \beta''=\frac{H_{uu}+2H_{bu}\beta'+H_{bb}(\beta')^2}{-H_b}
$$

gives (1). The minimizer on $`J`$ is therefore unique.

## 4. Enclosing the minimizer and bounding the threshold for general couplings

Set $`u_-=0.6661972915,\ u_+=0.666197292`$. The [central](results.txt), [left](left_results.txt) and [right](right_results.txt) calculations at $`b_d`$ give the following outward-rounded values of $`10^9 H_u(b_d,u)`$.

| $`u`$ | Lower bound | Upper bound |
|---|---:|---:|
| $`u_-`$ | $`-0.2924`$ | $`-0.2002`$ |
| $`u_+`$ | $`0.1876`$ | $`0.2796`$ |
| $`u_0`$ | $`7.865`$ | $`7.9572`$ |

First, the [earlier root enclosure](../../ratio_break/narrow.en.md) gives $`|\beta(u_0)-b_d|<1.15\cdot10^{-13}`$. Thus $`|H_{bu}|<24000,\ 129<-H_b<155.2`$ and $`7.7<10^9H_u(b_d,u_0)<8.1`$ imply

$$
 3.18\cdot10^{-11}<\beta'(u_0)<8.42\cdot10^{-11}.
$$

Consequently, on $`[u_-,u_0]`$ equation (1) gives $`|\beta(u)-\beta(u_0)|<8.42\cdot10^{-11}\cdot8.5\cdot10^{-9}+0.006(8.5\cdot10^{-9})^2<1.2\cdot10^{-18}`$.

Now use the [new root enclosure](../upper/README.en.md) $`0.22963485289499052<\beta(u_0)<0.22963485289499095`$. The error in transferring each entry to $`10^9H_u(\beta(u),u)`$ or $`10^9H_u(\beta(u_0),u)`$ is bounded by

$$
 10^9\cdot24000(5.95\cdot10^{-15}+1.2\cdot10^{-18})<0.143.
$$

Thus $`\beta'(u_-)<0<\beta'(u_+)`$. Combining this with strict convexity (1), the unique minimizer $`u_*`$ on $`J`$ satisfies

$$
 \boxed{0.6661972915<u_*<0.666197292}.
$$

### 4.1. Size of the improvement

Fix $`b_c=\beta(u_0)`$ and integrate $`H_u`$ between $`u_+`$ and $`u_0`$. The proof of $`0.47<H_{uu}<1.45`$ in §3 applies throughout $`|b-b_0|\le4\cdot10^{-12}`$. The points on either side at distance $`h=5\cdot10^{-6}`$ also lie in $`J`$. The central difference of $`H_{uu}`$ and (2) therefore give

$$
 |H_{uuu}(b_c,u)|\le\frac{1.45-0.47}{2h}+\frac{h}2\frac{24\cdot5000}{R^4}<220000 .
$$

The last term comes from the remainder in the two first-order Taylor approximations. Put $`\ell=u_0-u_+=8\cdot10^{-9}`$. The error in linear interpolation of $`H_u(b_c,u)`$ from its endpoints is at most $`220000\ell^2/8=1.76\cdot10^{-12}`$. Multiply the average of the endpoint entries in the table by $`10^{-9}`$, allow error $`1.43\cdot10^{-10}+1.76\cdot10^{-12}`$ and multiply by $`\ell`$ to get

$$
 3.1052\cdot10^{-17}<
 -H(b_c,u_+)=\int_{u_+}^{u_0}H_u(b_c,u)\,du
 <3.4106\cdot10^{-17}.
$$

The [central secant estimate](../upper/README.en.md) gives $`141.1988<-H_b(b,u_0)<143.0736`$ for $`b_0-2\cdot10^{-12}\le b\le b_0`$. At $`u_+`$ enlarge both sides by $`24000\ell`$ to obtain $`141.198<-H_b(b,u_+)<143.074`$. Both $`\beta(u_+),b_c`$ lie within this exponent range. Hence

$$
 2.17\cdot10^{-19}<\beta(u_0)-\beta(u_+)
 <\frac{3.4106\cdot10^{-17}}{141.198}.
$$

Furthermore $`0<\beta(u_+)-\beta(u_*)<0.006(5\cdot10^{-10})^2`$, so

$$
 \boxed{2.17\cdot10^{-19}<\beta(u_0)-\beta(u_*)<2.44\cdot10^{-19}.}
$$

### 4.2. Finite counterexample at a fixed rational breakpoint

The right endpoint in the `continuous local zero` row of the [central output](../upper/results.txt) is $`0.22963485289499094190503\pm4.12\cdot10^{-24}`$. Rounding outward gives $`b_c<0.22963485289499094190504`$, so

$$
 \beta(u_+)<0.22963485289499094168804.
$$

Thus at $`b_*=0.229634852894990941689`$ the bound $`-H_b>125`$ gives $`H(b_*,u_+)<-1.19\cdot10^{-19}`$. The [finite-grid transfer](../upper/README.en.md) uses the same envelope, monotonicity and moment bounds at $`u_+`$. For $`m\ge2^{2048}`$,

$$
 H_m(b_*,u_+)<-1.19\cdot10^{-19}+4\cdot10^{-20}=-7.9\cdot10^{-20}.
$$

Hence $`f(j)=\min(j,u_+m)^{-b_*}`$ is a log-convex counterexample satisfying the cap $`b_*`$ on the local decay exponent. Leave $`u_+m`$ unrounded. Strict negativity persists after decreasing the exponent slightly at fixed $`m`$, giving $`b_{\rm sup}<b_*`$.

### 4.3. Opposite signs at two breakpoints with a common exponent and size

With $`b_c=\beta(u_0)`$ as reference define $`\widehat b=b_c-10^{-19}`$. This real exponent is specified by a zero and is distinct from the rational $`b_*`$ of §4.2. Since §4.1 gives $`b_c-\beta(u_+)>2.17\cdot10^{-19}`$,

$$
 \widehat b-\beta(u_+)>1.17\cdot10^{-19},\qquad
 \beta(u_0)-\widehat b=10^{-19}.
$$

Applying $`-H_b>125`$ at both breakpoints yields $`H(\widehat b,u_+)<-1.4625\cdot10^{-17}`$ and $`H(\widehat b,u_0)>1.25\cdot10^{-17}`$. The grid error is less than $`4\cdot10^{-20}`$ at both, so for every integer $`m\ge2^{2048}`$,

$$
 \boxed{c_{m+1}[f_{u_+,\widehat b}]<0<c_{m+1}[f_{u_0,\widehat b}]},\qquad
 f_{u,b}(j)=\min(j,um)^{-b}.
$$

Thus even by the finite-size sign criterion there is a more restrictive example than the original breakpoint $`0.6661973`$.
