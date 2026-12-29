# Exclusion of stationary points as a single breakpoint moves

**English** · [日本語](wide.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Summary](README.en.md) · [Verification](stationarity.py) · [Eight-point quadrature](wide.py) · [Results](stationarity.txt)

Let $`H(b,u)`$ be the continuous quantity for $`F(x)=\min(x,u)^{-b}`$. Set $`v=0.66619729175`$ and consider

$$
 K=[v-0.015,v+0.015]=[0.65119729175,0.68119729175]
$$

Fix the exponent at $`b_*=\beta(u_*)`$. With $`g(u)=H_u(b_*,u)`$ the following two conclusions hold.

$$
 \boxed{\begin{aligned}
 0.829 &< \frac{g(u)}{u-u_*} < 1.10 && (u\in K,\ u\ne u_*),\\
 0.4145(u-u_*)^2 &\le H(b_*,u)\le 0.55(u-u_*)^2 && (u\in K).
 \end{aligned}}
$$

The latter follows by integrating from $`H(b_*,u_*)=0`$. Moreover, $`\widehat H=u^{3b_*}H`$ is the value for the profile normalized at the terminal endpoint, and

$$
 \frac{\widehat H'(u)}{u-u_*}
 = u^{3b_*}\left(\frac{g(u)}{u-u_*}+\frac{3b_* H(b_*,u)}{u(u-u_*)}\right)
 \gt 0.73(0.829-1.1\cdot0.55\cdot0.016)>0.59.
$$

Thus under either normalization the only stationary point in $`K`$ is $`u_*`$. The stationarity condition for general admissible profiles requires this directional derivative to vanish because the breakpoint can move in either direction. This extends the width of the [interval in the previous chapter](../../ratio_peak/upper/curve.en.md) from $`0.00097`$ to $`0.03`$. It does not establish global optimality against single breakpoints outside $`K`$, multiple breakpoints or profiles with arbitrary local exponents.

## 1. Height derivatives at eight points

Use the dimensionless coordinate $`t=(u-v)/0.015`$ and the points

$$
 t_i\in\{\pm0.3420,\ \pm0.6428,\ \pm0.8660,\ \pm0.9848\}
$$

Including the center gives points close to the roots of the Chebyshev polynomial $`T_9`$. The verification treats the rounded values themselves as rational numbers.

At each point set $`b=b_c=0.22963485289499073204934`$ and compute the height derivative with the same three subintervals and basis as in the [quadrature for curvature](anchor.py). The [integer tables](wide/probe0.json) and [finite sums](wide/probe0.txt) have indices 0 through 7. For the two trial functions the sum of absolute coefficients in each row is below 20 and the sum with the [complex-strip weights](errors.en.md) is below 200. Write $`s=2b_c`$, $`A=\int F^2`$, $`C=F(1)`$ and $`M_4=\int F^4`$, and let $`L`$ be the continuous Laplacian. We have $`C<1.11,\ A>1.75,\ M_4<14`$ and every interval width exceeds $`0.30`$.

**Quadrature.** Replace 120 by 220 in the coefficients of §3 of the [error calculation](errors.en.md). The bounds $`|G|\le40`$ and $`|\dot G|\le80`$ remain valid because in the three [primitive formulas](../../ratio_next/upper/README.en.md) we have $`C\le1.11`$ and lengths of magnitude at most 3. Use $`3\cdot2\cdot3\cdot220\cdot19<80000`$ for the off-diagonal integrals of the main and differentiated equations, and $`3\cdot500\cdot220\cdot12x^{-s}<4\cdot10^6x^{-s}`$ for a row of $`U`$. The outer residual is at most $`10^5`$ and the boundary integral of the differentiated quadratic term is at most $`9\cdot3\cdot220\cdot4\cdot10^6\cdot13`$.

On the real axis the trial functions are bounded by $`21x^{-s}`$. For the inner rows use $`6\cdot2\cdot21\cdot4\cdot3<5000`$. Near the outer left endpoint, $`\mu\le10^{-26}`$ gives $`|a|,|w|\le0.58 x^{-s}`$. The bound $`|W|\le2d^{-b_c}`$ follows from $`C^3/(1-b_c)<2`$. After subtracting the singular part, the product is bounded by $`500x^{-s}`$. Even for $`\dot W`$ the row integral difference is at most $`100x^{1-b_c}`$ and $`\int |W a(y)|\,dy\le336`$. Thus the corrected bound on the differentiated quadratic term is $`5(500\cdot6+100+21\cdot336)x^{-s}`$. All terms except the leading part of $`E`$ are bounded by $`2\cdot10^5\theta^{-s}`$, where $`\theta=\min(x,1-x)`$. Hence $`8\theta^{-3b_c}\le24\mu^{-3b_c}`$ bounds the height derivative before transformation. At the right endpoint and internal subdivision points the [earlier calculation](errors.en.md) applies, giving this bound for sufficiently small local coordinates.

|Quantity|Step|Index limit|Strip integral|Real-axis coefficient|Exponent|Error bound|
|---|---:|---:|---:|---:|---:|---:|
|Inner|0.327|156|$`10^8`$|5000|$`s`$|$`4\cdot10^{-8}`$|
|Outer squared residual|0.242|255|$`10^{12}`$|$`10^8`$|0|$`1.8\cdot10^{-15}`$|
|Outer height derivative|0.242|255|$`10^{14}`$|24|$`3b_c`$|$`1.5\cdot10^{-6}`$|
|Outer $`I,\dot I`$|0.242|255|$`10^{14}`$|$`10^5`$|$`b_c`$|$`2\cdot10^{-13}`$|

**Propagation.** Denote the outer sum by $`S`$. Verify $`S[x^{-2s}]=S[(1-x)^{-2s}]<13`$ at every point. The uniform inner error $`\delta=4\cdot10^{-8}`$ therefore takes a multiplier of 4 in the root-mean-square calculation and $`13(3\cdot21+1.11\cdot3\cdot3\cdot21)`$ in the derivative calculation. For reflected products we used the arithmetic–geometric mean inequality. Errors were added directly to the corrections for $`I,\dot I`$ and the endpoint residuals. Use the [earlier inequality (1)](../../ratio_break/variation/certificate.en.md) for the variational error of the height derivative. We have $`C^3/(1-b_c)<2`$ and $`\|z\|_L<4,\|\dot z\|_L<10`$. Since the endpoint residuals have been corrected, if the energy bounds derived from the residuals are $`e,g`$ respectively, the endpoint errors are at most $`4e/A`$ and $`(4(g+2e)+4e/A)/A`$.

## 2. Bounding the mixed derivative below 3800 in magnitude

For $`0.22963\le b\le0.22964`$ and $`0.65\le u\le0.682`$,

$$
 \boxed{|H_{bu}|<3800.}
$$

Replace the constants in §1.1 of the [mixed derivative proof](../../ratio_crest/upper/README.en.md) and §1 of the [product derivative calculation](../../ratio_surf/upper/location.en.md). The [verification for this chapter](stationarity.py) calls the [calculation program](branch_tide.py). In this section alone the subscript $`t`$ denotes differentiation with respect to the height variation.

The quantity $`\int F^j=u^{-jb}(1-u+u/(1-jb))`$ increases in $`b`$ and decreases in $`u`$. Thus

$$
 c=1.09<C<1.105,\quad 1.88<A<1.9,\qquad \sqrt{M_4-A^2}<3 .
$$

Set $`P=F^2`$, $`P_b=-2P\log\min(x,u)`$ and $`P_t=2P\mathbf1_{x>u}`$. The logarithmic moment formula and $`|\log u|<0.44`$ give the following upper bounds.

|Derivative|$`\lVert P_j\rVert_1`$|$`\lVert P_j\rVert_2`$|$`\lvert P_j(1)\rvert`$|$`\lVert L_j\rVert_{2\to2}`$|
|---|---:|---:|---:|---:|
|$`b`$|8|123|1.1|26|
|$`t`$|0.86|1.45|2.45|1.24|
|$`bt`$|1|1.3|2.2|1.1|

Indeed, $`\|P_b\|_2^2\le8/0.0814^3+4\cdot0.44^2\cdot1.105^4`$ and $`\|P_b\|_1\le2/0.54^2+2\cdot0.44\cdot1.105^2`$. As before, 26 bounds twice the maximum row integral for $`L_b`$. The operator $`L_t`$ has a triangular kernel on the two end intervals of length $`1-u`$. A row-sum check with weight $`1-1.6x+0.7x^2`$ gives $`\|L_t\|\le 1.45\cdot2C^2(1-u)<1.24`$. We also obtain $`L_{bt}=-2(\log u)L_t`$.

For $`z,z_t,z_b,z_{bt}`$ denote the energy norm bounds by $`E_j`$, the $`L^2`$ norm bounds by $`X_j=E_j/c`$ and the bounds on the absolute endpoint values by $`Y_j`$. Use subscript 0 for the undifferentiated solution. Since $`L\ge c^2`$ on the mean-zero subspace,

$$
 \begin{aligned}
 cE_0&=3,\qquad cE_t=1.45+1.24X_0,\qquad cE_b=141,\\
 cE_{bt}&=1.3+1.1X_0+1.24X_b+26X_t .
 \end{aligned}
$$

For the third expression we used $`\langle P_b-A_b,L_bz\rangle\ge0`$ because $`P_b,z`$ are both nonincreasing. Indeed, $`123^2+(26X_0)^2<141^2`$. Monotonicity of $`z`$ follows from the [lattice minimum principle](../../general_coupling/ratio/README.en.md) and [convergence to the continuous solution](../../ratio_crest/upper/transfer.en.md). Even for $`C>1.1`$ one can use convergence for $`F/C`$, since constant scaling leaves $`z`$ unchanged. At the endpoint apply the product rule to $`Az(1)=P(1)-A+\langle RP,z\rangle`$ and use $`\lvert\langle RP,z_j\rangle\rvert\le3X_j`$ by $`\int z_j=0`$. Thus

$$
 \begin{aligned}
 1.88Y_0&=1+3X_0,\\
 1.88Y_t&=2.45+0.86+3X_t+1.45X_0+0.86Y_0,\\
 1.88Y_b&=1.1+8+3X_b+123X_0+8Y_0,\\
 1.88Y_{bt}&=2.2+1+3X_{bt}+1.3X_0+Y_0+123X_t+8Y_t+1.45X_b+0.86Y_b .
 \end{aligned}
$$

With $`q=1-b`$, the constant term, linear terms and quadratic form of the triple products admit the bounds

$$
 2,\qquad D_j=6.5X_j+1.5Y_j,\qquad Q_{jk}=0.95E_jE_k
$$

Indeed, $`I\le C^3/(q\sqrt{(1+2q)(1-2b)})<1.5`$ follows from $`G(1-x,x)\le C^2x^q/q`$ and Cauchy–Schwarz. We also have $`\|T\|_2+3\|e\|_2\le C^3/(q\sqrt{1-2b})+3CA/\sqrt{1+2q}<6.5`$ and $`|W|/P(d)\le(C^2/q)d^b(1-d)^q<0.95`$. Canceling the common part of the oriented integrals gives the same bound even when integrating absolute values.

Since $`u>1/2`$, we can use a factor of 2 for the height derivative. As in the [earlier calculation](../../ratio_surf/upper/location.en.md), let $`\Lambda`$ be the sum of the three terms $`-\log\min(x,u)`$ in each triple product. Then $`\Lambda\le e^{0.15\Lambda}/0.4`$. Even after increasing the exponent by $`0.15`$ we have $`u^{-(b+0.15)}<1.2,\ 1-b-0.15>0.62,\ \sqrt{1-2(b+0.15)}>0.48`$. Thus for the exponent derivative multiply the following bounds by $`1/0.4`$.

$$
 3,\qquad D_j^+=3(Y_j/0.62+4X_j/0.48),\qquad Q_{jk}^+=3E_jE_k
$$

Substitution into the product rule gives $`|H_t|<130,\ |H_{bt}|<10130`$. Differentiating $`H_u=-(b/u)H_t`$ yields the desired bound of 3800.

## 3. Interpolation on a closed interval

Write $`D=0.015`$. The [central derivative](results.txt) and the shift in exponent bound the magnitude of $`g(v)`$ by less than $`7\cdot10^{-12}`$. Define the following function by continuity also at $`t=0`$.

$$
 Q(t)=\frac{g(v+Dt)-g(v)}{Dt},\qquad Q(0)=H_{uu}(b_*,v).
$$

Use $`0.95<Q(0)<0.97`$ at the center. At the other eight points add $`2\cdot10^{-16}`$ to the radius of each derivative ball. Denote the nine nodes including the center by $`\{t_i\}_{i=0}^8`$, and the degree-eight interpolation polynomial of $`Q`$ by $`P_8`$.

By [known holomorphy](../../ratio_peak/upper/curve.en.md) we have $`|H(b_*,u)|<3000`$ for $`|u-v|\le0.08`$. At each point of $`K`$ we can take a disk of radius $`R=0.065`$. Since $`Q(t)`$ is a first divided difference of $`g`$, the interpolation remainder is a tenth divided difference of $`g`$ times the nodal product. Use continuous extension even when the first argument $`v`$ of the divided difference coincides with the central node. Thus

$$
 |Q(t)-P_8(t)|\le
 \frac{11\cdot3000}{R^2}
 \left(\frac D R\right)^9
 \left|\prod_{i=0}^8(t-t_i)\right|.
$$

Indeed, we may use $`|g^{(10)}|/10!=|H^{(11)}|/10!\le11\cdot3000/R^{11}`$.

Construct $`P_8`$ by interpolating $`Q(t_i)`$ minus $`0.96`$ and restoring the constant. On each of 4,000 closed subintervals of $`[-1,1]`$ we added the remainder above to the ball for the interpolated value and verified $`0.83<Q(t)<1.095`$. Thus for $`|u-v|\ge10^{-5}`$, using $`|u_*-v|<7\cdot10^{-12}`$ and $`|g(v)|<7\cdot10^{-12}`$ gives the bound on $`g`$ stated at the outset. In the remaining range $`|u-v|<10^{-5}`$ we have $`u,u_*\in[0.666179,0.666216]`$, so use the [previous curvature bound](../../ratio_peak/upper/curve.en.md) $`0.902<H_{uu}<1.017`$ and the mean value theorem.

## 4. Extending the critical exponent branch over the whole interval

Let $`u\in K`$ and $`0.22963\le b\le0.22964`$. From $`-H_b(b_c,v)\in[142.13485,142.13504]`$, the [existing bound](../../ratio_break/variation/branch.en.md) $`|H_{bb}(b,v)|<1.4\cdot10^6`$ and §2 we obtain

$$
 77<-H_b(b,u)<207 .
$$

The maximum change in slope is $`3800\cdot0.015+1.4\cdot10^6\cdot5.2\cdot10^{-6}`$. We have $`H(b_*,u)\ge0`$, while $`0.22964-b_*>5\cdot10^{-6}`$ and $`H(b_*,u)\le0.55\cdot0.01501^2<77\cdot5\cdot10^{-6}`$. Thus in this rectangle, for each $`u`$ there is a unique solution $`\beta(u)`$ of $`H(\beta(u),u)=0`$. Its restriction to $`J`$ coincides with the original branch.

For $`x=u-u_*\ne0`$ the mean value theorem gives

$$
 0.002<\frac{0.4145}{207}\le\frac{\beta(u)-b_*}{x^2}\le\frac{0.55}{77}<0.0072 .
$$

The absolute difference between $`H_u(\beta(u),u)/x`$ and $`H_u(b_*,u)/x`$ is at most $`3800\cdot0.0072|x|`$. Thus §3 and the implicit differentiation formula give

$$
 0.002<\frac{\beta'(u)}{x}=
 \frac{H_u(\beta(u),u)/x}{-H_b(\beta(u),u)}<0.02 .
$$

Hence on $`K`$ as well, the only stationary point of $`\beta`$ is $`u_*`$, which is the unique minimum. This establishes strict monotonicity on each side and a quadratic gap on $`K`$. We use a uniform positive lower bound on the second derivative only on the [original small interval](../../ratio_wave/variation/convexity.en.md).
