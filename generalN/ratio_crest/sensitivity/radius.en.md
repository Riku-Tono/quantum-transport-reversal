# An explicit local comparison radius for arbitrary configurations

**English** · [日本語](radius.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

We give a sufficient condition for (1) of the [global sign theorem](README.en.md). We do not optimize the radius. It is very small because we use coarse uniform bounds for singular integrals near zero.

Set $`b=\beta(u_{\ast}),\ \alpha_{\ast}=b\mathbf1_{r<u_{\ast}}`$. Take any measurable function satisfying $`0\le\alpha\le b`$ and set $`G(x)=\exp(\int_x^1\alpha\,dr/r)`$ and $`d=\int_0^1|\alpha-\alpha_{\ast}|\,dr`$. Also put $`d_w=\int_0^1|\alpha-\alpha_{\ast}|\,dr/r`$, allowing infinity. Then

$$
 \boxed{d\le10^{-510}\ \text{or}\ d_w\le10^{-19}\quad\Longrightarrow\quad H[G]\ge\tfrac12d^2 .}
 \tag{1}
$$

For intermediate changes that fix the exponent from zero to $`r_0>0`$, the second condition holds if $`d\le10^{-19}r_0`$.

## 1. Sensitivity bounds throughout the neighborhood

In this section allow $`d\le10^{-509}`$ or $`d_w\le10^{-19}`$. Set $`F(x)=\min(x,u_{\ast})^{-b},\ C=F(1)`$ and compare $`F`$ with $`\widetilde G=CG`$, matching both endpoint values to $`C`$. Use $`\Delta`$ for their difference. Set $`\xi=10^{-490}`$. For $`x\ge\xi`$,

$$
 |\log(\widetilde G(x)/F(x))|\le \min(d/x,d_w)\le10^{-19}.
$$

Here $`P`$ is the squared amplitude. Both profiles satisfy $`C\le F,\widetilde G\le Cx^{-b}`$. On $`x<\xi`$ the difference in $`P`$ has $`L^2`$ norm bounded by

$$
 1.21\,\xi^{0.04}/\sqrt{0.08}<1.1\cdot10^{-19}
$$

while on $`x\ge\xi`$ the absolute difference is at most $`2.1\cdot10^{-19}F^2`$. Hence for $`\varepsilon=10^{-18}`$,

$$
 \|\Delta P\|_2<\varepsilon,\quad
 \|\Delta F\|_2<\varepsilon,\quad
 |\Delta A|<\varepsilon.
$$

Here $`\Delta F=\widetilde G-F`$. The reference bound $`\|P\|_2<3.6`$ follows from $`\int F^4=C^4(1-u_{\ast}+u_{\ast}/(1-4b))`$. Both profiles satisfy $`1.8<A<1.91`$.

**Row and solution differences.** Use the [earlier equations](../../ratio_wave/variation/README.en.md), §2. To avoid ambiguity rename the integral $`G(d,p)`$ as $`K(d,p)`$ here. We have $`K\le C^2/(1-b)<2`$. Over an interval of length at most $`1`$ the absolute integral of the difference of products of two $`F`$ factors is at most $`2\sqrt A\,\varepsilon`$. For $`\sqrt A`$ take the larger value across the two profiles. Thus $`(2t+d)\le2`$ gives $`|\Delta K|<6\varepsilon`$. For the distance kernels $`F(d)`$ and $`P(d)`$ the $`L^2`$ norm of each difference row is at most $`\sqrt2\varepsilon`$. Hence

$$
 \begin{aligned}
 &\|\Delta L\|\le4\varepsilon,\quad
 \|\Delta T\|_2,|\Delta I|\le11\varepsilon,\quad
 \|\Delta e\|_2\le8\varepsilon,\quad
 \|\Delta U_W\|\le32\varepsilon.
 \end{aligned}
$$

For $`e`$ the integral $`\int (y-x)F(|y-x|)F(y)\,dy`$ has absolute value at most $`2`$ and difference at most $`(2+\sqrt{2}\sqrt A)\varepsilon`$. For $`W`$ the difference of the two $`K`$ terms is over a single interval, so the absolute integral of the difference row is at most $`2\sqrt2\varepsilon+6\cdot2\varepsilon<16\varepsilon`$. For the norms of $`L,U_W`$ use twice the row bound. For the original kernels both profiles share $`\|L\|,\|U_W\|\le8`$ and $`\|T\|_2,\|e\|_2\le2.3`$.

The [error constants](constants.en.md), §1, give $`\|z\|_2<2.01,\ \|\lambda\|_2<3.01,\ |z_1|<1.5`$ at the reference profile. The inverse norm on the mean-zero space is at most $`1`$, so

$$
 \begin{aligned}
 \|\Delta z\|_2&\le (1+4\cdot2.1)\varepsilon<10\varepsilon,\\
 |\Delta z_1|&\le (3+2.1+4\cdot10)\varepsilon/1.8<26\varepsilon,\\
 \|\Delta\lambda\|_2&\le(4\cdot3.1+11+3\cdot8+2\cdot32\cdot2.1
                    +16\cdot10+30)\varepsilon<400\varepsilon .
 \end{aligned}
$$

In the second formula both profiles share $`P(1)`$. The last term in the third bounds $`\|\Delta((I/A)RP)\|_2`$ using $`|\Delta(I/A)|\le(11+0.6)\varepsilon/1.8`$. For both profiles we obtain $`\|z\|_2<2.1,\ \|\lambda\|_2<3.1,\ |z_1|<2`$.

**Sensitivity difference.** Substitute $`h=\mathbf1_{x<r}`$ into the [earlier adjoint formula](../../ratio_wave/variation/README.en.md) (2). Both profiles use the same $`h`$ with $`h(1)=0`$. For norms of the direct variations of $`T,e,U_W`$ and their differences between profiles use three times the absolute bounds above, because differentiating a triple product yields the sum of three values of $`h`$. The direct variations of $`B`$ differ by at most $`4\varepsilon`$. The following bounds on contributions to $`C^3|\Delta S(r)|`$ are in units of $`\varepsilon`$.

|Term|Upper bound|
|---|---:|
|Direct variations of $`B,T,e`$|$`4+3\cdot11\cdot4.1+3\cdot2.3\cdot36+3\cdot8\cdot3\cdot2.1+3\cdot2.3\cdot3\cdot10`$|
|Direct variation of $`W`$|$`3\cdot32\cdot2.1^2+3\cdot8\cdot4.2\cdot10`$|
|Integral of $`2Ph\lambda`$|$`2(3.1+4\cdot400)`$|
|Integral of the product of differences|$`2(4\cdot2.1\cdot3.1+8\cdot10\cdot3.1+8\cdot2.1\cdot400)`$|
|Term involving $`I/A`$|$`2(7\cdot4\cdot5.1+0.6\cdot5.1+0.6\cdot4\cdot36)`$|

For the product of differences use the Laplacian with kernel $`P(d)h(d)`$. The sum is below $`10^5`$, giving for every $`0<r<1`$

$$
 \boxed{ C^3 |S_{\widetilde G}(r)-S_F(r)|<10^{-13}. }
 \tag{2}
$$

## 2. A lower bound covering both endpoints and the center

Set $`\omega=10^{-11},\ I_{\ast}=(u_{\ast}-\omega,u_{\ast}+\omega)`$. Again assume $`d\le10^{-509}`$ or $`d_w\le10^{-19}`$.

**Center.** The [density continuity estimate](constants.en.md), §3, applies to $`\widetilde G`$ with unchanged constants. Indeed it uses only that a ratio of positive arguments within $`e^{\pm t}`$ yields an amplitude ratio within $`e^{\pm bt}`$, the bounds $`C\le\widetilde G(x)\le C x^{-b}`$ and the row and solution norms checked above. The row degrees also satisfy $`A\le m(x)\le4`$ and $`0\le m(x)-A\le 3 x^{1-s}`$ by monotonicity of $`P`$ and $`\int_0^xP\le 1.21 x^{1-s}/(1-s)`$. In particular,

$$
 |z(x)-P(x)/A|
 \le(6\cdot2.1+2)/1.8+3\cdot1.21/1.8^2<10,\qquad
 |z(x)|\le16x^{-0.46}.
$$

Thus for the sensitivity density of $`\widetilde G`$, $`D_{\widetilde G}=C^3 S_{\widetilde G}'`$, when $`r\in\overline I_{\ast},\ r\le y\le r+\omega`$,

$$
 |D_{\widetilde G}(r)-D_{\widetilde G}(y)|\le10^8\cdot5\omega=0.005.
$$

Similarly the reference profile satisfies $`D_F(y)>1.12C^3-0.01`$. Comparing averages over $`[r,r+\omega]`$ by (2) gives

$$
 D_{\widetilde G}(r)\ge1.12C^3-0.01-0.005-2\cdot10^{-13}/\omega>C^3 .
$$

**Near zero.** Throughout $`x\le10^{-24}`$ we have $`\widetilde G(x)\ge\widetilde G(10^{-24})\ge F(10^{-24})\exp(-10^{-19})>10^5`$. Here we need an estimate valid even if $`\widetilde G`$ remains bounded as $`x\downarrow0`$. Set $`P=\widetilde G^2,\ w(x)=\int W(x,y)dy`$. Then $`|w(x)-I|\le25 x^{1-b}`$. Indeed for $`y>x`$ set $`t=y-x`$ and compare $`K(t,1-t-x)-K(t,x)`$ with $`K(t,1-t)`$. From $`|K(t,a)-K(t,a')|\le4|a-a'|^{1-b}`$ and $`\int\widetilde G<1.4`$ this part is at most $`8\cdot1.4x^{1-b}`$. The final interval of length $`x`$ and the integral for $`y<x`$ are each bounded by $`2\int_0^x\widetilde G<3x^{1-b}`$. Thus

$$
 |U_W z-I P/A|\le4\cdot10+25x^{1-b}P(x)/A+4\cdot2.1<100 .
$$

As in the [origin estimate](README.en.md), §3, use $`m-A\le3 x^{1-s}`$ and $`|e(x)|\le2\widetilde G(x)`$ to get

$$
 \lambda(x)\le-0.6P(x)+1000\widetilde G(x).
$$

The triangle contribution corresponding to (4) is bounded by $`\widetilde G(x)(650+5P(x))`$ since $`|z(x)|\le10+P(x)/A,\ |z(1-x)|\le12`$. Hence

$$
 D_{\widetilde G}(x)\le-1.2 P(x)^2+6000P(x)\widetilde G(x)<-1 .
$$

For either profile the value of $`I`$ satisfies $`2I/A^2>0.6`$. Thus $`C^3S_{\widetilde G}(r)\le-r`$ holds on $`0<r\le10^{-24}`$.

**Remaining intervals.** On $`10^{-24}\le r<1,\ |r-u_{\ast}|\ge\omega`$ the proof of the [global sign theorem](README.en.md), §4, yields $`|C^3 S_F(r)|\ge\min(0.01-3\cdot10^{-5},0.5\omega)`$. Hence (2) preserves the sign. Together,

$$
 \boxed{\begin{aligned}
 S'_{\widetilde G}(r)&\ge1 &&(r\in\overline I_{\ast}),\\
 \operatorname{sgn}(r-u_{\ast}) S_{\widetilde G}(r)&\ge10^{-12}r
       &&(0<r<1,\ r\notin I_{\ast}).
 \end{aligned}}
 \tag{3}
$$

## 3. Comparing the central exponents together

Assume $`d\le10^{-510}`$ or $`d_w\le10^{-19}`$. Choose $`c`$ so that on $`I_{\ast}`$ the integral $`\int\alpha\,dr/r`$ agrees with that for $`\alpha_c=b\mathbf1_{r<c}`$. Then $`c\in\overline I_{\ast}`$ and $`b|c-u_{\ast}|\le2d`$. The latter follows from $`\int_{I_{\ast}}|\alpha_c-\alpha_{\ast}|\,dr/r=|\int_{I_{\ast}}(\alpha-\alpha_{\ast})\,dr/r|`$ and $`r>1/2`$. Along linear interpolation from $`\alpha_c`$ to $`\alpha`$, the distance to $`\alpha_{\ast}`$ in $`L^1(dr)`$ stays at most $`2d`$. By the same identity the distance in $`dr/r`$ is at most $`d_w`$. Thus (3) applies under either hypothesis.

The normalized one-breakpoint profile $`F_c`$ satisfies, by the [previous local curvature comparison](../../ratio_surf/local/README.en.md), §1, the bound $`H[F_c]\ge0.13(c-u_{\ast})^2`$. In the central interval subtracting $`S(c)`$ from the sensitivity being integrated leaves the contribution unchanged. To the left of $`c`$ we have $`\alpha-\alpha_c\le0`$ and to the right the difference is nonnegative. Combining with (3) gives

$$
 H[G]\ge0.13(c-u_{\ast})^2+
     \int_{I_{\ast}}|r-c|\,|\alpha-\alpha_c|\,dr/r+
     10^{-12}\int_{I_{\ast}^c}|\alpha-\alpha_{\ast}|\,dr .
$$

For changes near zero first bound $`r`$ away from zero, then pass to the limit. As before the first two terms are at least $`\tfrac34(\int_{I_{\ast}}|\alpha-\alpha_{\ast}|\,dr)^2`$. Since $`d\le10^{-12}`$ the final estimate in §1 of the [global sign theorem](README.en.md) gives (1).

The [auxiliary check](check.py) uses balls or fractions to verify norms near $`\xi`$, the coefficient sum for the sensitivity difference and numerical margins at the center and endpoints. [Check log](check.txt)
