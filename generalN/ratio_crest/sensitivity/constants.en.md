# Density error for the true solution and continuity close to the breakpoint

**English** · [日本語](constants.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use (2) of the [global sign theorem](README.en.md). Let $`z,\lambda`$ be the mean-zero solutions at the true $`b,u`$. At $`b_0=0.22963485289499074,\ u_0=0.66619729175`$ take the trial functions from the [previous quadrature](../../ratio_surf/upper/first.txt), denoted by $`v,l`$, and subtract both means in this chapter. For $`v(1)`$ subtract the same mean from the value before endpoint correction. Only differences and constant multiples of $`v`$ occur, so a constant shift of $`v`$ leaves the result unchanged.

## 1. Trial-function error

The [earlier enclosure](../../ratio_surf/upper/README.en.md) gives $`|b-b_0|<10^{-17},\ |u-u_0|\le1.1\cdot10^{-10}`$. At both parameter pairs and between them,

$$
 1.8<A<1.91,\quad C<1.1,\quad\|P\|_2<4,\quad
 \|T\|_2,\|e\|_2<2.3,\quad\|L\|,\|U_W\|\le8.
$$

The last two bounds follow the [earlier perturbation estimates](../../ratio_surf/upper/derivation.en.md), §4, and hold with absolute kernels. For $`U_W`$, monotonicity of $`G`$ lets us take the absolute difference of the two values of $`G`$ over just the corresponding integration interval. The row sum $`m(x)=\int P(|x-y|)dy`$ satisfies $`A\le m\le4`$.

**Changing parameters.** Use $`\Delta`$ for changes from $`(b_0,u_0)`$. For changes in $`b`$ multiply the derivative bounds of the previous §4 by $`10^{-17}`$. Changing $`u`$ alters $`\log F`$ by at most $`4\cdot10^{-11}`$ in absolute value. Thus each kernel of $`P`$ and $`L`$ has relative error at most $`8.1\cdot10^{-11}`$, and triple products have relative error at most $`1.21\cdot10^{-10}`$. For $`B`$ the derivative in $`b`$ is bounded, by $`\|F'\|_2<5`$, by $`20`$. Thus

$$
 \begin{aligned}
 &\|\Delta P\|_2<3.3\cdot10^{-10},\
 |\Delta A|<1.6\cdot10^{-10},\
 |\Delta P(1)|<1.1\cdot10^{-10},\
 \|\Delta L\|<7\cdot10^{-10},\\
 &\|\Delta T\|_2,\ \|\Delta e\|_2,\ |\Delta I|,\ |\Delta B|<4\cdot10^{-10},
 \qquad \|\Delta U_W\|<1.1\cdot10^{-9}.
 \end{aligned}
$$

The reference values of $`B,I`$ from the [earlier log](../../ratio_surf/upper/first.txt) and its error bounds are $`0.92483153259\pm10^{-10},\ 1.09895134268\pm10^{-10}`$. Hence take $`B<0.93,\ I\in[1.0989513,1.0989514]`$. Also $`\|\Delta((I/A)RP)\|_2<2\cdot10^{-9}`$.

**Solution differences.** The [mesh check](mesh.en.md) gives $`\|v\|_2<2,\ |v(1)|<1`$ even before centering, and after centering $`\|l\|_2<3`$. The absolute mean of $`v`$ is below $`0.35`$. The [earlier residual proof](../../ratio_surf/upper/derivation.en.md) and [output](../../ratio_surf/upper/first.txt) bound the main residual by $`3\cdot10^{-13}`$ and the adjoint residual by $`3\cdot10^{-7}`$. At the endpoint the main residual $`D(1)`$ has absolute value at most $`3\cdot10^{-12}`$ from the enclosure of $`I D(1)/A`$. Since the norm of $`L^{-1}`$ on the mean-zero space is at most $`1`$,

$$
 \begin{aligned}
 Z&=\|z-v\|_2\le3\cdot10^{-13}+\|\Delta P\|_2+2\|\Delta L\|<2\cdot10^{-9},\\
 E&=\|\lambda-l\|_2
 \le3\cdot10^{-7}+3\|\Delta L\|+4\cdot4\cdot10^{-10}
     +4\|\Delta U_W\|+16Z+2\cdot10^{-9}
 <4\cdot10^{-7}.
 \end{aligned}
$$

At the endpoint, $`A z_1=P(1)-A+\langle RP,z\rangle`$ gives

$$
 A |z_1-v(1)|\le 3\cdot10^{-12}+|\Delta P(1)|+3|\Delta A|
        +2\|\Delta P\|_2+4 Z.
$$

Thus $`Z_1=|z_1-v(1)|<10^{-8}`$. In particular $`\|z\|_2\le2.1,\ \|\lambda\|_2\le3.1,\ |z_1|\le2`$. In $`Lz=P-A`$ the integral term of each row has absolute value at most $`6\|z\|_2`$. Since $`0\le m(x)-A\le2 x^{1-s}`$,

$$
 |z(x)-P(x)/A|\le(6\cdot2.1+2)/1.8+2\cdot1.21/1.8^2<10 .
$$

Hence $`|z(x)|\le10+0.6 x^{-0.46}`$. Indeed on $`x\le u`$ we have $`P=x^{-s}`$, and on $`x>u`$ the bound $`P/A<0.68`$ leaves sufficient slack above.

## 2. Error in the variation over an interval

Take $`h`$ to be any interval indicator and use the [adjoint formula](../../ratio_wave/variation/README.en.md), §2. For the difference of the integrals of $`D,D_0`$, the term $`2P\lambda`$ in (2) contributes at most $`8E`$, the endpoint term $`1.2(4Z+2Z_1)`$, and the product of differences $`16(2.1E+3Z)`$. Differentiating three factors gives the sum of three values of $`h`$. Hence the contributions of $`T,e,W`$ are bounded respectively by

$$
 3\cdot2.3(Z+Z_1),\quad
 3\cdot2.3\cdot3Z,\quad 3\cdot8\cdot4.2Z
$$

For the endpoint term use $`h(1)=0`$, keeping only the integral over $`x<1`$. The sum above is below $`3\cdot10^{-5}`$.

Next take an interval inside $`[0.65,0.68]`$ of length $`j`$. We have $`P(r)<1.3,\ F(r)<1.2`$. Errors in the first three terms are bounded respectively by

$$
 2.6E\sqrt j,\qquad
 1.56(Z\sqrt j+Z_1 j),\qquad
 2.6\cdot4(2.1E+3Z)j
$$

For the product of differences fix $`r`$ and use the $`L^2`$ norms of each function and its translate. In each $`J`$ integral, the two factors $`F`$ other than the fixed factor have product with $`L^1`$ norm $`<2`$ and $`L^2`$ norm $`<4`$. For error $`z-v`$ at fixed arguments $`r,1-r`$ integrate last over the interval to obtain $`Z\sqrt j`$. For a variable argument integrate the product inside to get $`4Z`$. Differences of squares bound the error in $`R(d,t)`$ by $`2\cdot4\cdot4.2 Z`$. Thus the total error from the three $`J`$ terms is bounded by

$$
 3\cdot1.2\{2(4Z+2Z_1+2\cdot 34 Z)+6\cdot4Z\}\sqrt j
$$

Their combined sum is at most $`10^{-5}\sqrt j`$, proving (3) of the [global sign theorem](README.en.md).

## 3. Within $`10^{-10}`$ on either side of the true breakpoint

Make the [earlier logit estimates](../../ratio_surf/middle/approx.en.md), §§2.1–2.2, explicit over the small range needed here. Set $`\ell(x)=\log(x/(1-x)),\ \tau_t(x)=e^t x/(1-x+e^t x)`$ and $`p(x)=x^{-0.46},\ p_{\ast}(x)=p(x)+p(1-x)`$. For $`0<|t|\le0.001`$,

$$
 |z(\tau_t x)-z(x)|\le1000p(x)|t|,\qquad
 |\lambda(\tau_t x)-\lambda(x)|\le50000p_{\ast}(x)|t|.
 \tag{1}
$$

**Transforming rows.** Report changes divided by $`|t|`$. The derivative $`\tau_t'`$, distortion of pairwise distances and distortion of distances to either endpoint all lie between $`e^{\pm|t|}`$. The product of the distance kernel $`P`$ and the integration Jacobian therefore changes by at most $`2P`$. Write $`M=L+\Pi`$ with $`\Pi f=\int f`$, and denote the operator after both substitutions by $`M_t`$. To obtain $`\|M_t-M\|/|t|\le40`$ it suffices to bound the multiplication part by $`8`$ and each integral row in $`L^2`$ norm by $`2\cdot6+2=14`$. The main equation becomes

$$
 M(z\circ\tau_t-z)=P\circ\tau_t-P+(M-M_t)(z\circ\tau_t)
$$

The right side changes in $`L^2`$ by $`4+40\cdot2.2<100`$. Since $`\|M^{-1}\|\le1`$, the solution change in $`L^2`$ is also at most $`100`$. Dividing again row by row bounds its absolute value by

$$
 2p+8\cdot17p+14\cdot2.2+7\cdot100\le1000p
$$

Here we used $`|z|\le16p`$ and $`\|z\circ\tau_t\|_2\le2.2`$.

The adjoint right side is $`T+2e-Re-2U_W z-(I/A)RP`$. Handle reflection by replacing $`\tau_t`$ with $`\tau_{-t}`$. In $`G(d,x)`$ taking integration variable $`xv`$ puts every positive argument's distortion in the same range. Thus $`G`$ changes by at most $`4G`$. Each of $`T,e`$ changes by at most $`20p_{\ast}`$. For $`e`$ transform the integration variable as well. In both terms of $`W`$ use $`G\le2`$. Including the Jacobian the kernel changes by at most $`30F(d)`$. Let $`U_t`$ denote the transformed $`U_W`$. The changes in the multiplication part and integral row norms are each at most $`60`$, so the operator change is at most $`200`$. Here we used $`\int F(d)\,dy<2,\ \int P(d)\,dy\le4`$. For $`U_W`$ itself each bound is $`4`$. Dividing each adjoint row first gives $`|\lambda|\le200p_{\ast}`$. Indeed $`|T|\le2F(1-x),\ |e|\le2F(x)`$ and $`2|U_W z|\le2(4\cdot16p+4\cdot2.1)`$, while integrating a row of $`P`$ against $`\lambda`$ gives at most $`6\cdot3.1`$.

For $`M(\lambda\circ\tau_t-\lambda)`$ the right side changes, by $`\|p_{\ast}\|_2<8`$, in $`L^2`$ by at most

$$
 80\cdot8+2(200\cdot2.2+8\cdot100)+4+40\cdot3.2<4000.
$$

Pointwise, first estimating the operator difference and then the solution difference gives the upper bound

$$
 \left[80+2(60\cdot17+60\cdot2.2+4\cdot1000+4\cdot100)
        +2+8\cdot201+14\cdot3.2\right]p_{\ast}
$$

Adding $`7\cdot4000`$ to this and dividing by the degree gives (1).

**Transforming the density.** Set $`r,r'\in[0.65,0.68]`$ and $`\delta=|\ell(r')-\ell(r)|\le10^{-5}`$. As in the [previous chapter](../../ratio_surf/middle/approx.en.md), §2.2, rescale each integration interval to length $`1`$. All arguments and their complements are nonnegative linear combinations of $`r,1-r`$, so distortion lies between $`e^{\pm\delta}`$ and differences in $`\ell`$ at corresponding arguments are at most $`2\delta`$. Divide all changes below by $`\delta`$.

- Nonnegative weights combining interval length, factors of $`F`$ and linear coefficients change by at most $`10`$ times their original values. Pointwise changes of $`z,\lambda`$ are at most $`2000p,10^5p_{\ast}`$. Returning to original variables and integrating arguments of slope $`\pm1`$ gives $`L^2`$ norm bounds $`8000,800000`$. The transformed functions themselves have norms at most $`2.2,3.2`$. At fixed arguments $`r,1-r`$ use $`p<2,\ p_{\ast}<4`$.
- The change in $`R(d,t)`$ over both integrals is at most $`2(10\cdot4\cdot2.1^2+4\cdot4.3\cdot8000)<3\cdot10^5`$. The change in $`\int\Delta_r z\Delta_r\lambda`$ is at most $`10\cdot4\cdot2.1\cdot3.1+4(3.2\cdot8000+2.1\cdot800000)<8\cdot10^6`$. In both estimates restore the interval-length factor before applying Cauchy–Schwarz.
- Each of the three $`J`$ integrals in (2) changes by at most $`3\cdot10^6`$. Indeed, excluding the fixed $`F(r)<1.2`$, the other two factors have product with $`L^1,L^2`$ norms at most $`2,4`$. For changes in $`R`$ use $`1.2\cdot2\cdot2\cdot3\cdot10^5`$, for changes in the remaining $`z`$ use $`1.2(2+6)\cdot4\cdot8000`$, and for weight changes use ten times the absolute bound in (4).
- In the remaining terms use $`2\cdot1.3\cdot8\cdot10^6`$ for changes in products of differences and $`2\cdot1.3(4\cdot10^5+4000)`$ for changes at fixed arguments. Weight changes are bounded by $`10^5`$.

Thus $`|D(r)-D(r')|\le10^8\delta`$. For $`r'=u_{\ast}`$ and $`|r-r'|\le10^{-10}`$ we have $`\delta\le5\cdot10^{-10}`$, so the difference is at most $`0.05`$. For $`D`$ use the continuous interior representative from [earlier density continuity](../../ratio_surf/local/README.en.md).
