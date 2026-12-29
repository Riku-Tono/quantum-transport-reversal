# Two amplitude values exclude stationary profiles other than the single-breakpoint candidate

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Fix the [single-breakpoint critical exponent](../upper/README.en.md) $`b=b_{\ast}`$ and location $`u=u_{\ast}`$. Let $`R=2^{-16}`$ and $`\varepsilon=6\cdot10^{-6}`$. Normalize the endpoint to $`1`$ and write $`F_{\ast}=(u/\min(x,u))^b`$, $`\alpha_{\ast}(r)=b\mathbf1_{r<u}`$. Denote the local exponent of an admissible profile $`G`$ by $`\alpha`$. We compare profiles using the distance

$$
 d(G)=\int_R^1|\alpha-\alpha_{\ast}|\frac{dr}r
     = b\log(u/R)-\log G(R)+2\log G(u).
$$

Equality holds because the exponent difference can have only one sign on each side. Thus two amplitude values suffice.

**Theorem.** If $`d(G)\le\varepsilon`$, then regardless of the number of interior switches,

$$
 \boxed{\displaystyle H[G]\ge0.06\,d(G)^2+
       \frac17\int_0^R(b-\alpha(r))G(r)^4dr .} \tag{1}
$$

The right side vanishes only for $`G=F_{\ast}`$. Furthermore, if $`G`$ is a first-order stationary point with a pure power law on $`(0,R)`$, the only solution in this range is $`F_{\ast}`$. We prove exclusion by value and by first-order conditions separately. The [amplitude test in the next chapter](amplitude.en.md) removes the pure power assumption at the origin and allows testing on an interval excluding both ends.

**Global consequence.** Suppose an admissible profile distinct from $`F_{\ast}`$ ties or beats it. Applying the [replacement at the origin](../stationary/extend.en.md) to impose a pure power on the initial $`R`$ still gives a distinct profile with $`H\le0`$. It must satisfy $`d>\varepsilon`$. In the space with a pure power fixed on the initial $`R`$, every continuous path from the candidate to this profile crosses $`d=\varepsilon`$. Continuity of $`d`$ follows from the two-point formula. By §3 of the [earlier deformation argument for the mountain pass](../../ratio_crest/global.en.md) and the [stationarity condition at the origin](../stationary/extend.en.md), there exists another nonconstant stationary point $`V`$ satisfying

$$
 \boxed{\alpha_V=b\ \text{a.e. on }(0,R),\qquad
 d(V)>\varepsilon,\qquad H[V]\ge 2.16\cdot10^{-12}.} \tag{2}
$$

A stationary point at positive height alone implies neither a better value nor a tie. At this stage we have yet to exclude the entire range $`d>\varepsilon`$.

The [checker](check.py) verifies all 8,187 cells of the previous density table and the constants of this chapter using rational arithmetic. The table uses the [previous interval arithmetic](../../ratio_crest/sensitivity/mesh.en.md).

## 1. Sensitivity of nearby profiles

Use the notation of the [basic variation formula](../../ratio_wave/variation/README.en.md) and [density formula (2)](../../ratio_crest/sensitivity/README.en.md). Here $`S_G(r)`$ is the derivative for a uniform change in log amplitude on $`x<r`$, and $`D_G=S_G'`$. Set $`J=[0.65,0.68]`$. Initially assume $`\|\log(G/F_{\ast})\|_\infty\le\varepsilon`$. We prove the following estimates.

$$
 \begin{aligned}
 S_G(r)&<-0.003 &&(R\le r\le0.65),\\
 S_G(r)&>0.003 &&(0.68\le r<1),\\
 D_G(r)&>0.7 &&(r\in J).
 \end{aligned} \tag{3}
$$

**Reference profile.** The [previous table](../../ratio_crest/sensitivity/density.csv) gives trial density lower bounds for the profile multiplied by $`C=u^{-b}`$. We have $`C^3<1.331`$. Set $`h=1/8192`$. Starting in $`[2h,1-3h]`$ outside $`J`$, the trial density integral to the breakpoint exceeds $`0.029`$ even excluding the cell containing the breakpoint. Every cell overlapping $`J`$ has density lower bound above $`2`$. By §2 of the [previous error constants](../../ratio_crest/sensitivity/constants.en.md), the integral error is below $`3\cdot10^{-5}`$. From $`R`$ to $`2h`$, the left endpoint estimate in [the preceding §3](../../ratio_crest/sensitivity/README.en.md) gives a negative margin of at least $`0.1`$. From $`1-3h`$ rightward the remaining margin equals the endpoint value $`0.44`$ there minus the [right endpoint integral bound](../../ratio_crest/sensitivity/results.txt) $`0.393`$.

At each point of $`J`$ choose a one-sided interval inside $`J`$ of length $`j=4\cdot10^{-10}`$. The trial value differs from the true mean density by at most $`10^{-5}/\sqrt{j}=0.5`$. By §3 of the same error estimates, the log-odds derivative is below $`5`$, bounding the oscillation of the true density within the interval by $`5\cdot10^8 j=0.2`$. Thus $`D_{F_{\ast}}\ge(2-0.5-0.2)/1.331`$.

**Perturbation.** Interpolate log amplitudes linearly and rescale time so that the velocity has uniform norm at most 1 and vanishes at the endpoint. This takes at most $`\varepsilon`$. Dots denote derivatives in this variable. Combining the next two estimates gives (3).

$$
 |\dot S_G(r)|<3000\quad(0<r<1),\qquad
 |\dot D_G(r)|<32000\quad(r\in J). \tag{4}
$$

## 2. A uniform sensitivity estimate using energy

Let $`P=G^2,\ A=\int P`$ and $`\|f\|_E^2=\langle f,L f\rangle`$. Here $`L`$ is the Laplacian with distance kernel $`P`$, satisfying $`\|f\|_2\le\|f\|_E`$ on the mean-zero subspace. Derivatives of products of $`P`$ and $`G`$ are bounded by the respective degrees of the factors times the products. For $`T,E,W`$ with three positive factors use three times the bound. For $`W`$ cancel the common part of the two primitives with opposite signs before taking absolute values. Two simultaneous directional derivatives cost a factor of nine.

Throughout the interpolation,

$$
 1.5<A<1.86,\quad 0<I<1,\quad I/A<0.6,\quad
 \|P\|_2<3.54,\quad \|T\|_2,\ \|e_{\rm abs}\|_2<1.8 .
$$

From $`A[F_{\ast}]=1+2bu/(1-2b)>1.56`$ we obtain $`A>1.5`$. For $`I`$ and the ratio $`I/A`$ divide the [previous reference values](../../ratio_crest/sensitivity/constants.en.md) by $`C^3,C`$ respectively and apply the relative changes $`e^{\pm3\varepsilon},e^{\pm5\varepsilon}`$. The quantity $`e_{\rm abs}`$ takes absolute values inside the integral for $`e`$. Since $`G\le x^{-b}`$ we have $`|T|\le1.3G(1-x)`$, $`e_{\rm abs}\le1.3G(x)`$ and $`|W|\le1.3P(|x-y|)`$. The kernel $`P`$ has row sums at most $`2.6`$ and each row has $`L^2`$ norm bounded by $`\sqrt{2}\cdot3.54<5.1`$. The bound $`-1<1-A\le z_1\le0`$ follows from [monotonicity and endpoint values of the primal solution](../stationary/README.en.md).

Assume initially $`\|z\|_2\le2.1,\|\lambda\|_2\le3.1`$. At the starting point the norms are below $`2.01,3.01`$ by the preceding chapter. The primal equation and row sums give $`\|z\|_E\le\sqrt{2.1\cdot3.54}<2.8,\ \|\lambda\|_E\le\sqrt{5.2}\cdot3.1<8`$. Differentiate both primal and adjoint equations and bound the right sides on the mean-zero energy unit ball to get

$$
 \begin{aligned}
 \|\dot z\|_E&\le2(3.54+2.8)<13,\\
 \|\dot\lambda\|_E&\le2\cdot8+12\cdot1.8
       +2\cdot1.3(3\cdot2.8+13)+7\cdot0.6\cdot3.54<110,\\
 |\dot z_1|&\le(2\cdot3.54\cdot2.1+3.54\cdot13+2\cdot1.86)/1.5<44 .
 \end{aligned}
$$

We used $`|\langle a,\dot L f\rangle|\le2\|a\|_E\|f\|_E`$ and, for $`U_W`$ and its derivative, $`1.3,3\cdot1.3`$. The logarithmic derivative of $`I/A`$ is bounded by 5. The last estimate differentiates $`A(1+z_1)=1+\langle RP,z\rangle`$, where $`R`$ denotes reflection. Since $`13\varepsilon<0.09,\ 110\varepsilon<0.09`$, there can be no first failure of the assumed bounds.

Insert $`h=\mathbf1_{x<r}`$ into the basic variation formula and differentiate. The contributions to the upper bound for $`|\dot S|`$ follow. The endpoint stays fixed for $`B`$. In the other direct variations the sum of $`h`$ from the three factors is at most 3. For products of differences use $`0\le h\le1`$ and Cauchy–Schwarz in the energy norm.

|Term|Upper bound|
|---|---|
|$`B`$|$`4`$|
|$`T`$|$`3[3(1.8\cdot2.1+1)+1.8\cdot13+44]`$|
|$`e`$|$`9\cdot1.8(3\cdot2.1+13)`$|
|$`W`$|$`3\cdot1.3(3\cdot2.8^2+2\cdot2.8\cdot13)`$|
|$`2\int Ph\lambda`$|$`2\cdot3.54(2\cdot3.1+110)`$|
|Product of differences|$`2(2\cdot2.8\cdot8+13\cdot8+2.8\cdot110)`$|
|Integral from the endpoint|$`1.2[7(3.54\cdot2.1+1.86)+3.54\cdot13+1.86\cdot44]`$|

The sum is $`2905.3256`$.

## 3. Transferring the central density pointwise

For $`x=r,1-r,\ r\in J`$ we have $`P(x)<2,\ G(x)<1.4`$. Dividing the primal and adjoint equations by the row sum there gives, respectively,

$$
 |z(x)|<9,\quad |\dot z(x)|<100,\quad
 |\lambda(x)|<80,\quad |\dot\lambda(x)|<1500 .
$$

Here are the corresponding numerator bounds. The denominator is at least $`A>1.5`$. For $`\int P(|x-y|)f(y)dy`$ we used $`5.1\|f\|_2`$, and for the row sum $`2.6`$.

$$
 \begin{aligned}
 &2+5.1\cdot2.1,\\
 &4+2\cdot1.86+2\cdot2.6\cdot9+5.1(2\cdot2.1+13),\\
 &8+2\cdot0.6+2\cdot1.3(9\cdot2.6+5.1\cdot2.1)+5.1\cdot3.1,\\
 &24+14\cdot0.6+2\cdot1.3[127\cdot2.6+5.1(3\cdot2.1+13)]
       +160\cdot2.6+5.1(2\cdot3.1+110).
 \end{aligned}
$$

In the triangular integral for the density, $`R(d,t)`$ is a difference of two nonnegative integrals and hence bounded in magnitude by $`4\cdot2.1^2<18`$. Its derivative over both terms is bounded by $`16\cdot2.1\cdot13<437`$. The fixed factor of the three is below $`1.4`$. The product of the other two has $`L^1,L^2`$ norms at most $`2,4`$. Integrating against $`z`$ allows the bound $`18`$ even for fixed arguments, and against $`\dot z`$ the bound $`200`$. Thus the derivatives of the contributions in the three directions are bounded by

$$
 3\cdot1.4[3(8\cdot18+4\cdot19)+8\cdot200+4(44+437)] .
$$

The other terms give

$$
 4+4[2(80+10\cdot0.6+4\cdot2.1\cdot3.1)
   +1500+0.6(50+100+44)+4(13\cdot3.1+2.1\cdot110)] .
$$

The sum is $`29279.52`$. For bounded logarithmic directions one may differentiate the equations in $`L^2`$, obtaining pointwise values from the same row identities. The same product estimates control difference quotients under the integral. In particular the variable arguments of $`z,\lambda`$ are translations or reflections with slope $`\pm1`$ for each fixed $`r`$. Thus $`L^2`$ convergence and the integral estimates above justify differentiation. This proves (4).

## 4. Order of restoring the exponent

First restore the pure power on $`(0,R)`$ using the [strengthened theorem at the origin](../stationary/extend.en.md) to obtain the integral term of (1). Thereafter $`d\le\varepsilon`$ implies $`\|\log(G/F_{\ast})\|_\infty\le\varepsilon`$, so (3) applies.

Undo the changes on $`[R,1]\setminus J`$ and denote the distance there by $`d_o`$. Linear exponent interpolation decreases the distance, and (3) decreases $`H`$ by at least $`0.003d_o`$. The profile differing only on $`J`$ has distance $`d_i=d-d_o`$. Choose the unique $`c\in J`$ satisfying $`\int_J(\alpha-\alpha_c)\,dr/r=0`$, where $`\alpha_c=b\mathbf1_{r<c}`$. Since $`b|\log(c/u)|\le d_i`$ we have $`|c-u|<0.00002`$. The [breakpoint curvature estimate](../upper/curve.en.md) thus gives $`H[F_c]\ge0.01(c-u)^2`$.

On $`J`$ all profiles along the linear interpolation from $`\alpha_c`$ to the target still satisfy $`d\le\varepsilon`$. Setting $`e=\int_J|\alpha-\alpha_c|dr/r`$, we may subtract the constant $`S(c)`$ from each profile's sensitivity, so (3) gives

$$
 H[G_{\rm mid}]-H[F_c]\ge0.7\int_J|r-c|\,|\alpha-\alpha_c|\frac{dr}r
 \ge \frac{0.7}{4b/0.65}e^2>0.49 e^2
$$

The last inequality is strict only when $`e>0`$. We integrated the observation that the central mass density is at most $`b/0.65`$, so a radius $`t`$ contains at most $`2tb/0.65`$. By $`d_i\le e+(0.23/0.65)|c-u|`$ and Cauchy–Schwarz we have $`0.49e^2+0.01(c-u)^2\ge0.06d_i^2`$. Also $`0.06(d^2-d_i^2)\le0.12\varepsilon d_o`$, proving (1).

For a first-order stationary point (3) forces agreement with the candidate outside $`J`$. Within $`J`$ the sensitivity increases strictly and has exactly one zero. Thus the profile itself equals $`F_c`$. In the stated range only $`c=u`$ permits stationarity under breakpoint motion.
