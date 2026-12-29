# How far can competitors distant from the one-breakpoint profile be excluded?

**English** · [日本語](exclusion.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

As in [Theorem 1](README.en.md) set $`b=b_*`$, $`u=u_*`$, $`R=2^{-16}`$ and $`a=499/500`$.

$$
 \log G(x)=\int_x^1\alpha_G(r)\frac{dr}{r},\quad 0\le\alpha_G\le b,\qquad
 \alpha_c=b\mathbf1_{r<c},\qquad
 d_c=\int_R^a |\alpha_G-\alpha_c|\frac{dr}r .
$$

Let $`c\in[R,a]`$. The distance satisfies

$$
 d_c=b\log(c/R)-\log G(R)+2\log G(c)-\log G(a)
$$

so it depends only on the amplitudes at three points. Set $`\delta=d_u`$ and $`\tau=\log G(a)`$.

**Theorem 2.** For any admissible profile, if $`\delta\le10^{-4}`$ then

$$
 \boxed{\displaystyle H[G]\ge0.15 e^{3\tau}\delta^2+
  \frac2{1155}(e^{3\tau}-1)+0.31\int_0^R(b-\alpha_G)G^4\,dr .} \tag{1}
$$

In this range $`F_u`$ is the only profile with $`H\le0`$, and $`F_u`$ is the only first-order stationary point. Here a first-order stationary point is a profile satisfying, almost everywhere, $`\alpha_G=b`$ where the sensitivity $`S_G`$ is negative and $`\alpha_G=0`$ where it is positive. For the distance excluding the two ends, the permitted range has expanded from $`6\cdot10^{-6}`$ in the [previous chapter](../../ratio_peak/global/amplitude.en.md) to $`10^{-4}`$.

**Conditions for every breakpoint.** If another profile satisfies $`G\ne F_u,\ H[G]\le0`$, then

$$
 \boxed{\displaystyle d_c\ \ge\ \max\left(0,\ 10^{-4}-b|\log(c/u)|,\ \frac{(c-u)^2}{2300}\right)
 \qquad (R\le c\le a) .} \tag{2}
$$

The inequality is strict for the middle lower bound $`10^{-4}-b|\log(c/u)|`$. In addition to the candidate, there must be at least two distinct nonconstant stationary points, one with $`H\le0`$ and the other with $`H\ge1.5\cdot10^{-9}`$. Whether a global reversal occurs remains open.

## 1. Sensitivity margins for the reference profile

We use the same $`z,\lambda,T,e,W,Z=z-z_1`$ as in the [local comparison in the previous chapter](../../ratio_peak/global/README.en.md). Here $`S_F`$ is the derivative under a uniform change in log amplitude on $`x<r`$, and $`D_F=S'_F`$. Set $`I_0=[0.60,0.75]`$. For the reference profile $`F_u`$ we have

$$
 \begin{aligned}
 S_{F_u}(r)&<-0.11 && (R\le r\le0.60),\\
 S_{F_u}(r)&>0.11 && (0.75\le r\le a),\\
 D_{F_u}(r)&>0.85 && (r\in I_0).
 \end{aligned}
$$

Indeed, the [existing density table](../../ratio_crest/sensitivity/density.csv) gives lower bounds on trial values for the unnormalized profile scaled by $`C=u^{-b}`$, where $`C^3<1.331`$. Set $`j_0=1/8192`$. Within $`[2j_0,1-3j_0]`$, the integral lower bounds from each point to the left and right of $`I_0`$ up to the breakpoint cell exceed $`0.17,0.15`$ respectively. For the sum of whole cells with the two adjacent partial cells, linearity allows us to check endpoint values. The lower bound in the cell containing the breakpoint is positive, so its remainder can be discarded. From $`R`$ to $`2j_0`$ the upper bound in §3 of the [primitive near the origin](../../ratio_crest/sensitivity/README.en.md) is below $`-2.7`$ at both ends. The right endpoint $`a`$ lies within the table. Include the error $`3\cdot10^{-5}`$ and divide by $`C^3`$.

All trial density lower bounds on cells meeting $`I_0`$ are at least $`1.47`$. Take an interval of length $`j=2\cdot10^{-10}`$ with $`r`$ at one end and contained in $`I_0`$. In the local calculations of §§2–3 of the [sensitivity error proof](../../ratio_crest/sensitivity/constants.en.md), $`P(r)<1.3,\ F(r)<1.2`$, the bound $`x^{-0.46}<2`$ for both arguments $`r,1-r`$, and the bound $`<4`$ on their sum all remain valid on the enlarged interval. Use $`Z_0=2\cdot10^{-9},\ E=4\cdot10^{-7},\ Z_1=10^{-8}`$ from that proof. For the integral error divided by $`\sqrt j`$, retain the terms bounded there by $`j`$ without relaxing them to $`\sqrt j`$. The upper bound is

$$
 \begin{aligned}
 &2.6E+1.56(Z_0+Z_1\sqrt j)+10.4(2.1E+3Z_0)\sqrt j\\
 &\quad+3\cdot1.2\{2(4Z_0+2Z_1+68Z_0)+24Z_0\}<2.6\cdot10^{-6}.
 \end{aligned}
$$

The derivative of the log odds is at most $`5.34`$, so the oscillation of the true density is at most $`10^8\cdot5.34j<0.11`$. Thus $`(1.47-2.6\cdot10^{-6}/\sqrt j-0.11)/1.331>0.85`$. [Check of constants and all cells](bounds.py)

## 2. Removing the constant part of the log amplitude

Suppose $`G`$ is a pure power on $`(0,R)`$ and constant on $`(a,1)`$, with $`d_u=\delta\le10^{-4}`$. Interpolate the local exponent linearly from $`F_u`$ to $`G`$ over a time interval of length $`\delta`$. The case $`\delta=0`$ is immediate, so suppose the distance is positive. The log-amplitude velocity $`v`$ has total variation 1 and $`v(1)=0`$. Hence we can write $`v=h+c_0`$ with $`\|h\|_\infty\le1/2,\ |c_0|\le1/2`$. Under a constant shift in log amplitude the solution $`z`$ is invariant, the adjoint solution $`\lambda`$ is homogeneous of degree one in the amplitude scale, and $`H,S,D`$ are homogeneous of degree three. Thus to study the variation of $`S,D`$, differentiate in direction $`h`$ and, at time $`t`$, multiply by $`e^{-3c_0t}`$. This gives the derivatives of the sensitivity $`e^{-3c_0t}S`$ and density $`e^{-3c_0t}D`$ with the constant part removed.

Below, a dot denotes a derivative in direction $`h`$ at the current profile normalized at the terminal endpoint. Write $`P=G^2`$ and $`A=\int P`$, using the same notation for the profiles along the interpolation. Comparing factors with the reference values in [§2 of the previous chapter](../../ratio_peak/global/README.en.md) gives

$$
 1.5<A<1.86,\quad I<1,\quad I/A<0.6,\quad
 \|P\|_2<3.54,\quad
 \|T\|_2,\|e_{\rm abs}\|_2<1.8 .
$$

Here $`e_{\rm abs}`$ takes absolute values inside the integral. Apply the respective factors $`e^{\pm2\delta},e^{\pm3\delta}`$ to $`A[F_u]>1.56`$ and $`I[F_u]\le1.098952/1.09^3`$. Each row of the distance kernel has $`L^2`$ norm at most $`5.1`$ and row sum at most $`2.6`$. As in the previous chapter, assuming $`\|z\|_2\le2.1,\ \|\lambda\|_2\le3.1`$ gives energy norm bounds of $`2.8,8`$ respectively. Differentiation gives

$$
 \begin{aligned}
 \|\dot z\|_L &\le3.54+2.8=6.34,\\
 \|\dot\lambda\|_L
 &\le8+6\cdot1.8+2.6(1.5\cdot2.8+6.34)+3.5\cdot0.6\cdot3.54<54,\\
 |\dot z_1|&\le\{1+1.86+3.54(2.1+6.34)\}/1.5<22.
 \end{aligned}
$$

The factor for a differentiated weight is 1 for two factors and 1.5 for three. The numerator for $`z_1`$ also includes 1 for the derivative of $`P(1)`$. For the variation of the adjoint solution under the original velocity $`v`$, add $`3.1/2`$. Since the initial values are below $`2.01,3.01`$, the assumptions hold to the end.

**Sensitivity.** Set $`k=\mathbf1_{x<r}-1/2`$, so $`S=DH[k]+1.5H`$. We have $`|k|\le1/2`$ and retain the endpoint term $`P(1)k(1)`$ in the [adjoint formula](../../ratio_wave/variation/README.en.md). Use $`A_0=1.5,\ T_0=1.8,\ p=3.54,\ z_0=2.1,\ l=3.1,\ e_0=2.8,\ e_1=8,\ z'=6.34,\ l'=54,\ j=22`$ only as shorthand in the table. The contributions to the bound on $`D^2H[h,k]`$ are as follows.

|Term|Upper bound on magnitude|
|---|---|
|$`B`$|$`A_0^2`$|
|$`T`$|$`A_0[A_0(T_0 z_0+1)+T_0 z'+j]`$|
|$`e`$|$`3A_0T_0(A_0 z_0+z')`$|
|$`W`$|$`1.3A_0(A_0 e_0^2+2e_0z')`$|
|$`2\int Pk\lambda`$|$`p(l+l')`$|
|Product of differences|$`e_0e_1+z'e_1+e_0 l'`$|
|Endpoint and reflection|$`0.6[3.5(1+p z_0+1.86)+p z'+1.86j]`$|

For $`T`$ we used $`|z_1|\le0.86<1`$, and at the endpoint $`|1+z_1|\le1`$. Differentiating the functional directly bounds $`|\dot H|`$ by

$$
 A_0(1+T_0z_0+1+3T_0z_0+1.3e_0^2)
 +4T_0z'+j+2.6e_0z'
$$

Adding $`1.5`$ times this bound to the sum of the table entries gives less than $`1000`$.

**Density.** For $`x=r,1-r,\ r\in I_0`$ we have $`P(x)<2.1,\ |z(x)|\le4.3`$. The last bound follows from $`Z(x)\le0.86/x`$. The rows of the primal and adjoint equations give $`|\dot z(x)|<39,\ |\lambda(x)|<55,\ |\dot\lambda(x)|<590`$. Before dividing by the row sum $`A>1.5`$, the three numerator bounds are respectively

$$
 \begin{aligned}
 &2.1+1.86+2.6\cdot4.3+5.1(2.1+6.34),\\
 &8+0.6\cdot2.1+2.6(2.6\cdot4.3+5.1\cdot2.1)+5.1\cdot3.1,\\
 &12+3.5\cdot2.1\cdot0.6+
 2.6[1.5(2.6\cdot4.3+5.1\cdot2.1)+2.6\cdot39+5.1\cdot6.34]\\
 &\qquad +2.6\cdot55+5.1(3.1+54) .
 \end{aligned}
$$

The upper bound for $`T+2e-\mathcal Re`$ is $`1.3(1.45+2\cdot1.45+1.45)<8`$.

Outside the triangle terms of the [density formula](../../ratio_crest/sensitivity/README.en.md), $`r>1/2`$ ensures that the two supports in $`\Delta_r z`$ do not overlap. For the product of differences we may therefore use $`2\|z\|_2\|\lambda\|_2`$ and the derivative of that product. Since $`P(r)<1.32,\ F(r)<1.15`$, the contribution is bounded by

$$
 \begin{aligned}
 &1.5\cdot1.15\cdot1.45+2\cdot1.32[55+0.6(1+4.3+0.86)+2\cdot2.1\cdot3.1\\
 &\qquad+590+0.6(2.5(1+4.3+0.86)+39+22)+2(6.34\cdot3.1+2.1\cdot54)] .
 \end{aligned}
$$

On the triangle $`R_0`$ is the difference of two integrals of the same function, so the signed weight has magnitude at most 1. From $`\|\Delta_d z\|_2\le\|Z\|_2\le2.5`$ we have $`|R_0|\le6.25,\ |\dot R_0|\le2\cdot2.5\cdot2\cdot6.34<64`$. The product of the two free amplitude factors has $`L^1,L^2`$ norms bounded by $`1.86,3.54`$ respectively. Multiplying by $`z`$ and integrating gives an upper bound of $`8`$ for both fixed and variable arguments. For $`\dot z`$ the bound is $`73`$ for a fixed argument and $`23`$ for a variable argument. The sum of the absolute coefficients is $`2+2\cdot3=8`$, of which at most 3 in each direction come from fixed arguments. Thus the three directions contribute at most

$$
 3\cdot1.15[1.5(8\cdot8+2\cdot1.86(0.86+6.25))
 +3\cdot73+5\cdot23+2\cdot1.86(22+64)]
$$

Summing gives $`|\dot D|<5500`$. Differentiation uses the row formula of [§3 of the previous chapter](../../ratio_peak/global/README.en.md) and $`L^2`$ convergence.

Including $`e^{\pm1.5\delta}`$ in the two derivatives above and transferring the bounds from §1 gives

$$
 \boxed{S_G(r)<-0.009\ (R\le r\le0.60),\quad
 S_G(r)>0.009\ (0.75\le r\le a),\quad D_G(r)>0.29\ (r\in I_0).} \tag{3}
$$

## 3. Comparison and stationary points

First fix the exponents on $`(0,R),(a,1)`$ at $`b,0`$ respectively. Within this class, restoring the exponent outside $`I_0`$ to its candidate value decreases $`H`$ by at least $`0.009d_o`$ by (3), where $`d_o`$ is the distance on this part. The remaining distance is $`d_i=\delta-d_o`$. Replace the exponent on $`I_0`$ by $`\alpha_c`$ while preserving its integral against $`dr/r`$. From $`b|\log(c/u)|\le d_i`$ we obtain $`|c-u|<0.0003`$.

During linear interpolation from $`\alpha_c`$ to the original central exponent, the distance remains at most $`\delta`$. Let $`e`$ be the weighted distance from $`\alpha_c`$ in the central interval. Since the exponent difference integrates to zero, we may subtract the constant $`S(c)`$ from the sensitivity. By the lower bound (3) on its slope, the increase is at least

$$
 \ge0.29\int_{I_0}|r-c|\,|\alpha_G-\alpha_c|\frac{dr}r
 \ge\frac{0.29}{4\cdot0.23/0.60}e^2\ge0.18e^2.
$$

Here we integrated the fact that an interval of radius $`t`$ can contain at most $`2t\cdot0.23/0.60`$. The [central interpolation](README.en.md) gives $`h(c)\ge0.25(c-u)^2`$. From $`d_i\le e+(0.23/0.60)|c-u|`$, Cauchy–Schwarz gives $`0.18e^2+0.25(c-u)^2\ge0.15d_i^2`$. Combining this with $`0.15(\delta^2-d_i^2)\le0.3\delta d_o`$ gives $`H\ge0.15\delta^2`$ for profiles with both ends fixed.

For arbitrary profiles with free ends, [replace the origin side by a pure power](../../ratio_peak/stationary/extend.en.md) and then [make the terminal part constant](../../ratio_peak/stationary/tail.en.md). As in the [three-point test of the previous chapter](../../ratio_peak/global/amplitude.en.md), this yields (1). The three nonnegative terms vanish simultaneously only for $`F_u`$.

A first-order stationary point in the same distance range satisfies $`G(R)\ge (0.666\cdot2^{16})^{0.2296}\exp(-10^{-4})>11.5`$. Thus by the [amplitude theorem](../../ratio_peak/global/amplitude.en.md) the left part is a pure power, and by (1) and the terminal theorem the right part is constant. By (3) the sensitivity has exactly one central zero, so the profile must be $`F_c`$. The [central derivative](README.en.md) vanishes only at $`c=u`$, proving the assertion.

**Unweighted distance.** The condition $`d=\int_0^1|\alpha_G-\alpha_u|dr\le10^{-4}/65536`$ also implies $`\delta\le d/R\le10^{-4}`$. Let $`e_0`$ be the contribution of the two ends to $`d`$. Then $`e_0<0.00047,\ d\le\delta+e_0`$. The last two terms in (1) together are at least $`2e_0/385`$ and $`0.15(2\delta+e_0)<2/385`$, so $`H[G]\ge0.15d^2`$ follows as well.

## 4. Constraints at distant positions and the mountain pass

We show $`|S_G(r)|<92`$ throughout the admissible class. In the variation $`h=\mathbf1_{x<r}`$ the contribution of $`B`$ is at most $`1.86`$. Since $`T`$ is nondecreasing, $`\int TZ\le-Iz_1`$ gives a bound of $`3\cdot1.122\cdot0.86`$. The term $`E`$ is a nonnegative integral involving differences of the monotone solution, hence has bound $`9\|e\|_2\|z\|_2\le9\cdot0.738\cdot2.332`$. For the quadratic term use $`3\cdot1.3\cdot2.332^2`$. Combining the two adjoint terms gives

$$
 2\langle Ph,\lambda\rangle-2\int_\triangle P(d)h(d)\Delta z\Delta\lambda .
$$

By the primal equation, replacing $`h`$ by $`h-1/2`$ leaves this expression unchanged, giving the bound $`(3.54+2.332)\cdot8.04`$. For the remaining endpoint term use $`\int P\mathcal R Z=A-1`$ to obtain the bound $`2I\le2\cdot1.122`$. These bounds sum to less than 92.

Thus $`H`$ differs by at most $`92d_c`$ between a profile with both ends fixed and $`F_c`$. If $`H[G]\le0`$, the endpoint operations in the previous section preserve $`H\le0`$. The [comparison over all positions](README.en.md) therefore gives $`92d_c\ge0.04(c-u)^2`$. For a different profile, (1) gives $`\delta>10^{-4}`$ and the triangle inequality gives $`d_c>10^{-4}-b|\log(c/u)|`$. This proves (2).

Finally, as in the [mountain-pass argument of the previous chapter](../../ratio_peak/global/README.en.md), fix a pure power on $`(0,R)`$. Changing only the origin side of a competitor leaves it distinct from $`F_u`$ and preserves $`H\le0`$. Every continuous path from the candidate to this profile passes through $`\delta=10^{-4}`$. Continuity of the distance follows from the three-point formula and (1) guarantees height $`0.15\cdot10^{-8}`$. Thus the [existence argument by deformation](../../ratio_crest/global.en.md) and the origin theorem require a nonconstant stationary point other than the candidate with $`H\ge1.5\cdot10^{-9}`$. A separate global minimizer with $`H\le0`$ is also necessary for the [same reason as in the previous chapter](../../ratio_peak/global/amplitude.en.md). Both satisfy $`\delta>10^{-4}`$ and diverge at the origin. These necessary conditions still leave open the possibility of distant profiles with multiple switches.
