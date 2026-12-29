# Local comparison with arbitrarily many switches and necessary conditions for a counterexample

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`u_{\ast}`$ be the [one-breakpoint minimizer in the previous volume](../../ratio_wave/variation/convexity.en.md) and put $`b_{\ast}=\beta(u_{\ast})`$. Here $`b_{\ast}`$ is the exact locally minimizing exponent, distinct from the rational number used for the finite counterexample in that volume. The preceding bounds give

$$
 0.6661972915<u_{\ast}<0.6661972920,\qquad
 0.2296348528949905<b_{\ast}<0.229634852894991
$$

We express a general normalized coupling in terms of distance $`x\in(0,1]`$ and a local decay exponent $`\alpha(x)`$ as

$$
 G(x)=\exp\left(\int_x^1 \alpha(r)\frac{dr}{r}\right),\qquad
 0\le\alpha(r)\le b_{\ast}
$$

We take $`\alpha`$ to be measurable. This representation is equivalent to the ratio constraint in the continuum limit. The exponent of $`F_c(x)=\min(x,c)^{-b_{\ast}}/c^{-b_{\ast}}`$ is $`\alpha_c=b_{\ast}\mathbf1_{r<c}`$. In particular, the [continuum functional](../../ratio_wave/variation/README.en.md) satisfies $`H[F_{u_{\ast}}]=0`$.

## 1. Theorem and comparison inequality

There exists $`\epsilon>0`$ such that we can change $`\alpha_{u_{\ast}}`$ **arbitrarily and simultaneously** within the three intervals

$$
 I_0=(0,\epsilon),\qquad I=(u_{\ast}-\epsilon,u_{\ast}+\epsilon),\qquad I_1=(1-\epsilon,1)
$$

and still have $`H[G]>0`$ whenever $`G\ne F_{u_{\ast}}`$. The ratio constraint above is the only restriction on the amplitude and number of switches of the modified exponent. This includes the resulting changes in the scale of the coupling elsewhere. The result extends the [theorem for the two endpoints alone](../../ratio_wave/global.en.md) in §5 of the previous volume to an interval containing the breakpoint itself.

More precisely, put $`a_0=u_{\ast}-\epsilon`$ and

$$
 c=a_0\exp\left(\frac1{b_{\ast}}\int_I\alpha(r)\frac{dr}{r}\right)
 \in\overline I
$$

Then for some common $`\kappa>0`$ we have

$$
\begin{aligned}
 H[G]\ \ge{}&0.13(c-u_{\ast})^2+
 \int_I |r-c|\,|\alpha(r)-\alpha_c(r)|\frac{dr}{r}\\
 &+\kappa\left[\int_{I_0}(b_{\ast}-\alpha(r))\,dr
                 +\int_{I_1}\alpha(r)\frac{dr}{r}\right] .
\end{aligned}
\tag{1}
$$

We prove only the existence of the width $`\epsilon`$. At this stage, changes on the intervals between $`I`$ and the two endpoint neighborhoods remain open, as does worst-case behavior over all finite sizes.

**Proof.** Use the [adjoint formula in the previous volume](../../ratio_wave/variation/README.en.md) for normalized couplings. Here $`S_G(r)=DH_G[\mathbf1_{x<r}]`$ is a directional derivative with respect to log amplitude. For a change $`\delta\alpha`$ of the exponent supported away from the origin,

$$
 \delta H[G]=\int_0^1 S_G(r)\delta\alpha(r)\frac{dr}r .
$$

The new facts proved below are

$$
 \boxed{S'_{F_{u_{\ast}}}(u_{\ast})>1.12}
 \tag{2}
$$

and the joint continuity of $`S'_G(r)`$ in the coupling and the interior point $`r`$.

As $`\epsilon\to0`$, all $`G`$ under the above constraints approach $`F_{u_{\ast}}`$ uniformly from any fixed $`x>0`$ to $`1`$. Indeed, for $`x>\epsilon`$ the difference of log amplitudes is at most $`b_{\ast}\int_{I\cup I_1}dr/r`$. Thus by (2), fixing $`\epsilon`$ sufficiently small gives the following bounds uniformly over all allowed changes.

$$
 S'_G(r)\ge1\ (r\in I),\qquad
 S_G(r)\le-\kappa r\ (r\in I_0),\qquad
 S_G(r)\ge\kappa\ (r\in I_1)
$$

For the last two we used [endpoint stability (6) from the previous volume](../../ratio_wave/global.en.md). If any of the three bounds failed for arbitrarily small $`\epsilon`$, choosing violating points along a sequence with $`\epsilon\to0`$ would contradict joint continuity or the endpoint limits.

Take $`\overline I\subset J=[0.666179,0.666216]`$. Use the [curvature and exponent derivative bounds in the previous volume](../../ratio_wave/variation/convexity.en.md), $`\,\beta''>0.0029,\ -H_b>125`$. Normalizing the estimate for the unnormalized profile using $`c^{-3b_{\ast}}<1.1^3`$ gives

$$
 H[F_c]\ge \frac{125(\beta(c)-b_{\ast})}{1.1^3}
          \ge 0.13(c-u_{\ast})^2 .
$$

Interpolate linearly from $`\alpha_c`$ to $`\alpha`$. All intermediate profiles also differ in exponent only on the three intervals, so the three bounds above apply. In the central interval the definition of $`c`$ gives $`\int_I(\alpha-\alpha_c)\,dr/r=0`$. Thus

$$
 \int_I S_G(\alpha-\alpha_c)\frac{dr}{r}
 =\int_I(S_G(r)-S_G(c))(\alpha-\alpha_c)\frac{dr}{r}
 \ge\int_I |r-c|\,|\alpha-\alpha_c|\frac{dr}{r}.
$$

For the last inequality we used $`\alpha-\alpha_c\le0`$ to the left of $`c`$ and nonnegativity to the right. The same argument applies at $`c\in\partial I`$. The endpoint contributions follow from the signs above. Near the origin first change only the part with $`r\ge1/j`$. After integrating over the interpolation parameter, let $`j\to\infty`$ and use [continuity from the previous volume](../../ratio_wave/global.en.md). This gives (1). If the right side vanishes, then $`c=u_{\ast}`$ and the exponent must agree with $`\alpha_{u_{\ast}}`$ almost everywhere.

**A lower bound in terms of distance from the original one-breakpoint profile.** The first two terms of (1) alone also give

$$
 \boxed{H[G]\ge\frac34
       \left(\int_I|\alpha(r)-\alpha_{u_{\ast}}(r)|\,dr\right)^2}
$$

Indeed, set $`D=\int_I|\alpha-\alpha_c|\,dr`$. The region $`|r-c|\le t`$ can contain at most $`2b_{\ast}t`$ of the mass of the difference. Integration over distance therefore gives

$$
 \int_I |r-c|\,|\alpha-\alpha_c|\frac{dr}{r}
 \ge \int_0^\infty(D-2b_{\ast}t)_+dt=\frac{D^2}{4b_{\ast}}.
$$

Meanwhile the quantity being squared in the box is at most $`D+b_{\ast}|c-u_{\ast}|`$. Weighted Cauchy–Schwarz and $`4b_{\ast}+b_{\ast}^2/0.13<4/3`$ give the claim. Both endpoint terms of (1) may be added unchanged to this bound.

## 2. Interior derivative of the sensitivity

In this section denote a general coupling by $`F`$, allowing $`C=F(1)`$ to differ from $`1`$. As in [§2 of the previous volume](../../ratio_wave/variation/README.en.md), put $`P=F^2,\ A=\int P,\ z_1=z(1)`$ and denote the adjoint solution by $`\lambda`$. Here we write $`I_T`$ for $`\int T`$. For a bounded perturbation $`h`$ of log amplitude,

$$
 DH_F[h]=a_F h(1)+\int_0^1 D_F(r)h(r)\,dr .
$$

Then $`S_F'(r)=D_F(r)/C^3`$. The density $`D_F`$ is continuous on the open interval. If $`F_j\to F`$ locally uniformly, $`1\le F_j/C_j\le x^{-0.23}`$, and $`r_j\to r\in(0,1)`$, then $`D_{F_j}(r_j)\to D_F(r)`$.

**Construction of the density.** We have $`a_F=B-2I_TP(1)/A`$. Apart from the direct variation, the density follows from (2) of the previous volume. With $`\Delta_d z(x)=z(x)-z(x+d)`$ it is

$$
 2P(r)\lambda(r)-\frac{2I_T}A P(r)(z(1-r)-1-z_1)
 -2P(r)\int_0^{1-r}\Delta_r z\,\Delta_r\lambda\,dx .
$$

The direct variation of $`B`$ adds $`C F(r)F(1-r)`$. With $`g=2z-Rz`$ the contribution of $`E`$ is

$$
 \int_0^1 (y-r)F(|y-r|)F(r)F(y)(g(r)-g(y))\,dy
 +rF(r)\int_0^{1-r} F(x)F(x+r)\Delta_r g(x)\,dx
$$

Combine $`T`$ and $`-Q`$. For $`t,d>0,\ t+d<1`$ define

$$
 \begin{aligned}
 K(t,d)&=(2t+d)F(t)F(t+d)F(d),\\
 V(t,d)&=z(1-d)-z_1-
 \int_0^{1-d}(\mathbf1_{t<1-d-x}-\mathbf1_{t<x})(\Delta_d z(x))^2 dx .
 \end{aligned}
$$

The integral of $`KV`$ over the triangle gives the two terms in question. Variation with $`z,z_1`$ fixed multiplies the integrand by $`h(t)+h(d)+h(t+d)`$. Thus we add

$$
 \int_0^{1-r}\{(KV)(r,d)+(KV)(d,r)\}\,dd
 +\int_0^r (KV)(r-d,d)\,dd
$$

to the density.

**Continuity.** We have $`P_j\to P`$ in $`L^2`$. For the distance kernels $`P_j(|x-y|)`$, even the row integral of the absolute difference is $`\le2\|P_j-P\|_1`$. Symmetry and uniform coercivity on the mean-zero subspace give $`z_j\to z`$ in $`L^2`$. The kernels $`W_j`$ are bounded by a common constant times $`|x-y|^{-0.23}`$ and converge uniformly away from the diagonal. Indeed, in the inner integral $`(2t+d)F_j(t+d)`$ is uniformly bounded and $`F_j(t)\lesssim t^{-0.23}`$. Thus the operators for $`W_j`$ also converge in norm. The same reasoning gives convergence of $`T_j,e_j`$ in $`L^2`$, and the adjoint equation gives $`\lambda_j\to\lambda`$ in $`L^2`$. Dividing each equation by the degree of its row gives locally uniform convergence of $`z_j`$ on $`(0,1]`$ and of $`\lambda_j`$ on $`(0,1)`$. Indeed, the kernel rows of each integral operator converge uniformly in the $`L^2`$ norm and the limiting rows are continuous in $`x`$ with respect to $`L^2`$. We can cut off a strip of width $`\delta`$ along the diagonal, since even for $`P_j`$ the integral of the square there is $`O(\delta^{1-4\cdot0.23})`$.

Apply these convergence results to the density formulas above. For differences with varying distance $`d`$ we use continuity of translations of zero-extended $`L^2`$ functions. In the integral of squared differences in $`V`$, convergence in $`L^1`$ and dominated convergence give continuity even when the endpoints of the indicator functions move. When $`r`$ is restricted to a neighborhood of an interior point, $`d`$ stays away from $`1`$, so $`V`$ is uniformly bounded. Each integral of $`KV`$ has endpoint behavior of order $`t^{-0.23}`$ or $`d^{-0.23}`$, and both endpoints can be handled this way when $`t+d=r`$ as well. For the $`E`$ term we use convergence of $`F_j,g_j`$ in $`L^2`$ and boundedness of $`F_j`$ at $`x+r`$. This proves joint continuity of the density. In particular, $`D_F`$ is continuous even when the amplitude derivative jumps at the breakpoint.

## 3. Separating the height derivative from the position derivative

Use the unnormalized $`F(x)=\min(x,u)^{-b}`$. Write $`H(b,u)=H[F]`$ and denote derivatives along $`F\exp(t\mathbf1_{x>u})`$ at $`t=0`$ by the subscript $`t`$. Then

$$
 H_u=-\frac bu H_t,\qquad
 H_{uu}=\frac b{u^2}H_t+\frac bu D_F(u)+\frac{b^2}{u^2}H_{tt}.
 \tag{3}
$$

Indeed, put $`\psi_u=\mathbf1_{x>u}`$. When $`u`$ moves to $`u+h`$, the change in log amplitude divided by $`h`$ is uniformly bounded and converges to $`-(b/u)\psi_u`$ almost everywhere and at $`x=1`$. Substitution gives the first identity. Differentiating $`DH_F[\psi_u]`$ again, the amplitude change contributes $`-(b/u)H_{tt}`$. The remaining term comes from movement of the support of $`\psi_u`$ and equals $`-D_F(u)`$ by joint continuity of the density in §2.

The following argument justifies termwise differentiation in bounded directions. When log amplitude changes by $`h_1 v_1+h_2 v_2`$ with $`v_i`$ uniformly bounded, we can expand $`P`$, the distance-kernel operator, and $`T,e,W`$ through second order using common integrable bounds. The third-order remainders are uniformly bounded in the same norms as in §2. For the inverse on the mean-zero subspace, use a Neumann series. The same expansion applies to the endpoint equation. If $`v_i`$ converge almost everywhere and at the endpoint while remaining uniformly bounded, dominated convergence applies to each coefficient. For example, for the operator associated with $`W`$ it suffices to use the square integral of the kernel and strong convergence of the multiplication term involving the row integral. This argument needs no differentiability in the uniform norm as the indicator function moves.

At $`(b_{\ast},u_{\ast})`$, $`H_u=0`$ gives $`H_t=0`$. The [curvature proof in the previous volume](../../ratio_wave/variation/convexity.en.md) gives $`H_{uu}>0.47`$. Consequently, (3) and the calculation in the next chapter give

$$
 S'_{F_{u_{\ast}}}(u_{\ast})=\frac1{C^3}
 \left(\frac{u_{\ast}}{b_{\ast}}H_{uu}-\frac{b_{\ast}}{u_{\ast}}H_{tt}\right)>1.12,\qquad C=u_{\ast}^{-b_{\ast}}.
$$

The sensitivity $`S`$ on the left is invariant under renormalization.

[Interval proof for the second variation in height](certificate.en.md) · [Computation log](results.txt) · [Independent cross-check](check.py)

## 4. Necessary conditions for a counterexample allowing the entire intermediate region

Here $`b=b_{\ast}`$ and there is no restriction on where the exponent $`\alpha`$ may change. Fix the three intervals of §1 and write the union of the remaining closed intervals as

$$
 M=[\epsilon,u_{\ast}-\epsilon]\cup[u_{\ast}+\epsilon,1-\epsilon],
 \qquad \sigma(r)=\operatorname{sgn}(r-u_{\ast})
$$

Write $`\alpha_{\ast}=\alpha_{u_{\ast}},\ F_{\ast}=F_{u_{\ast}}`$. Define the size $`d_M`$ of the change on $`M`$ and the lower bound $`P`$ from the center and the endpoints by

$$
 \begin{aligned}
 d_M&=\int_M|\alpha-\alpha_{\ast}|\,dr/r,\\
 P&=\tfrac34\left(\int_I|\alpha-\alpha_{\ast}|\,dr\right)^2
   +\kappa\left(\int_{I_0}(b_{\ast}-\alpha)\,dr+\int_{I_1}\alpha\,dr/r\right)
 \end{aligned}
$$

**Necessary size of the change.** There is a finite constant $`C_M>0`$ common to all admissible profiles such that

$$
 \boxed{H[G]\ge P-C_M d_M}
 \tag{4}
$$

Thus $`H[G]<0`$ requires $`d_M>P/C_M`$. Indeed, let $`G_0`$ be the profile obtained by restoring the original exponent $`\alpha_{\ast}`$ on $`M`$ alone. Interpolate the exponent linearly from there to $`G`$ to obtain $`G_t`$. By §1, $`H[G_0]\ge P`$, and

$$
 \frac{d}{dt}H[G_t]=\int_M\sigma(r)S_{G_t}(r)|\alpha-\alpha_{\ast}|\frac{dr}r.
 \tag{5}
$$

We can take $`C_M`$ to be a common upper bound on $`|S|`$ for every admissible profile and $`r\in M`$. This follows from the integrable bound in (3) of the [variation density estimate](../middle/approx.en.md). The same bound and joint continuity in §2 imply that $`S_G(r)=\int_0^r D_G(x)\,dx`$ is jointly continuous in the normalized profile and $`r\in M`$.

**What must happen before negativity occurs.** If the continuum critical exponent satisfies $`b_\infty<b_{\ast}`$, at least one of the following holds.

1. At some point of $`M`$, $`\sigma S_{F_{\ast}}<0`$, and we can obtain $`H<0`$ with **only three breakpoints**.
2. There is a set of positive measure in $`M`$ on which $`S_{F_{\ast}}=0`$.
3. A profile $`G^\circ`$ distinct from $`F_{\ast}`$ satisfies $`H[G^\circ]=0`$, with $`\sigma S_{G^\circ}\le0`$ on a set of positive measure in $`M`$.

Indeed, by the [properties of the continuum minimum in the previous volume](../../ratio_wave/global.en.md) we can choose a profile $`G`$ giving a negative value at $`b_{\ast}`$. By (4), $`d_M>0`$. At $`t_0=\inf\{t\in[0,1]:H[G_t]<0\}`$, continuity gives $`H[G_{t_0}]=0`$. Since there is a sequence approaching from the right with negative values, (5) is nonpositive. Hence $`\sigma S_{G_{t_0}}\le0`$ must hold on a set of positive measure within the part of $`M`$ where the exponent changed. If $`G_{t_0}\ne F_{\ast}`$ we obtain case 3, and equality gives case 1 or 2.

To verify the construction in case 1, reverse the exponent between $`b_{\ast}`$ and $`0`$ only on a short interval near the point with the wrong sign, away from $`u_{\ast}`$. As the interval shrinks to zero, even the intermediate profiles in the linear interpolation of the exponent approach $`F_{\ast}`$ uniformly, so $`\sigma S`$ remains negative on that interval. Integrating (5) gives strict negativity. The two ends of the interval add two breakpoints to the original one. A negative continuum profile can be sampled at a sufficiently large finite size, and negativity persists under a slight decrease of the exponent at that fixed size.

**A sufficient condition to extend the local comparison to all directions.** Suppose we can prove $`\sigma S_{F_{\ast}}>0`$ throughout $`M`$. Compactness gives a minimum $`\eta>0`$. Then for sufficiently small $`d_M`$, regardless of the size of changes outside $`M`$, we obtain $`H[G]>0`$ whenever $`G\ne F_{\ast}`$. For a contradiction, take a sequence of distinct profiles with $`d_M\to0`$ and $`H[G]\le0`$. By (4), $`P\to0`$. Thus $`\int_0^1|\alpha-\alpha_{\ast}|dr\to0`$, and at each fixed $`x>0`$ the difference of log amplitudes is at most $`1/x`$ times this integral. All intermediate profiles $`G_t`$ also approach $`F_{\ast}`$ locally uniformly. Consequently $`\sigma S_{G_t}\ge\eta/2`$ uniformly on $`M`$, and integration of (5) gives $`H[G]\ge P+(\eta/2)d_M>0`$, a contradiction.

The sign on all of $`M`$ assumed in this sufficient condition remained unproved at this stage. That sign alone also cannot rule out a distant second zero. A finite size reaching zero before the continuum limit would require separate treatment.
