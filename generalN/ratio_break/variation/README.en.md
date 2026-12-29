# Why is the breakpoint close to $`2/3`$?

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

A worse profile here means one whose coefficient can become negative at a smaller exponent. First consider the zeros of the continuum quantity $`H`$. Comparing values of $`H`$ itself requires care because constant rescaling of the coupling changes them.

$$
 F(x)=\min(x,u)^{-b},\quad C=u^{-b},\quad b_0=0.229634852896.
$$

**Local result.** The choice $`u=2/3`$ fails to minimize the critical exponent for $`H=0`$. Moving the breakpoint slightly left lowers this exponent. Each interval below contains at least one strict local minimum.

| Quantity | Range containing a locally minimizing $`u`$ |
|---|---|
| At fixed $`b=b_0`$, the value $`H(b_0,u)`$ | $`(0.66619,\ 0.66620)`$ |
| For $`H(b(u),u)=0`$, the local solution $`b(u)`$ | $`(0.666179,\ 0.666216)`$ |

This analysis leaves open whether these minimizers coincide, whether either is unique or globally minimizing over the one-breakpoint family, and optimality over all admissible couplings. Together with the [finite-size separation of signs](../upper/README.en.md) it shows that fixing the breakpoint at exactly $`2/3`$ misses negative examples. The derivative and critical branch here concern the continuum limit.

## 1. Which contributions balance?

In the notation of the [original definition](../../general_coupling/extremal/README.en.md),

$$
 H=B+\ell_T(z)+\ell_E(z)-Q(z,z),\qquad
 Lz=P-A,\quad P=F^2,\quad A=\int_0^1 P,\quad\int_0^1z=0 .
$$

The term $`B`$ is independent of $`z`$. The terms $`\ell_T,\ell_E`$ are linear in endpoint and internal differences respectively, and $`Q`$ is the quadratic form with weight $`W`$. The endpoint equation determines $`z(1)`$.

Fix the breakpoint $`u`$ and multiply the height on the right $`x>u`$ alone by $`e^t`$. A dot denotes differentiation at $`t=0`$ in this auxiliary variation. Continuity of $`F`$ at the breakpoint gives the derivative for breakpoint motion,

$$
 \boxed{\partial_u H=-\frac b u\dot H},\qquad
 \dot H=\dot B+\partial_t[\ell_T(z)]+\partial_t[\ell_E(z)]-\partial_t[Q(z,z)].
$$

Indeed $`\partial_u\log F=-(b/u)\mathbf 1_{\{x>u\}}`$ almost everywhere. The two values of $`F`$ agree at the moving boundary, leaving no concentrated boundary term. Difference quotients are uniformly bounded for nearby $`u`$, allowing differentiation of $`P`$ and $`L`$ in $`L^2`$ and operator norm respectively. For the latter use the kernel row-integral bound. On the mean-zero subspace the operator $`L`$ satisfies $`L\ge I`$. The solution obeys

$$
 L\dot z=\dot P-\dot A-\dot Lz,\qquad
 \dot P=2P\mathbf 1_{\{x>u\}},\quad
 \dot A=2 C^2(1-u).
$$

Differentiate the endpoint equation as well. In $`H`$ differentiate each triple product of $`F`$ by multiplying by the number of arguments exceeding $`u`$. Integrable majorants remain available after differentiation. This gives the total derivative including the change in the solution.

At $`u=2/3`$ the contributions are approximately as follows. The rigorous check uses unrounded sums.

| Contribution from varying the right-hand height | Value of $`\partial_t`$ |
|---|---:|
| $`B`$ | $`+1.5954`$ |
| $`\ell_T(z)`$ | $`-1.0653`$ |
| $`\ell_E(z)`$ | $`-0.5561`$ |
| $`-Q(z,z)`$ | $`+0.0247`$ |
| Total | About $`-0.001305`$ |

Raising the plateau causes a decrease from the two linear terms slightly larger than the increase from $`B`$ and the quadratic form. Moving left makes the difference vanish and then reverse. Equal thirds simplify the integration partition but no identity forces a balance there.

The [enclosures and proof for the derivative](certificate.en.md) give

$$
\begin{aligned}
 -7.022\cdot10^{-6}&< H_u(b_0,0.66619)<-6.974\cdot10^{-6},\\
  2.575\cdot10^{-6}&< H_u(b_0,0.66620)< 2.623\cdot10^{-6},\\
  4.4955\cdot10^{-4}&< H_u(b_0,2/3)<4.4961\cdot10^{-4}.
\end{aligned}
$$

Neither endpoint of the closed interval bounded by the first two points can minimize the function. It attains a minimum in the interior. Analyticity below makes this local minimum strict.

## 2. Minimizing the critical exponent itself

The [derivative bounds](branch.en.md) show that for $`0.666179\le u\le0.666216`$ there is in the range $`|b-b_0|\le0.00004`$ exactly one solution of $`H=0`$, denoted by $`b(u)`$. Since $`H_b<0`$, the signs from the [counterexample check](../upper/README.en.md) give

$$
 b(0.666179)>b_0,\qquad b(0.6661973)<b_0,\qquad b(0.666216)>b_0
$$

Hence there is a local minimum inside. At $`u=2/3`$ the root lies in $`b_0<b(2/3)<0.22963486`$, and

$$
 b'(2/3)=-H_u/H_b>0.
$$

The last claim includes the error in transferring the estimate for $`H_u`$ to the root exponent.

**Analyticity.** For $`u>1/2`$ partition at $`0,1-u,u,1`$ and parametrize each of the three intervals by a fixed variable in $`[0,1]`$. The distance crosses $`u`$ only for the first and last intervals paired together, along the line where both local coordinates coincide. The branches of $`G`$ are fixed similarly. Thus in a small complex neighborhood of $`b,u`$ each positive length undergoes a uniformly small relative change from its positive real value. Indeed the widths $`1-u,2u-1`$ enter distances and the positive part of $`u-d`$ as linear combinations with nonnegative coefficients. Outside null sets such as the diagonal we can choose powers holomorphically.

Near $`b<1/4`$ use a slightly larger real exponent $`b_*<1/4`$ to bound kernel row integrals, squared row integrals and the integral of the square of $`P`$ uniformly. In these fixed coordinates $`L`$ is analytic as a bounded operator and $`P`$ as an $`L^2`$ function. Include interval widths in the integration weights. Adding the mean projection onto constants to $`L`$ yields an invertible operator whose inverse is analytic by a local Neumann series. The same estimates apply to the endpoint equation and the integrals in $`H`$. Thus $`H`$ is real analytic, as is its root branch where $`H_b<0`$. Nonconstancy on each interval makes points matching a local minimum isolated nearby.

## 3. Conditions for general admissible couplings

After normalization set $`\alpha(x)=-d\log F/d\log x`$. Then

$$
 F(1)=1,\qquad \log F(x)=\int_x^1\alpha(r)\frac{dr}{r},\qquad 0\le\alpha\le b .
$$

Since $`H`$ is homogeneous of degree three under rescaling of $`F`$, use $`\mathcal H=H/F(1)^3`$ here. Write the derivative along $`F\mapsto F e^{th}`$ as $`D\mathcal H[h]`$. Then

$$
 S_F(r)=D\mathcal H[\mathbf 1_{x<r}],\qquad
 \delta\mathcal H=\int_0^1 S_F(r)\delta\alpha(r)\frac{dr}{r}.
$$

For bounded variations supported away from $`0`$ this follows by replacing $`\mathbf 1_{\{x>u\}}`$ in §1 by $`h`$ and exchanging the integrals after differentiation. The solution operator on the right is bounded and linear, hence commutes with integration. For $`0<r<1`$ the function $`S_F`$ is continuous. Thus a necessary condition for a local minimum is, almost everywhere,

$$
 \alpha=b\ \Longrightarrow\ S_F\le0,\qquad
 0<\alpha<b\ \Longrightarrow\ S_F=0,\qquad
 \alpha=0\ \Longrightarrow\ S_F\ge0 .
$$

For instance where $`\alpha=b`$ one may lower the local exponent. If $`S_F>0`$ there, decreasing that exponent lowers $`\mathcal H`$. For the one-breakpoint family the switch occurs at $`r=u`$ and $`S_F(u)=(3H-\dot H)/C^3`$. In particular an optimal switch on $`H=0`$ requires $`\dot H=0`$.

Even if one switch achieves balance, the necessary conditions at other $`r`$ and the possibility of a worse profile require separate investigation. This variation alone leaves the exact value of $`b_{\rm sup}`$ undetermined.
