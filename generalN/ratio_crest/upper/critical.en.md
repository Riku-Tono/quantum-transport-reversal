# Finite-size critical exponents for general couplings approach the limit from above

**English** · [日本語](critical.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

In the notation of the [earlier minima and continuum limit](../../ratio_wave/global.en.md) set $`B=b_\infty,\ r=1-4B>0`$. The quantity $`m_n(b)`$ is, for $`n=N-1`$, the minimum of the normalized coefficient $`H_n`$ over all admissible sequences. This chapter assumes no extremality of a one-breakpoint profile.

## 1. Result

Among all continuum profiles satisfying $`F(1)=1,\ \log F(x)=\int_x^1\alpha(t)dt/t,\ 0\le\alpha\le B`$ let those with $`H[F]=0`$ form $`\mathcal M`$. This nonempty set is compact for locally uniform convergence. Each $`F\in\mathcal M`$ has $`F(x)=c_F x^{-B}`$ at short distances and is constant at long distances. Here $`c_F>0`$ is its short-distance coefficient. Using the function $`Z`$ of the [lattice correction](transfer.en.md), §5, define

$$
 K_F=\frac{I_F}{A_F^2}\,c_F^4 Z(4B),\qquad
 D_F=-\left.\frac{d}{db}H[F^{b/B}]\right|_{b=B}
$$

Here $`D_F`$ is a scalar, distinct from the variation density elsewhere. These functions are positive and continuous on $`\mathcal M`$. For every fixed real $`t`$,

$$
 \boxed{\lim_{n\to\infty}n^r m_n(B+t n^{-r})
       =\min_{F\in\mathcal M}(K_F-tD_F).}
 \tag{1}
$$

In particular, **at $`b=B`$ all sufficiently large finite sizes have strictly positive coefficients for general couplings**. Define the fixed-size threshold by $`B_n=\inf\{b\ge0:m_n(b)\le0\}`$, taking the infimum of the empty set to be $`+\infty`$. Then $`B_n`$ is finite for sufficiently large $`n`$ and

$$
 \boxed{\lim_{n\to\infty} n^r(B_n-B)
             =\min_{F\in\mathcal M}\frac{K_F}{D_F}>0.}
 \tag{2}
$$

Thus $`B_n`$ eventually lies above $`B`$. This gives no monotonicity. Only finitely many sizes could satisfy $`B_n\le B`$, but this argument gives no explicit upper bound on such $`n`$. A [separate amplitude-ratio theorem](cutoff.en.md) proves positivity at $`B`$ for the remaining sizes as well, yielding $`b_{\rm sup}=B`$.

## 2. Signs of sensitivity and exponent variation

Let $`S_F(x)`$ denote sensitivity in log-amplitude direction $`\mathbf1_{y<x}`$ of the functional $`H`$. By the [earlier endpoint bounds](../../ratio_wave/global.en.md), §§2–5, for every $`F\in\mathcal M`$ and $`F_j\in\mathcal A_B`$ satisfying $`F_j\to F`$ and $`x_j\to0+`$,

$$
 \frac{S_{F_j}(x_j)}{\int_0^{x_j} F_j^4}
          \longrightarrow -4\,\frac{I_F}{A_F^2}.
 \tag{3}
$$

The left-endpoint proof of (6) there uses the property $`F(0+)=\infty`$ of the limiting profile. Indeed monotonicity gives $`F_j(x_j)\to\infty`$. Denote the main and adjoint solutions by $`z_j`$ and $`\lambda_j`$. Dividing both equations by row degree gives uniformly for $`0<x\le x_j`$ the limits $`z_j/F_j^2\to1/A_F,\ \lambda_j/F_j^2\to-2I_F/A_F^2`$. The first follows from common $`L^2`$ bounds on distance-kernel rows and solutions. The second also uses convergence of the row integral of $`W_j`$ to $`I_F`$ and the estimate $`e_j=O(F_j)`$. Sensitivity has leading term $`2\int_0^{x_j}F_j^2\lambda_j`$. As in §2 there, the remaining terms are $`\sum_{p=1}^3 O(\int_0^{x_j}F_j^p)`$ and vanish in the ratio.

Compactness of $`\mathcal M`$ and (3) give $`S_F<0`$ for all minimizers on a common interval $`(0,\delta_0)`$. Otherwise choose violating points and a convergent subsequence to contradict (3). Optimality requires $`\alpha=B`$ there, so $`c_F=\delta_0^B F(\delta_0)`$. Hence $`c_F`$ and in turn $`K_F`$ are continuous and positive.

For differentiation in the exponent use the [log-amplitude variation density](../../ratio_surf/middle/approx.en.md) (3), denoted here by $`V_F(x)`$. For all $`b\le0.23`$,

$$
 |V_F(x)|\le C_0\{x^{-0.92}+(1-x)^{-0.92}\},
 \qquad S_F(y)=\int_0^y V_F(x)dx .
$$

By [joint interior continuity](../../ratio_surf/local/README.en.md) and $`\log F(x)\le-B\log x`$, if $`F_j\to F,\ F_j\in\mathcal A_B,\ b_j\to B`$ then

$$
 H[F_j^{b_j/B}]-H[F_j]=(b_j-B)
 \left(\int_0^1 V_F(x)\frac{\log F(x)}B\,dx+o(1)\right).
 \tag{4}
$$

To apply the variation formula for bounded directions, truncate $`\log F_j(x)`$ to $`\log F_j(\max(x,\eta))`$ and integrate along the exponent segment. The truncated profiles remain admissible, so the integrable bound above applies. Taking $`\eta\downarrow0`$ then $`j\to\infty`$ gives (4). Thus $`D_F`$ is continuous and

$$
 D_F=-\int_0^1 S_F(y)\frac{\alpha(y)}B\,\frac{dy}y>0
$$

Indeed first-order optimality requires almost everywhere that $`S_F>0`$ imply $`\alpha=0`$ and $`S_F<0`$ imply $`\alpha=B`$. The latter applies on an open interval near zero.

## 3. Restoring missing decay at short distances

Set $`h=1/n`$ and denote the difference from the right-endpoint lattice sum by

$$
 J_h(G)=\int_0^1\big(G(x)^4-G(h\lceil x/h\rceil)^4\big)dx
$$

Assume $`G_j\to F\in\mathcal M,\ G_j\in\mathcal A_B`$ and $`h_j=1/n_j\to0`$. With $`c=I_F/A_F^2`$ the key inequality is

$$
 \liminf_{j\to\infty} h_j^{-r}\big\{H[G_j]+cJ_{h_j}(G_j)\big\}\ \ge K_F .
 \tag{5}
$$

Reducing the amplitude near zero to reduce the right-sum error increases the continuum functional. We compare both effects together.

Take $`0<\eta<c`$. Choose $`\delta\in(0,\delta_0)`$ sufficiently small. On $`0<x<\delta`$ replace $`G_j`$ by $`G_j(\delta)(\delta/x)^B`$ and call the resulting profile $`P_j`$. For every intermediate profile $`V`$ in linear interpolation of the local exponent from $`G_j`$ to $`P_j`$ and all sufficiently large $`j`$ we can ensure

$$
 S_V(x)\le-4(c-\eta)\int_0^x V^4\qquad(0<x<\delta)
$$

by choosing $`\delta`$ appropriately. Otherwise we could send $`\delta`$ to zero and $`j`$ to infinity, obtaining a sequence violating (3) even though $`V`$ converges locally uniformly to $`F`$. This also covers interpolation only over $`(\epsilon,\delta)`$ to stay away from zero.

In the direction of increasing exponent, $`\int V^4`$ has sensitivity $`4\int_0^x V^4`$. Thus $`H[V]+(c-\eta)\int V^4`$ cannot increase along this interpolation. First work on $`(\epsilon,\delta)`$, then take $`\epsilon\downarrow0`$ using continuity and an integrable majorant to obtain

$$
 H[G_j]\ge H[P_j]+(c-\eta)\int(P_j^4-G_j^4).
$$

Since $`P_j\in\mathcal A_B`$ we have $`H[P_j]\ge0`$. Also $`J_h(G_j)\ge0`$ and $`P_j\ge G_j`$, hence

$$
 H[G_j]+cJ_{h_j}(G_j)
 \ge(c-\eta)\Big(\int(P_j^4-G_j^4)+J_{h_j}(G_j)\Big)
 \ge(c-\eta)J_{h_j}(P_j).
$$

Keeping only the first $`\lfloor n_j\delta\rfloor`$ cells gives

$$
 h_j^{-r}J_{h_j}(P_j)\ge
 (\delta^B G_j(\delta))^4
 \sum_{i=1}^{\lfloor n_j\delta\rfloor}
 \left(\int_{i-1}^i t^{-4B}dt-i^{-4B}\right).
$$

The right side converges to $`c_F^4 Z(4B)`$. Finally take $`\eta\downarrow0`$ to obtain (5).

## 4. Application to the finite minimum

Set $`b_j=B+t h_j^r`$ and $`G_j\in\mathcal A_B,\ G_j\to F\in\mathcal M,\ V_j=G_j^{b_j/B}`$. Both $`G_j`$ and $`V_j`$ are normalized. Monotonicity immediately gives $`J_{h_j}(G_j)=O(h_j^r)`$. Moreover,

$$
 J_{h_j}(V_j)-J_{h_j}(G_j)=o(h_j^r).
$$

Indeed differentiating $`G_j^{4b/B}`$ along the exponent segment gives the expression corresponding to $`4G_j^{4b/B}\log G_j/B`$ for both the function and its right-endpoint samples. They have a common limit $`4F^4\log F/B`$ at every interior point and are bounded in magnitude by $`4x^{-0.92}|\log x|`$. Thus the integral difference is $`o(1)`$.

The [transfer theorem](transfer.en.md) (1) and (4) of this chapter give

$$
 H_{h_j}[V_j]=H[G_j]-tD_F h_j^r+\frac{I_F}{A_F^2}J_{h_j}(G_j)+o(h_j^r).
 \tag{6}
$$

Here $`1/2-b_j>r`$ holds with uniform positive slack and $`A_{V_j},I_{V_j}`$ converge to their limiting values. Fixing $`G_j=F`$, the [transfer theorem](transfer.en.md), §5, gives $`J_{h_j}(F)/h_j^r\to c_F^4 Z(4B)`$. Applying this to every $`F\in\mathcal M`$ proves the upper limit in (1).

Conversely interpolate a lattice minimizer of $`m_{n_j}(b_j)`$ linearly in log–log coordinates and extend constantly on $`x<h_j`$. Call the result $`V_j`$. Then $`G_j=V_j^{B/b_j}`$ belongs to $`\mathcal A_B`$. By the [convergence theorem](../../ratio_wave/global.en.md), §1, every subsequential limit lies in $`\mathcal M`$. Take such a subsequence of a sequence realizing the lower limit and apply (5) to (6) to obtain (1).

Finally $`T_{\ast}=\min_{\mathcal M}K_F/D_F`$ is positive. For $`t<T_{\ast}`$ the right side of (1) is positive and for $`t>T_{\ast}`$ negative. Since $`m_n`$ is nonincreasing, letting $`t`$ approach $`T_{\ast}`$ from both sides gives (2).

**Consequence.** For sufficiently large $`n`$ we have $`B_n`$ above $`B`$, converging to $`B`$ as size tends to infinity. Thus in determining $`b_{\rm sup}=\inf_{n\ge2} B_n`$ even these asymptotics alone leave only finitely many finite sizes competing with $`B`$. Moreover the [all-size comparison](cutoff.en.md) gives strict positivity at $`B`$ for every finite size. Continuity at fixed $`n`$ therefore gives $`B_n>B`$ in every case. Even another continuum minimizer differing in the intermediate region would leave (1) and (2) unchanged.
