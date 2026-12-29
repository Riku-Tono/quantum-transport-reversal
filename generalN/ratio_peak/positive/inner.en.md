# Amplitude at distance 1/4 and the cut error

**English** · [日本語](inner.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

This supplements the [main proof](README.en.md) and [implementation](inner.py). Work in the continuum limit. Set $`k=F^2,\ s=2b,\ a=1-s,\ r=1-2s,\ \rho=\int k`$, $`Z(x)=x^s k(x)`$. Take $`T=1/4,\ d=1/2,\ Y=17/32`$ and define

$$
 \ell\le Z(T)\le m,\qquad Z(Y)\le u,\qquad m\le u .
$$

The code stores $`\ell,m,u`$ as integers scaled by 1,000. Add $`k(x)\ge\ell\max(x,T)^{-s}`$ and $`k(x)\le m\min(x,T)^{-s}`$ to the bounds on amplitudes and integrals.

**Cut kernel.** For the two cuts $`x,y`$, integrating $`k(q-p)`$ over the rectangle crossing both gives $`M(x,y)`$. In its upper bound reduce the coefficient at distances $`0<q-p<T`$ from $`u`$ to $`m`$. For $`w=\min(x,y), l=\max(x,y)`$ subtract

$$
 (u-m)(J(1)-J(1-w)-J(l)+J(l-w)),\quad
 J(x)=z^a\left(\frac{x}{a}-\frac{z}{1+a}\right),\quad z=\min(x,T).
$$

Here $`J`$ is a second primitive of $`x^{-s}\mathbf1_{x<T}`$. We interpolate the kernel obtained by minimizing over $`x^{-s},m\min(x,T)^{-s},u\min(x,Y)^{-s}`$ and analogous long-distance upper bounds. It is nonincreasing in distance. For fixed $`y`$ the cut integral is convex separately on $`x<y`$ and $`x>y`$, so chords between nodes bound it above. Only when evaluating nodal integrals do we round up to coefficients for each distance band. When recovering the kernel difference later, even beyond $`T`$ we use the minimum capped at $`m T^{-s}`$.

## 1. Integrating the cut error

In the continuum version of the [cut identity](../../ratio_threshold/alternative/README.en.md) let $`t`$ be the second cut and take $`\eta=-dk(t)`$. We have absolute continuity on each closed interval away from the origin and $`0\le\eta\le Z(t)s t^{-1-s}dt`$. The quantity to estimate is

$$
 A(x)=\int_0^1 K_x(t)\eta,\quad
 K_x(t)=w(1-l)-M(x,t)/\rho
 =\int_0^w [C(l-p)+D(p)-l]\,dp,
$$

Here $`w=\min(x,t),l=\max(x,t), C(q)=\int_0^q k/\rho,\ D(p)=1-C(1-p)`$. Interchanging the order of integration across the cut gives this expression. Convergence at the origin follows from $`M=O(w)`$ and $`k\le t^{-s}`$. Below we sharpen only $`x\le d`$.

Sections 1–3 of the [moving-average inequalities](../../ratio_wave/positive/shift.en.md) give $`C(q)\le q^a`$, for $`q\le d`$ we have $`C(q)\le\lambda q^a`$, and for $`w\le d`$ we have $`\int_0^w D\le\beta w^2/2`$. Taking $`A_0`$ to be the integral of the squared cellwise amplitude lower bound, set

$$
 \lambda=\max(0.95,u/(a+s u^{1/s})),\quad
 \beta=\min(1,\max(0.65,10/(9A_0))),\quad
 \mu=\min(\lambda,\max(0.8,m/(a A_0))).
$$

Round each upper bound upward. In addition $`q\le T`$ implies $`C(q)\le\mu q^a`$ by integrating $`k(t)\le m t^{-s}`$.

For $`t\le d`$ bound $`K_x(t)`$ above by

$$
 K^\lambda=w(\lambda l^a-l)-\frac{w^2}{2}(\lambda a l^{-s}-\beta)
            -\frac{\lambda a s}{6} w^3 l^{-1-s}
$$

When $`x,t\le T`$ we may replace $`\lambda`$ by $`\mu`$. This follows by bounding $`(l-p)^a`$ from above to second order. The expression is nonnegative. Dividing by $`w`$ gives a concave function of $`w`$. The case $`w=0`$ is clear, while at $`w=l`$
is at least $`\lambda l^a/(1+a)-(1-\beta/2)l`$. The last step uses the exact power integral as a lower bound. We checked this for $`l\le d`$ using $`\lambda\ge0.95`$ and for $`l\le T`$ using $`\mu\ge0.8`$.

For $`t>d`$ use that $`C(l-p)+D(p)`$ is nonincreasing in $`p`$. Thus $`K_x(t)/x\le t^a-t`$. This function is nonincreasing on $`t\ge Y`$. For any $`z\ge Y`$,

$$
 \int_Y^z\eta=k(Y)-k(z)\le uY^{-s}-\max(1,uz^{-s})
$$

Indeed, using $`k(z)\ge\max(1,Z(Y)z^{-s})`$ makes the right-hand side nondecreasing in $`Z(Y)`$. For the contribution from $`t\ge Y`$, setting $`v=u^{1/s}`$ thus allows

$$
 \tau=u s\left(\frac{v^r-Y^r}r-\frac{v^a-Y^a}a\right)
$$

There are no admissible profiles in the region $`u<Y^s`$.

## 2. Integration by intervals

When $`0<x\le H`$,

$$
 \begin{aligned}
 X_H&=s\left(x^r/a+(H^r-x^r)/r\right),\\
 W_H&=c_0 x^r-(a/4)H^{-2s}x-\frac{a s^2}{6(1+2s)}H^{-1-2s}x^2,\\
 c_0&=\frac a2\left(\frac{s}{2-s}+\frac12\right)
    +\frac{a s^2}6\left(\frac1{3-s}+\frac1{1+2s}\right),\\
 Z_H^0&=x^a/(2-s)-H^{-s}x/2,\qquad
 J_H^\lambda=\lambda(X_H-W_H)+\beta Z_H^0-sH^a/a .
 \end{aligned}
$$

Direct integration gives $`J_H^\lambda=\int_0^H K^\lambda s t^{-1-s}dt/x`$. First use $`Z(t)\le u`$ throughout $`t<Y`$ to obtain the upper bound

$$
 D_0(x)=u\left\{\frac{s^2}{ar}(1-x^r)-s\left(\frac{1-Y^r}{r}-\frac{1-Y^a}{a}\right)
 -(1-\lambda)X_d-\lambda W_d+\beta Z_d^0\right\}+\tau .
$$

The terms depending on $`x`$ agree with (6) of the moving-average argument above, and $`D_0`$ is nonincreasing. For the increment at $`x<\delta=1/1024`$ the same upper bound $`u(s^2/(ar)+6/25)(\delta^r-x^r)`$ applies. The [shift.py](shift.py) check verifies the assumptions on these constants.

Subtract $`(u-m)\int_0^T K^\lambda s t^{-1-s}dt/x`$. If $`x\le T`$ this integral is $`J_T^\lambda`$ and we can also subtract $`m(\lambda-\mu)(X_T-W_T)`$. Even across $`x>T`$, for $`0<e\le\min(x,T)`$ we can bound the integral below by

$$
 \frac{s e^a}a(0.95 x^{-s}-1)
 -\frac{a s e^{2-s}x^{-1-s}}{2(2-s)}
 +\frac{0.65s e^{2-s}}{2(2-s)x}
 -\frac{a s^2 e^{3-s}x^{-2-s}}{6(3-s)}
$$

This uses only the part $`t\le e`$ and replaces $`\lambda`$ by $`1`$ in the negative term.

## 3. Rounding and regions

At node $`j/L`$ use $`L=1024`$ and set $`x_-=(j-1)/L,x_+=(j+1)/L`$. Bound $`D_0`$ from above at $`x_-`$. Bound the deductions below over $`[x_-,x_+]`$. Only for the deduction at $`j=2`$ set the left endpoint to zero, sharing the ratio at $`j=2`$ with the value at $`j=1`$. The constant term in the main proof covers the increment at $`x<\delta`$. The variables early and earlyz bound $`X_T-W_T`$ and $`Z_T^0`$ from below, choosing endpoints by the sign of each power. Omit these bounds when $`x_+>T`$. The variable late gives the last lower bound above with $`e=\min(x_-,T)`$. Multiply the extra deduction using $`\mu`$ by $`(1-j/256)_+^2`$. For $`j\le512`$ multiply the improvement over the previous upper bound by $`1-(j/512)^3`$. Both factors lie between 0 and 1, and the improvements vanish at the boundary nodes.

Integrals and matrices use scale $`10^9`$, $`\lambda,\mu,\beta`$ uses $`10^6`$ and powers generally use $`10^{14}`$. Positive coefficients in the second primitive are at most $`2`$. Subtracting 4 after combining the four terms gives a lower bound including the error from flooring to integers scaled by $`10^9`$. Check that absolute array values remain below $`7\cdot10^9`$. In forming products of multipliers the sum of three terms is at most $`21\cdot10^{15}`$. Multiply by the square of ramp only after removing one scale factor. The remaining products also fit in signed 64-bit integers.
