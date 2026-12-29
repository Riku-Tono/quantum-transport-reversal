# Bracketing the zero at each breakpoint to lower the upper bound

**English** · [日本語](narrow.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

Set $`u_0=0.6661973,\ u_1=2/3,\ b_0=0.229634852896`$. Let $`b(u)`$ denote the nearby solution of the [continuum equation](upper/README.en.md), $`H(b,u)=0`$. All terminating decimals below are exact rationals.

$$
 \boxed{\begin{aligned}
  0.22963485289487 &< b(u_0)<0.2296348528951,\\
  0.229634853628 &< b(u_1)<0.229634853650 .
 \end{aligned}}
$$

**Separation holds throughout an interval even at finite size.** Fix $`m=2^{1500}`$ and set $`f_{u,b}(j)=\min(j,um)^{-b}`$.

$$
 \boxed{
 0.2296348528951\le b\le 0.229634853628
 \quad\Longrightarrow\quad
 c_{m+1}[f_{u_0,b}]<0<c_{m+1}[f_{u_1,b}].}
 \tag{1}
$$

Strict negativity at the left endpoint and continuity at fixed $`m`$ imply $`b_{\rm sup}<0.2296348528951`$. Both root enclosures concern the continuum quantity at the specified breakpoint. Neither provides the same lower bound for $`b_{\rm sup}`$ over general couplings.

## 1. Bounding the derivative in the exponent by a secant

The [present interval calculation](upper/results.txt) and [previous calculation](../ratio_next/verification.txt) give

$$
 \begin{aligned}
 -1.452\cdot10^{-10} &< H(b_0,u_0)<-1.407\cdot10^{-10},\\
  1.05433\cdot10^{-7} &< H(b_0,u_1)<1.05438\cdot10^{-7},\\
 -2.102\cdot10^{-5} &< H(b_*,u_1)<-2.0589\cdot10^{-5},\qquad b_*=0.229635 .
 \end{aligned}
$$

Both calculations use $`F(x)=\min(x,u)^{-b}`$ and compare $`H`$ before normalization by $`F(1)`$. The last two lines place the negative of the secant slope strictly between $`140.67`$ and $`143.61`$. By the mean value theorem, $`-H_b(\xi,u_1)`$ lies in the same range for some $`\xi\in(b_0,b_*)`$.

The [derivative bounds](variation/branch.en.md) give $`|H_{bb}|<1400000,\ |H_{bu}|<24000`$.
For $`b_0-2\cdot10^{-12}\le b\le b_*`$ we have $`|b-\xi|<1.5\cdot10^{-7}`$ and $`u_1-u_0<0.00047`$. The change along $`b`$ is less than $`0.21`$, and the further change along $`u`$ is less than $`11.28`$. Thus

$$
 140<-H_b(b,u_1)<144,\qquad
 129<-H_b(b,u_0)<155.2 .
 \tag{2}
$$

## 2. Finite examples and the derivative sign

In this exponent range, $`1500(1/2-2b)>61`$. The coupling envelope and monotonicity are the same as in the [finite-lattice transfer](upper/README.en.md), §4. At either breakpoint

$$
 |H_m-H|\le427704\cdot 2^{-1500(1/2-2b)}
             <427704/2^{61}<1.86\cdot10^{-13}.
$$

At $`u_0`$, moving left from $`b_0`$ by $`1.13\cdot10^{-12}`$ gives a strict lower bound for $`H_m`$ of

$$
 -1.452\cdot10^{-10}+129\cdot1.13\cdot10^{-12}-1.86\cdot10^{-13}>3.8\cdot10^{-13}
$$

Moving left by $`9\cdot10^{-13}`$ gives

$$
 H_m<-1.407\cdot10^{-10}+155.2\cdot9\cdot10^{-13}+1.86\cdot10^{-13}
       <-8\cdot10^{-13}.
$$

At $`u_1`$, moving right from $`b_0`$ by $`7.32\cdot10^{-10}`$ and $`7.54\cdot10^{-10}`$ similarly gives

$$
 \begin{aligned}
 H_m(0.229634853628,u_1)&>1.05433\cdot10^{-7}-144\cdot7.32\cdot10^{-10}-1.86\cdot10^{-13}>0,\\
 H_m(0.229634853650,u_1)&<1.05438\cdot10^{-7}-140\cdot7.54\cdot10^{-10}+1.86\cdot10^{-13}<0 .
 \end{aligned}
$$

These inequalities include the errors in the unfavorable direction, so the continuum quantity $`H`$ has the same signs. Equation (2) gives uniqueness of each nearby continuum root and hence the two intervals stated above. The decrease of $`H`$ and the uniform lattice error then give (1) throughout the interval. This argument requires no monotonicity of $`H_m`$.

Finally, the [breakpoint derivative check](variation/verification.txt) gives
$`4.4955\cdot10^{-4}<H_u(b_0,u_1)<4.4961\cdot10^{-4}`$.
At the root exponent, widen both endpoints by $`24000\cdot7.54\cdot10^{-10}`$. By (2) and implicit differentiation,

$$
 \boxed{2.99\cdot10^{-6}< b'(2/3)=-H_u/H_b <3.35\cdot10^{-6}.}
$$

This small positive slope shows that moving slightly left of the two-thirds point lowers the critical exponent.

The [final rational check](narrow.py) verifies outward rounding including the ball radii displayed in the logs. The derivative estimates and the quadrature proof remain separate inputs. See the [output](narrow.txt).

~~~sh
python -B generalN/ratio_break/narrow.py
~~~
