# Short-distance margin under four amplitude constraints

**English** · [日本語](short.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

The [main check](verify.py) applies §§2–5 of the [earlier short-distance inequalities](../../ratio_surf/positive/README.en.md) to continuum profiles. Here we explain changes in [refine.py](refine.py) and [extra.py](extra.py). We use the notation of the [inner cut](inner.en.md), with $`\delta=1/L,\ L=1024`$.

## 1. Upper amplitude bounds

Take $`U`$ as the minimum of $`x^{-s}`$ and the following bounds for $`T,Y`$ and each long-distance position $`p`$. With the upper endpoint of $`Z(p)`$ denoted by $`u_p`$, the bound is $`u_p\min(x,p)^{-s}`$. Thus $`k=F^2\le U`$. Set $`m=\max(0.5,u_T)`$. For the two row bounds $`\rho_+\ge\int k,\ M\ge2\int xk`$, on $`(0,T)`$ integrate $`m x^{-s}`$, then on $`[T,1]`$ sum the left endpoint upper bounds of $`U`$ times the cell width or the difference between squared endpoints. The first contributions are $`mT^a/a,\ 2mT^{1+a}/(1+a)`$. Round both upward in units of $`10^{-6}`$.

Let $`w_{\rm old}`$ be the original lower bound before the long-distance correction. From $`Y`$ onward $`w_{\rm old}\le\max(1,Z(Y)x^{-s})`$. Thus the row constant $`\bar c+\gamma\Delta-\Psi`$ is at most $`\bar c+0.32\int_Y^1(U-w_{\rm old})`$. Omitting the $`T`$ constraint, extra.cap takes the positive part of the left endpoint upper bound on $`U`$ minus $`w_{\rm old}`$, multiplies the increment by 1,000 and rounds up to an integer. Even with this reference constant, retain the original decision rule when the minimum upper bound is at most $`\bar c`$.

## 2. Denominator for the solution difference

Take the continuum Laplacian equation $`L_k z=k-\rho`$ with $`z`$ nonincreasing. Summing the adjacent difference estimate over intervals and passing to the limit gives the measure inequality

$$
 -dz(x)\ \ge\ \frac{-dk(x)}{D(x)},\qquad
 D(x)=\int_0^x k+\int_0^{1-x}k .
$$

Indeed, the grid degree from right endpoint sums is at most $`D`$ at the corresponding point. Away from the origin $`D`$ is continuous, and $`k`$ and the grid samples converge uniformly. The $`L^2`$ convergence of nonincreasing grid solutions to a continuous limit implies convergence at every interior point and thus the interval inequality. No atom at the right endpoint is used.

For $`0<x\le t\le1/16`$,

$$
 D(x)\le D_+(t)=\rho_++m t^a/a-t .
$$

On the length $`x`$ removed on the right we used $`k\ge1`$. Since $`m\ge1/2>(1/16)^s`$ the upper bound increases monotonically. Set $`t_j=2^j/L`$, $`0\le j\le6`$, take $`r_j`$ as the downward rounding of $`1/D_+(t_j)`$ and set $`r_7=0`$. Round the denominator upward first and check that $`r_j`$ is nonincreasing.

$$
 K_0\ge\frac1{r_0}\sum_{j=0}^6(r_j-r_{j+1})m t_j^{-s}
 \quad\Longrightarrow\quad
 z(p)-z(q)\ge r_0(k(p)-K_0)_+\qquad (0<p\le\delta,\ q\ge1/16).
$$

Multiply each $`r_j-r_{j+1}`$ by the decrease from $`p`$ to $`t_j`$ and sum. In [the earlier (4)](../../ratio_surf/positive/README.en.md) use these $`r_0,K_0`$. For the $`B`$ term use $`0.49`$ to extract a positive first-cell amplitude remainder from one factor. The baseline amplitude is constant on that cell because $`p=\delta`$ is the first constrained position.

## 3. Short-distance quadratic form

For $`d\le1/16`$ the arithmetic-geometric mean inequality gives

$$
 \begin{aligned}
 G(d,1-d)
 &\le\int_0^{1-d}(t+d/2)(k(t)+k(t+d))dt\\
 &\le M-\int_{1-d}^1(t+d/2)k(t)dt-\int_0^d(t-d/2)k(t)dt\\
 &\le M-d+d^{1+a}/(2a)\le M-3d/4 .
 \end{aligned}
$$

Thus $`W(p,p+d)\le F(d)(M-3d/4)`$. On each distance interval $`(x,y]`$ round $`M-3x/4`$ upward, use $`D_+(y)`$ for the preceding denominator and bound $`k(d)`$ above by $`m x^{-s}`$. A lower bound for $`k(d)`$ is $`w=\ell_1\max(y,\delta)^{-s}`$ with $`\ell_1\le Z(\delta)`$. Take $`c_0\ge1/2`$ as the row coefficient lower bound.

Use only intervals satisfying $`c_0 w-(M-3x/4)\sqrt w>0`$. Set $`b=0.228`$ below. We verify nonnegativity of the remainder at shorter distances. The case $`0<d\le\delta`$ follows directly from $`\ell_1\ge0.3`$ and $`c_0\sqrt{0.3}\delta^{-b}>1.3>2/(2-s)`$, also using $`G\le 2/(2-s)`$. On $`\delta\le d\le1/16`$ the function
$`c_0\sqrt{\ell_1}d^{-b}-M+3d/4`$
is decreasing because $`b c_0\sqrt{\ell_1}d^{-b-1}>0.227\cdot0.5\sqrt{0.3}\cdot16>3/4`$. Thus the suffix comparison is needed only beyond the last interval used. Outside this paragraph $`M`$ includes upward rounding from Section 1.

For $`p<d`$ we have $`z(p)-z(p+d)\ge(k(p)-k(d))/D_+(y)`$. For $`p\ge d`$ the positive part of the right side vanishes. This validates the tangent at $`1/120`$ from §5 cited above. Subtracting $`2^{-24}`$ from the interval length rounds down, reducing only the positive addition. Return to scale $`10^6`$ before accumulation. We check $`w\le25`$, denominators at least 1 and coefficient bounds $`14`$ and $`61`$, so even the accumulated value satisfies $`14\cdot61\cdot10^6\cdot 2^{24}<2^{63}`$. The inner product of $`r_j`$ and $`m t_j^{-s}`$ is at most $`25\cdot10^{12}`$.
