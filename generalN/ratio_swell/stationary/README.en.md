# Excluding all bounded nonconstant stationary points

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Together with the [amplitude-dependent extension](window.en.md), the initial pure-power interval of a nonconstant stationary point extends beyond $`1/1600`$ at $`b=b_*`$ and beyond $`1/2400`$ at the true critical exponent for general couplings. When seeking a nonpositive profile at $`b=0.229`$ we may also fix a pure power up to $`1/750`$.

Assume $`0\le b\le 0.23`$, $`F(1)=1`$, $`\log F(x)=\int_x^1\alpha(r)dr/r`$ and $`0\le\alpha\le b`$. With $`S(t)=DH_F[\mathbf1_{x<t}]`$ from the [variation formula](../../ratio_wave/variation/README.en.md), take the first-order stationarity condition to be

$$
 S(t)<0\ \Longrightarrow\ \alpha(t)=b,\qquad
 S(t)>0\ \Longrightarrow\ \alpha(t)=0
$$

almost everywhere. There is no condition on the sign of $`H`$.

**Theorem.** The only bounded stationary point in this exponent range is $`F\equiv1`$. In particular, at $`b=b_*`$, if there is a different nonconstant stationary point away from the candidate, **it must diverge at the origin and start with a pure power**. This holds even for $`H>0`$. Uniqueness among unbounded stationary points remains open.

[Necessary condition at the origin](origin.en.md) · [Terminal variation](terminal.en.md) · [Finite interval check](check.cpp) · [Run log](results.txt)

The [extension to unbounded profiles](moments.en.md) also shows that, with $`u=\sup\{x:F(x)>1\},\ k=\int(F^2-1)`$, the inequalities

$$
 k>0.09u,\qquad \int(F^2-1)^2>\max(u,2.4k),\qquad \int(F^2-4)_+^2>0.35u
$$

are necessary for every nonconstant stationary point.

The [extension of the initial pure-power interval](prefix.en.md) shows that for $`0.2296\le b\le0.230`$ every nonconstant stationary point is a pure power from the origin to beyond $`2^{-12}`$. This length is 16 times the previous one. For $`R=2^{-12}`$ with $`F(R)\ge2`$ the initial segment can also be restored to a pure power without assuming stationarity.

## Proof outline

The constant profile has $`S(t)=4t-2t^2>0`$. Assume henceforth that the profile is nonconstant and put

$$
 u=\sup\{x:F(x)>1\},\qquad M=F(0+),\qquad M_c(u)=2.3+1.35u+0.55u^2
$$

There may be infinitely many flat intervals. We make no pure-power assumption to the left of $`u`$. For a stationary point with $`M<\infty`$ argue as follows.

1. By the [known amplitude theorem](../../ratio_peak/global/amplitude.en.md) we have $`M\le11.5`$. For bounded profiles the sensitivity density $`D=S'`$ extends continuously to the origin. If $`D(0)<0`$ the profile would be a pure power at the origin, contradicting boundedness. The [origin calculation](origin.en.md) shows that $`D(0)\ge0`$ implies $`M<M_c(u)`$.
2. For $`u<1`$, if $`S(u)>0`$ the local exponent would vanish in a left neighborhood as well, contradicting the definition of $`u`$. Yet the [terminal calculation](terminal.en.md) shows that $`M\le M_c(u)`$ implies $`S(u)>u/10`$. This calculation does not use stationarity at the origin either.
3. For $`u=1`$ set $`F_v(x)=F(\min(x/v,1))`$ and let $`v\uparrow1`$. Since $`M<M_c(1)`$ we have $`M<M_c(v)`$ for $`v`$ sufficiently close to 1, so the estimate in step 2 applies. By boundedness and continuity of $`F`$, convergence $`F_v\to F`$ is uniform. Thus the variation formula gives $`S_{F_v}(v)\to S_F(1-)`$. Indeed, the primal and adjoint solutions converge in $`L^2`$ since the inverse on the mean-zero space has norm at most 1, and the kernel and row formulas also give convergence at the endpoints. The endpoint value of the indicator in the variation is always kept at zero. Thus $`S_F(1-)\ge1/10`$, forcing the exponent to vanish at the right end, a contradiction.

In the unbounded case, the [asymptotic formula at the origin](../../ratio_wave/global.en.md) gives an initial pure-power interval. At $`b_*`$ the [interval extension](../../ratio_peak/stationary/extend.en.md) guarantees a pure power to at least $`2^{-16}`$.

## Rechecking

The C++17 program reads no external data. Use IEEE 754 binary64 round-to-nearest arithmetic with reassociation, fast math and multiply-add contraction disabled. With GCC run the following from the repository root.

~~~sh
g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math generalN/ratio_swell/stationary/check.cpp -o stationary
./stationary
~~~

In a Visual C++ x64 development environment one can also run the following.

~~~powershell
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_swell/stationary/check.cpp /Fe:stationary.exe
.\stationary.exe
~~~

**Rounding error.** Type $`I`$ in the code stores lower and upper endpoints. Each result $`x`$ of a basic arithmetic operation is enlarged on both sides by $`10^{-15}|x|+10^{-300}`$. Even allowing for rounding in this enlargement, it covers binary64 error $`2^{-53}`$ and the smallest positive subnormal. Interval products use endpoint pairs and quotients use reciprocals of positive denominators. Grid endpoints have power-of-two denominators, so grid construction and distance additions and subtractions are exact. For a noninteger power $`x^{n/d}`$ the library pow provides only a candidate. Enlarge the candidate by relative width $`10^{-10}`$ and check that the resulting endpoints $`l,h`$ satisfy $`l^d<x^n<h^d`$ using interval arithmetic for integer powers. First transform the base to be at least 1.

Check the final expressions for the [origin](origin.en.md) and [terminal end](terminal.en.md) on closed intervals, bisecting as necessary. In both cases the initial width in $`u`$ is $`1/128`$. The program exits with an error if it cannot verify the sign of the final inequality. This computer-assisted proof relies on existing analytic results and the specified floating-point environment. It has not been formally verified with a proof assistant.
