# A positive lower bound of the same order at every size even at the threshold

**English** · [日本語](rate.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`B=b_\infty=b_{\rm sup}`$, $`r=1-4B`$ and $`n=N-1\ge2`$. By the [amplitude-ratio dichotomy](../upper/cutoff.en.md) and [positivity up to ratio 180](../cap/README.en.md), for every $`f\in\mathcal F_B`$,

$$
 \boxed{H_n=\frac{A_h^2 f(n)c_{n+1}[f]}{2n}>4\cdot10^{-5}\,n^{-r},\quad
 A_h=\frac1n\sum_{j=1}^n(f(j)/f(n))^2.}
$$

In particular $`c_{n+1}[f]>8\cdot10^{-5}(1-2B)^2 n^{4B}/f(n)`$. The order matches the [finite-minimum asymptotics](../upper/critical.en.md). Set $`h=1/n,\ \tau=f(1)/f(n),\ s=2B,\ a=1-s,\ q=1-B,\ \delta=2^{-38}`$ below.

## 1. Uniform sensitivity bounds at short distances

Consider any normalized continuum profile with $`F(1)=1`$ and $`F\in\mathcal A_B`$. Set $`P=F^2`$ and let $`D_F(x)`$ be the [variation density](README.en.md) (2). For $`0<x\le\delta`$,

$$
 \begin{aligned}
 |D_F(x)|&\le8F^4+9F^3+1010F^2+1102F,\\
 F(x)\ge50&\quad\Longrightarrow\quad D_F(x)\le-0.18 F^4 .
 \end{aligned}
 \tag{1}
$$

On the right $`F`$ denotes the amplitude at $`x`$.

**Solution bounds.** The [adjoint equation](../../ratio_wave/variation/README.en.md) and [general profile estimates](../../ratio_wave/global.en.md) give

$$
 1\le A<1.852,\qquad 1/2\le I\le2,\qquad
 \|z\|_2\le\|P\|_2\le1/\sqrt{0.08}<3.54,\qquad
 \|\lambda\|_2\le48 .
$$

For the last bound $`|W|\le F(d)/q`$ gives absolute row sum at most $`2^B/q^2<2`$ and operator norm of $`U_W`$ at most four. Using $`\|T\|_2,\|e\|_2\le2`$ gives $`2+3\cdot2+2\cdot4\cdot4+2\cdot4=48`$.

At $`x`$ and $`1-x`$ the distance-kernel rows have $`L^2`$ norm bounded by $`\sqrt{(1+\delta^{0.08})/0.08}<4`$. The row degree $`m`$ satisfies $`A\le m(x)=m(1-x)\le A+2x^{0.54}<1.86`$. Thus

$$
 z(x)\ge(P(x)-18)/m(x),\qquad
 |z(x)|\le P(x)+16,\quad |z(1-x)|\le18,\quad |z(1)|\le17 .
$$

The [transfer proof](../upper/transfer.en.md), §3, gives $`\mu=\int W(x,y)dy\ge I-20 x^q>0.499`$. Also $`|\mu|\le2`$ and $`|\int W(x,y)z(y)dy|\le1.3\cdot2\cdot4=10.4`$. Nearby $`|T(x)|,|e(1-x)|\le2,\ |e(x)|\le1.3F(x)`$. The adjoint row equation gives

$$
 |m\lambda|\le4P+3F+300 .
$$

For $`F\ge50`$ drop $`-(I/A)P(1-x)`$ to obtain

$$
 m\lambda\le217+2.6F-0.998(P-18)/1.86\le-0.39P.
$$

**Contributions other than the leading term.** The endpoint density in the [adjoint variation formula](../../ratio_wave/variation/README.en.md) (2) has absolute value bounded by $`4P(18+1+17)\le160P`$. The function $`z`$ is nonincreasing and $`z(y)-z(1)\ge0`$. Indeed [lattice monotonicity](../../general_coupling/ratio/README.en.md) and [lattice solution convergence](../upper/transfer.en.md), §2, give a nonincreasing representative. The main equation selects a representative continuous in the interior and at $`1`$. Setting $`\Delta_x z(y)=z(y)-z(y+x)`$ gives

$$
 \|\Delta_x z\|_{L^2(0,1-x)}^2\le\int_0^x (z(y)-z(1))^2dy,\qquad
 \|\Delta_x z\|_2\le 3.54 x^{0.04}+33\sqrt x<1.3 .
$$

For the first formula bound the squared difference of nonnegative values by the difference of squares and integrate. Thus the term with $`\Delta_x z\Delta_x\lambda`$ is at most $`2P\cdot1.3\cdot96\le250P`$.

Use the [three-direction direct variation](../../ratio_surf/middle/approx.en.md) with $`J(d,t)`$. Set $`w=d+t,\ Y=2z-Rz`$, with $`R`$ denoting reflection. The absolute value of $`R_0`$ is at most $`4\|z\|_2^2\le64`$. The main row equations give $`|z(y)|\le P(y)+20`$ everywhere. Thus the part of $`J`$ containing $`2t+d`$ has absolute value at most

$$
 2F(d)F(t)(101+P(1-d))
$$

Indeed $`(2t+d)F(t+d)\le2`$. Integrating at $`d=x`$ or $`w=x`$ gives at most $`2F(x)\cdot1.3\cdot103`$ each. For $`w=x`$ factor out $`F(x)`$ and multiply the remaining bound $`2x\int_0^x F(t)F(x-t)dt\le2x A`$ by $`103`$. For $`t=x`$ the bound is $`2F(x)(1.3\cdot101+6)`$. Together these give at most $`850 F(x)`$.

For the remaining term $`d(Y(t)-Y(w))`$ use $`|Y(x)|\le2P(x)+54`$, $`\|Y\|_2\le12`$ and $`\int F|Y|\le17`$. At $`d=x`$ the contribution is at most $`96x F(x)`$ since $`\|F(t)F(t+x)\|_{L^2(dt)}\le4`$. At $`t=x`$ and $`w=x`$ the bounds are $`F(x)(2.6P(x)+90)`$ and $`x^q F(x)(2.6P(x)+90)`$ respectively, using $`dF(d)\le1,\ dF(d)\le x^q`$ in order. Hence the total contribution of $`J`$ has absolute value at most $`3F^3+1100F`$. The leading direct-variation term satisfies $`F(x)F(1-x)\le2F`$.

Combining with the leading term $`2P\lambda`$ gives the first upper bound. For the second, when $`F\ge50`$ use

$$
 \frac{D_F}{F^4}\le-\frac{2\cdot0.39}{1.86}
          +\frac{410}{50^2}+\frac3{50}+\frac{1102}{50^3}<-0.18
$$

This yields the stated estimate.

## 2. Two short-distance cases

If $`F(\delta)\le50`$ flatten the amplitude from zero to $`\delta`$ at $`F(\delta)`$, calling the profile $`F_0`$. The [amplitude-ratio theorem](../../ratio_wave/cap/README.en.md) and the sampling limit give $`H[F_0]\ge1/1000`$. Interpolate exponents linearly and apply the first estimate of (1) to get

$$
 |H[F]-H[F_0]|
 \le\delta\left(\frac{2\cdot50^4}{0.08}
        +\frac{3\cdot50^3}{0.31}+\frac{505\cdot50^2}{0.54}
        +\frac{1102\cdot50}{0.77}\right)<0.0006 .
 \tag{2}
$$

Indeed, denoting the intermediate amplitude by $`V`$, integrating the log-amplitude increment times $`V^k`$ over the interpolation parameter gives $`(F^k-F_0^k)/k`$. Use $`F(x)\le50(\delta/x)^B`$. For an unbounded direction near zero, as in the [asymptotic theorem](../upper/critical.en.md), §3, vary the local exponent away from zero first and then take the limit.

If $`F(\delta)>50`$ instead set on $`x<\delta`$ the amplitude $`P_{\ast}(x)=F(\delta)(\delta/x)^B`$ and elsewhere $`P_{\ast}=F`$. Here $`P_{\ast}`$ denotes an amplitude. We have $`H[P_{\ast}]\ge0`$ and throughout interpolation the amplitude on $`x\le\delta`$ exceeds $`50`$. Thus the second estimate of (1) gives

$$
 H[F]\ge0.045\int_0^\delta(P_{\ast}^4-F^4).
 \tag{3}
$$

## 3. Adding the discrete margin

For $`\tau\le180`$ we have $`H_n>10^{-3}`$ at every size. For $`\tau>180`$ follow the [power-extension theorem](../upper/cutoff.en.md), interpolating $`F(jh)=f(j)/f(n)`$ linearly in log–log coordinates and on $`0<x<h`$ taking $`F(x)=\tau(h/x)^B`$. By (3) there,

$$
 H_n>H[F]+7962h\tau^2,\qquad
 H_n>H[F]+0.245h\tau^4
$$

Indeed $`0.145\cdot9-30000/180^2-24/180>0.245`$.

If $`h\ge\delta`$ the first estimate gives $`H_n>7962\delta\cdot180^2>0.0009`$. If $`F(\delta)\le50`$ then (2) yields $`H_n>0.0004`$. Henceforth assume $`h<\delta,\ F(\delta)>50`$. Integrating the right side of (3) over the first cell alone gives

$$
 H_n>\frac{0.045}r h(P_{\ast}(h)^4-\tau^4)+0.245h\tau^4
       \ge0.245hP_{\ast}(h)^4
       \gt 0.245\cdot50^4\delta^{0.92}h^r>4\cdot10^{-5}h^r .
$$

Here we used $`B>0.226,\ r<0.1,\ P_{\ast}(h)\ge\tau`$. This proves the result.

[Rational check of constants](rate.py) · [Check log](rate.txt)

~~~sh
python -B generalN/ratio_crest/sensitivity/rate.py
~~~
