# Interval proof for the first derivative with respect to the breakpoint

**English** · [日本語](certificate.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

At the three points defined in the [main text](README.en.md) with $`b=b_0=0.229634852896`$, determine the first derivative including continuum residuals and quadrature errors.

## 1. Running the checks

Use Python and python-flint. From the repository root run

~~~sh
python -B generalN/ratio_break/variation/verify.py a
python -B generalN/ratio_break/variation/verify.py b
python -B generalN/ratio_break/variation/verify.py c
~~~

Arguments a, b and c correspond respectively to $`u=0.66619,\,0.66620,\,2/3`$. These commands compute the [triangle partition and trial functions](kernel.py), [finite-sum enclosures](shape.py) and [errors and signs](verify.py). To recompute errors from [sums for a](sums_a.txt), [sums for b](sums_b.txt) and [sums for c](sums_c.txt), append `--saved` after the argument. See the [run output](verification.txt). [Candidate generation](trial.py) uses NumPy. Only the integer tables enter the decision.

## 2. Differentiated equations and residuals

Set $`s=2b,\ a=1-s,\ q=1-b,\ d=|x-y|,\ P=F^2,\ k=P(d)`$ and $`\rho=-\dot A/A`$. For $`z,\dot z`$ take trial functions $`v,w`$, respectively, and define

$$
 V=Lv-P+A,\qquad D=Lw+\dot L v-\dot P+\dot A .
$$

Take $`\|V\|_2\le\epsilon,\ \|D\|_2\le\eta`$. Subtract constants to center both trial functions. Since $`\|v-z\|_L\le\epsilon`$ and $`0\le\dot L\le2L`$, the equation $`L(w-\dot z)=D-\dot L(v-z)`$ gives $`\|w-\dot z\|_L\le g=\eta+2\epsilon`$. The endpoint error bounds $`e_1,g_1`$ satisfy

$$
 e_1=\frac{|V(1)|+\sqrt{M_4}\epsilon}{A},\qquad
 g_1=\frac{|D(1)|+\sqrt{M_4}(g+2\epsilon)+\dot A e_1}{A}.
$$

The quantities $`Z=\sqrt{M_4-A^2},\ Z_t=2C^2\sqrt{1-u}+2Z`$ bound the energy norms of $`z,\dot z`$. Denote the derivative of $`H`$ evaluated with $`v,w`$ by $`H_t[v,w]`$. Then

$$
 |\dot H-H_t[v,w]|\le\frac{C^3}{q}
 \left\{\frac{g_1+3e_1}{q}+\frac{4(g+3\epsilon)}{\sqrt a}
 +3\epsilon(2Z+\epsilon)+2[g(Z+\epsilon)+Z_t\epsilon]\right\}.
 \tag{1}
$$

Differentiating each weight in the [basic residual estimate](../../general_coupling/extremal/README.en.md), §3, costs a factor of at most three. The last term comes from $`Q(w,v)-Q(\dot z,z)=Q(w-\dot z,v)+Q(\dot z,v-z)`$.

## 3. Integration and trial functions

For the definitions of $`G,W,T,I,J`$ and the antiderivative for $`G`$ use the [earlier integral representation](../../ratio_next/upper/README.en.md), §2. For any $`d`$, when $`p+d>u`$,

$$
 \dot G(d,p)=G(d,p)-\frac{[u(u-d)_+]^q}{q}
      +\mathbf 1_{p>u}\,C^2\{p(p+d)-u(u+d)\}.
$$

When $`p+d\le u`$, $`\dot G=0`$. Indeed we count each of the two factors $`F`$ in the integral whose argument exceeds $`u`$, starting with the larger argument. For $`\dot W,\dot T,\dot J`$ differentiate the outer factor as well.

Writing $`U_R(v)(x)=\int R(x,y)(v(x)-v(y))\,dy`$, evaluate the total derivative of the quadratic form using

$$
 \int [2w\,U_W(v)+v\,U_{\dot W}(v)]
$$

Symmetry of the kernel allows both instances of $`U`$ to use the same $`v`$. For the internal linear term differentiate the product $`\int FJ(2v-v(1-x))`$.

On each interval $`[0,1-u],[1-u,u],[u,1]`$ use a local coordinate $`\tau\in[0,1]`$ increasing from left to right. Take trial functions of the form

$$
 p(\tau)+\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
 [\tau^\lambda p_\lambda(\tau)+(1-\tau)^\lambda r_\lambda(1-\tau)]
$$

On the first interval alone add to $`v`$ the term $`x^{-s}/A`$ and to $`w`$ the term $`\rho x^{-s}/A`$. The two tables in [a](a.json), [b](b.json) and [c](c.json) represent $`v,w`$ in order, with one row per interval. Each row contains ten coefficients of $`p`$, then four groups each for $`p_\lambda`$ and $`r_\lambda`$ with four coefficients per group, all in ascending degree and scaled by $`10^{15}`$. Absolute coefficient sums per row are below 11. For $`v(1),w(1)`$ use left limits.

For $`y`$ take the local coordinate $`\tau+(1-\tau)l`$ or $`\tau(1-l)`$, with $`l\in(0,1)`$. Under this subdivision neither $`x=y`$ nor $`d=u`$ crosses a region's interior for any pair. The code uses the first region and simultaneous reflection of the whole domain to obtain the second. Reflection reverses the signs of $`W,\dot W`$ and $`y-x`$. On the three intervals $`\dot m(x)=\int\dot k(x,y)dy`$ takes the respective forms $`\dot A(1-\tau),0,\dot A\tau`$.

## 4. Quadrature error

Following the [previous infinite trapezoidal rule proof](../../ratio_next/upper/README.en.md), §4, use local coordinate $`\sigma(z)=e^z/(1+e^z)`$. The outer step is $`0.165`$ with indices $`-640,\ldots,640`$, the inner step $`0.28`$ with indices $`-265,\ldots,265`$. Denote the absolute integral on the boundary lines $`|\Im z|=2.4`$ by $`M`$. Given the bound $`B\min(\tau,1-\tau)^{-\gamma}`$ before transformation on the real axis, the error for step $`h`$ and maximum index $`n`$ is bounded by

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+\frac{4B e^{-(1-\gamma)nh}}{1-\gamma}.
$$

We use the bounds below. For inner rows other than $`J,\dot J`$ multiply separately by $`x^{-s}`$.

| Integral | $`M`$ | $`B`$ | $`\gamma`$ | Error bound |
|---|---:|---:|---:|---:|
| Each inner row | $`10^{11}`$ | $`10^4`$ | $`s`$ | $`2\cdot10^{-12}`$ |
| Outer $`V^2,D^2`$ | $`10^{18}`$ | $`10^{16}`$ | 0 | $`10^{-20}`$ |
| Outer $`H_t[v,w]`$ after correction | $`10^{18}`$ | $`10^5`$ | $`3b`$ | $`10^{-8}`$ |
| Outer $`\dot I+2\rho I`$ | $`10^{18}`$ | $`10^5`$ | $`b`$ | $`10^{-20}`$ |

### 4.1. Strip estimates

Complexify only one variable. On right sides below $`x,y,d`$ denote the corresponding real-axis values. Every base raised to a real power is a nonnegative linear combination of a local coordinate and its complement. Omit identically zero contributions. As before the modulus ratio for a base lies between $`1/3`$ and three, and that for $`\sigma'`$ is at most nine. Thus

$$
 |F(x)|\le2x^{-b},\quad |k|\le2d^{-s},\quad
 |v(x)|,\ |w(x)|\le220000 x^{-s}.
$$

The final estimate follows from $`11\cdot3^9+2<220000`$. As before $`|G|\le40`$, and §3 gives $`|\dot G|\le80`$. Hence $`|W|\le160d^{-b},\ |\dot W|\le500d^{-b}`$ and $`|T|\le80(1-x)^{-b},\ |\dot T|\le240(1-x)^{-b}`$.

Use $`\int d^{-s}\le4,\ \int d^{-s}y^{-s}\le19,\ \int d^{-b}y^{-s}\le8`$. Including a factor of up to three for the inner width relative to the real axis, before applying the factor nine for $`\sigma'`$ we have

$$
\begin{aligned}
 \int |k v|,\ \int |k w+\dot k v|
   &\le3\cdot 2\cdot3\cdot220000\cdot19<8\cdot10^7,\\
 |J|,\ |\dot J|&\le 3\cdot2\cdot3\cdot 2^2/q<100,\\
 |U_W(v)|,\ |U_{\dot W}(v)|&\le3\cdot500\cdot220000(4+8)x^{-s}
       <4\cdot10^9x^{-s}.
\end{aligned}
$$

These bounds on sums of absolute integrals over regions give the inner boundary constants. The first row includes the endpoint $`x=1`$.

For the outer residuals write $`m=\int k`$. Then $`|m|\le24,\ |\dot m|\le3`$. On the first interval

$$
 m-A=x^a/a-C^2x,\qquad \dot m-\dot A=-2C^2 x .
$$

In $`V`$ the singular term has multiplier $`m-A`$, and in $`D`$ the multiplier is $`\rho(m-A)+(\dot m-\dot A)`$. Both products are bounded since $`a>s`$. Use $`|m-A|\le11x^a`$ and, on the other intervals, $`x>0.33`$ to obtain $`|V|,|D|\le10^8`$. The differentiated quadratic term is at most $`3\cdot220000\cdot4\cdot10^9 x^{-2s}`$ and $`\int x^{-2s}<13`$. The correction and each remaining term have absolute integral at most $`10^{11}`$. For example the linear term uses $`\int x^{-s}(1-x)^{-s}\le13`$. Even with the factor nine the outer table constants suffice. The exponent $`2s<1`$ bounds the integrand throughout the strip, giving exponential decay after including the transformation derivative.

### 4.2. Real-axis tails and singular correction

On the real axis $`|v|,|w|\le12x^{-s},\ |W|\le2d^{-b},\ |\dot W|\le6d^{-b}`$. In each inner region let the width be $`\Delta`$ and set $`\mu=\min(l,1-l)`$. Then $`y,d\ge\Delta\mu`$ and $`\max(y,d)\ge x/2`$, so $`\Delta d^{-s}y^{-s}\le3 x^{-s}\mu^{-s}`$. Even summing over six regions the integral of $`k w+\dot k v`$ including the pre-transformation width is at most $`6\cdot2\cdot36\cdot3\, x^{-s}\mu^{-s}`$, and the corresponding bound for $`U_{\dot W}(v)`$ is $`6\cdot6\cdot12\cdot4\,x^{-s}\mu^{-s}`$. For the integrand of $`\dot J`$ use $`4y^{-s}`$.

Set $`M_R(x)=\int R(x,y)dy`$. Then $`M_W(0)=I,\ M_{\dot W}(0)=\dot I`$. The distance integral in the previous §4.3 over $`d`$ and the same estimate multiplied by at most three yield

$$
 |M_W(x)-I|\le20x^q,\qquad |M_{\dot W}(x)-\dot I|\le60x^q .
$$

The second estimate also needs only the difference in integration ranges and two short endpoint intervals. For fixed $`d`$ the difference $`G(d,p)-G(d,p')`$ remains the same oriented integral, and differentiation increases its absolute bound by at most a factor of two. Thus from $`2w\,U_W(v)+v\,U_{\dot W}(v)`$ subtract

$$
 (\dot I+2\rho I)x^{-2s}/A^2
$$

before outer integration and restore the exact integral $`(\dot I+2\rho I)/[(1-2s)A^2]`$. Indeed,

$$
 |v^2-x^{-2s}/A^2|,\ |vw-\rho x^{-2s}/A^2|\le150x^{-s}
$$

Here $`|M_W|,|M_{\dot W}|`$ are bounded by $`6,18`$ respectively, and $`\int|W v(y)|,\int|\dot W v(y)|`$ by $`192,576`$. The corrected quadratic term satisfies

$$
 [2(150\cdot6+20+12\cdot192)+150\cdot18+60+12\cdot576]x^{-s}.
$$

This bounds its absolute value. The other terms sum to at most $`2000\min(x,1-x)^{-3b}`$. Since the interval widths exceed $`0.33`$, the tabulated $`10^5`$ suffices. For the integral of $`\dot I+2\rho I`$ use $`|\dot T+2\rho T|\le10(1-x)^{-b}`$.

### 4.3. Combining errors

Write $`S`$ for the positive outer quadrature sum. Right-endpoint exponential sums as in the earlier §4.4 give

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]\le (2/0.33)^{2s}
       (0.165+1+1/(1-2s))<100.
$$

Let $`\delta=2\cdot10^{-12}`$ be the inner error coefficient. For each of $`V,D`$ denote the inner approximation by $`\widehat V`$ or its analogue. Then

$$
 \|V\|_2\le\sqrt{(\sqrt{S[\widehat V^2]}+10\delta)^2+10^{-20}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta .
$$

For $`H_t[v,w]`$ the inner substitutions introduce errors at most $`36\cdot100\delta`$ in the quadratic term and $`1.1\cdot3\cdot36\cdot100\delta`$ in the linear term. The reflected product uses $`x^{-b}(1-x)^{-s}\le(x^{-2s}+(1-x)^{-2s})/2`$. The correction coefficient contributes error at most $`113\cdot10^{-20}`$. Including the outer $`10^{-8}`$ gives less than $`5\cdot10^{-8}`$. Add this error and the radius from (1), then multiply by $`-b/u`$ to determine the sign of $`H_u`$.
