# A one-breakpoint counterexample at $`b=0.229635`$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## 1. Result and reproduction

$$
 b=229635/10^6,\qquad u=2/3,\qquad m=2^{850},\qquad
 \boxed{\displaystyle f(j)=\min(j,um)^{-b},\qquad c_{m+1}[f]<0.}
$$

This positive, nonincreasing sequence satisfies $`f(1)=1`$ and is log-convex, hence convex. Indeed, $`\log f(x)=\max(-b\log x,-b\log(um))`$. Also $`j^b f(j)`$ is nondecreasing, so $`(j/(j+1))^b\le f(j+1)/f(j)\le1`$. For fixed $`m`$, the first $`m`$ terms of $`f`$ and the coefficient $`c_{m+1}`$ depend continuously on $`b`$. For the latter, the finite Laplacian is nonsingular on the mean-zero subspace. Thus a slightly smaller exponent also admits a counterexample, giving $`b_{\rm sup}<0.229635`$.

We chose $`2/3`$ close to the decimal $`0.666`$ from the [earlier numerical search](../../ratio_threshold/upper/plateau.csv). This aligns the breakpoints of different integrals with a grid in thirds. The coupling itself requires neither the high-degree polynomials of the [earlier construction](../../ratio_threshold/upper/README.en.md) nor numerical coefficients. Only the trial solution of the integral equation uses numerical coefficients.

Run the following at the repository root with Python and python-flint 0.9.0.

~~~sh
python -B generalN/ratio_next/upper/certify.py
~~~

[Verification](certify.py) · [Integer data for the integrals and trial solution](profile.py) · [Execution record](results.txt) · [Optional NumPy code to generate candidates](choose.py)

## 2. Continuum formulas

**Scope.** The analysis and error bounds of §§2–4 apply throughout $`0.22963\le b\le0.22964`$ when each row of coefficients in §3 has absolute sum at most 7. The coarse bounds $`a>0.5407,\ 1-2s>0.0814,\ q>0.7703,\ 1-3b>0.311`$ suffice below. The numerical tail bounds in §4 remain valid even at the largest exponent $`b=0.22964`$. To certify the values and signs of the finite sums in §5 we must compute them at each specified exponent.

Set $`s=2b,\ a=1-s,\ q=1-b,\ C=u^{-b}`$, $`F(x)=\min(x,u)^{-b}`$, $`k(x,y)=F(|x-y|)^2`$ and $`A=\int_0^1 F^2,\ M_4=\int_0^1 F^4`$. From $`\int F^j=C^j(u/(1-jb)+1-u)`$ we have $`1<C<1.1,\ 1<A<2,\ M_4<20`$. With $`Lz=\int_0^1 k(x,y)(z(x)-z(y))\,dy`$, let $`z`$ be the mean-zero solution of $`Lz=F^2-A`$. Since $`k\ge1`$, we have $`L\ge I`$ on the mean-zero subspace. The equation at $`x=1`$ defines the endpoint value $`z(1)`$.

Take $`d=|y-x|,\ p+d\le1`$. We can integrate $`G(d,p)=\int_0^p(2r+d)F(r)F(r+d)\,dr`$ by splitting at $`r=u-d,u`$. With $`P_d=C b (u-d)_+^{2-b}/[q(2-b)]`$,

$$
 G(d,p)=
 \begin{cases}
  (p(p+d))^q/q & p+d\le u,\\
  P_d+C p^q(2p/(2-b)+d/q) & p\le u<p+d,\\
  P_d+C^2(p(p+d)+bu^2/(2-b)+bud/q)&u<p.
 \end{cases}
$$

We use §§2–3 of the [definitions and residual bounds in the first chapter](../../general_coupling/extremal/README.en.md). The kernel $`W`$ below is symmetric.

$$
\begin{aligned}
 W(x,y)&=F(d)\{G(d,1-\max(x,y))-G(d,\min(x,y))\},\\
 T(x)&=F(1-x)G(1-x,x),\qquad I=\int_0^1 T(x)\,dx,\\
 J(x)&=\int_0^1 (y-x)F(d)F(y)\,dy,\\
 Z(x)&=\int_0^1 k(x,y)v(y)\,dy,\qquad
 U(x)=\int_0^1 W(x,y)(v(x)-v(y))\,dy,\\
 D(x)&=m(x)v(x)-Z(x)-F(x)^2+A,\qquad
 m(x)=\int_0^1 k(x,y)\,dy,\\
 H[v]&=\int_0^1\left[\frac{C}{2} F(x)F(1-x)+T(x)(v(x)-v(1))\right]\,dx\\
 &\quad +\int_0^1\left[F(x)J(x)(2v(x)-v(1-x))-v(x)U(x)\right]\,dx .
\end{aligned}
$$

We symmetrized the first term by $`x\leftrightarrow1-x`$. Interchanging the two triangles of the square gives the expressions for $`J,U`$. For $`H=H[z]`$ and $`\epsilon\ge\|D\|_2`$,

$$
 |H-H[v]|\le
 \frac{C^3}{q}\left[
 \frac{|D(1)|+\sqrt{M_4}\epsilon}{Aq}
 +\frac{4\epsilon}{\sqrt a}+
 \epsilon(2\sqrt{M_4-A^2}+\epsilon)\right].
 \tag{1}
$$

Indeed, $`F(x)\le Cx^{-b}`$ implies $`|W|\le(C^3/q)d^{-b}\le (C^3/q)k`$, $`|T|\le(C^3/q)(1-x)^{-b}`$ and $`|F(x)J(x)|\le(C^3/q)x^{-b}`$. Adding a constant to $`v`$ leaves the expression unchanged. The $`L^2`$ and energy norms of the error after centering are both at most $`\epsilon`$. For the endpoint error use the equation at $`x=1`$. This bound also covers a trial function $`v`$ discontinuous at interior partition points.

## 3. Trial solution and integration regions

For $`i=0,1,2`$ put $`x=(i+t)/3,\ 0<t<1`$. The trial solution is

$$
 v(x)=\mathbf1_{\{i=0\}}\frac{x^{-s}}{A}+p_i(t)
 +\sum_{\lambda\in\{a,2a-1,3a-1\}}
 \left\{t^\lambda p_{i,\lambda}(t)
 +(1-t)^\lambda r_{i,\lambda}(1-t)\right\}.
$$

The polynomial $`p_i`$ has degree six and the others have degree at most two. Divide each row of the [integer table data](profile.py) by $`10^{12}`$. The first seven entries give $`p_i`$, followed by three triples for $`p_{i,\lambda}`$ and three for $`r_{i,\lambda}`$, each in ascending powers. Each row has absolute sum below 7. Define $`v(1)`$ by the left limit. [Candidate generation](choose.py) uses least squares at sample points. Its accuracy is not assumed.

Fix the outer variable $`t`$. For the inner integration take $`j=0,1,2,\ 0<l<1`$ and put

$$
 y=(j+t')/3,\qquad t'=t+(1-t)l\quad\text{or}\quad t'=t(1-l)
$$

The inner widths $`\ell=|dy/dl|`$ are $`(1-t)/3,t/3`$ respectively. All the lines $`x=y,\ d=u,\ x=u,\ y=u`$ and their reflected break lines fall on region boundaries. Within each region choose branches of $`G,F`$ using real comparisons before analytic continuation.

The code uses the first region and simultaneous reflection $`(x,y)\mapsto(1-x,1-y)`$. Combining results at $`t`$ and $`1-t`$ covers both regions. Both $`W`$ and $`y-x`$ change sign under reflection. The endpoint $`D(1)`$ requires only the three intervals $`y=(j+l)/3`$.

## 4. Infinite trapezoidal rule and truncation

Use $`t=\sigma(z)=e^z/(1+e^z)`$ and, for the inner variable, $`l=\sigma(w)`$ to transform $`(0,1)`$ to the real line. Include the derivative factor $`\sigma'(z)=t(1-t)`$ in the integral. Suppose the function is holomorphic in the strip $`|\Im z|\le d_0=2.4`$, decays exponentially and uniformly at both ends, and has absolute integral at most $`M`$ on each boundary line. The infinite trapezoidal rule with spacing $`h`$ has error bounded by

$$
 \operatorname{Trap}(M,h)=2M/(\exp(2\pi d_0/h)-1).
$$

Indeed, periodize the function on the real axis with period $`h`$. The Fourier coefficient at index $`k`$ is $`h^{-1}`$ times a real-line integral. Shift the contour down or up according to the sign of $`k`$ to bound the coefficient by $`Mh^{-1}e^{-2\pi d_0 |k|/h}`$. The series converges absolutely. Summing the nonzero frequencies at the origin gives the claim.

If the original integrand on the real interval has absolute value at most $`B\min(t,1-t)^{-\gamma}`$, the error from removing both tails $`|k|h>L`$, for $`L`$ an integer multiple of the spacing, is bounded by

$$
 \operatorname{Tail}(B,\gamma,L)
 =4B\,e^{-(1-\gamma)L}/(1-\gamma),\qquad 0\le\gamma<1
$$

This follows from $`\sigma'\le e^{-|z|}`$, $`\min(t,1-t)\ge e^{-|z|}/2`$ and the right-endpoint sum for the exponential. Rounding $`L`$ down from a multiple of the spacing still gives a valid upper bound.

### 4.1. Common complex-contour estimates

Complexify only one variable at a time, keeping the other real. For a linear combination $`L(t)=c(1-t)+dt`$ with nonnegative coefficients and $`c+d>0`$, put $`\tau=\sigma(\Re z)`$. Then

$$
 L(\tau)/3\le |L(\sigma(z))|\le3L(\tau),
 \qquad |\sigma'(z)|\le9\tau(1-\tau).
$$

This follows from $`|c+d e^z|\ge\cos(1.2)(c+d e^{\Re z})`$ and $`\cos(1.2)>1/3`$. Both numerator and denominator have arguments between $`0`$ and $`\Im z`$, so real powers of their quotient are holomorphic. All bases of powers have this form after removing identically zero terms. The variables $`x,y,d`$ on the right below denote the real coordinates recovered from the real parts of the parameters.

- We have $`|F(x)|\le2x^{-b}`$, $`|F(x)^2|\le2x^{-s}`$, $`|k|\le2d^{-s}`$ and $`|v(x)|\le6000 x^{-s}`$. Indeed, the trial solution excluding its singular term is bounded by $`7\cdot3^6=5103`$.
- To obtain $`|G|\le40`$ substitute $`|p|,|p+d|,|d|,|u-d|\le3`$ into the three formulas. Thus $`|W|\le160d^{-b}`$ and $`|T|\le80(1-x)^{-b}`$.
- The absolute inner width is also at most three times the real width. We have $`\int d^{-s}\le4,\ \int d^{-s} y^{-s}\le19,\ \int d^{-b} y^{-s}\le8`$. Cauchy–Schwarz bounds the last two integrals by $`\sqrt2/(1-2s)`$ and $`\sqrt{2/(a(1-2s))}`$ respectively.

Hence, before including the factor 9 from the inner logistic derivative, the absolute integrals for the complexified inner integration satisfy

$$
 |Z|\le7\cdot10^5,\qquad |J|\le50,\qquad |U|\le4\cdot10^7 x^{-s}.
$$

For example, $`U`$ is bounded by $`3\cdot160\cdot6000(4 x^{-s}+8)`$. These estimates also bound the sums of absolute integrals across all regions. Thus each inner boundary line has integral bounded by $`10^9 x^{-s}`$ for each row, including the endpoint $`Z(1)`$. When the outer variable is complexified, integration over real $`l`$ gives a holomorphic function. The majorants above are uniformly integrable on compact sets of real parts of the outer variable.

### 4.2. Inner integration error

On the real axis $`|v(x)|\le8x^{-s}`$ and $`|W|\le2d^{-b}`$. Put $`\mu=\min(l,1-l)`$. In each region $`y,d\ge\ell\mu`$. Also $`\max(y,d)\ge x/2`$, so

$$
 d^{-s}y^{-s}\le 2^s x^{-s}(d^{-s}+y^{-s}).
$$

For each integrand of $`Z,J,U`$, after multiplying by the width $`\ell`$ and summing absolute values over all six regions, the bound is $`2000 x^{-s}\mu^{-s}`$. For instance, for $`U`$ the bound per region is $`16\ell d^{-s}(x^{-s}+y^{-s})\le80x^{-s}\mu^{-s}`$. The same argument covers $`Z(1)`$. Thus inner spacing $`0.3`$ and indices $`-245,\ldots,245`$ give a per-row error bounded by

$$
 x^{-s}\left[\operatorname{Trap}(10^9,0.3)+
 \operatorname{Tail}(2000,s,73.5)\right]<10^{-12}x^{-s}.
 \tag{2}
$$

### 4.3. Outer integration error

First $`|D|\le2\cdot10^6`$ throughout the strip. We have $`|m(x)|\le24`$ and for $`i=0`$,

$$
 m(x)-A=x^a/a-C^2 x,\qquad
 m(x)v(x)-F(x)^2=m(x)(v(x)-x^{-s}/A)+(m(x)-A)x^{-s}/A.
$$

The second term on the right is bounded because $`a>s`$. Indeed, $`|m(x)-A|\le11x_{\rm real}^a`$. For $`i=1,2`$ the quantity $`F^2`$ is uniformly bounded. These facts and §4.1 yield the claim.

To evaluate $`H[v]`$, integrate the singular term $`x^{-2s}`$ at $`x\to0`$ separately. Write $`w(x)=\int W(x,y)\,dy`$, so $`w(0)=I`$. In place of $`v(x)U(x)`$ integrate

$$
 v(x)U(x)-I x^{-2s}/A^2
 \tag{3}
$$

and add $`I/((1-2s)A^2)`$ to the result. Enter this result in $`H[v]`$ with a minus sign. Throughout this section $`I`$ denotes the true real value.

On each outer boundary line, the absolute integrals of $`D^2`$, the integrand of $`H[v]`$ using (3), and $`T`$ are each bounded by $`10^{15}`$ including the factor 9 for the logistic derivative. For example, $`|vU|\le 6000\cdot 4\cdot10^7 x^{-2s}`$, $`I<3`$ and $`\int x^{-2s}<13`$. The integrals of the other terms in $`H[v]`$ are each at most $`10^9`$ by §4.1 and $`\int x^{-\lambda}(1-x)^{-\lambda}\le (1-2\lambda)^{-1}`$ for $`\lambda=b,s`$.

For (3) on the real tails we have $`|G(d,p)|\le C^2/q<2`$ and $`|G(d,p)-G(d,p')|\le4|p-p'|^q`$. The latter follows by integrating with $`2r+d\le 2(r+d)`$ and $`(r+d)F(r+d)\le1.1`$. Taking $`d`$ as integration variable gives

$$
\begin{aligned}
 w(x)={}&\int_0^{1-x}F(d)\{G(d,1-x-d)-G(d,x)\}\,dd\\
       &+\int_0^x F(d)\{G(d,1-x)-G(d,x-d)\}\,dd .
\end{aligned}
$$

Over the first integration range the difference from $`w(0)`$ is at most $`8(C/q)x^q`$. The remaining two integrals of length $`x`$ together contribute at most $`4(C/q)x^q`$. Thus $`|w(x)-I|\le20x^q`$. On the real axis,

$$
 \left|v(x)^2-x^{-2s}/A^2\right|\le 63x^{-s},\quad
 |w(x)|\le6,\quad \int |W(x,y)v(y)|\,dy\le128 .
$$

Consequently (3) has absolute value at most $`2000 x^{-s}`$. Indeed, $`vU=v^2w-v\int Wv`$ and $`x^{q-2s}\le x^{-s}`$. For the other three terms use $`|F(x)J(x)|\le 2 x^{-b}`$, $`|T(x)|\le2(1-x)^{-b}`$ and $`|v(x)|\le8x^{-s}`$. Their combined bound is $`100\min(x,1-x)^{-3b}`$. Since $`\min(x,1-x)\ge\min(t,1-t)/3`$, summing the three intervals with width $`1/3`$ for the outer integral in $`t`$ gives the bound $`10^4\min(t,1-t)^{-3b}`$ before changing variables. This also bounds the integral of $`T`$ alone.

Thus for outer spacing $`h=0.19`$ and indices $`-530,\ldots,530`$, we have $`530h>100`$, and the respective errors are bounded by

$$
\begin{aligned}
 D^2:\quad &\operatorname{Trap}(10^{15},0.19)+
 \operatorname{Tail}(4\cdot10^{12},0,100)<10^{-18},\\
 H[v]\text{ corrected integral}:\quad &
 \operatorname{Trap}(10^{15},0.19)+
 \operatorname{Tail}(10^4,3b,100)<10^{-8}.
\end{aligned}
$$

We use a sharper estimate for the integral $`I`$ of $`T`$ alone. By $`|T|\le2(1-x)^{-b}`$ the real-axis bound $`6\min(t,1-t)^{-b}`$ suffices, giving $`\operatorname{Trap}(10^{15},0.19)+\operatorname{Tail}(6,b,100)<10^{-18}`$. Throughout the strip §4.1 bounds the integrand by a constant times $`\min(t,1-t)^{-2s}`$, so including the derivative gives the required uniform exponential decay. For the inner integration use the same separation as in §4.2 with the factors of §4.1.

### 4.4. Combining the errors

Write $`S_h`$ for the outer quadrature sum with positive weights. At $`t=\sigma(z)`$, we have $`x^{-2s}\le 3^{2s}2^{2s}\max(1,e^{-2s z})`$. Using the central real-axis point and right-endpoint sums of exponentials on both sides gives

$$
 S_h[x^{-2s}]=S_h[(1-x)^{-2s}]
 \le 3^{2s}2^{2s}\left(h+1+\frac1{1-2s}\right)<100,\qquad
 S_h[1]\le h+2<3.
$$

Let $`\widehat D`$ be the approximation of $`D`$ from the inner quadrature. The triangle inequality in the weighted norm and (2) give

$$
 \|D\|_2\le\sqrt{\left(\sqrt{S_h[\widehat D^2]}+10^{-11}\right)^2+10^{-18}},
 \qquad |D(1)|\le|\widehat D(1)|+10^{-12}.
$$

In $`H[v]`$ the error from substituting for $`U`$ is at most $`8\cdot100\cdot10^{-12}`$. For $`J`$, multiplication by $`F(x)\le1.1x^{-b}`$ also occurs, so use (2) without the factor $`x^{-s}`$. In fact $`|(y-x)F(d)F(y)|\le 2y^{-s}`$, so the factor $`x^{-s}`$ is unnecessary in the tail bound in §4.2 and in the strip bound for $`J`$. Thus this error is at most $`1.1\cdot24\cdot100\cdot10^{-12}`$. We have used $`x^{-b}(1-x)^{-s}\le (x^{-2s}+(1-x)^{-2s})/2`$.

The program also replaces $`I`$ by $`S_h[T]`$. The extra error is $`10^{-18}|1/(1-2s)-S_h[x^{-2s}]|/A^2<113\cdot10^{-18}`$. It suffices to allow $`10^{-8}`$ for these combined errors and $`10^{-8}`$ for the outer quadrature, a total of $`2\cdot10^{-8}`$. The program encloses all finite sums and final tests in 154-bit Arb balls.

## 5. Continuum sign and transfer to finite sizes

The [verification results](results.txt) give

$$
 S_h[\widehat D^2]<6.49\cdot10^{-17},\qquad
 |\widehat D(1)|<1.89\cdot10^{-9},\qquad
 \epsilon<8.13\cdot10^{-9}.
$$

The quadrature value of $`H[v]`$ lies between $`-0.00002080433`$ and $`-0.00002080432`$. The error in (1) is below $`1.95\cdot10^{-7}`$, and adding the quadrature error gives $`H<-0.000017`$. This test makes no use of the earlier numerical prediction of negativity.

Here $`F`$ is nonincreasing, $`xF(x)`$ is nondecreasing, $`1\le F(x)\le1.1 x^{-b}`$ and $`A<2`$. For $`0\le v<w\le1`$ we also have $`wF(w)-vF(v)\le 1.1(w-v)^{1-b}`$. Thus §§1–2 of the [first chapter's grid transfer](../../general_coupling/finite_negative.en.md) and §3.3 of the [error bound retaining the exponent](../../ratio_threshold/upper/README.en.md) apply. Differentiability at the breakpoint is unnecessary. The slowly decaying terms come from $`\sqrt{\int_0^h F^4}`$ and $`\sqrt h F(h)^2`$, each a constant multiple of $`h^{1/2-2b}`$. Taking $`m=2^{850},\ A_m=m^{-1}\sum_{j=1}^m F(j/m)^2,\ f(j)=F(j/m)/F(1/m)`$, we obtain

$$
 \left|\frac{A_m^2 c_{m+1}[f]}{2mF(1/m)}-H\right|
 \le427704\,m^{-0.04073}
 <0.000016194<0.000017.
$$

Hence $`c_{m+1}[f]<0`$. For each $`m\ge 2^{850}`$ one can construct the corresponding coupling anew and obtain the same conclusion. This leaves undetermined the first negative size for a fixed sequence.
