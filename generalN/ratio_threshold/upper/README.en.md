# A counterexample lowering the upper bound on the critical exponent for all coupling sequences

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## 1. Result

Let $`b_{\rm sup}`$ be the supremum of the exponents for which every positive sequence satisfying the adjacent-ratio constraint has $`c_N>0`$ at every size. Fix

$$
 b=229637/10^6,\qquad m=2^{790}
$$

We exhibit a single positive, nonincreasing, log-convex, convex infinite sequence $`f`$, regularly varying with index 0, and prove that

$$
 f(1)=1,\qquad \left(\frac r{r+1}\right)^b\le\frac{f(r+1)}{f(r)}\le1
 \quad (r\ge1),\qquad c_{m+1}[f]<0
$$

It follows that $`b_{\rm sup}<0.229637`$. This improves on $`0.2297`$ from the [previous counterexample](../../general_coupling/finite_negative.en.md). The proof is independent of the critical value for pure powers.

**Verification.** Run the following command from the repository root using Python 3 and python-flint 0.9.0.

~~~sh
python -B generalN/ratio_threshold/upper/certify.py
~~~

[Verification log](results.txt) · [Integer data and tests](certify.py) · [Integration and residual calculations](moments.py)

## 2. Definition of the counterexample

Let $`a_i`$ be the [integer sequence vector in certify.py](certify.py). This list and the formulas below completely determine the couplings. Set $`p=4,\ q=3`$ and define

$$
\begin{aligned}
 V(t)&=\sum_{i=0}^{24} a_i\sum_{j=0}^i(-1)^j
 \binom{i+p}{i-j}\binom{i+p+q+j}{j}t^j,\\
 g(t)&=\frac{\int_0^t u^p(1-u)^q V(u)^2\,du}
 {\int_0^1 u^p(1-u)^q V(u)^2\,du}=\sum_{j=1}^{56}g_j t^j,\\
 P(x)&=1+\sum_{j=1}^{56}\frac{b g_j}{2j-b}x^{2j}.
\end{aligned}
$$

These are polynomials with rational coefficients. The denominator is positive since $`a_{24}\ne0`$. Define $`F(x)=x^{-b}P(x)`$ for $`0<x\le1`$, extend it by $`F(x)=F(1)`$ for $`x>1`$, and put

$$
 f(r)=\frac{F(r/m)}{F(1/m)}
$$

We have $`0\le g\le1`$, with $`g`$ nondecreasing and $`g(0)=0,\ g(1)=1`$. Hence

$$
 P(x)-1=bx^b\int_0^x u^{-1-b}g(u^2)\,du,\qquad
 -x\frac{F'(x)}{F(x)}=b\,\frac{1-g(x^2)}{P(x)}
$$

for $`0<x\le1`$. Since $`P`$ is nondecreasing and $`P\ge1`$, the right side of the second identity is a nonnegative, nonincreasing function bounded above by $`b`$. It vanishes at $`x=1`$. Thus $`(\log F)'`$ is nondecreasing, proving log-convexity including the constant extension. Integrating the logarithmic derivative gives the adjacent-ratio bounds in §1.

## 3. Certifying negativity in the continuum

We use the same coordinates and orientation measured from the exit as in §§2–3 of the [previous continuum estimate](../../general_coupling/extremal/README.en.md). Write $`A=\int_0^1F^2,\ M_4=\int_0^1F^4,\ d=|x-y|`$ and $`Lz=\int_0^1 F(d)^2(z(x)-z(y))\,dy`$. Let $`z`$ be the mean-zero solution of $`Lz=F^2-A`$. Since $`k=F(d)^2\ge1`$, we have $`L\ge I`$ on the mean-zero subspace. With the notation $`Rv(x)=v(1-x),\ \Delta v=v(x)-v(y)`$, define for $`x<y`$

$$
\begin{aligned}
 W(x,y)&=F(d)\int_x^{1-y}(2u+d)F(u)F(u+d)\,du,\\
 E(x,y)&=d F(d)F(x)F(y),\qquad T(x)=-W(x,1),\qquad B=\int_0^1 E(x,1)dx,\\
 H[v]&=B+\int_0^1 T(x)(v(x)-v(1))dx
    +\int_{x<y}\left\{E\,\Delta(2v-Rv)-W(\Delta v)^2\right\}dx\,dy.
\end{aligned}
$$

Set $`H=H[z]`$ and $`K=2H/A^2`$. The functional $`H[v]`$ is invariant under constant shifts. Writing $`D=Lv-F^2+A,\ \epsilon\ge\|D\|_2,\ t=1-b,\ r=1-2b,\ c=P(1)`$, we can use the same residual inequality

$$
 |H[v]-H|\le\frac{c^3}{t}
 \left[\frac{|D(1)|+\sqrt{M_4}\epsilon}{At}
       +\frac{4\epsilon}{\sqrt r}
       +\epsilon\left(2\sqrt{M_4-A^2}+\epsilon\right)\right]
$$

This follows from the bounds on the mean-zero version of $`v-z`$, whose $`L^2`$ norm and energy norm are both at most $`\epsilon`$, together with the equation at $`x=1`$ and the bound $`|W|\le c^3 d^{-2b}/t`$. We compute $`B,A,M_4`$ by finite sums or beta integrals.

### 3.1. Integrating the triangle sum in polynomial form

Write $`P(x)=\sum_i p_i x^i`$ and define the symmetric polynomial $`S`$ by

$$
 t(x+y)S+xy(\partial_x+\partial_y)S=(x+y)P(x)P(y).
$$

All powers in $`P`$ are even, so $`P(u)P(u+d)`$ is a polynomial in $`u(u+d)`$ and $`d^2`$. To see this, group the product symmetrically and use the recurrence for the sums of even powers of the two roots $`u+d,-u`$. The substitution $`w=u(u+d)`$ gives an antiderivative at fixed $`d`$,

$$
 \int_0^x(2u+d)F(u)F(u+d)\,du = (xy)^t S(x,y),\qquad y=x+d
$$

where $`S`$ has degree at most $`2\deg P`$. Differentiation gives the equation above. We compute the coefficients $`S_{ij}`$ in rational arithmetic in order of increasing degree $`j`$ in $`y`$, interpreting negative indices as zero, via

$$
 (t+j)S_{ij}=p_i p_j+p_{i+1}p_{j-1}-(t+i+1)S_{i+1,j-1}
$$

Putting $`U(x,y)=P(x-y)S(x,y)`$ gives

$$
 W=d^{-b}\{[(1-x)(1-y)]^t U(1-x,1-y)-(xy)^t U(x,y)\},
 \qquad T=x^t(1-x)^{-b}U(x,1).
$$

For the quadratic form associated with $`W`$, put $`A_U w(x)=\int d^{-b} U(x,y)y^t w(y)\,dy`$ and use $`\mathcal U(w)=\int x^t w(x)(w(x)A_U1(x)-A_U w(x))\,dx`$. Symmetry and reflection of the variables give $`-\int_{x<y} W(\Delta v)^2=\mathcal U(v)-\mathcal U(Rv)`$. The coefficient of the exit term is $`F(x)\int d^{-b}P(x-y)(y-x)F(y)\,dy`$. The kernel of $`L`$ also involves $`P(x-y)^2`$. This reduces all calculations to the form below.

### 3.2. Reducing convolutions to two basis integrals

For $`0<\lambda<1,\ i,j>-1`$ define

$$
 T_l(x)=\int_0^1 |x-y|^{-\lambda}y^{i+l}(1-y)^j\,dy
$$

Multiply the integrand by $`y(1-y)(y-x)`$ and differentiate with respect to $`y`$. Integrate after splitting the interval at $`y=x`$. The boundary values vanish at both endpoints and at $`y=x`$. Expanding gives

$$
 (i+j+l+3-\lambda)T_{l+2}
 =[i+l+2-\lambda+(i+j+l+2)x]T_{l+1}-(i+l+1)xT_l.
$$

Thus even an integral with a high-degree polynomial factor in $`y`$ is a sum of $`T_0,T_1`$ multiplied by polynomials in $`x`$. This reduces the number of hypergeometric series needed for high-degree $`P`$. For $`T_0,T_1`$ we use §2 of the [existing series formulas and remainder bounds](../../beta_positivity/root/README.en.md). Only $`\lambda=b,2b`$ occurs, and we check the exclusion of resonances, the ratio bound, and integrability each time.

The trial function is $`x^{-2b}/A`$ plus a finite sum of terms of the form $`x^i(1-x)^j`$. We select candidate coefficients by least squares at collocation points. For verification we freeze the coefficients and enclose $`\int D^2`$ and $`H[v]`$ on both half-intervals using ball arithmetic. No accuracy assumption on the collocation solution is needed.

Rounding the values in the [log](results.txt) outward gives the following enclosures.

$$
\begin{aligned}
 1.09759&<c<1.09760,\qquad 1.88700<A<1.88702,\\
 \epsilon&<1.33\cdot10^{-7},\qquad |D(1)|<6.80\cdot10^{-10},\\
 -0.000094086&<H[v]<-0.000094085,\quad |H[v]-H|<3.15\cdot10^{-6},\\
 -0.000098&<H<-0.000090,\qquad -0.000055<K<-0.000045.
\end{aligned}
$$

The actual tests use the balls before rounding for display. For the [recorded run](results.txt), the finite-grid test was added after the continuum computation and checked separately on balls obtained by rounding the recorded upper endpoints outward. The current verification code runs the same test immediately after the continuum calculation.

### 3.3. Transfer to finite sizes

Sections 1–2 of the [transfer to finite sums](../../general_coupling/finite_negative.en.md) are independent of the pure-power critical value and the degree of $`P`$. They require the following hypotheses and consequences.

* $`1\le F(x)\le1.1x^{-b}`$, $`A<2`$, and $`0\le b\le0.23`$. The function $`F`$ is nonincreasing and $`xF(x)`$ is nondecreasing.
* Consequently, $`1/2-2b\ge1/25`$ and $`\int F^4\le1.1^4/0.08`$.
* The variation of $`xF(x)`$ for $`0\le v<u\le1`$ satisfies $`0\le uF(u)-vF(v)\le1.1(u-v)^{1-b}`$.

The logarithmic derivative in §2 gives the monotonicity claims in the first item. Rational arithmetic verifies $`c<1.1,\ A<2`$. The third item follows from $`F(v)\ge F(u)`$ and $`u-v\le u`$.

Here we keep the error exponent and constant unrounded. For $`h=1/m`$ set $`\epsilon_h=h^{1/2-2b}=h^{0.040726}`$. Indeed, the slowest convergence in the original estimates comes from $`\big(\int_0^h F^4\big)^{1/2}\le 1.1^2 h^{1/2-2b}/\sqrt{1-4b}`$ and $`\sqrt h\,F(h)^2\le1.1^2 h^{1/2-2b}`$. The term $`h^{1/2-b}`$ from the integral of the square, $`h^{1-b}`$ at the exit, and the coordinate difference $`h`$ are all at most $`\epsilon_h`$. We can therefore replace $`\epsilon`$ by $`\epsilon_h`$ in the [table of transfer errors](../../general_coupling/finite_negative.en.md). Summing its constants gives

$$
 100+[600(8+100)+16(330+6000)]
 +[200\cdot24+10\cdot3\cdot330]
 +[1200\cdot64+32\cdot16\cdot330]+(32\cdot8+10)\cdot4=427704 .
$$

Put $`A_m=m^{-1}\sum_{i=1}^m F(i/m)^2`$. Since $`790\cdot 0.040726=32.17354>32+1/6`$ and $`(10/9)^6<2`$, we have

$$
 \left|\frac{A_m^2 c_{m+1}[f]}{2m F(1/m)}-H\right|
 \le 427704\, m^{-0.040726}
 < \frac{427704\cdot9}{10\cdot2^{32}} < 0.000090 .
$$

Combining this with $`H<-0.000090`$ yields $`c_{m+1}[f]<0`$. The proof works for all $`m\ge2^{790}`$, including $`m=2^{800}`$. We construct $`f(r)=F(r/m)/F(1/m)`$ anew for each $`m`$. This leaves open how long negativity persists for any single infinite sequence.

For fixed $`m`$ and $`g`$, the finite sum depends continuously on $`b`$. Indeed, the finite Laplacian is nonsingular on the mean-zero subspace and $`f(r)`$ varies continuously with $`b`$. Negativity therefore persists at a slightly smaller exponent, giving the strict inequality for the supremum. This counterexample does not identify the first negative size. The sequence is eventually constant, so the [regular variation result](../../general_coupling/regular.en.md) implies that positivity returns at still larger sizes.

## 4. Function families explored and how to reproduce the search

The [search over piecewise functions with a plateau](plateau.py) used $`F_u(x)=\min(x,u)^{-b}`$ near $`u=2/3`$. We split the integral at $`0,1-u,1/2,u,1`$, applied a cubic change of variables to the two outer intervals, and used Gauss–Legendre quadrature. The correction that replaces only the leading singular term of $`Q`$ by its integral is the same as in §6 of the [previous search](../../general_coupling/extremal/README.en.md). In the [numerical table](plateau.csv), with $`b=0.229635`$, $`u=0.666`$, and 576 nodes, $`K`$ is approximately $`-1.67\times10^{-5}`$. At 144 nodes a negative value appeared at $`b=0.229634`$, but the sign changed at 288 and 576 nodes. These double-precision results helped identify promising directions and play no role in certifying the upper bound.

We designed $`g`$ in §2 to rise sharply at $`t=x^2\simeq0.444`$, close to that bend. The [search code](choose.py) uses a basis of orthogonal polynomials for the weight $`t^4(1-t)^3`$. It searches for an eigenvector of a tridiagonal matrix that makes

$$
 \frac{\int_0^1 (t-0.444)^2 t^4(1-t)^3 V(t)^2\,dt}
      {\int_0^1 t^4(1-t)^3 V(t)^2\,dt}
$$

small, then rounds the vector to integers. This procedure generates candidates only. The list of integers used for the rigorous calculation is fixed in the verification code, so the proof requires no assumptions about the reproducibility or accuracy of the eigenvector rounding. To rerun only the search, use NumPy.

~~~sh
python -B generalN/ratio_threshold/upper/plateau.py
python -B generalN/ratio_threshold/upper/choose.py
~~~
