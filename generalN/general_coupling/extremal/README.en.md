# A counterexample under a local decay cap of 0.2297

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## 1. Coupling function

Set $`b=2297/10000`$ and for $`0<x\le1`$ take

$$
 P(x)=1+\frac{15b}{8-b}x^8-\frac{24b}{10-b}x^{10}
          +\frac{10b}{12-b}x^{12},\qquad
 F(x)=x^{-b}P(x)
$$

Extend to $`x>1`$ by $`F(1)`$. Each positive integer $`n`$ gives one infinite sequence

$$
 f_n(r)=F(r/n)/F(1/n),\qquad r=1,2,\ldots
$$

Each sequence is positive, nonincreasing, log-convex, convex and regularly varying with index zero, and satisfies $`f_n(1)=1`$.

Indeed, setting $`g(t)=t^4(15-24t+10t^2)`$ gives
$`g(0)=0,\ g(1)=1,\ g'(t)=60t^3(1-t)^2\ge0`$.
By $`P(x)-1=b x^b\int_0^x u^{-b-1}g(u^2)\,du`$ the function $`P`$ is nondecreasing, and

$$
 1\le P(x)\le c=P(1)<1.1,\qquad
 -xF'(x)/F(x)=b\frac{1-g(x^2)}{P(x)}\in[0,b].
$$

the local decay exponent is nonincreasing and vanishes on $`x=1`$. Thus $`(\log F)'`$ is nondecreasing, giving log convexity including the constant extension.
Integrating the bounds on the local decay exponent against $`\log x`$ gives, for all integers $`r`$,

$$
 \left(\frac r{r+1}\right)^b\le f_n(r+1)/f_n(r)\le1
$$

Here $`n`$ is a parameter selecting one counterexample length. The argument requires no claim of negativity at every length for a single fixed sequence.

## 2. Continuum quantities

All integrals below are over $`[0,1]`$.
$`A=\int F^2,\ M_4=\int F^4,\ k(x,y)=F(|x-y|)^2`$,
Put $`Lz=\int k(x,y)(z(x)-z(y))dy`$.
Solve $`Lz=F^2-A`$ with zero mean and define $`z(1)`$ by the equation at $`x=1`$.
Since $`k\ge1`$, on the mean-zero subspace of $`L^2`$ we have $`L\ge I`$. Kernel row integrals are bounded, so a unique solution exists.

Let $`d=|x-y|,\ Rz(x)=z(1-x),\ \Delta z=z(x)-z(y)`$ and for $`x<y`$ write

$$
\begin{aligned}
 W(x,y)&=F(d)\int_x^{1-y}(2u+d)F(u)F(u+d)\,du,\\
 E(x,y)&=dF(d)F(x)F(y),\qquad T(x)=-W(x,1),\qquad B=\int E(x,1)\,dx,\\
 Q(v,v)&=\int_{x<y}W(x,y)(\Delta v)^2\,dx\,dy,\\
 H[v]&=B+\int T(x)(v(x)-v(1))\,dx\\
 &\quad+\int_{x<y} E(x,y)\Delta(2v-Rv)\,dx\,dy-Q(v,v).
\end{aligned}
$$

The integral in $`W`$ is oriented and positive toward the exit.
Set $`H=H[z],\ K=2H/A^2`$. Here $`K`$ depends on $`F`$ and differs from $`K(b)`$ for a pure power law.
For the finite sum we use the grid-to-continuum comparison in the main text.

## 3. Certified error via the residual

Set $`D=Lv-(F^2-A)`$ and $`\epsilon\ge\|D\|_2`$.
The functional is independent of additive constants, so shift $`v`$ to mean zero.
With $`e=v-z`$,

$$
 \|e\|_2\le\|e\|_L\le\epsilon,\qquad
 \|z\|_L\le\sqrt{M_4-A^2},\qquad
 |e(1)|\le\frac{|D(1)|+\sqrt{M_4}\epsilon}{A}=d_1 .
$$

Here $`\|e\|_L^2=\langle e,Le\rangle`$. The last estimate applies Cauchy–Schwarz to the endpoint row.
Put $`t=1-b,\ a=1-2b,\ C=c^3/t`$.
The estimate $`|W|\le C d^{-b}\le Ck`$ follows by using $`F(x)\le cx^{-b}`$ to bound the endpoint difference of $`[u(u+d)]^{1-b}/(1-b)`$.
Also $`|T|\le C(1-x)^{-b}`$, and the coefficient of the linear functional in $`E`$ has magnitude at most $`Cx^{-b}`$.
Thus

$$
 |H[v]-H|\le C\left(\frac{d_1}{t}+\frac{4\epsilon}{\sqrt a}
           +\epsilon(2\sqrt{M_4-A^2}+\epsilon)\right).
$$

The last term bounds the difference of quadratic forms in the energy inner product after writing $`Q(e,2z+e)`$.
No accuracy assumption is needed for the approximate solver that generates the trial function.

## 4. Kernel integrals and verification

The program [certify_profile.py](certify_profile.py) reuses only the elementary operations in §2 of the [earlier continuum check](../../beta_positivity/root/README.en.md).
Here $`H`$ depends on neither the location nor the sign calculation of the pure power-law zero.

Set $`P(x)=\sum_m p_m x^m`$. All degrees in $`P`$ are even, so with $`w=u(u+d)`$
the expression $`P(u)P(u+d)`$ is a polynomial in $`w,d`$.
Indeed, pairing the two terms in $`m>\ell,\ k_0=m-\ell`$ gives

$$
 u^m(u+d)^\ell+u^\ell(u+d)^m
 = w^\ell\sum_{j=0}^{k_0/2}
     \frac{k_0}{k_0-j}\binom{k_0-j}{j}d^{k_0-2j}w^j .
$$

This follows because power sums of the two roots $`u+d,-u`$ satisfy $`S_i=dS_{i-1}+wS_{i-2}`$ and
$`S_0=2,\ S_1=d`$. For $`m=\ell`$ use only the single term $`w^m`$.
Since $`dw=(2u+d)du`$, multiplying each monomial $`d^l w^j`$ by $`w^{-b}`$ and integrating gives $`d^l w^{j+t}/(j+t)`$.
Write the result after multiplication by $`F(d)`$ as

$$
 W(x,y)=\sum_{m,q} h_{mq}\,d^{m-b}
   \left([(1-x)(1-y)]^q-(xy)^q\right)
$$

The index $`q`$ equals $`t`$ plus a nonnegative integer. For $`x<y`$ the upper endpoint is $`(1-y)(1-x)`$ and the lower one $`xy`$.
Thus $`T(x)=\sum h_{mq}x^q(1-x)^{m-b}`$.

Set $`T_\lambda v(x)=\int|x-y|^{-\lambda}v(y)\,dy`$. By symmetry and reflection,

$$
\begin{aligned}
 U_{mq}(v)&=\int x^q v(x)
   \left\{v(x)T_{b-m}[y^q] (x)-T_{b-m}[y^qv(y)] (x)\right\}\,dx,\\
 -Q(v,v)&=\sum h_{mq}\left(U_{mq}(v)-U_{mq}(Rv)\right).
\end{aligned}
$$

The coefficient of the linear functional in $`E`$ is
$`F(x)\sum_\ell p_\ell\{T_{b-\ell}[yF(y)](x)-xT_{b-\ell}[F(y)](x)\}`$.
For $`L`$ use the coefficient of degree $`\ell`$ in $`P^2`$ and apply $`T_{2b-\ell}`$.
Evaluate $`B,A,M_4,D(1)`$ from powers or beta integrals.

The original hypergeometric formula assumed $`\lambda\in(0,1)`$. Here we also use negative $`\lambda`$.
For $`p,u>-1`$ the function $`T_\lambda[y^p(1-y)^u](x)`$ at fixed $`0<x<1`$ is holomorphic in $`\Re\lambda<1`$.
The two-series representation is also holomorphic in the same half-plane with the points $`1+p-\lambda\in\mathbb Z`$ removed.
Connectedness and the identity theorem therefore extend the formula to negative exponents. The code stops at a resonance.
Truncate each series at 640 terms. Existing routines check the ratio bound and integrability on every call.
Use four times the absolute value of the first omitted coefficient for the truncation error.

The trial function $`v`$ has leading term $`x^{-2b}/A`$. The remaining terms are linear combinations of $`x^p`$ or $`(1-x)^u`$.
Select the candidate by least squares at collocation points including points near both ends. After freezing its coefficients, use closed-interval computations in Arb
to enclose $`\int D^2`$ and $`H[v]`$. The sign test uses these enclosures independently of the collocation estimates.

## 5. Results and reproduction

The run used Python 3.13 and python-flint 0.9.0. Reproduce the [record](results.txt) from the repository root as follows.

~~~sh
python -B generalN/general_coupling/extremal/certify_profile.py
~~~

$$
\begin{aligned}
 1.87830237&<A<1.87830238,\qquad 1<c<1.1,\\
 \epsilon&<6.45\cdot10^{-8},\qquad |D(1)|<1.24\cdot10^{-8},\\
 -0.000178140&< H[v] <-0.000178139,\qquad
 |H[v]-H|<1.45\cdot10^{-6},\\
 -0.000180&<H<-0.000176,\qquad
 -0.000102<K<-0.000100 .
\end{aligned}
$$

The program verifies $`A<2,\ c<1.1,\ H<-10^{-5},\ K<0`$ as required in the main text.
Together with grid convergence, this shows that a local exponent bound of $`0.2297`$ cannot guarantee positivity at all sizes.
The finite sum at the chosen counterexample size is continuous in the coupling values. Thus a slight reduction in $`b`$ still leaves a negative example in this family.

## 6. Discovery and numerical experiments

The double-precision search [explore.py](explore.py) uses NumPy to generate the [exploration CSV](exploration.csv).

~~~sh
python -B generalN/general_coupling/extremal/explore.py
~~~

- clipped denotes $`F(x)=\min(x,u)^{-b}\max(x/v,1)^{-b}`$. The case $`u=v=1`$ is the pure power law.
- polynomial substitutes $`g(t)=\sum_{j=R}^M\binom Mj t^j(1-t)^{M-j}`$ in §1. The proof uses $`(M,R)=(6,4)`$.

Apply a cubic transformation on both half intervals followed by Gauss–Legendre quadrature, setting two-point differences to zero on the diagonal.
In the approximation of $`Q`$ add
the correction $`\int W(0,y)dy\cdot(\int F^4-\sum_i w_iF(x_i)^4)/A^2`$.
This approximation has no rigorous error guarantee. In particular, the value $`K\approx-0.00123`$ at $`b=0.22965`$ and $`(u,v)=(0.67,1)`$ is
a candidate for tightening the upper bound further. The certified negative case here is $`b=0.2297`$ for the polynomial in §1.
