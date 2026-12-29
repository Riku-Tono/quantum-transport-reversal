# The critical supremum for general couplings and the rate of approximation by finitely many breakpoints

**English** · [日本語](approx.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

If the local decay rate takes only the two values $`0`$ and $`b`$, how quickly does the critical supremum over all sizes approach the general-coupling value as the number of switches increases? We prove that **with at most $`4K`$ breakpoints, the gap between the critical suprema is $`O(K^{-2})`$**. We establish only the existence of the constant. This result leaves open whether equality already holds for $`K=1`$ or for one breakpoint.

## 1. Theorem

Use the notation of the [general-coupling theorem in the previous volume](../../ratio_wave/global.en.md). For $`0\le b\le B_0=23/100`$ let $`\mathcal A_b`$ be the class of all profiles

$$
 F(x)=\exp\!\left(\int_x^1\alpha(r)\frac{dr}{r}\right),
 \qquad 0\le\alpha\le b,\qquad 0<x\le1
$$

Extend them by a constant for $`x>1`$. Let $`\mathcal P_{b,L}`$ be the subclass in which $`\alpha`$ is piecewise constant, takes only the values $`0,b`$, and switches at most $`L`$ times. A switch at $`x=1`$ also counts once. Near the origin the profile may be either a power law or a constant.

For an integer $`n=N-1\ge2`$ sample a profile from $`\mathcal P_{b,L}`$ as $`f(j)=F(j/n)`$. Let $`b_L`$ be the infimum of $`b`$ for which such a sample satisfies $`c_{n+1}[f]\le0`$ for some $`n`$. Like $`b_{\mathrm{sup}}`$ for general couplings, $`b_L`$ takes all sizes into account. This infimum exists because the class for every $`L\ge1`$ includes the [finite counterexample from the previous volume](../../ratio_wave/variation/convexity.en.md).

**Theorem.** There are absolute constants $`C,C'>0`$ such that both statements below hold for every integer $`K\ge1`$.

1. For every $`F\in\mathcal A_b`$ there exists $`F_K\in\mathcal P_{b,4K}`$ such that

$$
 |H[F_K]-H[F]|\le C/K^2 .
 \tag{1}
$$

2. The critical suprema over all sizes satisfy

$$
 \boxed{0\le b_{4K}-b_{\mathrm{sup}}\le C'/K^2.}
 \tag{2}
$$

In particular, if $`b_{\mathrm{sup}}<b_\infty`$, then $`b_{4K}=b_{\mathrm{sup}}`$ for all sufficiently large $`K`$. Here $`b_\infty`$ is the unique exponent at which the continuum minimum vanishes.

Below, $`C`$ denotes a common bound that may change from line to line. The constants are independent of the profile, $`b`$, and $`K`$.

## 2. Variation density for log amplitude

Use $`P=F^2,A=\int P,z,z_1,\lambda,T,I,G,W`$ from §2 of the [adjoint equation in the previous volume](../../ratio_wave/variation/README.en.md). Take $`F(1)=1`$. For bounded perturbations of log amplitude satisfying $`h(1)=0`$, we study the density $`D_F`$ in

$$
 DH[h]=\left.\frac{d}{d\epsilon}H[Fe^{\epsilon h}]\right|_{\epsilon=0}
       =\int_0^1 D_F(r)h(r)\,dr
$$

This is the derivative with respect to $`r`$ of the switching function $`S_F(r)`$ for the local decay rate in the previous volume. Put $`s=2B_0=0.46`$, $`p(x)=x^{-s}`$, $`p_{\ast}(x)=p(x)+p(1-x)`$, and $`\ell(x)=\log(x/(1-x))`$. The lemma we need is

$$
 \begin{aligned}
 |D_F(r)|&\le C\left(r^{-2s}+(1-r)^{-2s}\right),\\
 |D_F(r')-D_F(r)|&\le C\left(r^{-2s}+(1-r)^{-2s}\right)
                 |\ell(r')-\ell(r)|,\quad |\ell(r')-\ell(r)|\le1 .
 \end{aligned}
 \tag{3}
$$

It is essential that these estimates be independent of the number and locations of breakpoints. We choose $`s`$ as a common upper bound for the actual $`2b`$ over the full range of exponents.

### 2.1. A simultaneous change of coordinates for the solutions

Set $`\tau_\eta(x)=e^\eta x/(1-x+e^\eta x)`$. For $`|\eta|\le2`$ the derivative of $`\tau_\eta`$ lies between $`e^{-|\eta|}`$ and $`e^{|\eta|}`$. Consequently every distance between two points, as well as the distances to either endpoint, changes by a factor in the same range. If $`t'/t\in[e^{-|\eta|},e^{|\eta|}]`$ then $`|\log(F(t')/F(t))|\le B_0|\eta|`$. Using these facts, we prove

$$
 \begin{aligned}
 |z(x)|+\frac{|z(\tau_\eta x)-z(x)|}{|\eta|}&\le C p(x),\\
 |\lambda(x)|+\frac{|\lambda(\tau_\eta x)-\lambda(x)|}{|\eta|}
 &\le C p_{\ast}(x),\qquad 0<|\eta|\le2
 \end{aligned}
 \tag{4}
$$

For pointwise values of the solutions we use the representatives defined by dividing the equations by the degree of each row.

First, the rows of $`P(d)`$ and $`W(x,y)`$ have uniformly bounded $`L^2`$ norms. Indeed, $`P(d)\le p(d)`$, $`2s<1`$, and

$$
 0\le G(d,a)\le [a(a+d)]^{1-B_0}/(1-B_0),\quad
 |W(x,y)|\le d^{-B_0}/(1-B_0)
$$

Thus the right sides of $`Lz=P-A`$ and then the adjoint equation are bounded in $`L^2`$. The norm of the inverse on the mean-zero subspace is at most $`1`$, so both solutions are bounded in $`L^2`$. For the entrance term $`T`$ and the linear term $`e`$ we can use the respective bounds $`C(1-x)^{-B_0}, C x^{-B_0}`$. Cauchy–Schwarz for the integral terms in the equations and the lower bound $`1`$ on the degree give the pointwise bounds in (4).

With $`\Pi v=\int v`$ the inverse of $`M=L+\Pi`$ has norm at most $`1`$. Consider the operator obtained by changing variables via $`\tau=\tau_\eta`$,

$$
 M_\eta v(x)=\int_0^1
 \left(P(|\tau x-\tau y|)(v(x)-v(y))+v(y)\right)\tau'(y)\,dy
$$

The multiplication part of $`M_\eta-M`$ is uniformly $`O(|\eta|)`$ and the integral kernel part is uniformly $`O(|\eta|)`$ in the row $`L^2`$ norm. Thus the operator norm is also $`O(|\eta|)`$. Since $`M_\eta(z\circ\tau)=P\circ\tau-A`$, we have

$$
 M(z\circ\tau-z)=P\circ\tau-P+(M-M_\eta)(z\circ\tau).
$$

As $`\|z\circ\tau\|_2`$ is uniformly bounded, the difference is $`O(|\eta|)`$ in the $`L^2`$ norm. Moreover the absolute value of the right side is at most $`C|\eta|p(x)`$ pointwise. Dividing again by the row degree gives (4) for $`z`$.

Apply the same change of coordinates to the adjoint right side $`T+2e-Re-2U_W(z)-(I/A)RP`$. Here $`R`$ denotes reflection and $`U_W(z)=\int W(x,y)(z(x)-z(y))\,dy`$. Write the integration variable of $`G(d,a)`$ as $`av`$. When the factors by which $`d,a`$ change both lie in the range $`e^{\pm|\eta|}`$, the same is true of the factor for $`av+d`$. Hence the change in $`G`$ is $`O(|\eta|)`$, and that in $`W`$ is at most $`C|\eta|d^{-B_0}`$. For $`e`$ also replace $`y`$ by $`\tau y`$. Since $`1-\tau_\eta x=\tau_{-\eta}(1-x)`$, the same estimate applies to reflected terms. Together with (4) for $`z`$ this bounds the change in the adjoint right side pointwise by $`C|\eta|p_{\ast}(x)`$. For example, in the integral term of $`U_W`$ we use the boundedness of the rows of $`d^{-B_0}`$ and of $`p(y)`$ in $`L^2`$. Thus the same argument with $`M`$ applies to $`\lambda`$ and proves (4).

### 2.2. Integrating the density in three directions on the triangle

Put $`Y=2z-Rz`$. On the triangle $`d,t>0,\ w=d+t<1`$ set

$$
\begin{aligned}
 R_0(d,t)&=\int_0^{1-w}(z(x)-z(x+d))^2dx-\int_t^{1-d}(z(x)-z(x+d))^2dx,\\
 J(d,t)&=F(d)F(t)F(w)\big[
 (2t+d)\{z(1-d)-z_1-R_0(d,t)\}+d(Y(t)-Y(w))\big].
\end{aligned}
$$

Then $`H=\tfrac12\int F\,RF+\int_\triangle J(d,t)\,dd\,dt`$. Indeed, set $`d=1-x`$ in $`T`$ and $`d=y-x,t=x`$ in $`E`$. In $`Q`$ fix $`d=y-x`$ and interchange the integral defining $`G`$ with the integral in $`x`$. In the two terms the conditions $`t<1-x-d`$ and $`t<x`$ give the respective intervals in $`R_0`$.

Thus with $`z,z_1`$ fixed the variation density of the triple product is

$$
 D_J(r)=\int_0^{1-r}(J(r,t)+J(t,r))\,dt+\int_0^r J(t,r-t)\,dt .
$$

The [adjoint variation formula (2)](../../ratio_wave/variation/README.en.md) gives

$$
\begin{aligned}
 D_F(r)={}& D_J(r)+F(r)F(1-r)+2P(r)\lambda(r)
 -\frac{2I}A P(r)(z(1-r)-1-z_1)\\
 &-2P(r)\int_0^{1-r}(z(x)-z(x+r))(\lambda(x)-\lambda(x+r))\,dx .
\end{aligned}
$$

Compare the formulas at $`r`$ and $`r'`$ with $`\eta=\ell(r')-\ell(r)`$ and $`|\eta|\le1`$. Rescale each integration variable by its interval length to obtain an integral over $`[0,1]`$. The factors by which $`r`$ and $`1-r`$ change lie between $`e^{-|\eta|}`$ and $`e^{|\eta|}`$. The same holds for linear combinations of these quantities with nonnegative coefficients. The arguments of $`z,\lambda`$ and their complements have this form after the transformation to $`[0,1]`$. Thus the change in $`\ell`$ for each argument is at most $`2|\eta|`$ and (4) applies.

For example, in the last line, putting $`x=(1-r)v,\ 0<v<1`$ gives $`1-x=(1-r)(1-v)+r,\ x+r=(1-r)v+r,\ 1-x-r=(1-r)(1-v)`$. Since $`p_{\ast}^2`$ is integrable, this integral term is bounded and its change is $`O(|\eta|)`$. Similarly in $`R_0`$ set $`x=(1-w)v`$ or $`x=t+(1-w)v`$. If the factors for $`d,t,1-w`$ lie in the range above, $`x,x+d`$ and their complements are linear combinations of these three quantities with nonnegative coefficients. Thus $`R_0`$ is also uniformly bounded and its change is $`O(|\eta|)`$. In these estimates we multiply by the interval length and then integrate $`p_{\ast}^2`$ in the original variable $`x`$. The constants do not grow when the interval shrinks.

For all terms except $`D_J`$, (3) follows from (4). In the three integrals of $`D_J`$, too, $`d,t,1-w`$ are linear combinations of $`r,1-r`$ with nonnegative coefficients. Both the absolute value of $`J`$ and the magnitude of its change divided by $`|\eta|`$ are at most

$$
 C (dtw)^{-B_0}\{t^{-s}+(1-w)^{-s}\}
$$

Here $`(dtw)^{-B_0}`$ denotes a power of the product of the three numbers $`d,t,w`$. For $`d=r`$, use $`w^{-B_0}\le r^{-B_0}`$ to bound the integral by $`Cr^{-s}(1-r)^{1-3B_0}`$. For $`t=r`$ use $`w^{-B_0}\le r^{-B_0}`$ similarly to obtain the bound $`Cr^{-s}(r^{-s}(1-r)^{1-B_0}+(1-r)^{1-3B_0})`$. For $`w=r`$ the bound is $`C(r^{1-5B_0}+r^{1-3B_0}(1-r)^{-s})`$. All three are bounded by $`C(r^{-2s}+(1-r)^{-2s})`$. The relative change in interval length is also $`O(|\eta|)`$. This proves (3). The same absolutely integrable bounds justify interchanging the order of integration.

## 3. Concentrating the exponent on one subinterval of each interval

The case $`b=0`$ is immediate, so assume $`b>0`$. Fix $`q=32`$. Take the partition points on the left half to be

$$
 x_j=\tfrac12(j/K)^q\quad(0\le j\le K)
$$

and those on the right half by reflection, $`x_{2K-j}=1-x_j`$. On each interval $`[a,c]=[x_j,x_{j+1}]`$ from $`x_1`$ to $`1`$ define

$$
 m=\int_a^c\frac{\alpha(r)}{b}\frac{dr}r,\qquad
 l=\int_a^c\frac{\alpha(r)}{b}\,dr .
$$

Preserving both quantities, replace $`\alpha`$ by $`b`$ on one subinterval and by $`0`$ elsewhere. Indeed, if $`m=0`$ set the exponent to $`0`$ everywhere. For $`m>0`$ take

$$
 \alpha_K(r)=b\mathbf1_{[v,ve^m]}(r),\qquad v=\frac{l}{e^m-1}
$$

For a density on the $`\log r`$ axis with mass $`m`$ and values in $`[0,1]`$, the integral of $`r`$ is minimized by the indicator of an interval of length $`m`$ at the left end and maximized by one of length $`m`$ at the right end. To see this, integrate the difference from the indicator multiplied by the difference between $`r`$ and its value at the boundary. This guarantees $`a\le v,\ ve^m\le c`$. Direct integration recovers the original $`m,l`$.

Only on the interval $`0<r<x_1`$ near the origin do we set $`\alpha_K=b`$ throughout. The number of switches is at most $`1+2(2K-1)\le4K`$. Let $`F_K`$ be the normalized amplitude for this exponent and put $`h=\log F_K-\log F`$. Then on each interval with $`a>0`$,

$$
 h(a)=h(c)=0,\qquad
 \int_a^c h(x)\,dx=\int_a^c(\alpha_K-\alpha)(r)(r-a)\frac{dr}r=0.
 \tag{5}
$$

Simply placing the switch against an endpoint of the interval would lose the last equality.

## 4. Quadratic rate of approximation

Set $`\log F_\theta=(1-\theta)\log F+\theta\log F_K`$. For every $`0\le\theta\le1`$ we have $`F_\theta\in\mathcal A_b`$, so (3) applies uniformly. First keep $`\alpha`$ unchanged to the left of $`x_1`$ and apply the construction only to $`[x_1,1]`$. Then $`h`$ is bounded and vanishes near the origin, and

$$
 H[F_1]-H[F]=\int_0^1\int_{x_1}^1 D_{F_\theta}(r)h(r)\,dr\,d\theta .
$$

Each interval with $`j=1,\ldots,K-1`$ on the left half and its reflected interval have length at most $`Cx_j/j`$, oscillation of $`\ell`$ at most $`2q/j`$, and $`|h|\le B_0 q/j`$. The last bound follows from the range of $`\alpha_K-\alpha`$ and the endpoint values of $`h`$. By (3), the oscillation of $`D_{F_\theta}`$ on this interval is at most $`Cx_j^{-2s}/j`$. When $`2q/j>1`$, we have $`j<2q`$ and can increase the constant in the first bound of (3). By (5) we can subtract the left endpoint value of the density before integration. The sum of absolute values is at most

$$
 C\sum_{j=1}^{K-1}x_j^{1-2s}j^{-3}
 \le C K^{-q(1-2s)}\sum_{j=1}^{K-1}j^{q(1-2s)-3}
 \le C K^{-2}.
$$

The last step uses $`q(1-2s)=2.56>2`$. On $`[1-x_1,1]`$ we have $`|h|\le Cx_1`$, so the first bound in (3) alone bounds the contribution by $`Cx_1^{2-2s}`$.

For the remaining change on $`0<r<x_1`$, first restrict it to $`\epsilon<r<x_1`$, integrate, then let $`\epsilon\downarrow0`$. The change of log amplitude is bounded by $`B_0\log(x_1/r)`$ for $`r<x_1`$ and vanishes elsewhere. The same bound applies where the change is constant for $`r<\epsilon`$. By (3) the absolute change is at most

$$
 C\int_0^{x_1}r^{-2s}\log(x_1/r)\,dr\le Cx_1^{1-2s}\le CK^{-2}.
$$

Continuity of $`H`$ under locally uniform convergence follows from [§1 of the previous volume](../../ratio_wave/global.en.md). This proves (1).

## 5. Gap between the critical suprema

Every sampled sequence satisfies the original adjacent-ratio constraint, so $`b_L\ge b_{\mathrm{sup}}`$. For the rest we distinguish the two cases of [§4 in the previous volume](../../ratio_wave/global.en.md).

**A finite size reaches zero first.** If $`b_{\mathrm{sup}}<b_\infty`$, then for some finite $`n`$ and some admissible sequence, $`c_{n+1}[f]=0`$ holds at exactly $`b=b_{\mathrm{sup}}`$. To realize $`\int \alpha\,dr/r=\log(f(j)/f(j+1))`$ on each $`[j/n,(j+1)/n]`$, a single interval with exponent $`b`$ suffices. Taking exponent zero elsewhere reproduces all $`f(j)/f(n)`$ with at most $`2(n-1)`$ switches. Positive rescaling preserves the sign. Thus $`b_{4K}=b_{\mathrm{sup}}`$ for sufficiently large $`K`$.

**Equality with the continuum value.** Suppose $`b_{\mathrm{sup}}=b_\infty`$. We necessarily have $`b_\infty<B_0`$. A continuum minimizer $`F_\infty`$ satisfies $`H[F_\infty]=0`$. Increase its local exponent by $`\delta>0`$ on one closed interval $`I_0`$ at short distances but away from the origin. The resulting $`F^\delta`$ belongs to $`\mathcal A_{b_\infty+\delta}`$. Choose $`I_0`$ of positive length within the region where the previous volume established $`S_{F_\infty}<0`$. Then

$$
 H[F^\delta]=\delta\int_{I_0} S_{F_\infty}(r)\frac{dr}r+o(\delta)
 \le-c\delta
$$

for some $`c>0`$ and all sufficiently small $`\delta>0`$. Taking $`\delta=2C/(cK^2)`$ in (1), for sufficiently large $`K`$ we have $`F^\delta_K\in\mathcal P_{b_\infty+\delta,4K}`$ and $`H[F^\delta_K]<0`$. Sampling this fixed profile at $`j/n`$ gives a negative value at a sufficiently large finite size by the [convergence lemma](../../general_coupling/oscillation.en.md). Thus $`b_{4K}\le b_\infty+\delta`$. Increase $`C'`$ to cover the finitely many remaining $`K`$. This proves (2).

The same argument shows that the infimum of $`b`$ attaining $`H\le0`$ in the continuum, restricted to $`\mathcal P_{b,4K}`$, differs from $`b_\infty`$ by $`O(K^{-2})`$. Here we vary only the exponent cap. The approximation does not directly extend to problems with additional constraints such as a nonincreasing local exponent or log-convexity.
