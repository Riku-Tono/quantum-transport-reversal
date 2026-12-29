# Differentiating the exponent to improve the general-coupling lower bound

**English** · [日本語](lower.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`b_0=47/207,\ b_1=0.2271`$. Normalize to $`F(1)=1`$ and write $`F=F_b=\exp(b\ell)`$. For $`0<x<y\le1`$ require
$`0\le\ell(x)-\ell(y)\le\log(y/x)`$ and $`\ell(1)=0`$. Fix any such $`\ell`$. We prove

$$
 \frac{d}{db}H[F_b]\ge-268.754,\qquad b_0\le b\le b_1
$$

This parametrization covers every admissible profile at each exponent, so the [margin for the continuum minimum](../positive/README.en.md), §6, gives

$$
 m_\infty(b)\ge\frac{19}{9000}-268.754(b-b_0).
$$

Thus for the [general critical exponent](../upper/critical.en.md) and the [all-size theorem](../upper/cutoff.en.md),

$$
 \boxed{b_{\rm sup}=b_\infty>\frac{47}{207}+\frac{19}{9000\cdot269}
 =\frac{4214479}{18561000}>0.2270609880933139.}
$$

## 1. Derivative terms with known sign

Use the [variation formula](../../ratio_wave/variation/README.en.md), §2, with $`P=F^2,\ A=\int P,\ G,T,I,E,e,W,R`$. Set $`d=|x-y|,\ \Delta v=v(x)-v(y)`$. For symmetric kernel $`K(x,y)`$ define its Laplacian by $`L_K v(x)=\int K(x,y)\Delta v\,dy`$. Put $`L=L_{P(d)},\ Q(f,g)=\langle f,L_Wg\rangle`$. Solving $`Lz=P-A`$ with zero mean gives

$$
 H=\tfrac12\int F(x)F(1-x)\,dx+\int T(z-z(1))+\langle e,2z-Rz\rangle-Q(z,z).
$$

Fix $`s_0=2b_0,\ s=2b_1,\ a=1-s,\ r=1-2s,\ q=1-b_1,\ t=s/a,\ c=17/4`$ throughout. With $`X=-\log x`$ we have $`\ell\le X`$, and $`x^{-s}(1+X)`$ is square integrable. We can differentiate $`P`$ in $`L^2`$ and $`L`$ in operator norm. Indeed four times the $`L^1`$ norm of the distance kernel bounds the Laplacian norm. On the mean-zero space $`L\ge 1`$, so differentiating the inverse and the endpoint equation determines the derivatives of $`z,z(1)`$. In other integrals a slightly larger power with exponent $`b_1<\tilde b<1/4`$ controls logarithms from differentiation.

$$
 U=(2\ell-c)P,\quad \mathcal{K}=L_{U(d)},\quad
 Lu=U-\int U,\quad Lw=\mathcal{K}z,\quad \int u=\int w=0 .
$$

Since $`\dot P=cP+U`$, we have $`\dot z=u-w`$. With respect to $`\ell`$ the derivative of $`U`$ is $`2P(1+b(2\ell-c))>0`$, so both $`P,U`$ are nonincreasing in $`x`$. Thus $`z,u`$ are nonincreasing as well. Indeed [nonnegativity of the adjacent-difference inverse](../../general_coupling/ratio/README.en.md) applies to step functions of right-endpoint samples. Pass to the limit by $`L^2`$ convergence of the right sides and [lattice operator convergence](../upper/transfer.en.md), §2. For endpoint values use the continuous representative given by the equation. This follows because the rows of $`P(d)`$ depend continuously on $`x`$ in $`L^2`$.

Holding $`z`$ fixed, derivatives of the first three terms are nonnegative. Indeed $`\dot F,\dot T,\dot E\ge0`$, the function $`2z-Rz`$ is nonincreasing and $`\langle e,j\rangle=\int_{x<y} E\Delta j`$. The changes in the linear forms due to $`u`$ are likewise nonnegative. By the [row suffix bounds](../caprow/README.en.md), §1,

$$
 Q(z,u)\le0.605\langle z,Lu\rangle .
$$

The hypotheses for exponent $`0.23`$ hold here, and on each lattice row $`\Delta z\,\Delta u`$ is nonnegative and nondecreasing with distance, giving the same constant. Drop the negative second term to bound the lattice $`Q`$ and pass to the limit using [kernel and solution convergence](../upper/transfer.en.md), §§2–3. Thus with $`\dot Q`$ differentiating the kernel alone,

$$
 -\dot H\le 2\cdot0.605\langle z,Lu\rangle+
 |\dot Q(z,z)|+2|Q(z,w)|+
 (\|T\|_2+3\|e\|_2)\|w\|_2-Iw(1).
 \tag{1}
$$

## 2. Subtracting interval means to bound the mixed energy

Set $`Jf(x)=f(x)-x^{-1}\int_0^x f`$. Differentiate the product of $`x`$ and the two interval means, then integrate to get
$`\langle Jf,Jg\rangle=\langle f,g\rangle-\int f\int g`$. The boundary term at zero vanishes by Cauchy–Schwarz. Denote the Laplacian of $`P(\max(x,y))`$ by $`L_0`$ and its row sum by $`m_0=xP(x)+\int_x^1 P`$. Then

$$
 J L_0 f=m_0 Jf .
$$

Indeed pairs inside $`(0,x)`$ cancel under interval averaging, and each external point $`y>x`$ has constant weight over the interval.

Set $`L_0 v=P-A,\ \int v=0`$. We have $`Jv=JP/m_0\le0`$. Also,
From $`L_0 v=m_0 v-P(x)\int_0^x v-\int_x^1 Pv`$, $`v`$ is locally absolutely continuous and $`m_0 v'=P'(1-xJv)\le0`$. For $`h=P,U`$ choose $`y=z,u`$ respectively. Both $`v,y`$ are nonincreasing, so comparing the two kernels gives

$$
 \langle z,Ly\rangle=\langle v,L_0y\rangle
 \le\langle v,Ly\rangle
 =\int\frac{JP\,Jh}{m_0}.
 \tag{2}
$$

The ratio constraint gives $`0\le-JP\le tP,\ A-m_0\le t xP`$.
Since $`m_0\ge P(x)[x+x^s(1-x^a)/a]\ge x^sP(x)`$ we have $`A/m_0\le1+t x^a`$.
Also with $`D=2/(s_0(1-s_0))-c>0`$,
$`0\le-JU\le tP(2X+D)`$. Indeed for $`0<y<x`$ replacing $`\ell(y)-\ell(x)`$ by $`\log(x/y)`$ increases $`U(y)`$. Averaging this upper bound with $`\sigma=2b`$ gives

$$
 -JU\le P(x)\frac{\sigma}{1-\sigma}
 \left(2\ell(x)+\frac2{\sigma(1-\sigma)}-c\right)
 \le tP(x)(2X+D).
$$

The ratio of density $`P/A`$ to $`a x^{-s}`$ is nondecreasing, so the latter gives a larger average for nonincreasing functions. The difference of densities changes sign at most once. The function $`x^{-s}(1+t x^a)`$ is nonincreasing by $`t(a-s)<s`$. In (2) bound $`P^2/A`$ by $`(P/A)x^{-s}`$ and apply this comparison to get

$$
 \begin{aligned}
 \|z\|_2^2\le\|z\|_L^2:=\langle z,Lz\rangle
 &\le Z^2=t^2 a\left(\frac1r+\frac t{r+a}\right),\\
 \langle z,Lu\rangle&\le M=t^2 a\left[
 \frac2{r^2}+\frac D r+t\left(\frac2{(r+a)^2}+\frac D{r+a}\right)\right].
 \end{aligned}
$$

Applying the comparison successively to $`P/A`$ itself and $`a x^{-s}`$ gives the first inequality below.
Since $`\int(P/A)^2\le a^2/r`$, $`\|P-A\|_2/A\le k=s/\sqrt r`$.

## 3. Kernel derivative and endpoint

We have $`-c\le U(d)\le\rho(d)=d^{-s}(-2\log d-c)_+`$. The function $`\rho`$ is nonincreasing, convex and zero from $`d_0=\exp(-c/2)`$ onward. Hence the integral operator with kernel $`\rho(|x-y|)`$ is positive semidefinite. Indeed $`\rho`$ is the integral against its distributional derivative $`\rho''`$ of $`(p-d)_+`$. The kernel $`(p-|x-y|)_+`$ is an inner product of indicators of an interval of length $`p`$ translated by $`x,y`$. Exchanging integrals is justified by $`\rho\in L^1`$ and $`2|f(x)f(y)|\le f(x)^2+f(y)^2`$.

$$
 J_0=\int_0^1\rho(d)\,dd=\frac2{a^2}e^{-ac/2},\qquad 2J_0<c.
$$

Thus $`-c\,\mathrm{Id}\le\mathcal{K}\le L_{\rho(d)}\le2J_0\,\mathrm{Id}`$. The last inequality bounds row sums. Consequently
we get $`\|w\|_2\le\|w\|_L\le cZ=:W_0`$.

The endpoint equation gives $`z(1)\ge-1-kZ`$. Monotonicity and zero mean yield $`z(1-d)\le Z\sqrt{d/(1-d)}`$ by averaging on the left interval, subtracting the mean from its indicator and applying Cauchy–Schwarz. Only $`U>0`$ contributes negatively to $`(\mathcal{K}z)(1)`$, so

$$
 -w(1)=-\frac{(\mathcal{K}z)(1)+\langle RP,w\rangle}{A}
 \le kW_0+W_1,\qquad
 W_1=J_0\left(1+kZ+Z\sqrt{\frac{d_0}{1-d_0}}\right).
$$

## 4. Integral bounds

The power antiderivative gives $`G(d,p)\le[p(p+d)]^q/q`$. Set $`V=1/q-q/(q+1)`$.
From $`T(1-d)\le d^{-b_1}(1-d)^q/q`$ and $`(1-d)^q\le1-qd,\ (1-d)^{2q}\le1-d`$,

$$
 I\le I_0=V/q,\qquad
 \|T\|_2\le T_0=\frac1q\sqrt{1/a-1/(a+1)},\qquad
 \|e\|_2\le E_0=V/\sqrt a.
$$

For the last estimate bound the positive part of $`e(x)/F(x)=\int(y-x)F(d)F(y)\,dy`$ by $`\int y^{q-b_1}\,dy=1/(a+1)<V`$ and the absolute negative part by $`\int(1-y)^q y^{-b_1}dy\le V`$.

For any nonnegative nonincreasing function $`\kappa`$,

$$
 \int_{x<y}\kappa(d)(\Delta z)^2\,dx\,dy
 \le 2Z^2\int_0^1\kappa(d)(1-d)\,dd .
$$

Indeed set $`x=(1-d)v,\ y=d+(1-d)v`$. For fixed $`0<v<1`$ the quantity $`(\Delta z)^2`$ is nondecreasing in $`d`$. Use the integral mean inequality for oppositely monotone functions with density $`2(1-d)`$, and $`\int_{x<y}(\Delta z)^2=\|z\|_2^2`$.

Since $`|W|\le F(d)(1-d)^q/q`$, Cauchy–Schwarz and the last bound yield

$$
 |Q(z,w)|\le
 \left(\int_{x<y}\frac{W^2}{P(d)}(\Delta z)^2\right)^{1/2}
 \|w\|_L\le Q_z W_0,\qquad Q_z=\frac{Z}{q\sqrt{1+q}} .
$$

In $`W`$ the difference of the two values of $`G`$ is an integral over one interval. To bound the absolute kernel derivative extend to $`[0,1-d]`$ and use the pure-power bounds on logarithms and factors. Differentiating the antiderivative in the exponent gives

$$
 |\dot W|\le \frac{d^{-b_1}(1-d)^q}{q}
 \big[-\log d-\log(1-d)+1/q\big].
$$

The right side is nonincreasing. In particular $`(1-d)^q[-\log(1-d)+1/q]`$ is nonincreasing. Apply the integral mean comparison followed by $`-\log(1-d)\le d/(1-d)`$ and $`(1-d)^q\le 1-qd`$ to get

$$
 \begin{aligned}
 |\dot Q(z,z)|&\le Q_d=\frac{2Z^2}{q}\int_0^1
 d^{q-1}(1-qd)\left[(1-d)(-\log d+1/q)+d\right]\,dd .
 \end{aligned}
$$

Substitution in (1) gives

$$
 -\dot H\le 2\cdot0.605M+Q_d+
 (T_0+3E_0+I_0 k+2Q_z)W_0+I_0W_1<268.754 .
$$

The [cross-check](lower.py) uses rationals, rounds square roots up via integer square roots and bounds $`\exp(-x)`$ by the reciprocal of the degree-29 Taylor sum for $`\exp(x)`$. The bound $`Q_d`$ follows from $`\int_0^1 d^{p-1}(-\log d)\,dd=1/p^2`$. Decimals in the [log](lower.txt) are for display.

~~~sh
python -B generalN/ratio_crest/sensitivity/lower.py
~~~

## 5. Transferring the same margin to all finite sizes

Take $`b_0\le b\le 4214479/18561000`$. If $`\tau=f(1)/f(n)\le180`$ the [amplitude-ratio theorem](../cap/README.en.md) gives $`H_n>1/1000`$. If $`\tau\ge180`$ the [power extension](../upper/cutoff.en.md) gives $`H_n>H[F]\ge m_\infty(b)`$. Thus throughout this range, for every $`n\ge2`$ and admissible coupling,

$$
 H_n>\min\left(\frac1{1000},\,\frac{19}{9000}-268.754(b-b_0)\right).
$$

In particular through $`b\le b_0+1/(900\cdot269)=0.22705727062119\ldots`$ we retain $`H_n>1/1000`$, and even at $`b=4214479/18561000`$ we have $`H_n>1.93\cdot10^{-6}`$.
