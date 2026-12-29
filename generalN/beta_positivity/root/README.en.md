# A computer-assisted enclosure of the first zero of the continuum coefficient $`K`$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html)

Use the [definition of the continuum coefficient](../../claude_beta_star/report.en.md) in §§3.2–3.3. We obtain

$$
 K>0.54\quad(0\le\beta\le0.22),\qquad
 K'<-28\quad(0.22\le\beta\le0.23),
$$

$$
 \boxed{0.2298032773285294<\beta_*<0.2298032773285295}
$$

The values of $`K`$ at the two endpoints are positive and negative respectively, so $`\beta_*`$ is the only zero on $`[0,0.23]`$. At the exact decimal rational $`0.2298033`$ we have $`-1.914\cdot10^{-6}<K<-1.913\cdot10^{-6}`$. We bound the continuum equation directly without assuming convergence from the finite grid.

Run [certify.py](certify.py) as follows from the repository root. The tested environment used Python 3.13.17 and python-flint 0.9.0. The [record](results.txt) ends with PASS.

~~~text
python -m pip install python-flint==0.9.0
python generalN/beta_positivity/root/certify.py
~~~

Skip installation if the package is available. The code also searches the local .codex_math_dependencies directory. Exponents and nodes are rational. Numerical enclosures use Arb real balls and polynomials. The approximate linear solve only selects trial functions, so its accuracy does not affect the proof.

## 1. Residual guarantees at real points

Let $`s=2\beta,\ r=1-s,\ q=1-\beta`$ and define
$`T_t f(x)=\int_0^1|x-y|^{-t}f(y)\,dy`$,
with $`L f=(T_s1)f-T_sf`$ and $`R f(x)=f(1-x)`$.
For $`g=1-rx^{-s}`$ solve $`L\varphi=g`$ with mean zero.
On mean-zero functions $`\langle f,Lf\rangle\ge\|f\|_2^2`$, giving uniqueness.
The operator $`T_s`$ maps $`L^2`$ into continuous functions. Indeed, translations of $`|x-\cdot|^{-s}`$ are continuous in $`L^2`$. Thus the equation defines $`\varphi(1)`$.

For a trial function $`f`$ set $`D=Lf-g,\ \epsilon\ge\|D\|_2,\ d=\sqrt{1-2s}`$.
When necessary, subtract the mean of $`f`$. This leaves both $`D`$ and $`K[f]`$ unchanged.
Writing $`e=f-\varphi`$ gives

$$
 \|e\|_2\le\|e\|_L\le\epsilon,\qquad
 \|\varphi\|_L\le\|g\|_2=s/d,\qquad
 |e(1)|\le r(|D(1)|+\epsilon/d)
$$

Here $`\|e\|_L^2=\langle e,Le\rangle`$. The last bound uses $`Le(1)=D(1)`$.

Let $`\mathrm B`$ denote the beta function. Compute $`K[f]=2r(F_1+F_3+r\mathrm B(q+1,q))+F_2`$ as follows.

$$
\begin{aligned}
 F_1&=q^{-1}\int x^q(1-x)^{-\beta}(f(1)-f(x))\,dx,\\
 E(v)&=\int x^qv\{vT_\beta[x^q]-T_\beta[x^qv]\}\,dx,\\
 F_2&=2q^{-1}\{E(f)-E(Rf)\},\\
 F_3&=\int x^{-\beta}(2f-Rf)
           \{xT_\beta[x^{-\beta}]-T_\beta[x^q]\}\,dx .
\end{aligned}
$$

All integration intervals are $`[0,1]`$. We reverse the coordinate to measure from the exit. In $`F_2`$ the product of differences $`\Delta f\,\Delta(Rf)`$ is invariant under reflection while the weight is odd, so the cross term vanishes. In $`F_3`$ interchange variables on one side of the ordered double integral, giving the kernel factor $`(x-y)|x-y|^{-\beta}`$.

Set $`h=1/(q\sqrt r)`$. The error bound for each functional $`F_i`$ is

$$
 d_1=r(|D(1)|+\epsilon/d)\mathrm B(q+1,q)/q+h\epsilon,\quad
 d_2=2\epsilon(2s/d+\epsilon)/q,\quad d_3=3h\epsilon.
$$

Indeed, both the weight in $`F_1`$ and the expression in braces in $`F_3`$ multiplied by $`x^{-\beta}`$ have $`L^2`$ norm at most $`h`$. Use $`\int |x-y|^q y^{-\beta}dy\le 1/q`$ for the latter. The absolute weight of the double integral in $`F_2`$ is at most $`|x-y|^{-s}/q`$, so apply Cauchy–Schwarz to the product of differences. Thus $`|K-K[f]|\le2r(d_1+d_3)+d_2`$.

## 2. Enclosing the integrals

The trial function is a finite sum of $`x^p(1-x)^u`$ with leading term fixed at $`-r^2x^{-s}`$. Freeze the remaining coefficients from fit as dyadic rationals after selection. Evaluate $`D(1)`$ directly by beta integrals. For $`\int D^2`$ and $`F_i`$ use the following convergent series on both half intervals.

Write $`H(a,b;c;x)={}_2F_1(a,b;c;x)`$ and $`a=1+p-t`$. Every call to conv has $`p,u>-1,\ 0<t<1,\ a>0,\ a\notin\mathbb Z`$. On the left half,

$$
\begin{aligned}
 T_t[x^p(1-x)^u]
 &=\mathrm B(a,1+u)H(t,-a-u;1-a;x)\\
 &\quad +x^a\{\mathrm B(1+p,1-t)+\mathrm B(-a,1-t)\}
                   H(1+p,-u;1+a;x).
\end{aligned}
$$

On the right half interchange $`p,u`$ and expand in $`1-x`$. Write the beta function as $`\Gamma(A)\Gamma(B)/\Gamma(A+B)`$ and use the reciprocal gamma function at poles of the denominator.

**Derivation.** Split the integral at $`y=x`$. With $`y=xv`$, the term $`y<x`$ gives the first beta term on the second line. For the part $`y>x`$, use $`y=1-(1-x)v`$ to obtain

$$
 (1-x)^{1+u-t}\mathrm B(1+u,1-t)H(-p,1+u;2+u-t;1-x).
$$

By the series coefficient recurrence this satisfies
$`x(1-x)Y''+[1-a-(1+t-a-u)x]Y'+t(a+u)Y=0`$
Substitution in the same equation shows that the displayed $`H(t,-a-u;1-a;x)`$ and $`x^aH(1+p,-u;1+a;x)`$ form two independent solutions.
For $`a>0`$ the limit of $`x\downarrow0`$ gives the first coefficient $`\mathrm B(a,1+u)`$. For the second coefficient first take $`-1<p<t-1`$, multiply by $`x^{-a}`$ and pass to the limit $`y=xv`$ to get
$`\int_1^\infty(v-1)^{-t}v^p\,dv=\mathrm B(-a,1-t)`$. The part $`y\ge1/2`$ vanishes in this limit. At fixed $`x\in(0,1)`$ the two equations for the function and its derivative determine coefficients holomorphic on the connected region obtained by deleting the points $`a\in\mathbb Z`$ from $`\Re p>-1`$. Thus the identity extends to $`a>0`$.

**Truncation error.** Let $`z=2x`$. The coefficient $`b_k`$ of $`z^{p+k}`$ in $`x^pH(U,V;W;x)`$ satisfies

$$
 b_0=2^{-p},\qquad
 b_{k+1}=b_k\frac{(U+k)(V+k)}{2(W+k)(1+k)}.
$$

For $`k\ge N\ge10\max(|U|,|V|,|W|)`$ the absolute ratio is below $`3/4`$. Thus for $`p+N\ge0`$ the uniform truncation error is at most $`4|b_N|`$. For $`x^p(1-x)^u`$ use $`H(-u,1;1;x)`$.

Series stores a finite sum $`\sum_a z^a P_a(z)`$ and absolute error $`e z^\lambda`$, choosing $`\lambda`$ nonpositive and at most the lowest degree of every term. With sum of absolute coefficients $`M`$, add the lower degree bounds in a product and use $`e_1(M_2+e_2)+e_2 M_1`$ as the error coefficient. For integration check $`\lambda>-1`$, replace each $`z^v`$ by $`1/[2(1+v)]`$ and replace the error by $`e/[2(1+\lambda)]`$.

## 3. Certified interpolation over real intervals

Denote each interval by $`\beta=c+h t,\ |t|\le1`$. The code checks $`h\le0.015,\ c-4h\ge-0.045,\ c+4h\le0.245`$. On the complex disk $`|t|\le4`$ we have $`|s|\le0.49,\ |r|\le1.09,\ |q|\ge0.755,\ |\Im\beta|\le0.06`$.

On this disk $`L`$ is holomorphic on the mean-zero subspace of $`L^2`$ and satisfies $`\Re\langle f,L f\rangle\ge\frac12\|f\|_2^2`$. Indeed, put $`\sigma=\Re s,\ \eta=\Im\beta`$. The operator norm error in comparing the real part with $`L_\sigma`$ is at most

$$
 2\sup_x\int_0^1 |x-y|^{-\sigma}
              \,2\eta^2\log^2|x-y|\,dy
 \le 16\eta^2/(1-\sigma)^3
$$

This follows from $`1-\cos u\le u^2/2`$ and the row integral. For $`\sigma\ge0`$ the error is below $`0.44`$. For $`\sigma<0`$ it is below $`0.058`$ and the norm difference between $`L_\sigma`$ and $`L_0`$ is at most $`4|\sigma|/(1+|\sigma|)\le0.36`$.
The kernels and their derivatives with logarithmic factors are locally uniformly integrable, and the right-hand side is holomorphic in $`L^2`$. Thus the inverse operator, the solution, the endpoint values and the integrals are holomorphic. Products use no complex conjugation.

From $`\|g\|_2=|s|/\sqrt{1-2\sigma}<3.5`$ we obtain
$`\|\varphi\|_2<7`$,
$`|\varphi(1)|\le |r|(|s|+7/\sqrt{1-2\sigma})<57`$.
Hence $`|F_1|\le128,\ |F_3|\le42`$.
For $`F_2`$,
$`(xy)^{\Re q}+((1-x)(1-y))^{\Re q}\le1`$
Combining this with $`\sup_x\int |x-y|^{-\Re\beta}dy\le 2/0.755`$ gives
$`|F_2|\le8\cdot7^2/0.755^2`$.
Together with $`|\mathrm B(q+1,q)|\le1/0.755`$ this gives $`|K|<1200`$ on the disk.

Choose the nodes $`m=10,\ t_i=(2i+1-m)/m,\ 0\le i<m`$.
Let $`\omega(t)=\prod_i(t-t_i)`$ and denote the interpolating polynomial of $`K(c+ht)`$ at the nodes by $`P(t)`$.
The Cauchy integral on the circle $`|w|=4`$,
$`\frac1{2\pi i}\oint K(c+hw)\omega(t)/[(w-t)\omega(w)]\,dw`$
equals $`K(c+ht)-P(t)`$ by the residue theorem.
Since $`|w-t|\ge3,\ |\omega(w)|\ge3^m`$, the error on the real interval is at most $`C|\omega(t)|`$ and the error in its derivative with respect to $`t`$ is at most $`C(|\omega'(t)|+|\omega(t)|/3)`$. Here $`C=4\cdot1200/3^{m+1}`$.

The code interpolates the centers of the enclosing balls at the nodes. For each radius it adds the radius times the absolute value of the Lagrange basis function or its derivative. Evaluate these expressions in ball arithmetic on each of 256 closed intervals covering $`[-1,1]`$, dividing by $`h`$ at the end for the derivative. The conclusion covers points between nodes as well.

## 4. Constants at criticality

Given the root enclosure above, [critical.py](critical.py) verifies the following bounds for the constants in the [all-sizes proof](../proof.md). Reproduce the [record](critical_results.txt) from the repository root as follows.

~~~text
python generalN/beta_positivity/root/critical.py
~~~

$$
\begin{aligned}
2.117515282630 &< C_* < 2.117515282631,\\
12.378245919727 &< \gamma < 12.378245919728,\\
-84.4063100 &< K'(\beta_*) < -84.4063096,\\
0.02508716808 &< C_*/(-K'(\beta_*)) < 0.02508716814 .
\end{aligned}
$$

**Slope.** Denote the left endpoint and width of the root interval by $`b`$ and $`w=10^{-16}`$, and set $`\rho=0.015`$ and $`\epsilon=10^{-8}`$. On the complex disk of radius $`\rho`$ centered at any point of this interval, $`|K|<1200`$ holds under the same conditions as in §3. By Cauchy's estimate, combining the contribution of the odd Taylor terms $`3,5,\ldots`$ with the shift of the center controlled by the second derivative gives

$$
 \left|K'(\beta_*)-
 \frac{K(b+\epsilon)-K(b-\epsilon)}{2\epsilon}\right|
 \le\frac{1200}{\rho}
 \frac{(\epsilon/\rho)^2}{1-(\epsilon/\rho)^2}
 +\frac{2400w}{\rho^2}.
$$

Enclose both function values afresh using §§1–2.

**Positive coefficient.** With $`u=4\beta_*`$ and $`t=1-\beta_*`$,

$$
 \gamma=\frac1{1-u},\qquad
 C_*=\frac{2(1-2\beta_*)^4\mathrm B(t+1,t)}{t}\, Z(u),\qquad
 Z(u)=\sum_{j=1}^\infty\left(\int_{j-1}^j x^{-u}\,dx-j^{-u}\right).
$$

Set $`f(x)=x^{-u}`$ and evaluate the first $`m=1024`$ terms directly. For $`j>m`$ integrate by parts four times to obtain

$$
\begin{aligned}
 &\int_{j-1}^j f(x)\,dx-\frac{f(j-1)+f(j)}2+\frac{f'(j)-f'(j-1)}{12}\\
 &\qquad=\frac1{24}\int_{j-1}^j(x-j+1)^2(j-x)^2 f^{(4)}(x)\,dx .
\end{aligned}
$$

The polynomial factor on the right is at most $`1/16`$ and $`f^{(4)}`$ is positive. Thus the tail after term $`m`$ satisfies

$$
 \frac{m^{-u}}{2}-\frac{u m^{-u-1}}{12}+R,\qquad
 0\le R\le\frac{u(u+1)(u+2)}{384}m^{-u-3}.
$$

Substituting a real ball containing the root in these formulas encloses all the constants above.
