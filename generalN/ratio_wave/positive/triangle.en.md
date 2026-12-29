# A row bound using all three amplitudes together

**English** · [日本語](triangle.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Take $`b=9/40`$ or $`61/271`$ and set $`s=2b,\ t=1-b,\ n\ge2^{24},\ h=1/n`$. Interpolate $`a_d=f(d)/f(n)`$ at $`x=d/n`$ linearly in log–log coordinates and extend constantly over $`0<x<h`$ to obtain $`a(x)`$. Put $`k=a^2,\ k_d=a_d^2,\ Z(x)=x^s k(x)`$. Then $`a`$ is nonincreasing, $`Z`$ is nondecreasing and $`a(1)=1`$.

Take $`\delta=1/1024,\ Y=17/32,\ \gamma=8/25`$. When $`\ell\le Z(\delta),\ Z(Y)\le u`$ define

$$
 L(x)=\max(1,Z(Y)x^{-s}),\qquad
 \Delta=\int_Y^1(k(x)-L(x))\,dx\ge0 .
$$

The quantity $`\Delta`$ measures the excess of the long-distance squared amplitude above the lower bound forced by its actual value at $`Y`$.

**Lemma.** For every entry $`(1000u,1000\ell,10^6 C)`$ in the [table for 9/40](coefficients.csv) or the [table for 61/271](coefficients_plus.csv) and every nonincreasing vector $`v`$,

$$
 \boxed{Q(v,v)\le(C+\gamma\Delta)\langle v,L_h v\rangle.}
$$

Here $`L_h`$ is the grid Laplacian. For example, when $`\ell=0.800,\ u=0.880`$ and $`b=0.225`$, the constant is $`C=0.567917`$. The [main proof](README.en.md) offsets the variable part proportional to $`\Delta`$ against the increase of the denominator.

## 1. From a finite sum to an integral on a triangle

Using the [original row definition and equation (2)](../../general_coupling/ratio/README.en.md) with $`m=n-p+1`$ gives

$$
 \begin{aligned}
 W_{p,p+d}&=a_d[G_d(m-1-d)-G_d(p-1)],\\
 G_d(M)&=h^2\sum_{j=1}^M(2j+d)a_j a_{j+d},\\
 W_{p,p+d}/k_d&\le(m/n)^{2t}(1-d/m)^t/(t a_d).
 \end{aligned}
$$

Since $`(v_p-v_{p+d})^2`$ is nondecreasing in $`d`$, for each $`1\le D<m`$ we need only compare the sums of $`W`$ and $`(C+\gamma\Delta)k_d`$ over $`d=D,\ldots,m-1`$. Below $`1/2\le C\le0.76`$.

If $`m<n/2`$ or $`d/m\ge3/4`$, the ratio above is less than $`1/2`$. When $`m\ge n/2`$ and $`(d-1)/m<\delta`$, we also have

$$
 a_d^2\ge k(\delta+2^{-23})\ge 0.6(\delta+2^{-23})^{-s}>4/t^2 .
$$

After handling these initial terms individually we need only consider $`z=(D-1)/m\in[\delta,3/4]`$. Assume $`m\ge2^{23}`$ below. Define

$$
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\qquad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

Drop the second term of $`W`$. By monotonicity of $`Z`$ we have $`a_d\le(m/n)^{-b}a(d/m)`$ and similarly for the other two factors. Divide the sum by $`m`$ and associate each term with the square of side $`1/m`$ and upper right corner $`(d/m,j/m)`$. These squares lie inside the integration triangle. Their common factor is $`(m/n)^{2-3b}\le1`$. Amplitudes are smallest at the upper right corner, and the distance factor differs from $`x+2y`$ by at most $`3/m`$. Bounding the product by $`x^{-s}y^{-b}`$ gives

$$
 \frac1m\sum_{d=D}^{m-1}W_{p,p+d}
 \le\mathcal N(z)+\frac{3}{m(1-s)t}<\mathcal N(z)+8/m .
$$

Conversely $`k_d\ge k(d/m)`$, and subtracting the first term of the left-endpoint sum gives

$$
 \frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-k(z)/m>\mathcal D(z)-23/m .
$$

We have $`C+\gamma\Delta\le0.76+\gamma(1-Y)(Y^{-s}-1)<1`$. Hence by $`31/2^{23}<4\cdot10^{-6}`$ the following continuum inequality suffices.

$$
 \mathcal N(z)-(C+\gamma\Delta)\mathcal D(z)<-4\cdot10^{-6}.
 \tag{1}
$$

## 2. The same amplitude at three arguments

$$
 U(x)=\min(x^{-s},u\min(x,Y)^{-s}),\quad F(x)=\sqrt{U(x)},\quad
 L_-(x)=\max(1,\ell x^{-s}),\quad L_+(x)=\max(1,u x^{-s}).
$$

We have $`k\le U`$. For $`x\ge\delta`$, $`k\ge L_-`$ and $`k/U\ge\ell`$. For the three arguments $`x,y,w=x+y`$ set $`q_v=k(v)/U(v)`$ and replace its value by $`1`$ when $`v<z`$. Using the arithmetic–geometric mean inequality and the secant of $`q^{3/2}`$ on $`[\ell,1]`$ yields

$$
 \frac{a(x)a(y)a(w)}{F(x)F(y)F(w)}
 \le\left(\frac{q_x+q_y+q_w}{3}\right)^{3/2}
 \le1-\lambda\sum_{v=x,y,w}(1-q_v),\qquad
 \lambda=\frac{\sqrt\ell+1/(1+\sqrt\ell)}{3}.
$$

Reintegrating the three differences in a common variable gives

$$
 \mathcal N(z)\le\int_z^1\{G(x)-p_z(x)(U(x)-k(x))\}\,dx ,
$$

$$
 \begin{aligned}
 D_1(x)&=\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy,\\
 D_2(x)&=\int_z^{1-x}(2x+y)F(y)F(x+y)\,dy,\\
 D_3(x)&=\int_z^x(2x-y)F(y)F(x-y)\,dy,\\
 G(x)&=F(x)D_1(x),\qquad p_z(x)=\lambda(D_1+D_2+D_3)/F(x).
 \end{aligned}
$$

Integrals over empty intervals are zero. The term $`D_2`$ comes from the factor at $`y`$, and $`D_3`$ from the one at $`w`$.

Take nonnegative $`M\le\mathcal D(z)`$ and set $`g=\gamma M`$. The integral of the following function over $`[z,1]`$ bounds the left-hand side of (1) from above.

$$
 G-CU+(C-p_z)_+(U-L_-)
 -\mathbf1_{x\ge Y}\min((p_z-C)_+,g)(U-L_+)_+ .
 \tag{2}
$$

Indeed, discard the contribution to $`\Delta`$ from $`x<z`$. If $`p_z\le C`$ use $`k\ge L_-`$. If $`p_z>C`$ then for $`x\ge Y`$ use $`(p_z-C)(U-k)+g(k-L)\ge\min(p_z-C,g)(U-L_+)_+`$. This eliminates the unknown function $`k`$.

## 3. Integer verification of the integral upper bound

Only in this section of the [verification](triangle.py) let $`N=4096`$ denote the number of integration cells. Cell $`i`$ is $`[i/N,(i+1)/N]`$. Denote upper and lower bounds on $`F`$ at endpoint $`j/N`$ by $`f_j^+,f_j^-`$ and those on the cell average by $`a_j^+,a_j^-`$. For the average use both endpoints of the nondecreasing factor in

$$
 F(x)=x^{-b}\min(1,\sqrt u\max(1,(x/Y)^b))
$$

and the integral of $`x^{-b}`$. Extend $`F`$ beyond $`1`$ by the value $`1`$. An upper bound on the cell average of $`G`$ is

$$
 I_i=\frac{a_i^+}{N^2}\sum_{j=0}^{N-1-i}(i+2j+3)a_j^+f_{i+j+2}^+.
$$

Indeed, $`(x+2y)F(x+y)`$ is nondecreasing in both variables because $`-wF'(w)/F(w)\le b<1/2`$ on each smooth piece. Include the entire last square even if only part lies in the triangle. The remaining factor $`F(x)`$ is nonincreasing, so the same bound applies to **the average on any right-hand subinterval of the cell**.

For $`z\in[L_0/N,H_0/N]`$ the following give pointwise lower bounds for $`D_1,D_2,D_3`$ within each cell.

$$
 \begin{aligned}
 N^{-2}\sum_{j=0}^{N-2-i}(i+2j)a_j^-f_{i+j+2}^-,\quad
 N^{-2}\sum_{j=H_0}^{N-2-i}(2i+j)a_j^-f_{i+j+2}^-,\\
 N^{-2}\sum_{j=H_0}^{i-1}(2i-j-1)a_j^-f_{i-j+1}^- .
 \end{aligned}
$$

The sums use only fully contained cells. The third formula uses $`x-y\le(i-j+1)/N`$. Divide the total by $`f_i^+`$ and multiply by a lower bound on $`\lambda`$ to obtain a lower bound for $`p_z`$. For $`M`$ use the right-endpoint sum of $`L_-`$ over $`i\ge H_0`$.

Expression (2) is nonincreasing in $`p_z,g`$. For $`-CU`$ use the right-endpoint lower bound on $`U`$. For a positive coefficient bound $`U-L_-`$ using the left-endpoint upper bound of the first term minus the right-endpoint lower bound of the second. For a negative coefficient take the positive part of the right-endpoint lower bound of $`U`$ minus the left-endpoint upper bound of $`L_+`$. Sum the resulting cell-average upper bounds from the right and check (1) at starting indices $`i=L_0,\ldots,H_0`$. For a start inside a cell the bound depends linearly on the length of its first piece, so both endpoints suffice. The union of 34 intervals covers $`[\delta,3/4]`$.

**Arithmetic bounds.** Confirm floors of rational powers by integer power comparisons. Use scales $`10^{12}`$ for antiderivatives, $`10^8`$ for amplitudes and multipliers, $`D=50000`$ for averages and endpoints and $`S=10^6`$ for factors of (2). Round $`I_i`$ up at scale $`S^2`$ with Python integers. For $`p_z`$ divide the total of the three sums by $`N^2`$, rounding down before applying the multiplier. Check that the endpoint and average arrays for $`F`$ each have sum of squares below $`2ND^2`$. By Cauchy–Schwarz the same bound applies to shifted sums of products, so $`20N^2D^2<2^{63}`$ bounds the combined three sums and all intermediate sums of products. We verify that $`I_i<200`$, the computed lower bound for $`p_z`$ is below $`20`$, and the squared amplitudes used in the cells are below $`43`$. The absolute suffix sums are bounded by $`1103NS^2<2^{63}`$. For the three uppermost entries we also compare [direct sums in arbitrary-precision integers](check_triangle.py).

Add `--generate` to `triangle.py` only for regeneration. The default check applies (1) directly to all 230 saved rows.
