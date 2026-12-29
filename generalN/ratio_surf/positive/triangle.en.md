# Incorporating the effect of reduced intermediate-distance amplitude into row tail sums

**English** · [日本語](triangle.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`b=113/500=0.226`$ or $`b=31/137`$, and put $`s=2b,\ t=1-b,\ n\ge2^{24},\ h=1/n`$. Construct $`a(x)`$ by log–log linear interpolation of $`a_d=f(d)/f(n)`$ at $`x=d/n`$ with constant extension on $`0<x<h`$. Set $`k=a^2,\ k_d=a_d^2,\ Z(x)=x^s k(x)`$. Then $`a`$ is nonincreasing, $`Z`$ is nondecreasing, and $`a(1)=1`$.

Take $`\delta=1/1024,\ Y=17/32,\ X=5/32,\ \gamma=8/25`$ and assume $`\ell\le Z(\delta),\ Z(Y)\le u`$. Here $`u,\ell`$ are the upper and lower endpoints, respectively, in the verification table for each exponent. Define

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\qquad
 L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\qquad
 \phi(x)=\tfrac12(x-X)_+\mathbf1_{x<Y},\qquad
 \Psi=\int_X^Y\phi(U-k).
 \end{aligned}
$$

Both integrals are nonnegative. For $`\Delta`$ we use the actual $`Z(Y)`$, and for $`\Psi`$ the value $`u`$ from the verification table. When the amplitude at intermediate distances decreases relative to the bound provided by $`U`$, the positive terms in the row, expressed as products of three amplitudes, decrease as well. We retain this effect in the upper bound of the [previous volume](../../ratio_wave/positive/triangle.en.md).

**Tail-sum lemma.** For each row $`(1000u,1000\ell,10^6 C)`$ of the [113/500 table](coefficients.csv) or the [31/137 table](coefficients_plus.csv) set $`c_\triangle=C+\gamma\Delta-\Psi`$. **For each row $`1\le p<n`$ and every starting point $`1\le D\le n-p`$** we have

$$
 \boxed{\displaystyle
 \sum_{d=D}^{n-p} W_{p,p+d}\ \le\ c_\triangle\sum_{d=D}^{n-p}k_d .}
$$

For example, the row for $`b=0.226,\ \ell=0.800,\ u=0.880`$ gives $`C=0.568380`$. The inequality remains valid after weighting the terms by a nonnegative, nondecreasing sequence, since such a sequence is a nonnegative linear combination of tail indicators. For a nonincreasing vector $`v`$, multiply by $`(v_p-v_{p+d})^2`$ and sum over all rows to obtain $`Q(v,v)\le c_\triangle\langle v,L_h v\rangle`$. Here $`L_h`$ denotes the grid Laplacian.

## 1. From finite sums to integrals over a triangle

For every row of the verification tables, $`0.54\le C\le0.76`$ and

$$
 \Psi\le(u-\ell)X^{-s}\frac{(Y-X)^2}4<0.04,\qquad
 \Delta\le(1-Y)(Y^{-s}-1).
$$

Hence $`1/2<c_\triangle<1`$. Only this range is needed for the endpoint treatment and discretization errors below.

By the [row definition and (2)](../../general_coupling/ratio/README.en.md), with $`m=n-p+1`$ we have

$$
 \begin{aligned}
 W_{p,p+d}&=a_d[G_d(m-1-d)-G_d(p-1)],\\
 G_d(M)&=h^2\sum_{j=1}^M(2j+d)a_j a_{j+d},\\
 W_{p,p+d}/k_d&\le(m/n)^{2t}(1-d/m)^t/(t a_d).
 \end{aligned}
$$

If $`m<n/2`$ or $`d/m\ge3/4`$, the ratio above is less than $`1/2`$. Also, when $`m\ge n/2`$ and $`(d-1)/m<\delta`$,

$$
 a_d^2\ge k(\delta+2^{-23})\ge 0.6(\delta+2^{-23})^{-s}>4/t^2 .
$$

Handling such initial terms individually leaves only $`z=(D-1)/m\in[\delta,3/4]`$. From now on assume $`m\ge2^{23}`$. Define

$$
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\qquad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

Drop the second term of $`W`$. By monotonicity of $`Z`$ we have $`a_d\le(m/n)^{-b}a(d/m)`$, and similarly for the other two factors. Divide the sum by $`m`$ and associate each term with a square of side $`1/m`$ whose upper right corner is $`(d/m,j/m)`$. These squares lie in the integration triangle and the common factor is $`(m/n)^{2-3b}\le1`$. The amplitudes are smallest at the upper right corner, and the distance factor differs from $`x+2y`$ by at most $`3/m`$. Bounding the product by $`x^{-s}y^{-b}`$ gives

$$
 \frac1m\sum_{d=D}^{m-1}W_{p,p+d}
 \le\mathcal N(z)+\frac{3}{m(1-s)t}<\mathcal N(z)+8/m .
$$

On the other hand, $`k_d\ge k(d/m)`$. Subtracting the first term of the left-endpoint sum gives

$$
 \frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-k(z)/m>\mathcal D(z)-24/m .
$$

Since $`32/2^{23}<4\cdot10^{-6}`$, it suffices to prove the continuum inequality

$$
 \mathcal N(z)-(C+\gamma\Delta-\Psi)\mathcal D(z)<-4\cdot10^{-6}.
 \tag{1}
$$

## 2. Bounding the triple product and allocating the correction

Set $`F=\sqrt{U},\ L_-=\max(1,\ell x^{-s}),\ L_+=\max(1,u x^{-s})`$. We have $`k\le U`$, and for $`x\ge\delta`$ we have $`k\ge L_-`$ and $`k/U\ge\ell`$. For the three arguments $`x,y,w=x+y`$ put $`q_v=k(v)/U(v)`$, replacing it by $`1`$ when $`v<z`$. The arithmetic–geometric mean inequality and the secant of $`q^{3/2}`$ on $`[\ell,1]`$ give

$$
 \frac{a(x)a(y)a(w)}{F(x)F(y)F(w)}
 \le\left(\frac{q_x+q_y+q_w}{3}\right)^{3/2}
 \le1-\lambda\sum_{v=x,y,w}(1-q_v),\qquad
 \lambda=\frac{\sqrt\ell+1/(1+\sqrt\ell)}{3}.
$$

Rewriting the integrals of the three differences with a common argument yields

$$
 \mathcal N(z)\le\int_z^1\{G(x)-p_z(x)(U(x)-k(x))\}\,dx ,
$$

where

$$
 \begin{aligned}
 D_1(x)&=\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy,\\
 D_2(x)&=\int_z^{1-x}(2x+y)F(y)F(x+y)\,dy,\\
 D_3(x)&=\int_z^x(2x-y)F(y)F(x-y)\,dy,\\
 G(x)&=F(x)D_1(x),\qquad p_z(x)=\lambda(D_1+D_2+D_3)/F(x).
 \end{aligned}
$$

Take integrals over empty intervals to be zero. The term $`D_2`$ comes from the factor at $`y`$, and $`D_3`$ from that at $`w`$.

Let $`0\le M\le\mathcal D(z)\le M^+`$ and put $`g=\gamma M,\ p=p_z-M^+\phi`$. The left side of (1) is at most

$$
 \begin{aligned}
 &\int_0^z M^+\phi(U-L_-)_+\,dx\\
 &\quad +\int_z^1\left[G-CU+(C-p)_+(U-L_-)
 -\mathbf1_{x\ge Y}\min((p-C)_+,g)(U-L_+)_+\right]dx
 \end{aligned}
 \tag{2}
$$

Indeed, for $`+\Psi\mathcal D(z)`$ use the upper bound $`M^+`$, and for $`-\gamma\Delta\mathcal D(z)`$ use the lower bound $`M`$. On $`x<z`$ we may drop the part from $`\Delta`$ but must keep the part from $`\Psi`$. For $`x\ge z`$ the contribution from $`\Psi`$ has been included in the definition of $`p`$, so if $`p\le C`$ use $`k\ge L_-`$. When $`p>C`$ use $`(p-C)(U-k)+g(k-L)\ge\min(p-C,g)(U-L_+)_+`$ for $`x\ge Y`$. This comparison also covers negative $`p`$.

## 3. Checking every integration starting point in integer arithmetic

In the [verification](triangle.py) we use $`N=4096`$ integration subdivisions, with this notation local to the section. Let cell $`i`$ be $`[i/N,(i+1)/N]`$. At endpoint $`j/N`$ write $`f_j^+,f_j^-`$ for upper and lower bounds on $`F`$, and $`a_j^+,a_j^-`$ for the corresponding bounds on the cell mean. To bound the mean, use the two endpoint values of the nondecreasing multiplier in

$$
 F(x)=x^{-b}\min(1,\sqrt u\max(1,(x/Y)^b))
$$

and the integral of $`x^{-b}`$. Extend $`F`$ to the right of $`1`$ by $`1`$. An upper bound on the cell mean of $`G`$ is

$$
 I_i=\frac{a_i^+}{N^2}\sum_{j=0}^{N-1-i}(i+2j+3)a_j^+f_{i+j+2}^+.
$$

Indeed, $`(x+2y)F(x+y)`$ is nondecreasing in both variables because $`-wF'(w)/F(w)\le b<1/2`$ on each smooth interval. Include the entire last square even though it lies only partly inside the triangle. The remaining $`F(x)`$ is nonincreasing, so the same bound also applies to **the average over any right-hand portion of the cell**.

For $`z\in[L_0/N,H_0/N]`$, the following are pointwise lower bounds on each cell for $`D_1,D_2,D_3`$, respectively.

$$
 \begin{aligned}
 N^{-2}\sum_{j=0}^{N-2-i}(i+2j)a_j^-f_{i+j+2}^-,\quad
 N^{-2}\sum_{j=H_0}^{N-2-i}(2i+j)a_j^-f_{i+j+2}^-,\\
 N^{-2}\sum_{j=H_0}^{i-1}(2i-j-1)a_j^-f_{i-j+1}^- .
 \end{aligned}
$$

We use only fully contained cells, and in the third expression use $`x-y\le(i-j+1)/N`$. Divide their sum by $`f_i^+`$ and multiply by a lower bound on $`\lambda`$ to get a lower bound on $`p_z`$. For $`M`$ use the right-endpoint sum of $`L_-`$ over $`i\ge H_0`$. For $`M^+`$ use the left-endpoint sum of $`U`$ over $`i\ge L_0`$.

Let $`U_i^+,U_i^-`$ be the upper bound at the left endpoint and lower bound at the right endpoint for $`U`$, respectively. Set $`B_i=(U_i^+-L_{-,i}^-)_+,\ A_i=(U_i^--L_{+,i}^+)_+`$ and take bounds $`L_{\pm,i}^{\pm}`$ in the same way. Set $`\phi_i`$ equal to $`\tfrac12((i+1)/N-X)_+`$ for $`i<NY`$ and zero elsewhere. Let $`v_i`$ be an upper bound on $`M^+\phi_i`$ and let $`p_i`$ be the lower bound on $`p_z`$ minus $`v_i`$. The integrand in (2) for $`x\ge z`$ is nonincreasing in $`p,g`$. Thus we can use the following upper bounds for the respective cell means in (2).

$$
 \begin{aligned}
 R_i&=v_i B_i && (x<z),\\
 T_i&=I_i-C U_i^-+(C-p_i)_+ B_i-
       \mathbf1_{i\ge NY}\min((p_i-C)_+,g)A_i && (x\ge z)
 \end{aligned}
$$

For $`i<NX`$, $`R_i`$ is always zero and we need no upper bound on $`U`$ at the origin. For $`j=L_0,\ldots,H_0`$ check

$$
 N^{-1}\left(\sum_{i<j}R_i+\sum_{i\ge j}T_i\right)<-4\cdot10^{-6}
$$

If $`z`$ lies inside a cell, use $`R_i`$ on the left portion and $`T_i`$ on the right. Linear interpolation of the two endpoint values suffices, since every estimate except $`I_i`$ holds pointwise and $`I_i`$ also applies to the mean over the right portion. The 34 intervals cover $`[\delta,3/4]`$.

**Rounding and storage ranges.** Certify floors of rational powers by comparing integer powers. Use scale $`10^{12}`$ for antiderivatives, $`10^8`$ for amplitudes and multipliers, $`D=50000`$ for averages and endpoints, and $`S=10^6`$ for the factors in (2). Round $`I_i`$ up at scale $`S^2`$ with Python integers. For $`p_z`$ first divide the total of the three sums by $`N^2`$ and round down, then apply the multiplier. Round $`M^+,\phi_i,v_i`$ up at scale $`S`$. For each of the arrays of endpoint values and averages of $`F`$, verify that the sum of squares is below $`2ND^2`$. Cauchy–Schwarz therefore puts shifted sums of products within the same bound. The combined three sums and the intermediate sums of products are bounded by $`20N^2D^2<2^{63}`$. We have $`I_i<200,\ -1\le p_i<20,\ 0\le v_i\le1`$, and squared amplitudes used on the cells are below $`44`$. The combined prefix and tail sum also lies within $`1200NS^2<2^{63}`$.

An [independent calculation](check_triangle.py) checks endpoint powers with arbitrary-precision integers. For selected cells at all 49 upper endpoints it recomputes the three integral lower bounds and the sum defining $`I_i`$ without convolution. For the final sum in (2), it first adds $`R_i`$ over the whole interval and then replaces $`R_i`$ by $`T_i`$ from right to left. It checks all 286 rows of each table at every starting point. See the [113/500 cross-check log](check_triangle.txt) and the [31/137 cross-check log](check_triangle_plus.txt).

~~~sh
python -B generalN/ratio_surf/positive/triangle.py
python -B generalN/ratio_surf/positive/check_triangle.py
python -B generalN/ratio_surf/positive/triangle.py --plus
python -B generalN/ratio_surf/positive/check_triangle.py --plus
~~~

Append `--generate` to the `triangle.py` command only when regenerating the tables.
