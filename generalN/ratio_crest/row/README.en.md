# Row suffix sums using intermediate-distance monotonicity and long-distance mass

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Take $`b=227/1000=0.227`$ or $`b=47/207`$ and set $`s=2b,\ t=1-b,\ n\ge2^{24},\ h=1/n`$. Interpolate $`a_d=f(d)/f(n)`$ at $`x=d/n`$ linearly in log–log coordinates, extending constantly on $`0<x<h`$ to obtain $`a(x)`$.
Set $`k=a^2,\ k_d=a_d^2,\ Z(x)=x^s k(x)`$. Then $`a`$ is nonincreasing, $`Z`$ is nondecreasing and $`a(1)=1`$.

Set $`\delta=1/1024,\ Y=17/32,\ X=5/32,\ \gamma=8/25`$.
Assume $`\ell\le Z(\delta),\ Z(Y)\le u`$. Here $`u,\ell`$ are the upper and lower endpoints in the table for the chosen exponent.

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\qquad
 L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\qquad
 \phi(x)=\tfrac7{10}(x-X)_+\mathbf1_{x<Y},\qquad
 \Psi=\int_X^Y\phi(U-k).
 \end{aligned}
$$

Both integrals are nonnegative. In $`\Delta`$ use the actual $`Z(Y)`$, and in $`\Psi`$ use the tabulated $`u`$. When the intermediate amplitudes drop relative to $`U`$, the positive row terms involving triple products also decrease. We refine the [previous pointwise estimate](../../ratio_surf/positive/triangle.en.md) by aggregating the short-distance increments with their signs intact.

**Suffix-sum lemma.** For each entry of the [227/1000 table](coefficients.csv) or [47/207 table](coefficients_plus.csv), $`(1000u,1000\ell,10^6 C)`$, set $`c_\triangle=C+\gamma\Delta-\Psi`$. **For every row $`1\le p<n`$ and every starting point $`1\le D\le n-p`$** we have

$$
 \boxed{\displaystyle
 \sum_{d=D}^{n-p} W_{p,p+d}\ \le\ c_\triangle\sum_{d=D}^{n-p}k_d .}
$$

For instance the row $`b=0.227,\ \ell=0.750,\ u=0.900`$ gives $`C=0.571769`$. The same inequality holds after multiplying each term by a nonnegative, nondecreasing sequence, since it is a nonnegative linear combination of suffix indicators. For a nonincreasing vector $`v`$ multiply by $`(v_p-v_{p+d})^2`$ and sum over all rows to get
$`Q(v,v)\le c_\triangle\langle v,L_h v\rangle`$
Here $`L_h`$ is the lattice Laplacian.

## 1. From finite sums to triangle integrals

Every table entry satisfies $`0.54\le C\le0.76`$ and

$$
 \Psi\le(u-\ell)\int_X^Y\phi(x)x^{-s}dx\le0.091(u-\ell)<0.04,\qquad
 \Delta\le(1-Y)(Y^{-s}-1).
$$

Check the first integral by the power antiderivative and integer power comparisons. Thus $`1/2<c_\triangle<1`$. Only this range matters for the endpoint treatment and discretization error below.

By the [row definition and (2)](../../general_coupling/ratio/README.en.md), with $`m=n-p+1`$,

$$
 \begin{aligned}
 W_{p,p+d}&=a_d[G_d(m-1-d)-G_d(p-1)],\\
 G_d(M)&=h^2\sum_{j=1}^M(2j+d)a_j a_{j+d},\\
 W_{p,p+d}/k_d&\le(m/n)^{2t}(1-d/m)^t/(t a_d).
 \end{aligned}
$$

If $`m<n/2`$ or $`d/m\ge3/4`$ the ratio above is less than $`1/2`$. Also when $`m\ge n/2`$ and $`(d-1)/m<\delta`$,

$$
 a_d^2\ge k(\delta+2^{-23})\ge 0.6(\delta+2^{-23})^{-s}>4/t^2 .
$$

Handling these initial terms individually leaves only $`z=(D-1)/m\in[\delta,3/4]`$. Henceforth $`m\ge2^{23}`$.

$$
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\qquad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

Drop the second term of $`W`$. Monotonicity of $`Z`$ gives $`a_d\le(m/n)^{-b}a(d/m)`$ and similarly for the other two factors. Divide the sum by $`m`$. Associate each term with the square of upper-right corner $`(d/m,j/m)`$ and side $`1/m`$. These squares lie inside the integration triangle and the common factor is $`(m/n)^{2-3b}\le1`$. Amplitudes are smallest at the upper-right corner and the distance factor differs from $`x+2y`$ by at most $`3/m`$. Bounding the product by $`x^{-s}y^{-b}`$ gives

$$
 \frac1m\sum_{d=D}^{m-1}W_{p,p+d}
 \le\mathcal N(z)+\frac{3}{m(1-s)t}<\mathcal N(z)+8/m .
$$

On the other hand $`k_d\ge k(d/m)`$. Subtracting the first term of the left-endpoint sum gives

$$
 \frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-k(z)/m>\mathcal D(z)-24/m .
$$

Since $`32/2^{23}<4\cdot10^{-6}`$ it suffices to prove the following continuum inequality.

$$
 \mathcal N(z)-(C+\gamma\Delta-\Psi)\mathcal D(z)<-4\cdot10^{-6}.
 \tag{1}
$$

### 1.1. Retaining the row-position factor

Write $`W^+_{p,d}=a_dG_d(m-1-d)`$ and $`r=m/n`$. Here $`W^+`$ is the first term of $`W`$. We can use the second term of $`W=W^+-a_dG_d(p-1)`$ separately. Under the above hypotheses, for all $`1\le D\le m-1`$,

$$
 \boxed{\displaystyle
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le \begin{cases}
 r^{2-3b}\,c_\triangle\displaystyle\sum_{d=D}^{m-1}k_d,
       &r\ge1/2,\\
 r^{2-3b}\,(c_\triangle+0.00015)\displaystyle\sum_{d=D}^{m-1}k_d,
       &1/16\le r<1/2,\\
 0.020\displaystyle\sum_{d=D}^{m-1}k_d,
       &r<1/16 .
 \end{cases}}
 \tag{1a}
$$

Thus the middle estimate works throughout $`r\ge1/16`$. The coefficient on the right is independent of $`D`$, so both sides also admit nonnegative, nondecreasing weights term by term.

**Proof.** The upper bound on $`G_d`$ gives

$$
 \frac{W^+_{p,d}}{k_d}\le r^{2t}\frac{(1-d/m)^t}{t a_d}.
$$

For $`r<1/16`$ use $`a_d\ge1,\ t\ge17/22`$ to obtain $`16^{-17/11}(22/17)<0.020`$. The last inequality is equivalent to $`1100^{11}<17^{11}16^{17}`$.

For $`r\ge1/16`$ we have $`m\ge2^{20}`$. Since $`2t\ge2-3b`$, $`r^{2t}\le r^{2-3b}`$. On $`d/m\ge3/4`$ we have $`(1-d/m)^t/t<1/2`$. If $`(d-1)/m<\delta`$ then $`d/n\le d/m\le\delta+2^{-20}<2^{-9}`$, so $`s>4/9`$ and $`Z(\delta)\ge0.6`$ give $`a_d^2\ge k(\delta+2^{-20})>0.6\cdot16>4/t^2`$. Either way $`W^+_{p,d}/k_d\le r^{2-3b}/2`$. Removing the short initial terms separately therefore leaves only $`z=(D-1)/m\in[\delta,3/4]`$.

Retaining $`r^{2-3b}`$ in the triangle conversion, the proof of §1 gives

$$
 \frac1m\sum_{d=D}^{m-1} W^+_{p,d}
 \le r^{2-3b}\{\mathcal N(z)+8/m\},\qquad
 K_m=\frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-24/m
$$

By (1) and $`c_\triangle<1`$, $`\mathcal N(z)+8/m\le c_\triangle K_m+32/m-4\cdot10^{-6}`$. For $`r\ge1/2`$ we have $`m\ge2^{23}`$, making the sum of the last two terms negative. Otherwise we still have $`\mathcal D(z)\ge 1-z\ge1/4`$, so

$$
 \frac{32}{mK_m}\le\frac{32}{2^{20}/4-24}<0.000123<0.00015 .
$$

This proves (1a).

**Combining with the reference constant.** In the [weighted triangle sum](../../ratio_next/row/README.en.md), §§1–2, set $`Y`$ to $`17/32`$ and use the [new reference table](../positive/rowref.py). For $`1000c`$ modify the [earlier table](../../ratio_break/large/rows.py) by adding to the four rows $`1000u=785,800,860,880`$ the value $`2`$, and to all other rows $`1`$. Choose a tabulated $`u`$ covering the upper bound on $`Z(Y)`$ in the current box. For $`r\ge1/16`$, $`m\ge2^{20}>16384`$, so the same quadratic substitution and suffix comparison by monotonicity of $`z_d^2`$ apply. In computing the first term $`W^+`$ retain the factor $`r^{2-b}`$ from §2 throughout. Then the reference constant $`c`$ gives

$$
 \sum_{d=D}^{m-1}W^+_{p,d}\le r^{2-b}c\sum_{d=D}^{m-1}k_d.
$$

Hence in both cases of (1a) with $`r\ge1/16`$ use $`r^{2-b}\le r^{2-3b}`$ to replace $`c_\triangle`$ by $`\min(c,c_\triangle)`$. The bound using $`c`$ still holds for boxes without a triangle-table entry. [First reference check](../positive/rows.txt) · [Second reference check](../positive/rows_plus.txt)

## 2. Retaining the shorter-distance integral

Now take $`z\in[\delta,3/4]`$. Write $`F=\sqrt U`$, $`L_-=\max(1,\ell x^{-s})`$ and $`L_+=\max(1,u x^{-s})`$. For $`x\ge\delta`$ we have $`L_-\le k\le U`$, and for $`x\ge Y`$ also $`L\le L_+\le U`$.

For the three arguments $`v=x,y,w=x+y`$ set $`q_v=k(v)/U(v)`$, replacing it only for $`v<\delta`$ by $`q_v=1`$. If $`v\in[\delta,Y)`$ then $`q_v\ge\ell/u`$, and for $`v\in[Y,1]`$ we have $`q_v\ge\max(\ell,1/U(v))`$. Call these lower bounds $`q_0(v)`$. Compare arithmetic and geometric means and take a secant of the convex function $`q^{3/2}`$ on $`[q_0(v),1]`$ **for each argument separately** to obtain

$$
 \begin{aligned}
 \frac{a(x)a(y)a(w)}{F(x)F(y)F(w)}
 &\le \frac{q_x^{3/2}+q_y^{3/2}+q_w^{3/2}}3
 \le 1-\sum_{v=x,y,w}\lambda(v)(1-q_v),\\
 \lambda(v)&=\frac13\left(\sqrt{q_0(v)}+\frac1{1+\sqrt{q_0(v)}}\right).
 \end{aligned}
$$

For $`v<\delta`$ set $`\lambda(v)=0`$. The coefficient $`\lambda`$ increases with $`q_0`$.

$$
 \begin{aligned}
 D_1(x)&=\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy,\\
 D_2(x)&=\int_z^{1-x}(2x+y)F(y)F(x+y)\,dy,\\
 D_3(x)&=\int_z^x(2x-y)F(y)F(x-y)\,dy,\\
 G(x)&=F(x)D_1(x),\\
 p_0(x)&=\lambda(x)D_2(x)/F(x),\qquad
 p_1(x)=\lambda(x)(D_1(x)+D_2(x)+D_3(x))/F(x).
 \end{aligned}
$$

Integrals over empty intervals are zero. Expressing the three contributions from $`x,y,w`$ in the same variable gives

$$
 \mathcal N(z)\le
 \int_z^1\{G-p_1(U-k)\}\,dx-\int_\delta^z p_0(U-k)\,dx .
 \tag{2}
$$

The last term matters because the outer integral starts at $`z`$ but the inner variable may be less than $`z`$.

## 3. Long-distance correction and denominator lower bound

Choose $`\mathcal D(z)\le M^+`$. When $`z\le Y`$,

$$
 \begin{aligned}
 M&\le\int_z^Y U+\int_Y^1 L_+,\qquad
 \Delta_+=\int_Y^1(k-L_+)_+\le\Delta,\\
 \eta&\ge \gamma\int_Y^1(U-L_+),\qquad g=\gamma M\ge0 .
 \end{aligned}
$$

The quantity $`\mathcal D(z)`$ may be smaller than $`M`$, but retaining the subtraction gives

$$
 -\gamma\Delta\mathcal D(z)
 \le -g\Delta_++\eta\left(\int_z^Y(U-k)+\int_Y^1(L_+-k)_+\right).
 \tag{3}
$$

Indeed $`\mathcal D(z)`$ is at least $`M`$ minus the parentheses, and $`\gamma\Delta_+\le\eta`$ applies.

On any test interval where $`z`$ can exceed $`Y`$ set $`0\le M\le\int_z^1 L_-`$ and $`\eta=0`$. Then use $`-\gamma\Delta\mathcal D(z)\le-g\int_{\max(Y,z)}^1(k-L_+)_+`$. This remains valid if part of the interval has $`z<Y`$.

For $`x\ge\max(Y,z)`$ set $`v=C-p_1(x)`$. All contributions except $`G-CU`$ are bounded above by

$$
 v(U-k)-g(k-L_+)_++\eta(L_+-k)_+
$$

Since the dependence on $`k`$ is piecewise linear, take as an upper bound $`E(x)`$

$$
 \max\left\{
 \begin{aligned}
 &-g(U-L_+),\\
 &v(U-L_+),\\
 &v(U-L_-)+\eta(L_+-L_-)
 \end{aligned}\right\}
$$

For $`\eta=0`$ use $`v(U-L_-)`$ when $`v\ge0`$ and $`\max(v,-g)(U-L_+)`$ when $`v<0`$. Drop the negative contribution on $`Y<x<z`$.

## 4. Comparing signed integrals at intermediate distances

On $`[\delta,Y]`$ we have $`U-k=x^{-s}(u-Z(x))`$. Moreover $`0\le u-Z\le u-\ell`$ and $`u-Z`$ is nonincreasing. Thus

$$
 \begin{aligned}
 P_z(x)&=x^{-s}
 \begin{cases}
 M^+\phi(x)-p_0(x),&x<z,\\
 M^+\phi(x)+C-p_1(x)+\eta,&x\ge z
 \end{cases}\\
 \int_\delta^Y P_z(x)(u-Z(x))\,dx
 &\le (u-\ell)\max_{\delta\le v\le Y}\int_\delta^v P_z(x)\,dx .
 \end{aligned}
$$

The second formula decomposes a nonnegative nonincreasing function into indicators of its upper level sets. This compares losses where $`p_1<C`$ with gains over shorter distances. Combining (2), (3) and $`\Psi\mathcal D(z)\le M^+\Psi`$, the following inequality suffices for (1).

$$
 \boxed{\int_z^1(G-CU)+\int_{\max(z,Y)}^1 E
 +(u-\ell)\max_{\delta\le v\le Y}\int_\delta^v P_z<-4\cdot10^{-6}.}
 \tag{4}
$$

This only bounds an auxiliary integral. It places no restriction on the number of breakpoints in the worst coupling itself.

## 5. Checking all starting points with integers

In the [verification](triangle.py) use $`N=4096`$ subdivisions in this section only. Denote cell $`i`$ by $`[i/N,(i+1)/N]`$ and the starting-point interval by $`L_0/N\le z\le H_0/N`$. The same 34 intervals as in the [preceding §3](../../ratio_surf/positive/triangle.en.md) cover $`[\delta,3/4]`$. Earlier endpoint and cell-average enclosures give for $`G`$ a cell-average upper bound $`I_i`$ and for $`D_j`$ pointwise lower bounds in each cell. As before $`I_i`$ also bounds averages on any right-hand subinterval of the cell.

- For the lower bound on $`p_1`$ use all three sums $`D_1+D_2+D_3`$. For $`p_0`$ use only $`D_2`$ from the same calculation. Divide both by the left-endpoint upper bound on $`F`$ and multiply by the lower bound on $`\lambda`$. Verify by integers that the square of the proposed square-root bound for $`q_0`$ does not exceed the input.
- For $`M^+`$ sum left-endpoint upper bounds starting at $`L_0`$ for $`U`$ and divide by $`N`$. If $`H_0\le NY`$, bound $`M`$ by integrating from $`H_0`$ to $`NY`$ the right-endpoint lower bounds on $`U`$ and from $`NY`$ to the end those on $`L_+`$. For $`\eta`$ use left-endpoint upper bounds on $`U`$ and right-endpoint lower bounds on $`L_+`$. If $`H_0>NY`$, obtain $`M`$ by integrating from $`H_0`$ to the end the right-endpoint lower bounds on $`L_-`$ and set $`\eta=0`$.
- For $`E`$ round $`g`$ down and $`v`$ up. Multiply positive coefficients by upper bounds on differences and negative coefficients by their nonnegative lower bounds. This bounds the maximum of the three terms in §3 from above. For $`G-CU`$ use $`I_i`$ and right-endpoint lower bounds on $`U`$.
- For $`P_z`$ form the upper bounds on the $`x<z`$ side, $`a_i`$, and on the $`x\ge z`$ side, $`b_i`$. For $`\phi`$ use the maximum in each cell before $`Y`$. Round the parentheses up and multiply according to sign by the left-endpoint upper bound or right-endpoint lower bound on $`x^{-s}`$.

If $`j=Nz`$ is an integer set $`d=N\delta,\ q=\min(j,NY)`$ and use $`A_k=\sum_{i=d}^{k-1}a_i,\ B_k=\sum_{i=d}^{k-1}b_i`$. The final maximum in (4) multiplied by $`N`$ is at most

$$
 \max\left\{ \max_{d\le k\le q}A_k,\quad
 A_q+\max_{q\le k\le NY}B_k-B_q\right\}
$$

Check (4) for all integers in $`L_0\le j\le H_0`$.

The check also covers off-grid $`z,v`$. Fix the cells containing the two variables. If they coincide, split into triangles $`z\le v`$ and $`v\le z`$. On each region the integral of cellwise constant upper bounds is affine in $`z,v`$ and thus maximal at a grid vertex. Only $`G`$ lacks a pointwise upper bound. There only the lower integration limit moves, and $`I_i`$ still bounds the average on the cell's right-hand part.

**Integer ranges.** For $`F`$ use scale $`D=50000`$ and for factors in (4) use $`S=10^6`$ as before. The same calculations of antiderivatives, amplitude bounds and triangle sums lie within $`20N^2D^2<2^{63}`$ by Cauchy–Schwarz. Scale $`a_i,b_i`$ by $`S^2`$ and cap $`x^{-s}`$ at $`44S`$ and its absolute coefficient at $`20S`$. Even combining three partial sums gives $`3\cdot2176\cdot44\cdot20S^2<2^{63}`$. For the combined maximum check a nonnegative coefficient bound $`2S`$ and, corresponding to $`\int_0^1 x^{-s}<2`$, the bound $`4NS^2`$. Multiplying by $`1000(u-\ell)\le400`$ still gives less than $`2^{63}`$. At long distances $`I_i<200`$, $`U_i<44`$, $`\eta<0.1`$, $`|v|\le 11`$ and $`g<1`$, so $`1200 S^2`$ comfortably bounds the combined terms. Thus the final sum satisfies $`(1200+4)NS^2<2^{63}`$.

**Cross-check.** A [separate calculation](check_triangle.py) verifies endpoint and antiderivative rounding by integer power comparisons and bisection. For all 49 upper endpoints it recomputes $`I_i`$ and the two coefficients on selected cells without convolution. It checks (4) for all 286 rows and all starts with a right-to-left recurrence in arbitrary-precision integers. The table and integration arrays are shared with the main verifier.

~~~sh
python -B generalN/ratio_crest/positive/rowref.py
python -B generalN/ratio_crest/row/triangle.py
python -B generalN/ratio_crest/row/check_triangle.py
python -B generalN/ratio_crest/positive/rowref.py --plus
python -B generalN/ratio_crest/row/triangle.py --plus
python -B generalN/ratio_crest/row/check_triangle.py --plus
~~~

[Verification for 227/1000](results.txt) · [Verification for 47/207](results_plus.txt). Add `--generate` to `triangle.py` only to regenerate the tables.
