# Cut sums and a dual inequality covering every sequence at large sizes

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## Theorem and verification

Let $`n=N-1\ge2^{19}`$ and $`b=221/1000`$. Assume only that $`f_j>0`$ and $`(j/(j+1))^b\le f_{j+1}/f_j\le1`$. Then

$$
 \boxed{\quad H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},
 \qquad \rho=n^{-1}\sum_{p=1}^n(f_p/f_n)^2 .\quad}
$$

We combine the [row lemma](../finite/row.en.md) with the [cut-sum lemma](../alternative/README.en.md). The key step is to treat adjacent differences of the unknown solution as nonnegative variables and eliminate them using identities from the original linear system. This removes the need to bound each component of the solution at each size.

[verify.py](verify.py) reads the nonnegative weights from the [main certificate](witness221.csv) and checks all constraints again with integers and rationals. For comparison, we also retain an [independent version](witness.csv) for $`b=0.22`$ that omits the kernel reduction.

~~~sh
python -B generalN/ratio_threshold/large/verify.py
python -B generalN/ratio_threshold/large/verify.py --base
~~~

| Version | $`b`$ | $`n_0`$ | Row constant $`c`$ | $`Y_1,Y_2`$ | Error $`e_0`$ | Regions | Empty regions | Floor of $`10^6`$ times the minimum lower bound over nonempty checks |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| Main proof | 0.221 | 524288 | 0.610 | $`1/1024,3/8`$ | $`1/160`$ | 493 | 7 | 1019 |
| Comparison | 0.220 | 1048576 | 0.607 | $`1/1024,1/16`$ | $`1/50`$ | 103 | 0 | 1809 |

Throughout, $`h=1/n,\ h_0=1/n_0,\ s=2b,\ \alpha=1-s,\ u=1-2s,\ t=1-b`$. We use $`L`$ for the graph Laplacian. The number of subdivisions in the verification is $`m=1024`$ in the text and L in the code.

## 1. Retaining the positive reflection term

We use the notation of §§1–2 of the [adjacent-ratio proof in Volume 1](../../general_coupling/ratio/README.en.md). Set $`a_p=f_p/f_n,\ k_p=a_p^2`$ and number the sites from the exit. Solve $`LF=k-\rho`$ with zero mean and write $`\nu_i=F_i-F_{i+1}\ge0`$. Let $`D=(L+\mathcal P)^{-1}`$, where $`\mathcal P`$ projects onto the mean. Define $`v_p=k_{n-p}-k_{n+1-p}`$ for $`p<n`$, $`v_n=0`$, $`\mu=h(k_1-1)`$, and $`\lambda=\rho/(\rho+\mu)`$. Up to an additive constant, $`U=\lambda(n e_n+\mathcal RF+Dv)`$. Here $`\mathcal R`$ reflects the index to $`n+1-p`$.

For $`d=q-p>0`$, put

$$
 J_{pq}=dh\,a_d a_p a_q,\qquad
 W_{pq}=a_d[G_d(n-q)-G_d(p-1)],\qquad
 G_d(l)=h^2\sum_{j=1}^l(2j+d)a_j a_{j+d}.
$$

Extend $`W`$ by symmetry and set $`\mathcal E(g)=h^2\sum_{p<q}J_{pq}(g_p-g_q)`$ and $`Q(g,w)=h^2\sum_{p<q}W_{pq}(g_p-g_q)(w_p-w_q)`$. Equation (1) of Volume 1 becomes $`H=2\mathcal E(F)-\mathcal E(U)-Q(F,F)+Q(F,U)`$. We have $`Q(F,\mathcal RF)=0`$. For each cut $`i`$, define

$$
 \begin{aligned}
 B&=\frac h2\sum_{p<n}a_p a_{n-p},\\
 J_i&=h^2\sum_{p\le i<q}J_{pq},\quad
 J_i^r=h^2\sum_{p\le i<q}J_{n+1-q,n+1-p},\\
 T_i&=h\sum_{p\le i} a_{n-p}G_{n-p}(p-1)
 \end{aligned}
$$

Then $`-\mathcal E(ne_n)=B,\ Q(F,ne_n)=\sum_i\nu_i T_i`$. We also have $`-\mathcal E(\mathcal RF)=\sum_i\nu_i J_i^r`$.

We bound the contributions from the two shifts. In the row estimate of Volume 1, §2, we have $`2^b\operatorname{sd}(k)/t^2\le2^b s/(t^2\alpha\sqrt u)<5`$, giving $`Q(F,Dv)\ge-5\mu`$. Also, $`Dv`$ is nonnegative and $`dh\,a_d\le1,\ h\sum a_q\le1/t`$, so $`\mathcal E(Dv)\le\langle a,Dv\rangle/t=\langle Da,v\rangle/t`$. The vector $`Da`$ is nonnegative. Applying the minimum principle for adjacent differences to $`L(Da)=a-\overline a`$ shows that it is nonincreasing. Its mean is at most $`1/t`$, so for $`p\ge n/2`$ we have $`(Da)_p\le2/t`$. For $`p<n/2`$ we have $`v_p\le s2^{1+s}h<2h`$. Hence

$$
 5\mu+\mathcal E(Dv)\le5 h_0^\alpha+
 \frac{2 h_0^\alpha+2h_0}{t^2}<e_0,\qquad
 \lambda\ge1-\mu\ge0.999 .
$$

Combining these estimates with the row lemma and cut-sum identity (1) gives

$$
 H\ge\lambda B-e_0-\frac{c\,\operatorname{Var}(k)}\rho
    +\sum_i\nu_i\{2J_i+\lambda J_i^r+\lambda T_i-c A_i\}.
 \tag{1}
$$

Here $`A_i`$ denotes the quantity in the cut-sum lemma, distinct from the lower bound $`A`$ on the mean introduced below.

## 2. Classifying infinitely many inputs by two values

Define $`a(x)`$ to equal $`a_p`$ at $`x=p h`$, interpolate linearly in $`\log x,\log a`$ between these points, and extend it by a constant to the left of the first point. Then $`z(x)=x^s a(x)^2`$ is nondecreasing and $`a`$ is nonincreasing. Fix bounds $`\ell_j\le z(Y_j)\le u_j`$ at two points $`Y_j`$. It follows immediately that

$$
 \max\left(1,\max_j\sqrt{\ell_j}\max(x,Y_j)^{-b}\right)
 \le a(x),\qquad
 a(x)^2\le\min\left(x^{-s},\min_j u_j\min(x,Y_j)^{-s}\right).
 \tag{2}
$$

Set $`Z=1000`$. In the code, lo and hi denote $`\ell_j,u_j`$ multiplied by $`Z`$. We cover the triangle $`0\le z(Y_1)\le z(Y_2)\le1`$ with rectangles. Starting from $`[0,1]^2`$, we bisect one axis at its integer midpoint at each step. We discard regions ruled out by the ordering constraint alone and recurse into both remaining children whenever possible. If a certificate row is available, we check the inequality on that region. If subdivision is no longer possible and no row is available, verification fails. Both regions include their common boundary.

## 3. A piecewise linear lower bound for the bracket

Index the cells of width $`1/m`$ by $`j=1,\ldots,m`$. Write $`f'_j`$ for a downward approximation to the left side of (2) at the right endpoint of a cell. In the code this is the integer amp divided by $`F_0=1280`$. With $`X=h\lceil x/h\rceil`$, we have $`a(X)\ge(1-bmh_0) f'_j\ge0.999 f'_j`$ throughout the cell, by $`(1+mh_0)^{-b}\ge1-bmh_0`$. We use the same bound on the reflected side.

**Constant term at the exit.** For a lower bound on $`\lambda B`$ we use

$$
 B_-=\frac{0.997}{2m}\sum_{j=1}^m f'_j f'_{m+1-j}
                  -\frac{h_0}{2}(f'_1)^2
$$

Indeed, $`1-X\le 1-x`$, so the amplitude in the corresponding reflected cell provides a lower bound. The final cell at $`p=n`$ contributes nothing, so we remove the corresponding part of the lower bound added earlier.

**Cut sum at the exit.** For two distinct cells $`i<j`$, let $`r=j-i`$ be their index separation. The actual grid distance $`d h`$ is at least $`(r-1)/m-h`$. Since $`x a(x)`$ is nondecreasing, $`dh\,a_d\ge (1-mh_0)(r-1)f'_r/m`$. Thus assign the cell pair weight

$$
 \frac{r-1}{m} f'_r f'_i f'_j
$$

and use zero for a pair in the same cell. Multiplying by the common factor $`\theta=1-0.003-mh_0`$ gives a lower bound. For the reflected weight replace $`f'_i f'_j`$ by $`f'_{m+1-i} f'_{m+1-j}`$. Multiply by the cell-pair area $`1/m^2`$ and sum over pairs crossing the cut. Since pairs in the same cell contribute zero, the area sum interpolates linearly as the cut moves within a cell.

**Cut sum at the entrance.** Suppose $`x`$ lies in cell $`i`$ and let $`r=m-i+1`$. Zero suffices as a lower bound in the first and last cells. If the integration variable of $`G_{n-p}(p-1)`$ lies in cell $`j`$ with $`1\le j\le i-2=m-r-1`$, its right grid endpoint is less than $`X`$. The linear weight is at least $`(2j+r-4)/m`$ and the arguments of the two amplitudes are at most $`j/m+h,(j+r)/m+h`$, respectively. The argument of the outer amplitude is at most $`r/m`$. Apart from the common factor, the resulting lower bound on the integrand for $`T_i`$ is

$$
 f'_r\,m^{-2}\sum_{j=1}^{m-r-1}(2j+r-4) f'_j f'_{j+r}.
$$

Integrate this from the left endpoint. The code explicitly removes the final term $`(2m-r-4) f'_m f'_{m-r}`$ of the two correlation sums. Integration here represents a finite sum by a function that is constant on each cell. The grid remains discrete throughout the argument.

**Loss term.** By (2a) in the cut-sum lemma, $`A_i`$ is bounded above by

$$
 I_1(x)-(1-u_j)I_{Y_j}(x)+s x h_0^\alpha,\qquad x=ih
$$

We also use the upper bound that involves only $`I_1/x`$. Dividing each expression by $`x`$ gives a nonincreasing function, since $`K_x(t)/x`$ is nonincreasing for every $`t`$. To obtain the value assigned to the right endpoint of a cell, multiply an upper bound on the ratio at the left endpoint by the right endpoint coordinate. If the left endpoint is 0, use the right limit. For $`x\le Y`$ use $`(I_1-I_Y)/x=s[(1-Y^u)/u-(1-Y^\alpha)/\alpha]`$, and for $`x\ge Y`$ use $`I_Y/x=s(x^{-s}-1)Y^\alpha/\alpha`$. The comparison version relaxes the latter to zero. Monotonicity of the ratio also allows us to retain a running minimum from the left. The upper bounds on the ratio used at both endpoints hold throughout the cell, so linear interpolation of the endpoint loss bounds still gives an upper bound.

This yields a piecewise linear lower bound $`R(x)`$ for the bracket in (1). At each node we round positive sums down and losses up. We set $`R(0)=0`$ and also check $`R(1)\ge0`$.

## 4. A dual inequality eliminating the unknown solution

Denote $`H_j=h\sum_{p\le j}(k_p-\rho)`$ from the cut-sum lemma by $`P_h(jh)`$ and interpolate linearly between the points. Interpolate $`M_h`$ in its second argument in the same way. Then

$$
 \sum_i\nu_i M_h(ih,y)=P_h(y).
$$

Choose fixed points $`y`$ among integer multiples of $`1/m`$. Divide the integers in each column of the certificate by $`10^8`$ to obtain $`v_y\ge0`$. If

$$
 R(x)\ge\sum_y v_y M_h(x,y)
 \tag{3}
$$

holds for every cut, the final sum in (1) is at least $`\sum_y v_y P_h(y)`$. With $`k_h(x)=a(X)^2`$, this quantity equals exactly

$$
 \int_0^1 V(x) k_h(x)\,dx,\qquad
 V(x)=\sum_y v_y(\mathbf1_{\{x\le y\}}-y)
$$

Here $`V`$ is constant on each cell.

### Why checking the nodes suffices for (3)

Let $`M_*`$ be the continuous cut integral with weight $`d^{-s}`$. By (4) of the cut-sum lemma, $`M_h(x,y)\le(1+1/25000)M_*(x,y)`$. On each side, $`x\le y`$ and $`x\ge y`$, $`M_*`$ is convex in $`x`$. Since $`y`$ is a node, linear interpolation of the endpoint values gives an upper bound. Indeed, for $`x<y`$ the derivative $`\int_y^1(q-x)^{-s}dq`$ is increasing, and reflection gives the other side. The comparison version uses this upper bound directly.

In the main proof we also incorporate the information at $`Y=Y_2=3/8`$. At a node $`x_j=j/m`$ put $`l=\min(x_j,y)-1/m,\ r=\max(x_j,y)+1/m`$. For interior nodes define

$$
 D_j(y)=\int_{0\le p\le l,\ r\le q\le1,\ q-p\le Y-1/m}(q-p)^{-s}\,dp\,dq .
$$

At the two end nodes set $`D_j=0`$. For any actual cut $`x`$ in either cell adjacent to $`x_j`$, this integration region crosses $`x`$ and both grid points used to interpolate at $`y`$. Indeed, the shifts of the cuts are at most $`1/m`$ and $`h`$, respectively. The actual grid distance is at most $`Y-1/m+h\le Y`$. Thus $`k_d\le u_2(dh)^{-s}`$ on the corresponding fine cell pairs. By convexity, the grid value of the pure power is at most its integral average on the fine cell pair. Apply this comparison on the whole cell pair and restrict only the integral for the reduction to the subset above.

Consequently, within each cell we can subtract $`(1-u_2)D_j(y)`$ for either endpoint node from the pure-power continuous integral interpolated at the two grid points in $`y`$. We may therefore also subtract the linear interpolation of the two reductions. The error bound in (4) of the lemma applies directly to the interpolation of the pure-power continuous integral. The resulting nodal upper bound on the kernel used on the right of (3) is

$$
 (1+1/25000)M_*(x_j,y)-(1-u_2)D_j(y) .
$$

With $`w(v)=\min(v,Y-1/m)`$ and $`P(v)=w(v)^\alpha(v/\alpha-w(v)/(1+\alpha))`$, we have $`D_j=P(1)-P(1-l)-P(r)+P(r-l)`$. This follows by using $`P(v)=\int_0^v(v-d)d^{-s}\mathbf1_{d\le Y-1/m}\,dd`$ for the double integral. Each value of $`P`$ is constructed from floors of rational powers scaled by $`10^{13}`$ and rounded down at scale $`10^9`$. The error per term is less than 2 at this latter scale. Subtracting another 12 from the sum and taking the nonnegative part therefore gives a safe lower bound. This reduces (3) to integer comparisons at $`m-1`$ nodes.

## 5. Scalar interval checks

Let $`A`$ be a positive lower bound on $`\rho`$. To compute $`A`$, round down the bound $`\max(1,0.998(f'_j)^2)`$ on $`k_h`$ in each cell, take the mean, and round down again. The least-squares representation of the variance gives

$$
 \frac{\operatorname{Var}(k)}{\rho}
 \le\frac1A\int_0^1 (k_h(x)-A)^2 dx.
$$

Thus (1) and (3) imply

$$
 H\ge B_- - e_0-\int_0^1
 \left[\frac cA(k_h-A)^2 - V k_h\right]dx .
$$

Round $`V`$ down. The expression in square brackets is convex in $`k_h`$. Cover $`[2^{-20},1]`$ by dividing each band $`[2^{-j},2^{1-j}]`$ into 2048 equal subintervals. Each subinterval lies in a single coarse cell. For $`k_h`$, use the lower bound given above and round the right side of (2) up at the left endpoint of the subinterval for the upper bound. If the lower bound exceeds the upper bound, the input region is empty. Otherwise the larger of the values of the bracket at the two endpoints gives an upper bound. Set $`\delta=2^{-20}`$. On the remaining interval $`0<x<\delta`$ check $`V\ge0`$ and use $`k_h\le u_1 x^{-s}`$ to bound the integral above by

$$
 \frac cA\left(u_1^2\frac{\delta^{1-2s}}{1-2s}+A^2\delta\right)
$$

Keeping this final interval allows us to cover arbitrarily large sizes.

## 6. Arithmetic and scope of verification

For rational powers we use floating point to propose a floor and compare integer powers to certify both sides. Numerical solutions of linear systems serve only to generate optional candidates. Verification of a saved certificate skips candidate generation. To regenerate, append `--generate` to each command. Integer comparisons determine acceptance even when the candidates differ.

The operations using NumPy signed 64-bit integers satisfy the following bounds.

- For the amplitude integers $`f`$, check $`f_j\le5F_0,\ j f_j\le mF_0,\ \sum f_j\le1.3mF_0`$. The sum on one side of the exit is at most $`mF_0(\sum f_j)^2`$. The sum of the positive terms at the entrance is at most $`2mF_0(\sum f_j)^2<2^{63}`$. The same bound applies to each correlation element. We use Python integers to combine the last three sums.
- The kernel scale is $`10^9`$ and the upper bound is positive and less than 1. The total mass of $`v`$ is restricted to less than 2000. In matrix products we split the weight integers into two parts in base $`10^4`$ and check an upper bound for each sum. We round up when combining the two parts.
- The scale for the final integral is $`S=10^5`$. We have $`k\le500 S`$ and $`S\le A S\le2S`$, and the scaled value of $`|V|`$ is at most $`2000 S`$. The numerator of the quadratic term is at most $`610(500S)^2<2^{63}`$ and the product in the linear term is at most $`2000\cdot500 S^2`$. The sum of 2048 terms after division is also less than $`3\cdot10^{14}`$. We use arbitrary-precision rational arithmetic for the endpoint integral and the combination of bands.

This check treats all admissible sequences and every $`n\ge n_0`$ with the same inequality. The [finite range](../finite/README.en.md) extends to $`589824`$ in the main proof and $`1048576`$ in the comparison version, so both versions cover $`n\ge2`$.
