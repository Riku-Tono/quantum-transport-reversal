# Positivity for every large size

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Let $`b=223/1000,\ n=N-1\ge 2^{20}`$. For every positive sequence satisfying $`(j/(j+1))^b\le f_{j+1}/f_j\le1`$ for all $`1\le j<n`$,

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\tau,\qquad
 \rho=\frac1n\sum_{p=1}^n k_p,\quad a_p=f_p/f_n,\quad k_p=a_p^2,\quad \tau=1/1000 .
$$

[Certificate](witness223.csv) · [Verification code](verify.py) · [Execution record](../verification.txt)

We follow the [previous large-size proof](../../ratio_threshold/large/README.en.md), with three changes. We choose the row constant according to the amplitude, bound cut sums in 21 distance bands, and improve the mean estimate using the variance term forced by the hypothesis $`H\le\tau`$. The last change determines the sign.

## 1. Starting from the finite sum

Set $`h=1/n,\ h_0=2^{-20},\ s=2b,\ \alpha=1-s,\ r=1-2s,\ t=1-b`$. The [cut-sum lemma](../../ratio_threshold/alternative/README.en.md) denotes our exponent $`r`$ by $`u`$. Number sites from the exit and let $`F`$ be the mean-zero solution of $`LF=k-\rho`$. Here $`L`$ is the graph Laplacian with weights $`h k_{|p-q|}`$. The [minimum principle in §1 of the first chapter](../../general_coupling/ratio/README.en.md) gives $`\nu_i=F_i-F_{i+1}\ge0`$.

Let $`M_h(x,y)`$ be the sum of weights $`h^2 k_{q-p}`$ crossing both cuts $`x=ih,y=jh`$, with linear interpolation in the second argument. For $`k_h(x)=k_{\lceil nx\rceil}`$ we have

$$
 P_h(y)=\int_0^y(k_h(x)-\rho)\,dx,\qquad
 \sum_i\nu_i M_h(ih,y)=P_h(y).
$$

The equality follows by summing the first $`j`$ rows. Put $`G(x,y)=\min(x,y)-xy`$. Equation (1) of the cut-sum lemma reads

$$
 \langle F,LF\rangle=
 \frac{\operatorname{Var}(k)}{\rho}+\sum_i\nu_i A_i,\quad
 A_i=\sum_{j<n}\big[G(ih,jh)-M_h(ih,jh)/\rho\big] (k_j-k_{j+1}).
$$

The inner product and variance use uniform probability on the $`n`$ points.

The reflection identity in [§1 of the previous proof](../../ratio_threshold/large/README.en.md) and [the present row lemma](../row/README.en.md) give

$$
 H\ge \lambda B-e_0-\frac{c\,\operatorname{Var}(k)}{\rho}
 +\sum_i\nu_i\{2J_i+\lambda J_i^r+\lambda T_i-c A_i\}.
 \tag{1}
$$

Here $`B=\tfrac h2\sum_{p<n} a_p a_{n-p}`$, $`J_i,J_i^r`$ are the cut sums for the exit and reflected exit terms, and $`T_i`$ is the entrance cut sum. Put $`\mu=h(k_1-1),\ \lambda=\rho/(\rho+\mu)`$. We may take the error $`e_0=1/250`$. Indeed, the checker first verifies

$$
 \mu\le h_0^\alpha<1/2000,\quad
 \frac{2^b s}{t^2\alpha\sqrt r}<5,\quad
 s2^{1+s}<2,\qquad
 5h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0
$$

Substitute these into the two shift estimates of the earlier §1.

The previous cut-sum lemma states $`b\le0.222`$, so we check the range required here. The finite-dimensional identities and §§1.1–1.3 of that lemma require only $`0<s<1/2`$, which holds. The same applies to Jensen's inequality between grid points and the proof of linear interpolation in §2. We replace the last three numerical bounds. Set $`m=1024,\ \delta=1/m`$. Every $`y`$ used here lies in $`[\delta,1-\delta]`$. Bounds on rational powers verify that the maximum of the following three quantities is less than $`1/25000`$.

$$
 \frac{h_0^{1+\alpha}}{2\alpha\delta(1-\delta)},\qquad
 \frac{s h_0^2}{2(\delta/2-h_0)^{1+s}},\qquad
 \frac{s h_0^2}{4\delta(1/4-h_0)^{1+s}} .
$$

The previous factor $`1+1/25000`$ thus remains valid in the interpolated pure-power upper bound for $`M_h`$.

## 2. Classifying the sequences and bounding the cut coefficients

Define $`a(x)`$ by log–log linear interpolation of the grid values $`a_p`$ and constant extension to the left of the first point. Then $`Z(x)=x^s a(x)^2`$ is nondecreasing. At $`Y_1=1/1024,\ Y_2=3/8`$ suppose $`\ell_j\le Z(Y_j)\le u_j`$. We cover the entire region $`0\le Z(Y_1)\le Z(Y_2)\le1`$. Select the smallest row in the [table of row constants](../row/README.en.md) whose parameter is at least $`u_2`$ and use $`c`$ from the column for $`b=0.223`$.

Both bounds below follow by monotonicity.

$$
 \max(1,\max_j \ell_j\max(x,Y_j)^{-s})
 \ \le a(x)^2\le\
 \min(x^{-s},\min_j u_j\min(x,Y_j)^{-s}).
 \tag{2}
$$

Let $`f'_j`$ be the square root of the left side at $`x=j/m`$ rounded down. The shift toward the right endpoint is at most $`h_0`$, so the grid amplitude in the cell is at least $`(1-bmh_0)f'_j\ge(1-1/4000)f'_j`$. Since $`\lambda\ge1-1/2000`$,

$$
 \lambda B\ge B_-=\frac{0.999}{2m}\sum_{j=1}^m f'_j f'_{m+1-j}
 -\frac{h_0}{2}(f'_1)^2.
$$

For the lower bound $`R(x)`$ on the expression in parentheses use the cell sums from [the previous §3](../../ratio_threshold/large/README.en.md) with two changes.

- Use the common factor $`1-0.001-mh_0`$ for the positive exit and entrance sums. For an exit pair $`l`$ cells apart, monotonicity of $`x a(x)`$ allows $`(1-mh_0)(l-1) f'_l/m`$ as the distance factor. Each of the other two amplitudes loses at most $`1/4000`$. At the entrance, the outer amplitude is at least the lower bound at the right cell endpoint, so again only two amplitudes need shift allowances.
- For $`A_i`$ use (2b) of the cut-sum lemma. We may take the minimum of $`I_1(x)-(1-u_j)I_{Y_j}(x)`$ and $`I_1(x)`$ as the upper bound. Since $`u_j\ge Z(h)\ge h^s`$, there is no extra grid error. Dividing each expression by $`x`$ gives a nonincreasing function. The previous interpolation therefore still applies, using an upper bound for the ratio at the left endpoint in the coefficient at the right endpoint.

## 3. Bounding cut sums by distance

Let $`M_*`$ be the continuum integral for the same cuts with distance raised to the power $`-s`$ as weight. The coordinate $`y`$ is an integer multiple of $`1/m`$. At an interior node $`x_j=j/m`$ put $`l=\min(x_j,y)-1/m,\ R_0=\max(x_j,y)+1/m`$ and define

$$
 D_j(Y)=\int_{0\le p\le l,\ R_0\le q\le1,\ q-p\le Y-1/m}
 (q-p)^{-s}\,dp\,dq .
$$

In this section only write $`Y_k=k/32`$ for $`k=12,\ldots,32`$, taking $`D_j(Y_{11})`$ equal to zero by convention. Since $`Z(3/8)\le u_2`$ and $`a`$ is nonincreasing, every grid distance $`d\le Y_k`$ satisfies $`Z(d)\le u_2(Y_k/(3/8))^s`$. Set

$$
 \xi_k=[1-u_2(Y_k/(3/8))^s]_+,\qquad
 \overline M_j(y)=(1+1/25000)M_*(x_j,y)
   -\sum_{k=12}^{32}\xi_k\big[D_j(Y_k)-D_j(Y_{k-1})\big].
 \tag{3}
$$

At both endpoint nodes use zero as the upper bound. At every actual grid point $`x`$, the value $`M_h(x,y)`$ is at most the linear interpolation of the two adjacent $`\overline M_j`$.

**Proof.** If the actual cut $`x`$ lies in a coarse cell adjoining $`x_j`$, every pair in the integration domain crosses $`x`$ as well as both grid points used to interpolate $`y`$. Whenever $`q-p\le Y_k-1/m`$ in this domain, the corresponding fine-grid distance is bounded by $`q-p+h\le Y_k`$. If a fine-cell pair intersects several distance bands, we may use the largest $`\xi_k`$ among them for the whole cell pair. First bound the grid value of the pure power by the average over the **entire fine-cell pair**. Then restrict the integral subtracted in each band to its intersection with the pair, using the smaller coefficient for that band. This order avoids changes in the mean distance on a subdomain.

The correction is common to both grid points used in the second argument, so it survives interpolation. The corrections from the nodes on either side of the true cut are both valid, and we can subtract their linear interpolation. For the pure-power part use the error in §1 and convexity of $`M_*(x,y)`$ in $`x`$ on each of the two sides $`x\le y,\ x\ge y`$. This proves (3).

With $`w=\min(v,Y-1/m)`$, compute $`D_j(Y)`$ from

$$
 P(v)=w^\alpha(v/\alpha-w/(1+\alpha)),\qquad
 D_j(Y)=P(1)-P(1-l)-P(R_0)+P(R_0-l)
$$

Round $`w^\alpha`$ down at scale $`10^{13}`$ and $`P`$ down at scale $`10^9`$. Each term has error below 2 in the latter units. A difference of two $`D_j`$ values involves eight terms, so subtract 24 and take the positive part. In $`\xi_k`$, round the power of the ratio up to reduce the amount subtracted.

For the nonnegative certificate weights $`v_y`$ check $`R(x_j)\ge\sum_y v_y\overline M_j(y)`$ at every node. By interpolation and $`\nu_i\ge0`$, the last sum in (1) is at least $`\sum_y v_y P_h(y)`$. Thus

$$
 H\ \ge\ B_--e_0+\int_0^1 V(x) k_h(x)\,dx
               -\frac{c\,\operatorname{Var}(k)}{\rho},\qquad
 V(x)=\sum_y v_y(\mathbf1_{\{x\le y\}}-y).
 \tag{4}
$$

We can now round $`V`$ downward.

## 4. Using variance under a small-value hypothesis

Let $`A`$ be a positive lower bound for $`\rho`$ and $`D`$ a lower bound for $`B_--e_0-\tau+\int V k_h`$. If $`H\le\tau`$, then (4) implies

$$
 \frac{c\,\operatorname{Var}(k)}{\rho}\ge\max(0,D).
$$

Choose $`0\le g\le\max(0,D)/A`$. An identity and the least-squares representation of variance yield

$$
 \begin{aligned}
 \frac{c\,\operatorname{Var}(k)}{\rho}
 &=\frac{c\,\operatorname{Var}(k)}{A}
   -\frac{\rho-A}{A}\frac{c\,\operatorname{Var}(k)}{\rho}\\
 &\le\frac cA\int (k_h-A)^2-g(\rho-A).
 \end{aligned}
$$

Under the same hypothesis,

$$
 H\ge B_- -e_0-\int_0^1 \Phi_x(k_h(x))\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g(w-A).
 \tag{5}
$$

Therefore **if the right-hand side of (5) exceeds $`\tau`$, the hypothesis leads to a contradiction**. The conditional bound on each region need not hold for $`H`$ without that hypothesis. The bound on $`D`$ is calculated from (2) and the certificate independently of any lower bound on $`H`$.

### Bounds on the integrals

In each coarse cell round the lower bound $`\max(1,0.9995(f'_j)^2)`$ for $`k_h`$ downward. Round the mean of these bounds down again to obtain $`A`$. Set $`\eta=2^{-20}`$. On $`[\eta,1]`$ divide each dyadic interval $`[2^{-j},2^{1-j}]`$ into 2048 equal parts. Each subinterval fits in a coarse cell. Evaluate the right side of (2) at the left endpoint, rounding upward. If the lower bound exceeds this upper bound, the region is empty.

For the lower bound on $`\int Vk_h`$ choose the appropriate endpoint according to the sign of $`V`$. By convexity of $`\Phi_x`$, comparing both endpoints bounds the maximum.

On $`0<x<\eta`$ check $`V=V_1\ge0`$ and use zero as the lower bound for $`\int Vk_h`$. Here $`w=k_h(x)\le u_1 x^{-s}`$ and

$$
 \Phi_x(w)=\frac cA w^2-(2c+V_1+g)w+(c+g)A.
$$

If $`c u_1\eta^{-s}\ge A(2c+V_1+g)`$, the right endpoint gives the larger value on $`[0,u_1 x^{-s}]`$. Use the integral upper bound

$$
 \frac cA u_1^2\frac{\eta^r}{r}
 -(2c+V_1+g)u_1\frac{\eta^\alpha}{\alpha}
 +(c+g)A\eta
$$

If this condition cannot be verified, discard the negative term. Neither case requires an upper bound on $`n`$.

## 5. Integer checks and conclusion

In the [checker](verify.py) the scale factors are $`P=10^9`$ for cut coefficients, $`U=10^8`$ for weights and $`S=10^5`$ for scalars. Round $`g`$ down at scale $`S`$. Use the integer bounds of the previous §6. For the distance-band correction each component is less than $`P`$ with multiplier at most $`10^9`$. The new linear term is handled within the checked ranges $`|V|\le2000,\ g\le5,\ k_h\le500`$. The last bound on $`k_h`$ applies only on $`[\eta,1]`$. Before summing 2048 terms, verify that the largest absolute value times the number of terms fits in a signed 64-bit integer. Combining bands, integrating near the origin and checking rounding use Python integers and rational arithmetic.

Bisect rectangles on the integer scale $`0,\ldots,1000`$. Follow both branches, discarding only parts excluded by the ordering constraint. When a region has no matching certificate row the checker bisects it again and stops if the region remains uncovered and cannot be split. Floating-point calculations propose the saved weights. The proof rechecks nonnegativity and the integer inequalities. Verification solves no linear systems.

Of the 658 regions, three are empty. The minimum conditional bound on the other 655 exceeds $`0.00105196`$. The minimizing rectangle is $`[796,798]\times[796,804]`$ divided by $`1000`$. Hence $`H\le0.001`$ leads to a contradiction in every nonempty region. Since the [finite-range proof](../finite/README.en.md) covers sizes through $`n=2^{20}`$, the theorem holds for every integer $`n\ge2`$.

~~~sh
python -B generalN/ratio_next/row/weighted.py
python -B generalN/ratio_next/large/verify.py
python -B generalN/ratio_next/large/crosscheck.py
~~~

Only add `--generate` to `verify.py` to regenerate the weights. This writes to the same CSV file.

The [additional check](crosscheck.py) shares inputs such as the amplitudes and cut coefficients with the main check. It reevaluated 1,568,259 distance-band integral components with a separate distance-density formula, checked the weighted sums of products with Python integers and recomputed scalar integrals with a common dyadic denominator. It also verified coverage of all 500,500 unit squares at the finest scale. See the [output](crosscheck.txt).
