# Large chains, cuts near zero and monotonicity across distances

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

We treat all $`n=N-1\ge2^{24}`$ together. For each of $`b=28/125=0.224`$ and $`b=37/165`$ and every admissible sequence we prove

$$
 H=\frac{\rho^2 f(n)c_N[f]}{2n}>\tau,\qquad
 \tau=1/1000,\quad a_j=f(j)/f(n),\quad k_j=a_j^2,\quad \rho=n^{-1}\sum_{j=1}^n k_j
$$

Run the checks below **once per exponent**. Nesting of the admissible classes gives the extension to smaller exponents.

[Row check](rows.py) · [Main check](verify.py) · [Certificate for 0.224](witness224.csv) · [Certificate for 37/165](witness_plus.csv) · [Cross-check](crosscheck.py)

## 1. Starting equations and constants

Set $`h=1/n,\ h_0=2^{-24},\ s=2b,\ \alpha=1-s,\ r=1-2s,\ t=1-b`$.
Write $`k_h(x)=k_{\lceil x/h\rceil}`$ and $`\operatorname{Var}(k)=\int_0^1(k_h-\rho)^2`$. For the graph Laplacian
$`(LF)_p=h\sum_{q\ne p} k_{|p-q|}(F_p-F_q)`$, solve $`LF=k-\rho`$ with zero mean.
The [minimum principle for gradients](../../general_coupling/ratio/README.en.md) gives $`\nu_i=F_i-F_{i+1}\ge0`$.

Put $`x_i=ih`$ and denote the total weight crossing two cuts by

$$
 M_h(x_i,x_j)=h^2\sum_{p\le\min(i,j),\,q>\max(i,j)} k_{q-p}
$$

Interpolate linearly in the second argument. Set $`G(x,y)=\min(x,y)-xy`$ and
$`P_h(y)=\int_0^y(k_h-\rho)`$. Summing the first $`j`$ rows gives

$$
 \sum_{i<n}\nu_i M_h(x_i,y)=P_h(y).
 \tag{1}
$$

The [finite-dimensional cut-sum identity](../../ratio_threshold/alternative/README.en.md) gives

$$
 \langle F,LF\rangle=\frac{\operatorname{Var}(k)}{\rho}+\sum_{i<n}\nu_i A_i,\qquad
 A_i=\sum_{j<n}(G(x_i,x_j)-M_h(x_i,x_j)/\rho)(k_j-k_{j+1}).
$$

The inner product has weight $`h`$. Use the constant exit term $`B`$ and the positive exit, reflected exit and entrance terms $`J_i,J_i^r,T_i`$ for each cut defined in the [reflection decomposition](../../ratio_threshold/large/README.en.md), §1. Set $`\mu=h(k_1-1),\ \lambda=\rho/(\rho+\mu)`$. If $`c`$ bounds the rows of the quadratic form, then

$$
 H\ \ge\ \lambda B-e_0-\frac{c\operatorname{Var}(k)}{\rho}
 +\sum_{i<n}\nu_i\left(2J_i+\lambda J_i^r+\lambda T_i-c A_i\right).
 \tag{2}
$$

Here $`c`$ is the row comparison coefficient, distinct from $`c_N[f]`$.

Take $`m=1024,\ \delta=1/m,\ \gamma=1/30000,\ e_0=1/950`$. The preparatory check uses integer comparisons of rational powers to verify

$$
 \begin{gathered}
 \mu\le h_0^\alpha<1/9000,\quad bmh_0\le\gamma,\quad
 h_0^\alpha+2\gamma< 2/10000,\qquad s\,2^{1+s}<2,\\
 \frac{2^b s}{t^2\alpha\sqrt r}<6,\qquad
 6 h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0
 \end{gathered}
$$

Thus the above $`e_0`$ covers both shift terms in (2).

Define $`a(x)`$ by log–log linear interpolation of $`(jh,a_j)`$, with a constant extension over $`x<h`$.
Then $`Z(x)=x^s a(x)^2`$ is nondecreasing and $`a(x)`$ is nonincreasing.
Set $`Y_1=\delta,\ Y_2=Y=17/32`$ and partition the domain according to $`\ell_j\le Z(Y_j)\le u_j`$.
For every $`0<x\le1`$,

$$
 \max(1,\max_j \ell_j \max(x,Y_j)^{-s})\le a(x)^2
 \le\min(x^{-s},\min_j u_j\min(x,Y_j)^{-s}).
 \tag{3}
$$

The right side is nonincreasing, so it also bounds $`k_h(x)`$ from above.

**Row comparison.** In the proof of the [previous weighted row lemma](../../ratio_next/row/README.en.md), §§1–3, change the distance from $`3/8`$ to $`17/32`$ and use $`\bar b=9/40`$ for this comparison alone.
Since $`b\le\bar b`$, the same $`a_j`$ satisfy this weaker constraint and $`Y^{2\bar b}a(Y)^2\le Z(Y)\le u_2`$. The distance factor in that lemma becomes

$$
 B_U(w)=\min\{w^{1-\bar b},\sqrt U\max(w^{1-\bar b},w/Y^{\bar b})\}.
$$

Choose $`U`$ as the smallest tabulated value at least $`u_2`$. The earlier location enters only through monotonicity of this factor and the fact that $`Y`$ is a subdivision point. Triangle pairing, negativity on the last quarter and the variation estimate for right-endpoint sums are unchanged.
Use $`8192`$ subdivisions, weight position $`1000/8192`$ and short-row cutoff $`16384`$ to check [all 26 rows](rows.txt). This gives, for $`n\ge65536`$, $`Q(F,F)\le c\langle F,LF\rangle`$.
The two integers in each entry represent $`1000U,1000c`$, respectively.

## 2. Bounding the total loss in the first cell

The [cut-sum lemma](../../ratio_threshold/alternative/README.en.md) (2b) applies for $`0<s<1/2`$ and $`u_j\ge Z(h)\ge h^s`$.
$`K_x(v)=\min(x,v)(\max(x,v)^\alpha-\max(x,v))`$,
Set $`I_y(x)=\int_0^y K_x(v)s v^{-1-s}\,dv`$.

$$
 \frac{A_i}{x_i}\le D(x_i),\qquad
 D(x)=\min_{j=1,2}\frac{I_1(x)-(1-u_j)I_{Y_j}(x)}x,\qquad
 \frac{I_1(x)}x=\frac{s^2}{\alpha r}(1-x^r).
$$

Since $`K_x(v)/x`$ is nonincreasing in $`x`$, so is $`D`$.
For $`0<x\le\delta`$ each $`(I_1-I_{Y_j})/x`$ is constant. Since $`u_1\le u_2`$,

$$
 D(x)\le D(\delta)+\frac{s^2 u_2}{\alpha r}(\delta^r-x^r).
 \tag{4}
$$

For the right side, fix the index $`j`$ attaining the minimum in $`D(\delta)`$.

At each node $`j/m`$ of the polygonal upper bound on $`A_i`$, round $`D(\max(1,j-1)/m)`$ up and multiply by $`j/m`$. Assign zero at the origin. From the second cell onward, the ratios at both endpoints dominate $`D`$ throughout the cell. Only the first cell needs a separate allowance for the second term in (4).
Indeed, $`x_i\le y`$ implies $`M_h(x_i,y)\ge x_i(1-y)`$ by $`k_d\ge1`$ and linear interpolation. By (1) and (3), for $`0<y\le\delta`$,

$$
 \sum_{x_i\le y}\nu_i x_i \le\frac{P_h(y)}{1-y}
 \le\frac{u_1 y^\alpha}{\alpha(1-\delta)} .
$$

Thus, using $`\delta^r-x_i^r=\int_{x_i}^\delta r y^{r-1}\,dy`$, the amount to deduct separately in (2) is

$$
 \frac{c s^2 u_2}{\alpha r}
 \sum_{x_i\le\delta}\nu_i x_i(\delta^r-x_i^r)
 \le E=\frac{c u_1u_2 s^2\,\delta^{\alpha+r}}
                 {\alpha^2(\alpha+r)(1-\delta)}.
 \tag{5}
$$

This estimate needs no lower bound on $`h`$. The code replaces the initial entries in the cut array by the following values and subtracts the upper bound on $`E`$ once from the constant term.

For the three positive terms follow the [cell-sum derivation](../../ratio_threshold/large/README.en.md), §3, and the [previous explanation of the factors](../../ratio_next/large/README.en.md), §2. Let $`f'_j`$ be the square root of the left side of (3) at $`x=j/m`$ rounded down. The true lattice amplitude is at least $`(1-\gamma) f'_j`$. Accounting for losses in the two shifted amplitudes and $`\lambda`$ gives a common factor $`0.9998-mh_0`$ for the three cut terms. This constructs a piecewise linear bound $`R(x)`$ for the parentheses in (2). For the constant part use

$$
 B_0=\frac{0.9998}{2m}\sum_{j=1}^m f'_j f'_{m+1-j}
       -\frac{h_0}{2}(f'_1)^2-E
$$

In other words, $`\lambda B+\sum_i\nu_i(\cdots)\ge B_0+\sum_i\nu_i R(x_i)`$.

## 3. Interpolating a continuous upper bound in the distance

Here $`M_g(x,y)`$ denotes the integral over $`0\le p\le\min(x,y),\ \max(x,y)\le q\le1`$ of $`g(q-p)`$. Write $`M_*`$ for the case $`g(d)=d^{-s}`$.

$$
 z_+(d)=\min\{1,u_2\max(1,(d/Y)^s)\},\qquad
 g(d)=d^{-s}z_+(d).
$$

Both $`g`$ and $`d^{-s}-g(d)`$ are nonincreasing. Indeed, to the left of $`Y`$ we have $`(1-u_2)d^{-s}`$ and to the right $`[d^{-s}-u_2Y^{-s}]_+`$, with continuity at $`Y`$. Thus $`M_g`$ and $`M_*-M_g`$ are convex in each variable on intervals that do not cross the other cut. For example, when $`x<y`$ the derivative in the first variable is $`\int_y^1 g(q-x)dq`$, which is nondecreasing.

Take a pair of lattice cells with lattice distance $`d_0`$ and within-cell distance $`d`$. Then $`d_0\le d+h`$ and the relative growth of $`z_+`$ satisfies

$$
 z_+(d_0)\le (1+h/Y)^s z_+(d)\le(1+\varepsilon)z_+(d),\qquad
 \varepsilon=s h_0/Y
$$

We can disregard the null set $`d=0`$. Since $`d_0`$ is the mean distance across the cell pair, Jensen's inequality for the pure power and (3) give

$$
 k_{d_0/h}\le z_+(d_0)d_0^{-s}
 \le z_+(d_0)\operatorname{avg} d^{-s}
 \le (1+\varepsilon)\operatorname{avg} g(d).
$$

Hence at pairs of lattice points $`M_h\le(1+\varepsilon)M_g`$.

Take $`y`$ to be an integer multiple of $`\delta`$. If it lies between actual lattice points, interpolate from those endpoints. The first argument $`x_i`$ is a lattice point and cannot lie in the interior of that interval. By convexity of $`M_*-M_g`$, the interpolation excess for $`M_g`$ is at most the excess for the pure power. By the [interpolation estimate](../../ratio_threshold/alternative/README.en.md), §2.2, set

$$
 e=\max\left\{
 \frac{h_0^{1+\alpha}}{2\alpha\delta(1-\delta)},
 \frac{s h_0^2}{2(\delta/2-h_0)^{1+s}},
 \frac{s h_0^2}{4\delta(1/4-h_0)^{1+s}}\right\}
$$

Then the excess is at most $`e M_*`$. We check $`(1+\varepsilon)(1+e)<1+1/25000`$, so

$$
 M_h(x_i,y)\le M_g(x_i,y)+ M_*(x_i,y)/25000 .
$$

The right side is itself convex in $`x`$ on each coarse cell, which permits linear interpolation of the endpoint upper bounds.

**Node calculation.** Split into 16 bands, namely $`d\le17/32`$ and $`(k-1)/32<d\le k/32`$ for $`18\le k\le32`$. On each band bound $`z_+(d)`$ by its value at the right endpoint. To bound $`M_g`$ from above, subtract from $`M_*`$ the pure-power integral on each band times $`1-z_+(k/32)`$. In the [earlier antiderivative](../../ratio_next/large/README.en.md), §3, take $`w=\min(v,k/32)`$ and use the rectangle determined by the cut positions. Thus, setting $`l=\min(x,y),\ R_0=\max(x,y)`$,

$$
 P(v)=w^\alpha\left(\frac v\alpha-\frac w{1+\alpha}\right),\qquad
 \int_{q-p\le k/32}(q-p)^{-s}\,dp\,dq
 =P(1)-P(1-l)-P(R_0)+P(R_0-l)
$$

The integral is over the rectangle just specified. At scale $`10^9`$, bound the error in each $`P`$ by less than 2. For a lower bound on each band difference subtract 24 and take the positive part.
We **interpolate the continuous upper bound first** and then split into distance bands at nodes. This requires no convexity for a kernel with a step multiplier.

Write the node upper bounds as $`\overline M(x_j,y)`$, using $`x_j=j/m`$ here only. For the nonnegative certificate weights $`v_y`$ verify at every node that

$$
 \sum_y v_y\overline M(x_j,y)\le R(x_j)
$$

Applying interpolation, $`\nu_i\ge0`$ and then (1) gives

$$
 H\ge B_0-e_0+\int_0^1 V(x)k_h(x)\,dx-\frac{c\operatorname{Var}(k)}{\rho},
 \qquad V(x)=\sum_y v_y(\mathbf1_{x\le y}-y).
 \tag{6}
$$

We may round $`V`$ down.

## 4. Reducing the loss from choosing sequences independently at different distances

Following the [earlier variance argument](../../ratio_next/large/README.en.md), §4, assume $`H\le\tau`$. Let $`A`$ be a positive lower bound on $`\rho`$ and $`D_0`$ a lower bound on $`B_0-e_0-\tau+\int V k_h`$. Choosing $`0\le g_0\le\max(0,D_0)/A`$ gives by (6)

$$
 \frac{c\operatorname{Var}(k)}{\rho}
 =\frac{c\operatorname{Var}(k)}{A}
 -\frac{\rho-A}{A}\frac{c\operatorname{Var}(k)}{\rho}
 \le \frac cA\int(k_h-A)^2-g_0(\rho-A).
$$

Hence under this assumption

$$
 H\ge B_0-e_0-\int_0^1\Phi_x(k_h(x))\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g_0(w-A).
 \tag{7}
$$

For $`A`$ average the rounded-down lower bounds $`\max(1,0.9999(f'_j)^2)`$ on squared amplitude in each coarse cell. This follows from $`1-2\gamma>0.9999`$.
Set $`\eta=2^{-20}`$. On $`[\eta,1]`$ split each of 20 dyadic intervals into 2048 equal parts. Each subinterval lies in one coarse cell. Evaluate the right side of (3) at the left endpoint of the subinterval. For $`D_0`$ use the sign of $`V`$ to select the appropriate endpoint for $`k_h`$. For the ordinary upper integral bound use the larger endpoint value by convexity of $`\Phi_x`$.

**Additional integral bound.** On $`I=[1/1024,1/8]`$ put $`X=h\lceil x/h\rceil`$. Then $`X`$ is nondecreasing and $`Y_1\le X\le Y_2`$. Thus

$$
 k_h(x)=X^{-s}z(x),\qquad z(x)=Z(X)\ \text{is nondecreasing},\qquad
 \ell_1\le z(x)\le u_2.
$$

For each subinterval $`C`$ compute $`p_C\le X^{-s}\le q_C`$. Use the left endpoint raised to $`-s`$ as the upper bound and the right endpoint raised to $`-s`$ times $`1-mh_0`$ as the lower bound. The latter follows from $`x\ge1/m`$ and $`(1+mh_0)^{-s}\ge1-mh_0`$.
For each $`z\in\{\ell_1,u_2\}`$ bound the following quantity from above.

$$
 L_C(z)=\max\{\Phi_x(p_C z),\Phi_x(q_C z)\}
$$

Round products down at the lower end and up at the upper end before comparing them. When $`\ell_1<u_2`$, set $`\theta(x)=(z(x)-\ell_1)/(u_2-\ell_1)`$. By convexity of $`\Phi_x`$,

$$
 \Phi_x(k_h(x))\le(1-\theta(x))L_C(\ell_1)+\theta(x)L_C(u_2).
$$

On the right we may replace $`L_C`$ by the computed upper bound. The function satisfying $`0\le\theta\le1`$ is nondecreasing and
$`\theta(x)=\int_0^1\mathbf1_{\theta(x)>v}\,dv`$. For fixed $`v`$ this indicator selects a single interval at the right. The upper bound on the integral is therefore

$$
 \max_z\left\{\int_{I\cap\{x\le z\}}L_C(\ell_1)\,dx+
              \int_{I\cap\{x>z\}}L_C(u_2)\,dx\right\}.
 \tag{8}
$$

Here $`C`$ is the subinterval containing $`x`$. It suffices to test the maximum at subinterval boundaries. For $`\ell_1=u_2`$ use the same constant throughout. On $`I`$ take the smaller of the ordinary bound and (8). A single switch suffices only for **bounding the integral in (7)**. This gives no conclusion about the number of breakpoints of a worst sequence for the original $`c_N`$.

On $`0<x<\eta`$ check $`V=V_1\ge0`$ and use zero in the integral for $`D_0`$. We have $`0<k_h\le u_1 x^{-s}`$. Under $`c u_1\eta^{-s}\ge A(2c+V_1+g_0)`$, the right endpoint gives the larger value of $`\Phi_x`$. The upper bound on the integral is

$$
 \frac{c u_1^2}A\frac{\eta^r}{r}
 -(2c+V_1+g_0)u_1\frac{\eta^\alpha}{\alpha}
 +(c+g_0)A\eta.
$$

If the condition cannot be verified, omit the negative term. This covers the full interval down to zero.

## 5. Certificates and rounding

The [row constants](rows.txt) apply for $`n\ge65536`$. The main verification covers $`0\le Z(Y_1)\le Z(Y_2)\le1`$ by rectangles on the integer scale $`0,\dots,1000`$. When bisecting a rectangle, check both halves and discard only combinations excluded by ordering. A box is empty if the lower bound on $`k_h`$ exceeds its upper bound on any subinterval. Otherwise check the right side of (7).

|Exponent|Certificate boxes|Empty boxes|Boxes improved by (8)|Minimum conditional lower bound rounded down|
|---|---:|---:|---:|---:|
|$`28/125`$|487|6|471|0.00100731|
|$`37/165`$|1542|6|1526|0.00101081|

Thus for either exponent every nonempty box contradicts $`H\le0.001`$. The [finite-size proof](../finite/README.en.md) covers $`b\le0.230`$ through $`n=2^{24}`$. Hence for every $`n\ge2`$ we have $`H>0.001`$.

For rational powers use floating point to propose a floor and compare integer powers to certify it. Replay skips the linear solves used to propose weights. The scale is $`10^9`$ for cuts, $`10^8`$ for weights and $`S=10^5`$ for the final integral.

- Check the same constraints as in [ranges for convolutions and sums of products](../../ratio_threshold/large/README.en.md), §6. Use amplitude scale $`1280`$, cut-kernel upper bound $`1`$ and total weight bound $`2000`$. Split the weights in two to evaluate sums of products.
- On $`[\eta,1]`$ we have $`k_h<550,\ |V|\le2000,\ 1\le A\le2,\ g_0\le5`$. The quadratic numerator is at most $`599(550 S)^2`$ and the linear product at most $`2000\cdot550 S^2`$, both within signed 64-bit range. For each band check the sum of 2048 terms via the count times the maximum absolute value.
- For (8) order intervals from left to right and convert lengths to integers with denominator $`2^{31}`$. For the two arrays using the lower and upper endpoints of $`L_C`$ and the ordinary cost array, check that twice the maximum absolute value times the total integer width is below $`2^{63}`$ before maximizing prefix sums. Use Python integers for the final difference of upper bounds. Coefficient selection and aggregation over bands use rational comparisons.

Besides the [main verification log](results.txt), [cross-check 1](crosscheck.txt) and [cross-check 2](crosscheck_plus.txt) recheck, for each exponent, coverage of 500,500 ordered unit boxes, 1,194,864 distance-band integral components and power enclosures on the 14,336 subintervals of the switching region. They compute sums of weighted products with Python integers and check (8) by separate prefix and suffix sums. The checks share some routines, including the amplitude and cut calculations, with the main verifier.

~~~sh
python -B generalN/ratio_break/large/rows.py
python -B generalN/ratio_break/large/verify.py
python -B generalN/ratio_break/large/verify.py --plus
python -B generalN/ratio_break/large/crosscheck.py
python -B generalN/ratio_break/large/crosscheck.py --plus
~~~

Add `--generate` to the corresponding `verify.py` command only to regenerate certificates.
