# Covering arbitrary central variations by superposing intervals

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Application to all sizes](../README.en.md) · [Reference functions and residuals](../lower/README.en.md) · [Interval arithmetic](interval.en.md) · [Results](replay.txt)

Set $`b=229/1000,\ s=2b,\ q=1-b,\ \delta=1/1024`$. Let $`\widetilde F(1)=1`$ and $`\log\widetilde F(x)=\int_x^1\alpha(t)\,dt/t,\ 0\le\alpha\le b`$. Write $`\widetilde P=\widetilde F^2,\ Z(x)=x^s\widetilde P(x)`$. We prove

$$
 \left.
 \begin{array}{l}
 \alpha=b\quad (0,1/750),\qquad \alpha=0\quad (0.998,1),\\
 Z(\delta)>0.54,\qquad Z(1/4)-Z(\delta)<0.125
 \end{array}
 \right\}
 \quad\Longrightarrow\quad \boxed{H[\widetilde F]>0.015}.
 \tag{1}
$$

Exponent equalities hold almost everywhere. The exponent need not be binary and the number and locations of switches are unrestricted.

## 1. Using the geometry of the level sets

For $`i=54,\ldots,99`$ take $`i/100\le Z(\delta)\le(i+1)/100`$. The tabulated $`u>1/4`$ satisfies
$`i/100-10^{-6}<c_0=u^s\le i/100`$. Define the reference profile and relative change by

$$
 F(x)=\left(\frac{u}{\min(x,u)}\right)^b,\qquad P=F^2,\qquad
 p=\widetilde P/P-1
$$

Since $`Z`$ is nondecreasing and constant on $`(0,\delta)`$, we have $`p\ge0`$. The function $`p`$ increases weakly through $`u`$ and decreases weakly thereafter, vanishing on $`[0.998,1]`$. From $`4^s<1.887`$ and $`\widetilde P(u)\le\widetilde P(1/4)`$,

$$
 w=\max p\le m=\min(1/c_0-1,\ 1.887(i/100+0.135)-1),\qquad
 p(0+)\le m_0=(i+1)/(100c_0)-1 .
$$

Bound $`p(x)`$ above for $`x<u`$ by $`M(x)=m`$ and for $`x\ge u`$ by $`M(x)=\min(m,x^{-s}-1)`$. At each height $`0<y<w`$,

$$
 p(x)=\int_0^w h_y(x)\,dy,\quad
 h_y=\mathbf1_{[a,d]},\qquad
 0\le a\le u\le d\le0.998,\quad y\le M(d).
$$

Here $`[a,d]`$ is the closure of $`\{x:p(x)\ge y\}`$. If $`a=0`$ then $`y\le m_0`$. Otherwise $`a\ge\delta`$ and $`P(a)(1+y)\ge 1+w`$. The last relation follows from $`\widetilde P(a)\ge\widetilde P(u)`$. We even relax nesting between levels and use lower bounds over all permitted intervals.

## 2. Expressing the unknown solution through two residuals

Use §2 of the [continuum variation notation](../../ratio_wave/variation/README.en.md). Denote reflection by $`\mathcal R`$ and write $`A=\int P,\ C=I/A,\ U=L_W,\ Q(f,g)=\langle f,Ug\rangle`$. Here $`L`$ is the Laplacian for the distance kernel $`P(|x-y|)`$. Write $`z,\lambda`$ for the [reference primal and adjoint trial functions](../lower/README.en.md) $`v,l`$, both mean zero. Hold both and the endpoint value $`z_1`$ fixed below.

$$
\begin{aligned}
 D&=Lz-P+A,\qquad D(1)=A(1+z_1)-1-\langle\mathcal RP,z\rangle,\\
 Y&=-T-2e+\mathcal Re+2Uz,\qquad R=L\lambda+Y+C\mathcal RP,\\
 H_F[z]&=B+\langle T,z-z_1\rangle+\langle 2e-\mathcal Re,z\rangle-Q(z,z),\\
 J&=H_F[z]+C D(1)-\langle\lambda,D\rangle .
\end{aligned}
$$

For the reference profile impose $`D(1)=0`$ to select $`z_1`$. The table gives $`J\ge J_-`$ and $`\|D\|_2\le\epsilon,\ \|R\|_2\le\eta`$, with $`J_-`$ in Hlo and $`\epsilon,\eta`$ in Rhi and Rlhi.

Tildes denote the same definitions with only the profile changed. For every profile $`D,R`$ have zero mean. The difference of the exact primal solution from the trial solution is $`-L^{-1}D`$, with endpoint difference $`-(D(1)+\langle\mathcal RP,L^{-1}D\rangle)/A`$. Substitution and quadratic expansion give the identity

$$
 H[\widetilde F]=\widetilde J+
 \langle\widetilde R,\widetilde L^{-1}\widetilde D\rangle
 -\widetilde Q(\widetilde L^{-1}\widetilde D,\widetilde L^{-1}\widetilde D)
 \tag{2}
$$

On the mean-zero space $`\widetilde L\ge1`$.

## 3. Distributing the three factors over levels

In the triple products for $`B,T,e,W`$ write $`r_j=\sqrt{1+p_j}`$ for each argument. For $`B`$ include the unchanged endpoint factor. By $`r_j\ge1`$ and the arithmetic-geometric mean inequality,

$$
 \sum_j(r_j-1)\le\prod_jr_j-1\le\frac13\sum_j(r_j^3-1).
$$

Interpolating both endpoint expressions with the same fraction represents the middle difference exactly as $`\sum_j\theta_j p_j`$. This choice is symmetric in the arguments and satisfies

$$
 \ell(p_j)=\frac1{1+r_j}\le\theta_j\le
 E(p_j)=\frac{1+r_j+r_j^2}{3(1+r_j)} .
$$

When the endpoints agree use the lower coefficients. Quantities built by multiplying the original product by $`\sum_j\theta_j h_y(x_j)`$ are denoted by $`\delta_y T,\delta_y e,\delta_y U,\delta_y I,\delta_y Y`$ and so on. In $`W`$ cancel the common integral using identical coefficients. This ensures $`\int\delta_yY=-\delta_y I`$ at each height. All interchanges follow from $`p\le m`$ and absolute integrability of the reference products.

Set $`k_y=P h_y,\ g_y=\int k_y,\ d_y=\int k_y(1+z_1-\mathcal Rz)`$ and let $`L_{k_y}`$ denote the distance-kernel Laplacian. Then $`\widetilde D(1)=\int_0^w d_y\,dy`$ and

$$
\begin{aligned}
 c_y&=(\delta_y I-\widetilde Cg_y)/A,\qquad
 \widetilde C-C=\int_0^w c_y\,dy,\\
 D_y&=L_{k_y}z-k_y+g_y,\\
 R_y&=L_{k_y}\lambda+\delta_yY+\widetilde C\mathcal R k_y+c_y\mathcal RP .
\end{aligned}
$$

The quantities $`D_y,R_y`$ also have mean zero, and their height integrals equal $`\widetilde D-D,\widetilde R-R`$. Enclose $`\widetilde C`$ in $`[0.5,0.600]`$. For the upper endpoint use §5 of the [row reference constants](../../ratio_tide/positive/rows.en.md) at $`u=1,z=0`$ with $`N_0(0)=\widetilde I,\ D_0(0)=\widetilde A`$. For the lower endpoint linear terms of the triple product give $`\widetilde I\ge1/2+1.5\int(\widetilde F-1)`$. Indeed, writing $`\sigma(l)=|\{\widetilde F^2>l\}|`$, we have $`l^{1/s}\sigma(l)`$ nonincreasing for $`l\ge1`$. The similarly ordered product inequality under $`l^{-1/s}dl`$ yields

$$
 \frac{\int(\widetilde F-1)}{\widetilde A-1}
 =\frac{\int_1^\infty \sigma(l)/(2\sqrt l)\,dl}{\int_1^\infty \sigma(l)\,dl}
 \ge\frac{1-s}{2-s}>\frac13
$$

The constant profile can be checked directly.

For $`a=0`$ write the distance kernel as $`P`$ minus the remaining right part, canceling singular terms in both residuals. Specifically, setting $`v_y=D_y-\mathbf1_{a=0}D,\ l_y=R_y-\mathbf1_{a=0}R`$ gives

$$
 \widetilde D=(1+p(0+))D+\int_0^w v_y\,dy,\qquad
 \widetilde R=(1+p(0+))R+\int_0^w l_y\,dy .
 \tag{3}
$$

## 4. Lower bound on the trial functional

Denote the [trial density](../lower/README.en.md) in §2 by $`D_v(x)`$. Taking all $`\theta_j`$ equal to $`1/2`$ and including the linear change in $`P`$ gives, at fixed $`C`$, the log-amplitude derivative of $`J`$ in direction $`h_y/2`$. At the reference profile $`D(1)=0`$, so no derivative of $`C`$ enters the density formula. Thus

$$
 \widetilde J\ge J_-+\int_0^w
  \left[\underbrace{\tfrac12\int_a^d D_v(x)dx}_{\mathrm{lin}}
       +\underbrace{(\widetilde C-C)d_y}_{\mathrm{ep}}
       -\mathrm{cost}\right]dy .
 \tag{4}
$$

Over $`[a,d]`$ take an upper bound on absolute triple-product contributions at fixed argument $`x`$.
Multiply this by $`\max(1/2-\ell(M(x)),E(M(x))-1/2)`$ and integrate to define cost. For absolute contributions use the sum of Bhi, TEhi, Qhi and Qrhi. For $`a=0`$ handle the left endpoint cost and linear integral [separately](interval.en.md). Since $`d\le0.998`$ we omit the invalid right endpoint columns.

## 5. Bounding the signed quadratic form

For any real $`f\in L^2`$ we prove $`\widetilde Q(f,f)\le\gamma\langle f,\widetilde L f\rangle`$ with the following coefficients.

|$`i`$|54–60|61–65|66–75|76–99|
|---|---:|---:|---:|---:|
|$`\gamma`$|0.71|0.70|0.68|0.66|

The [integer check](energy.py) uses $`n=256`$ equal cells with zero-based indices $`j,k`$. Let $`t`$ denote the smallest $`i`$ for each table column. On a cell pair we have $`X=\widetilde F(|x-y|)\ge f_{jk}`$ and

$$
 f_{jk}=\max\left(1,\sqrt{t/100-10^{-6}}\left(\frac{|j-k|+1}n\right)^{-b}\right).
$$

When $`j+k<n`$ and $`\widetilde W`$ is positive, bound the integral weights above by a pure power to obtain

$$
 \widetilde W\le Xg_{jk},\qquad
 g_{jk}=\frac{[(1-j/n)(1-k/n)]^q-(jk/n^2)^q}{q}.
$$

This uses the derivative of $`(t(t+d))^q/q`$ and shifts endpoints to the left cell boundaries. The same bound applies when the kernel is negative. When $`j+k\ge n`$ all product factors are at least 1, giving $`\widetilde W\le1-(j+k)/n`$. Thus the lower bound on $`\gamma\widetilde P(|x-y|)-\widetilde W`$ in the first case is $`\min_{X\ge f_{jk}}(\gamma X^2-g_{jk}X)`$ and in the second $`\gamma f_{jk}^2+(j+k)/n-1`$.

Scale the downward-rounded bounds by $`10^7`$ to obtain integer matrix $`K`$. All row sums are positive and $`\mathrm{diag}(K\mathbf1)-K+10^7\mathbf1\mathbf1^T`$ is positive definite. Divide the latter by $`n10^7`$ and multiply by $`S^2,\ S=256\cdot10^5`$. We verified that subtracting integer matrix $`LL^T`$ leaves a strictly diagonally dominant matrix with positive diagonal entries. Floating-point factorization only proposes $`L`$. Integer comparisons verify the direction of power bounds. Row sums control cellwise mean-zero components, the matrix test handles cell constants, and the constant direction lies in the Laplacian kernel. This proves the quadratic form bound.

## 6. Squaring only once over heights

For the reference kernel $`P(\max(x,y))`$ let the Laplacian be $`L_0`$. Then $`\widetilde L\ge L_0\ge1`$ on the mean-zero space. Set $`m_F=xP(x)+\int_x^1 P`$ and $`\|f\|_*^2=\langle f,L_0^{-1}f\rangle`$. By §2 of [the interval-average subtraction isometry](../../ratio_crest/sensitivity/lower.en.md) and integration by parts, for mean-zero $`f`$,

$$
 \|f\|_*^2=\int_0^1\frac{f^2}{m_F}
       +\int_0^1\frac{(\int_0^x f)^2}{x}\,d(1/m_F).
$$

The correction in (2) is bounded below by $`-\|\widetilde D\|_*\|\widetilde R-\gamma\widetilde D\|_*`$. Combine both residuals before estimating.

Split $`[0,m]`$ into 48 equal intervals. For the one containing $`w`$ denote the upper endpoint by $`h`$. Fill $`(w,h)`$ with empty layers, setting $`v_y,l_y,\mathrm{lin},\mathrm{ep},\mathrm{cost}`$ to zero there. By (3),

$$
 X_y=\|v_y\|_*+(1+h)\epsilon/h,\qquad
 Y_y=\|l_y-\gamma v_y\|_*+(1+h)(\eta+\gamma\epsilon)/h
$$

the respective integrals bound the two norms above. For any $`r>0`$ bound the product by a sum of squares and use integral Cauchy–Schwarz on each to obtain

$$
 \boxed{
 H[\widetilde F]\ge J_-+
 \int_0^h\left[\mathrm{lin}+\mathrm{ep}-\mathrm{cost}
       -\frac h2\left(rX_y^2+Y_y^2/r\right)\right]dy .}
 \tag{5}
$$

For each $`w`$ interval split $`[0,h]`$ into 192 equal parts. In each height interval minimize the lower endpoint of the bracket over all endpoint pairs compatible with Section 1 and the empty layer. Use each $`r=0.8,1,1.2,1.4,1.6,1.8,2`$ **uniformly across heights** and take the largest result after integration. Check the minimum over 48 cases per reference profile. Among the 46 cases the smallest output, for $`i=70`$, was about $`0.015938039`$. The unrounded lower endpoints were directly checked to exceed $`0.0151`$, proving (1).
