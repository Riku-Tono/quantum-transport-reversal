# Arbitrary changes in the interior at the critical exponent

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md)

[Main proof](../README.en.md) · [Trial functions and quadrature errors](trial.en.md) · [Interval check](verify.cpp) · [Coverage check](run.py) · [Full output](replay.txt)

Set $`b=b_*,\ s=2b,\ \delta=1/1024,\ a_0=.998`$. For $`G(1)=1,\ \log G(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b`$, define

$$
 Z(x)=x^sG(x)^2,\quad t=Z(\delta),\qquad
 T_0=\int_\delta^{u_*}(b-\alpha)\frac{dx}x+
      \int_{u_*}^{a_0}\alpha\frac{dx}x
$$

The quantity $L+P$ in the [local theorem](../near/README.en.md) is $`T_0`$ here. We will prove

$$
 \boxed{\left.
 \begin{array}{l}
 \alpha=b\ \text{a.e. on }(0,.01),\quad
 \alpha=0\ \text{a.e. on }(a_0,1),\\
 t>.561,\quad t\le.66\ \Longrightarrow\ Z(1/4)-t<.114,\\
 T_0\ge.029
 \end{array}
 \right\}\quad\Longrightarrow\quad H[G]>0 .}
 \tag{1}
$$

The condition $t>.561$ in the second row is unconditional. The exponent in the interior may be any admissible measurable function.

## 1. Two reference profiles chosen by the coefficient at the left end

Set $V=t^{1/s}$, so $`V\le a_0`$. Write the profile with breakpoint $r$ as $`F_r(x)=(r/\min(x,r))^b`$. Locate $V$ between adjacent positions $`u_i,u_j`$ in the [table](summary.csv), with final right endpoint $`u_{1000}=1`$. Each $`u_i`$ satisfies $`i/1000-2\cdot10^{-6}<u_i^s\le i/1000`$, starting at $i=560$. **The positions in the table determine where consecutive intervals meet.** With $`u=u_i,\ c=u^s,\ F=F_u,\ P=F^2`$, put

$$
 p=G^2/P-1,\qquad \bar p=F_V^2/P-1,\qquad
 c_0=t/c-1,\quad m_0=j/(1000c)-1 .
$$

Since $Z$ is nondecreasing and $G$ is nonincreasing, $`0\le\bar p\le p`$. On the initial interval of length $.01$ both functions have the same value $`c_0\le m_0`$. Both are nondecreasing up to $u$, nonincreasing thereafter, and zero on $`[a_0,1]`$.

The peak $w=p(u)$ is at most $1/c-1$. When $`j\le660`$, the fact that $u>1/4$ and (1) also give $`w\le4^s(j/1000+.115)-1`$. We bound the profile under the assumption $`w\le m`$, covering the whole possible range. Set $M(x)=m$ for $x<u$ and $`M(x)=\min(m,x^{-s}-1)`$ for $`x\ge u`$. Then $`p(x)\le M(x)`$. Taking $`t_*=u_*^s`$ also gives

$$
 T_0=2\log G(u_*)+\tfrac12\log(t_*/t),\qquad
 p(u_*)\ge\left[
 \frac{(1+r+r^2/2+r^3/6)\sqrt{c/t_*}}{\max(1,c/t_*)}-1
 \right]_+
 \quad (0\le r\le T_0).
 \tag{2}
$$

The check uses one of the values $0,.024,.029$ for $r$.

At each height $0<y<w$, the function $`h_y=\mathbf1_{\{p\ge y\}}`$ is the indicator of an interval $[a,d]$. The endpoints have no effect on the integral. We have $`p=\int_0^w h_y\,dy`$, with the following necessary conditions.

$$
 \begin{gathered}
 0\le a\le u\le d\le a_0,\qquad
 y\le M(d),\quad 1+y\ge (1+w)(u/d)^s,\\
 a=0\ \Longrightarrow\ y\le c_0,\qquad
 a>0\ \Longrightarrow\ a\ge .01,\quad 1+y\ge (1+w)/P(a).
 \end{gathered}
$$

The right constraint follows from $`Z(d)\ge Z(u)`$ and the left from $`G(a)\ge G(u)`$. Every layer below the lower bound in (2) contains $`u_*`$. The layers of $`\bar p`$ for $`y<c_0`$ are $`[0,x_y]`$, where $`x_y=V/(1+y)^{1/s}\in[u,V]`$. Thus the contribution of $`p-\bar p`$ on layers with $a=0$ is confined to $`[x_y,d]`$.

## 2. An identity for fixed trial functions

Use the notation of [Continuum variation, §2](../../ratio_wave/variation/README.en.md). Let $`\mathcal R`$ denote reflection and $`\mathcal L`$ the Laplacian with distance kernel $P$. Set $`U=L_W,\ Q(v,v)=\langle v,Uv\rangle`$ and $`A=\int P,\ C=I/A`$. Choose [mean-zero trial functions](trial.en.md) $`z,\lambda`$ and fix the endpoint value $`z_1`$ as well.

$$
 \begin{aligned}
 D&=\mathcal Lz-P+A,& D(1)&=A(1+z_1)-1-\langle\mathcal RP,z\rangle,\\
 Y&=-T-2e+\mathcal Re+2Uz,& R&=\mathcal L\lambda+Y+C\mathcal RP,\\
 H_F[z]&=B+\langle T,z-z_1\rangle+\langle2e-\mathcal Re,z\rangle-Q(z,z),\\
 J&=H_F[z]+C D(1)-\langle\lambda,D\rangle .
 \end{aligned}
$$

Impose $D(1)=0$ only for the reference profile $F$. Let $`\epsilon,\eta`$ bound $`\|D\|_2,\|R\|_2`$ there. The table gives a lower bound Hlo for the true value, so

$$
 J\ge J_-=\mathrm{Hlo}-\epsilon(\eta+1.30\epsilon).
$$

A subscript $G$ changes only the profile. Since $`D_G,R_G`$ have mean zero, we take the inverse on that space. The [residual formula including the endpoint, §2](../../ratio_reef/central/README.en.md) gives

$$
 H[G]=J_G+\langle R_G,\mathcal L_G^{-1}D_G\rangle
 -Q_G(\mathcal L_G^{-1}D_G,\mathcal L_G^{-1}D_G).
 \tag{3}
$$

Distribute the change in each triple product among its three arguments. For $`r_i=\sqrt{1+p_i}`$ we have
$`\sum(r_i-1)\le\prod r_i-1\le\sum(r_i^3-1)/3`$. Use the same interpolation fraction between the two bounds for all three arguments to write

$$
 \prod r_i-1=\sum_i\theta_i p_i,\qquad
 \ell(p_i)=\frac1{1+r_i}\le\theta_i\le E(p_i)=\frac{1+r_i+r_i^2}{3(1+r_i)} .
$$

Keep the coefficients attached to the same arguments under permutations. Include the endpoint 1 in $B$. Write $`\delta_y I,\delta_yY`$ and similar expressions for the quantities obtained by multiplying each product by $`\sum_i\theta_i h_y(x_i)`$. Cancel common terms of $W$ first.

For $`k_y=P h_y,\ g_y=\int k_y`$ define

$$
 \begin{aligned}
 d_y&=\int k_y(1+z_1-\mathcal Rz),& c_y&=(\delta_y I-C_G g_y)/A,\\
 D_y&=\mathcal L_{k_y}z-k_y+g_y,&
 R_y&=\mathcal L_{k_y}\lambda+\delta_yY+C_G\mathcal R k_y+c_y\mathcal RP,\\
 v_y&=D_y-\mathbf1_{a=0}D,& l_y&=R_y-\mathbf1_{a=0}R.
 \end{aligned}
$$

The bound $`C_G\in[.5,.605]`$ follows from the [distribution comparison, §3](../../ratio_reef/central/README.en.md) and the [row bound](../../ratio_peak/slope/README.en.md). Each residual has mean zero by $`\int\delta_yY=-\delta_y I`$. Integration over height yields

$$
 \begin{aligned}
 D_G(1)&=\int d_y\,dy,\quad C_G-C=\int c_y\,dy,\\
 D_G&=(1+c_0)D+\int v_y\,dy,\qquad
 R_G=(1+c_0)R+\int l_y\,dy .
 \end{aligned}
 \tag{4}
$$

On layers containing the origin we subtract $D,R$ to cancel the singular part of the distance kernel. All exchanges of integrals follow from boundedness of $p$, the condition $4b<1$ and absolute integrability of the original products.

## 3. Completing two squares

For every real function use $`|Q_G(v,v)|\le\gamma\langle v,\mathcal L_G v\rangle`$. The same estimate holds on replacing $G$ by $`F_V`$. In the [integer check](energy.py), select the largest starting index that does not exceed $i$.

|Starting index $`i_0`$|540|610|660|760|830|900|940|
|---|---:|---:|---:|---:|---:|---:|---:|
|$`\gamma`$|.72|.71|.69|.67|.65|.63|.62|

As in the [quadratic form check, §5](../../ratio_reef/central/README.en.md), use 256 subintervals. At distance $x$ bound the amplitude below by $`\max(1,\sqrt{i_0/1000-.000002}\,x^{-.229})`$ and use $x^{-.23}$ for the integral upper bound. Check positivity of row sums and strict diagonal dominance after factoring the integer matrix. Reflection reverses the sign of $W$ and preserves the distance kernel, giving both sides of the bound.

Let $`\mathcal L_0`$ be the Laplacian with kernel $`P(\max(x,y))`$. On the mean-zero subspace, $`\mathcal L_G,\mathcal L_{F_V}\ge\mathcal L_0\ge1`$. Write $`m_F=xP(x)+\int_x^1P`$. Then [§6 of the same proof](../../ratio_reef/central/README.en.md) gives

$$
 \|f\|_*^2=\langle f,\mathcal L_0^{-1}f\rangle
 =\int_0^1\frac{f^2}{m_F}+
 \int_0^1\frac{(\int_0^x f)^2}{x}\,d(1/m_F).
$$

Take $`\xi=1.7`$. Subtracting and adding back $`\xi D_G`$ in the correction in (3) gives

$$
 H[G]-J_G\ge-\frac{\|R_G-\xi D_G\|_*^2}{4(\xi-\gamma)},\qquad
 (C_G-C)D_G(1)\ge-\frac{(D_G(1)-4(C_G-C))^2}{16}.
$$

The first inequality completes the square in $`\mathcal L_G^{-1}D_G`$. Let $h$ be the upper endpoint of the bin containing $w$ and set all layer quantities to zero on $(w,h)$. By (4) and the integral Cauchy–Schwarz inequality, the total loss from these two terms is at most $`\int_0^h E_y\,dy`$, where

$$
 E_y=h\left\{\frac{(d_y-4c_y)^2}{16}
 +\frac{\big(\|l_y-\xi v_y\|_*+(1+h)(\eta+\xi\epsilon)/h\big)^2}
 {4(\xi-\gamma)}\right\}.
 \tag{5}
$$

The trial error is distributed over the empty layers as well.

## 4. Two estimates for the direct term

Put $`J_G^0=J_G-(C_G-C)D_G(1)`$. This fixes the endpoint coefficient at $C$. Let $`D_v`$ be the [trial density in §3](trial.en.md) and let $`B_v`$ bound the sum of the absolute contributions of the triple products there.

### Comparison from the left tabulated position

The terms with $`\theta_i=1/2`$ and the first-order change in squared amplitude give $`D_v/2`$. Hence

$$
 J_G^0\ge J_-+\int_0^h A_y\,dy,\qquad
 A_y=\frac12\int_a^d D_v-\int_a^d B_v\max\{1/2-\ell(M),E(M)-1/2\}.
 \tag{6}
$$

On an empty layer take $`A_y=0`$. At uncertain endpoints count all negative contributions and only the positive contributions certain to be included.

When $a=0$, apply the [total integral identity, §2](../../ratio_reef/central/interval.en.md) to the linear term to obtain

$$
 \int_0^d D_v\ge 3J_- -4\epsilon-B+2C-\int_d^1 D_v
$$

The upper bound on the last three cells is $.12$. Add $`.38\min(m,m_0)`$ to the error budget on the initial segment $`[0,\delta]`$. Indeed, $`\max\{1/2-\ell(p),E(p)-1/2\}\le p/8`$, with $`p=c_0`$ here. In the absolute contribution estimate in the same section we can take $`\|z\|_2\le1.8,\ |z_1|\le1,\ |z(1-x)|\le2`$. We have $`\int_0^\delta F<.0063,\ \int_0^\delta P<.044`$, giving $`\int_0^\delta F|z|<.52`$. The quantity $`8\|z\|_2^2`$ for the quadratic term remains at most 48, giving a total of

$$
 .0063(1+49\cdot2.62+2.6+16\cdot3.5\cdot2.45)+1.002(1.04+.0126)<3 .
$$

For $`u\ge.666198`$, the [sign of the position derivative](../../ratio_reef/stationary/README.en.md) gives $`S_F(u)\ge0`$. We may then use a second lower bound,

$$
 \tfrac12\int_0^u D_v\ge-120\epsilon-20\eta
$$

and add the linear lower bound on $[u,d]$. To see this, let $`z^*,\lambda^*`$ be the true primal and adjoint solutions and take the energy norm of $`\mathcal L`$. The norm of $`v=z-z^*`$ is at most $`\epsilon`$ and its endpoint difference is at most $`3.5\epsilon/A`$. The norm of $`z^*`$ is at most $3.5$. From $`\mathcal L(\lambda-\lambda^*)=R-2Uv`$ the adjoint difference is at most $`\eta+2.6\epsilon`$. In the logarithmic direction $`\mathbf1_{x<u}/2`$, take $`k=P\mathbf1_{x<u}`$. We have $`|\dot W|\le1.95P`$, $`|\dot T|\le1.95\mathcal RF`$, $`|\dot I|\le1.65`$ and $`|\dot e|\le1.5 AF`$. Thus the difference in direct terms with the primal solution held fixed is bounded by

$$
 (1.95\sqrt A+1.65\cdot3.5+4.5 A\sqrt A+1.95(7+\epsilon))\epsilon
$$

The endpoint difference is at most $`2\cdot.605\cdot3.5\epsilon`$. By $`\mathcal L_k\le\mathcal L\le4A`$ and $`\|\lambda\|_2\le2.2`$ the adjoint contribution differs by at most
$`7(\eta+2.6\epsilon)+2.2\sqrt{4A}\epsilon`$. Round the sum upward.

### Comparison from the position matching the coefficient at the origin

Use a bar for quantities at $`F_V`$ and set $`c_X=\min(m,m_0)`$. For $`0\le y\le c_0`$ inspect boxes with $`a=0,\ d=x_y\in[u,V]`$. Let $`m_D,m_R`$ bound $`\|\bar v_y\|_*,\|\bar l_y+\gamma\bar v_y\|_*`$, respectively, and let $`D_b,C_b`$ enclose $`\bar d_y,\bar c_y`$, respectively, together with zero. An **upper bound** on the correction in (3) is $`\|\bar D\|_*\|\bar R+\gamma\bar D\|_*`$. Hence

$$
 \bar J^0\ge B_-:=h_-
 -[(1+c_X)\epsilon+c_Xm_D][(1+c_X)(\eta+\gamma\epsilon)+c_Xm_R]
 -c_X^2\sup(D_bC_b).
 \tag{7}
$$

Here $`h_-`$ is a lower bound on the true value of $`H[F_V]`$. The [quadratic bound](../../ratio_tide/global/README.en.md) gives $.04$ times the squared distance between $[u,(j/1000)^{1/s}]$ and $[.666197,.666198]$. By [monotonicity](../../ratio_reef/stationary/README.en.md), we may also take Hlo at the actual right endpoint $`u_j`$ when $`j\le829`$ or the left endpoint $`u_i`$ when $`u\ge.666198`$. Use the larger applicable bound.

Expand the difference of three-factor products around $`\bar p`$ using $`(p_i-\bar p_i)/(1+\bar p_i)`$. The coefficient of $`p_i-\bar p_i`$ equals that of §2 multiplied by $`\prod_j\sqrt{1+\bar p_j}/(1+\bar p_i)`$, giving

$$
 \frac{\ell(M(x_i))}{\sqrt{1+c_X}}\ \le\ \theta'_i\ \le\
 (1+c_X)E(M(x_i)).
$$

Replace the coefficient range in (6) by these endpoints. Only when $a=0$, restrict the integral to $`[x_y,d]`$. Call the resulting quantity $`B_y`$. Then $`J_G^0\ge B_-+\int_0^h B_y\,dy`$. Since $`x_y`$ is uncertain, count negative terms and costs starting at $u$. Count positive terms only on cells guaranteed to lie at or to the right of $(j/1000)^{1/s}$.

## 5. Checking the full range

Take the larger of the two comparisons **after integrating over height**.

$$
 \boxed{ H[G]\ge\max\left\{
 J_-+\int_0^h(A_y-E_y)\,dy,\quad B_-+\int_0^h(B_y-E_y)\,dy
 \right\}.}
$$

The [verifier](verify.cpp) divides $[0,m]$ into 192 equal bins. For each peak bin it divides $[0,h]$ into 384 equal parts. At each height it minimizes each lower endpoint over all endpoint boxes potentially consistent with §1. A layer below the lower edge of the peak bin cannot be empty. Discard bins whose upper edge falls below (2). Widen the height range of each endpoint box outward. Capping a lower bound at 5 cannot increase it.

In units of $1/1024$, the grid starts at $0,0,1,2,4,8$, then merges multiples of 16 greater than 8 with multiples of a chosen step of 8, 12 or 16. Append any positions from $1016,1020,1022,1024$ still to be reached. Reserve $[0,0]$ for a left endpoint of zero. For $a>0$ skip boxes that cannot reach $.01$. Right endpoint boxes extend at most to $1022/1024$. The indicator for the distance kernel, forward integrals of the three factors, endpoint cell signs and power moments, integration by parts for the norm and the error $10^{-7}$ on nonnegative cumulative sums follow [Interval arithmetic, §§3–5](../../ratio_reef/central/interval.en.md).

For noninteger powers, bring the mantissa $z$ into $.99<z<2.01$ and enclose $`\log z`$ using the series of $`2\operatorname{atanh}((z-1)/(z+1))`$ through degree 45. Enclose $`\log 2`$ in $[.6931471805599451,.6931471805599456]$, which follows from the same series. Divide the exponential argument by 16, check its absolute value is below $.7$, evaluate through degree 21 and square four times. Add $`\pm10^{-20}`$ for truncation in each series, since $2(.336)^{47}/(47(1-.336^2))$ and $3(.7)^{22}/22!$ are smaller. Use binary64 round-to-nearest without contraction or reassociation. Expand endpoints of the four basic operations and square roots outward by $`10^{-15}|x|`$ plus an absolute error allowance.

The [driver](run.py) covers 31 intervals. On the first pass choose $m$ as the smaller of $.999$, which covers every peak, and the bound from §1. Round the right edge of the last bin lacking a positive lower bound upward in units of $10^{-6}$. For indices 820, 825, 830, 835 and 840 subdivide again with $m=.045$ to cover this remainder. The other 26 intervals need no subdivision. The final two columns of the [record](replay.txt) give the remaining width in millionths and the smallest displayed lower bound among the accepted bins to its right. Intermediate negative values are bounds before subdivision. The remaining width reaches zero at every position. The smallest displayed bound on the accepted regions is about $`9.955\cdot10^{-6}`$. The sign test precedes rounding for decimal display. This establishes (1).
