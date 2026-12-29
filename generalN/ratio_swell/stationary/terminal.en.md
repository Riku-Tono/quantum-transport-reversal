# Lower bound on sensitivity at the start of a constant tail

**English** · [日本語](terminal.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use the notation of the [origin analysis](origin.en.md). For $`0<u<1`$ with $`F=1`$ on $`[u,1]`$ and $`M\le M_c(u)`$ we prove $`S(u)>0.1u`$ regardless of shape or number of switches. Here $`u`$ need not be the last switch itself. The constant case is known, so assume $`k>0`$.

## 1. Two solution comparisons

Let $`L`$ be the Laplacian with distance kernel $`P(|x-y|)`$ and $`L_0`$ the one with kernel $`P(\max(x,y))`$. Set $`g=P-1,\ a_u(x)=\mathbf1_{x<u}`$. Let $`L_h`$ be the Laplacian with distance kernel $`h(d)=\mathbf1_{d>u}`$.

As in the [breakpoint derivative](../../ratio_tide/global/README.en.md), use a dot for differentiation along $`F\exp(\theta a_u)`$ and set $`w=\dot z`$. Since $`\dot P=2(P-h)`$,

$$
 Lw=2(a_u-u+L_h z). \tag{1}
$$

Take $`z,w`$ and the solution $`v`$ of $`L_0 v=P-A`$ all with mean zero. All three are nonincreasing.

We verify this monotonicity and the following inequality. Put $`m_L(t)=\int_0^t P+\int_0^{1-t}P`$. For a nonincreasing function $`j`$, in the sense of measures,

$$
 -d(Lj)\ \le\ m_L(-dj).
 \tag{2}
$$

Indeed, for a left indicator $`j=\mathbf 1_{x<t}`$ the function $`Lj`$ is nondecreasing on both sides of the jump and has jump magnitude $`m_L(t)`$. Nonnegative superposition gives (2). The same argument works for the kernel $`P(\max(x,y))`$ with its corresponding row sum. Hence $`I_{\rm op}-L/6`$ and $`I_{\rm op}-L_0/6`$ preserve monotone decrease. On the mean-zero space both Laplacians are bounded below by 1 and their kernel row sums are at most $`2.6`$. By the geometric series their inverses also preserve monotone decrease, as in the [existing monotonicity proof](../../ratio_tide/branch/README.en.md). For $`L_h`$ the kernel is nondecreasing in distance, so $`L_h`$ itself preserves monotone decrease. This can also be checked on left indicators. Thus the right side of (1) is nonincreasing. In particular for the differences of $`z,w`$ we may use

$$
 -dz\ge \frac{-dP}{m_L},\qquad -dw\ge \frac{-d(Lw)}{m_L}
$$

The endpoint value of $`w`$ is given by the corresponding row of (1). Its right side is continuous except at $`u`$, and we include the jump of $`w`$ in the measure.

**Comparison by averages.** For every nonincreasing test function $`j`$ we have

$$
 \langle j,z\rangle\le\langle j,v\rangle .
$$

Indeed, if $`L_0 i=j-\int j`$ then $`i`$ is also nonincreasing. Comparison of the kernels gives $`\langle i,L_0z\rangle\le\langle i,Lz\rangle=\langle i,L_0v\rangle`$. In particular,

$$
 \langle z,Lz\rangle\le\langle v,L_0v\rangle,\qquad
 \langle z,L_hz\rangle\le\langle v,L_hv\rangle,\qquad
 \int_0^u z\le(1-u)k. \tag{3}
$$

For the middle inequality use $`L_hz,L_hv`$ in succession. The last follows from $`v=1-A=-k`$ on $`x>u`$.

## 2. Amplitude distribution and energy

Use the [interval average identity](../../ratio_crest/sensitivity/lower.en.md) with notation $`\mathcal Jj=j-x^{-1}\int_0^xj`$. On the mean-zero space $`\mathcal J`$ is an isometry and $`\mathcal J L_0 j=m_0\mathcal Jj`$, with $`m_0=xP(x)+\int_x^1P`$. Take a cap $`m\ge M`$ and use $`\sigma,q`$ of §1 of the [amplitude distribution analysis](origin.en.md) to get

$$
 -x\mathcal JP=q(P(x)),\qquad m_0=A-q(P(x)).
$$

Thus

$$
 \begin{aligned}
 \langle v,L_0v\rangle&=-k^2+\int_1^{m^2}
 \left[\frac{A^2}{(A-q(l))^2}-1\right]dl,\\
 \|v\|_2^2&=-k^2+\int_1^{m^2}\frac{2Aq(l)}{(A-q(l))^3}\,dl . \tag{4}
 \end{aligned}
$$

Indeed, for $`j=1,2`$ set $`\phi_j(y)=y^2/(A-y)^j`$. The corresponding left side is $`\int_0^1\phi_j(q(P(x)))dx/x^2`$. Since $`q(P(x))=O(x)`$ at the origin, integration by parts gives $`-k^2+\int \phi_j'(q(P(x)))d(q(P(x)))/x`$. We have $`-dq(l)=\sigma(l)dl`$ and, almost everywhere with respect to $`-dP(x)`$, $`\sigma(P(x))=x`$. This proves (4). Flat intervals of positive length are at most countable and the corresponding levels are negligible for $`dl`$.

For $`x<y,\ y-x>u`$ we have $`v(y)=-k`$, hence $`\langle v,L_hv\rangle=\int_0^u(1-u-x)_+(v(x)+k)^2dx`$. Set $`\epsilon=u/100`$ and

$$
 L_g=4.62+\frac{(2u-1)_+}{1-u+\epsilon}
$$

Then by $`\int_0^u (v+k)=k`$ and $`\int_0^u dx/(\epsilon+\min(x,1-u))\le L_g`$, Cauchy–Schwarz gives

$$
 \langle v,L_hv\rangle\le(1-u+\epsilon)(\|v\|_2^2+k^2)-k^2/L_g .
 \tag{5}
$$

Verify $`\log(101)<4.62`$ by expanding the exponential through degree 18.

## 3. Row sums for the quadratic term

Monotone decrease of $`z,w`$ and §1 of the [row tail sums](../../ratio_crest/sensitivity/lower.en.md) give

$$
 2Q(z,w)\le1.21\langle z,Lw\rangle
 =2.42\left(\int_0^u z+\langle z,L_hz\rangle\right).
$$

For differentiation of $`W`$ alone we seek $`\dot Q(z,z)\le c\langle z,Lz\rangle`$. First, $`c=3\cdot0.605=1.815`$ always works. Drop the second term of $`W`$ and bound the derivative of the first by three times the original term. We can also use

$$
 c_0(v)=\min\{1.815,\ v(1.82+0.75(v-0.4)_+)\},\qquad
 c=c_0\big(\max(1/4,(\lceil128u\rceil+1)/128)\big)
$$

as verified below.

First consider a row normalized to unit length. Take $`v_0=i/128,\ 32\le i\le128`$. Let $`\widehat F(1)=1`$ for a nonincreasing admissible profile with log-amplitude variation $`\mathbf 1_{x<v}`$, where $`v\le v_0`$ and $`\widehat F(x)=1`$ for $`x\ge v`$. Put $`F_+(x)=\max(1,(v_0/x)^\beta)`$ and let $`G_+`$ denote the [primitive](../../ratio_tide/global/quadrature.en.md) of §1 for this function. For distance $`d`$, applying the three indicators to the respective factors of the row weight $`\widehat W^+(d)=\widehat F(d)\widehat G(d,1-d)`$ gives

$$
 \dot{\widehat W}^+(d)\le\widehat F(d)\big[
 \mathbf1_{d<v_0}G_+(d,1-d)+G_+(d,\min(v_0,1-d))+G_+(d,(v_0-d)_+)
 \big].
$$

For $`d\in[x_0,x_1]`$ on a cell of width $`1/2048`$, use $`x_0`$ in the indicator and upper integration limits in brackets, and for the first argument of $`G_+`$ use $`x_1`$. Denote the resulting expression in brackets by $`g_+`$. Indeed $`(2t+d)F_+(t+d)`$ is nondecreasing in $`d`$ and we may extend to $`t+d>1`$ with $`F_+=1`$. Set $`m_+=F_+(x_0)`$, allowing the maximum on the cell with $`x_0=0`$ to range over all real numbers. With $`c_1=c_0(v_0)`$ we get

$$
 \dot{\widehat W}^+(d)-c_1\widehat F(d)^2\le \max_{1\le X\le m_+}(g_+X-c_1 X^2).
$$

For each $`v_0`$ with $`c_1<1.815`$ the [row function of the check](check.cpp) verifies that every tail sum of these cell upper bounds is negative. The same conclusion holds inside cells since the integral is linear there. For $`c_1=1.815`$ use the known row estimate, obtained by taking the first row of the grid inequality with $`0.605`$ and passing to the continuous limit. For bounded continuous profiles every tail integral is a limit of Riemann sums.

**Return to the actual row.** Fix the left point $`x`$ and set $`a=1-x`$. Divide $`d`$ by $`a`$ and set $`\widehat F(t)=F(at)/F(a)`$. The derivative of the first term of $`W`$, namely $`F(d)G(d,1-x-d)`$, is $`a^2F(a)^3`$ times the normalized row derivative, and $`P(d)`$ equals $`F(a)^2`$ times $`\widehat F(d/a)^2`$. Hold the reference constant $`F(a)`$ fixed in differentiation. For $`a\ge u`$ take $`F(a)=1,\ v=u/a`$ and $`v_0=\max(1/4,\lceil128v\rceil/128)`$. The coefficient for comparing tail integrals is $`a^2 c_0(v_0)`$. Since $`a v_0\le\max(1/4,u+1/128)`$, $`c_0`$ is nondecreasing and $`c_0(t)/t^2`$ nonincreasing, we have $`a^2 c_0(v_0)\le c`$. For $`a<u`$ set all three indicators to 1. The coefficient satisfies $`1.815a^2 F(a)\le1.815u^2\le c`$. This proves the comparison for all tail integrals of the actual row. Since $`(z(x)-z(x+d))^2`$ is nonnegative and nondecreasing in distance, the comparison remains valid after multiplication by it.

## 4. Accounting for positive terms with measures

For $`E(x,y)=(y-x)F(x)F(y)F(y-x)`$ and $`0<x<y<1`$ define

$$
 \Omega(t)=\int_{x<t<y}\big(2E(x,y)+E(1-y,1-x)\big)dxdy,\qquad
 \overline F_t=t^{-1}\int_0^tF
$$

The contribution of $`z`$ in the $`E`$ term is $`\int\Omega(-dz)`$.

$$
 \begin{aligned}
 \Omega(t)&\ge t(1-t)(\overline F_t+1/2),\\
 \dot\Omega(t)&\ge t(1-t)\overline F_t+t u(u-t)(2\overline F_t+1/2)
             +t j(1-t/2-j/2),\qquad
 0<t\le u,\quad j=\min(u,1-t).
 \end{aligned} \tag{6}
$$

In the first formula retain only the factor $`F(x)`$ of the $`2E`$ term. Both $`F(x)`$ and $`y-x`$ are nonincreasing in $`x`$. In the second formula count additionally, in $`2E`$, one contribution for $`x<u`$ and two for $`y<u`$ since then $`d<u`$ as well. For the reflected term count the contribution from $`d<u`$ when $`y<u`$ and the one from $`1-y<u`$. The latter length is $`j`$.

**Comparison with a linear function.** For $`\ell(x)=1-2x`$ and $`\Lambda=\min(A,\max(1+0.23u,(2u)^s))`$ we have

$$
 (L\ell)'(x)=-2\big(xP(x)+(1-x)P(1-x)\big)\ge-2\Lambda .
$$

The interval average shows that the quantity in parentheses is at most $`A`$. If both arguments are below $`u`$ use concavity of $`x^{1-s}`$. If only one is below $`u`$ use $`x(P(x)-1)\le su r^{r/s}<0.23u`$. Thus

$$
 \int t(1-t)(-dw)=\langle\ell,w\rangle\ge
 \Lambda^{-1}\langle L\ell,w\rangle
 =\Lambda^{-1}\int t(1-t)(-d(Lw)).
$$

The inequality follows from monotone decrease of $`w`$. Combining $`T(x)\ge x`$ with (2) and (6) gives

$$
 \begin{aligned}
 \langle T,w-w(1)\rangle+\int\Omega(-dw)
 \ge \int \Psi(t)(-d(Lw)),\\
 \Psi(t)=\frac{3t(1-t)}{2\Lambda}
 +\frac{t(1-t)(\overline F_t-1)}{m_L(t)}
 +\frac{\int_0^t T(x)dx}{m_L(t)} .
 \end{aligned} \tag{7}
$$

Also, $`\dot T\ge0,\ Z\ge0`$ so we may drop $`\langle\dot T,Z\rangle`$.

**Contribution at $`u`$.** We have $`m_L\le D_*=1+2k`$. Retaining only $`F(t)`$ among the amplitudes in the integral for $`T`$ gives

$$
 \int_0^u T(x)dx\ge\frac{u^2}2+\int_0^u(u-t)(1-u/2+3t/2)(F(t)-1)dt
 \ge\frac{u^2}2+(1-u/2)\frac{uC}2.
$$

The last step uses that $`u-t,\ F(t)-1`$ are both nonincreasing. Use $`C\ge uX`$ with $`X=(k/u)K_1(m)/K_2(m)`$. Taking the contribution of $`2a_u`$ in (1) to (7) gives

$$
 \frac{\dot B+2\Psi(u)}u\ge
 1+X+B_{\rm extra}
 +\frac{2X(1-u)+u+(1-u/2)uX}{D_*}+\frac{3(1-u)}{\Lambda}
 =:P_0. \tag{8}
$$

If $`u\le1/2`$ take $`B_{\rm extra}=0`$. If $`u>1/2`$ set $`y=(1-u)/u`$ and use $`B_{\rm extra}=(X+y-y^p/p)_+`$. Indeed $`\dot B=\int_0^u F(x)F(1-x)dx`$, and the integral of the reflected excess is $`C-\int_0^{1-u}(F-1)`$. In the last integral use the upper bound $`(u/x)^\beta`$.

**Remaining contributions.** For $`t\le u`$ the left indicator $`a_t`$ satisfies

$$
 -d(L_h a_t)=(1-u-t)_+\delta_t
  +\mathbf1_{0<x<\min(t,1-u)}dx
  +\mathbf1_{u<x<u+\min(t,1-u)}dx .
$$

Indeed, for $`x<t`$ we have $`L_h a_t=(1-u-x)_+`$, and for $`x>t`$ the value is $`-\min(t,(x-u)_+)`$. This measure is nonnegative, so when estimating the decrease of $`L_h z`$ we may retain only the superposition with weight $`-dP(t)/m_L(t)`$ of (2) on $`a_t`$. For $`t>u`$ we have $`-dP=0`$. Drop the middle interval in the preceding formula. On the last interval $`\Psi(x)\ge 1.5u(1-u-t)_+/\Lambda+u^2/(2D_*)`$. We next combine these two contributions and the lower bound on $`\int\dot\Omega(-dz)`$.

## 5. Combining into integrals over levels

On passing from $`-dP(t)`$ to $`l=P(t)`$ we have $`t=\sigma(l)`$. At each $`1<l<m^2`$ use the notation

$$
 \begin{aligned}
 z_l&=\sqrt l,\quad t_l=u l^{-1/s},\quad U_l=(1-u-t_l)_+,\quad
 j_l=\min(u,1-t_l),\\
 m_l&=A+\min(k,t_l(l/r-1)),\qquad
 \rho_l=\min(1,(1-u)/t_l).
 \end{aligned}
$$

Here $`t\le t_l\le u`$ and $`m_L(t)\le A+\int_0^t(P-1)\le m_l`$. The last bound follows from integration of $`P(x)\le(u/x)^s`$ up to $`t_l`$. The following $`G_l(Y)`$ is affine in $`Y`$.

$$
 \begin{aligned}
 G_l(Y)={}&\frac{(1-t_l)Y+(u-t_l)u(2Y+1/2)+j_l(1-t_l/2-j_l/2)}{m_l}\\
 &+\frac{2}{m_l}\left\{
 U_l(1-t_l)\left(\frac{1.5}{\Lambda}+\frac{Y-1}{m_l}\right)
 +\frac{1.5uU_l}{\Lambda}+\frac{u^2\rho_l}{2D_*}\right\}.
 \end{aligned} \tag{9}
$$

The first line bounds the second expression of (6) divided by $`t m_L(t)`$ from below. Its final $`j(1-t/2-j/2)`$ is nonincreasing in $`t`$. The second line is a lower bound for the part of (7) due to $`2L_hz`$, estimated by the method at the end of the previous section and divided by $`t`$. We omitted the last term in $`\Psi(t)`$. Thus the remaining positive contribution is at least $`\int \sigma(l)G_l(\overline F_{\sigma(l)})dl`$. Set terms with $`\sigma(l)=0`$ to zero.

To retain the full mean above its lower bound $`\sqrt l`$ use the identity

$$
 \sigma(l)\overline F_{\sigma(l)}
 =\sigma(l)\sqrt l+\int_l^{m^2}\frac{\sigma(v)}{2\sqrt v}dv
$$

Changing the order of integration now gives the following lower bound for the remaining positive contribution.

$$
 \int_1^{m^2}\sigma(l)
 \left(G_l(z_l)+\frac{1}{2z_l}\int_1^l G_v'(z_v)dv\right)dl
$$

The prime denotes differentiation of (9) with respect to $`Y`$.

**Negative contribution.** Set $`R_0=2.42`$. From the [distribution bound](origin.en.md) (1),

$$
 d_l=A-\frac{k}{K_2(m)}\frac{s}{r}(l^{-r/s}-m^{-2r/s})
 \le A-q(l).
$$

Combine (3)–(5) with §3. Since the integrand in the first expression of (4) is $`q(l)(A+(A-q(l)))/(A-q(l))^2`$,

$$
 \begin{aligned}
 \dot Q(z,z)+2Q(z,w)
 &\le R_0(1-u)k-(c+R_0/L_g)k^2+\int_1^{m^2}q(l)N_l\,dl,\\
 N_l&=\frac{2R_0(1-u+\epsilon)A}{d_l^3}+\frac{c(A+d_l)}{d_l^2}.
 \end{aligned} \tag{10}
$$

**Expression for verification.** Change the order in the last integral as well. Setting $`\kappa=k/u,\ f=\kappa/K_2(m)`$ gives

$$
 \begin{aligned}
 Y_l&=G_l(z_l)+\frac1{2z_l}\int_1^l G_v'(z_v)dv-\int_1^l N_vdv,\\
 \boxed{\displaystyle \frac{S(u)}u
 \ge P_0+u\kappa^2(c+R_0/L_g)-R_0(1-u)\kappa
      + f\int_1^{m^2} l^{-1/s}\inf_{1\le v\le l}Y_v\,dl .}
 \end{aligned} \tag{11}
$$

Indeed the integral after the interchange is $`\int\sigma(l)Y_l\,dl/u`$. Replacing $`Y_l`$ by its running infimum from the left gives a nonincreasing function, so we can apply the mean comparison in §1 of the [origin calculation](origin.en.md). Combining the contributions this way retains the margin that would be lost by taking separate worst-case distributions for the positive and negative terms.

In the [finite check](check.cpp), on each $`u`$ interval $`[i/128,(i+1)/128]`$ round the interval upper endpoint of $`M_c((i+1)/128)`$ up in units of $`1/4096`$ to obtain $`m`$. Use the whole interval of $`u`$ to bound $`c`$ and $`\Lambda`$ from above. In $`B_{\rm extra}`$ the expression $`y-y^p/p`$ is nonincreasing for $`0\le y\le1`$, so evaluate it at the lower endpoint in $`u`$. The partition points in $`l`$ are $`(1+(m-1)j/512)^2`$ for $`0\le j\le512`$. Since $`G'`$ is nonnegative, include cells only through the preceding cell in the cumulative lower bound and through the current cell in the cumulative upper bound for $`N`$. For $`N`$ use the left endpoint of the cell for $`d_l`$. Replace each cell lower bound for $`Y`$ by the running minimum from the left and multiply by the cell integral of $`l^{-1/s}`$. On every closed interval obtained by bisecting $`u`$ and $`f`$ as needed, the right side of (11) exceeds $`0.1`$. This proves the claim.
