# Determining the sign of one-breakpoint sensitivity throughout the interior and at both ends

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

On the [previous one-breakpoint branch](../../ratio_surf/upper/README.en.md) let the position minimizing the critical exponent within $`J=[0.666179,0.666216]`$ be $`u=u_{\ast}`$, with $`b=\beta(u_{\ast})`$. Set $`F(x)=\min(x,u)^{-b}`$ and $`C=F(1)`$. Let $`H`$ be the [continuum functional](../../ratio_wave/variation/README.en.md), §2, with $`H[F]=0`$. Denote the derivative in log amplitude by $`DH_F`$.

**Global sign theorem.** The normalized sensitivity to measurable local exponents, $`S_F(r)=C^{-3}DH_F[\mathbf1_{x<r}]`$, satisfies

$$
 \boxed{S_F(r)<0\quad(0<r<u_{\ast}),\qquad
        S_F(u_{\ast})=0,\qquad S_F(r)>0\quad(u_{\ast}<r<1).}
$$

This theorem concerns the **true $`u_{\ast}`$ and true $`b`$**. Rounding the location to fixed decimals need not preserve the zero. We make no claim of everywhere positive sensitivity density.

[Mesh density bounds](mesh.en.md) · [Transfer to the true solution and continuity constants](constants.en.md) · [Calculation log](results.txt) · [All cell bounds](density.csv)

## 1. Local minimality in every direction

The normalized $`F_{\ast}=F/C`$ has exponent $`\alpha_{\ast}(r)=b\mathbf1_{r<u_{\ast}}`$. For any measurable exponent satisfying $`0\le\alpha\le b`$ form

$$
 G(x)=\exp\left(\int_x^1\alpha(r)\frac{dr}{r}\right),\qquad
 d=\int_0^1|\alpha-\alpha_{\ast}|\,dr
$$

In every direction,

$$
 \boxed{\exists d_0>0,\quad d\le d_0\quad\Longrightarrow\quad H[G]\ge\tfrac12d^2.}
 \tag{1}
$$

In particular the value is strictly positive if $`G\ne F_{\ast}`$. Arbitrary positions, amplitudes and numbers of switches are allowed throughout the middle region. First we show existence of $`d_0`$. The [explicit radius estimate](radius.en.md) gives a very small sufficient choice $`d_0=10^{-510}`$. The same lower bound also holds for $`\int_0^1|\alpha-\alpha_{\ast}|\,dr/r\le10^{-19}`$. Both statements concern the continuum problem at fixed $`b=\beta(u_{\ast})`$.

**Proof.** Fix the three intervals $`I_0,I,I_1`$ and the union $`M`$ of the remaining closed intervals from the [earlier local comparison](../../ratio_surf/local/README.en.md), §§1 and 4. First restore the exponent on $`M`$ alone to $`\alpha_{\ast}`$. By the earlier theorem this profile has $`H`$ at least

$$
 \tfrac34\left(\int_I|\alpha-\alpha_{\ast}|\,dr\right)^2+
 \kappa\int_{I_0\cup I_1}|\alpha-\alpha_{\ast}|\,dr
$$

Next move the exponent on $`M`$ linearly to its target. The global sign theorem gives on $`M`$ the bound $`\sigma S_F\ge\eta>0`$ with $`\sigma=\operatorname{sgn}(r-u_{\ast})`$. The log amplitudes of any intermediate profile and $`F_{\ast}`$ differ at $`x`$ by at most $`d/x`$. Thus as $`d\to0`$ they converge locally uniformly, uniformly in the interpolation parameter. By joint continuity from the previous §4, for sufficiently small $`d`$ we have throughout $`M`$ and along the interpolation $`\sigma S\ge\eta/2`$, giving an increase in $`H`$ of at least $`(\eta/2)\int_M|\alpha-\alpha_{\ast}|\,dr`$. Set $`a=\int_I|\alpha-\alpha_{\ast}|\,dr`$ and $`m=\min(\kappa,\eta/2)`$. The total is at least $`3a^2/4+m(d-a)`$. For $`d\le m`$ we have $`d^2/2-a^2/2\le d(d-a)`$, proving (1).

This locality also holds for locally uniform amplitude convergence. Indeed if $`G_j\to F_{\ast}`$, for every $`0<e<u_{\ast}`$ the difference $`\alpha_j-\alpha_{\ast}`$ has a fixed sign on each of $`[e,u_{\ast}]`$ and $`[u_{\ast},1]`$. Its $`dr/r`$ integrals tend to zero by the endpoint log amplitudes. On $`[0,e]`$ its $`dr`$ integral has magnitude at most $`be`$.

**Implications for global optimality.** If the continuum minimum reaches zero before this exponent then some profile has $`H<0`$ at this exponent. Interpolating exponents linearly to it, (1) requires another profile at distance at least $`d_0`$ from $`F_{\ast}`$ satisfying $`H=0`$. With the choice in the preceding §4, sensitivity must also have the opposite sign or vanish on a positive-measure subset of the middle region. The existence of distant competitors remained open here. The [necessary conditions for improvement](../global.en.md) narrow this possibility further. A [separate theorem](../upper/cutoff.en.md) excludes an earlier zero on any finite lattice.

## 2. Proof of the sensitivity sign

Set $`s=2b,\ P=F^2,\ A=\int P`$. Let $`z`$ and $`\lambda`$ be the mean-zero solutions of the [main and adjoint equations](../../ratio_wave/variation/README.en.md), §2, and put $`z_1=z(1)`$. Define the unnormalized sensitivity density $`D`$ by $`C^3 S_F(r)=\int_0^r D(x)dx`$. Use the [previous density formula](../../ratio_surf/middle/approx.en.md), §2.2, adapted to $`C\ne1`$. For $`w=d+t<1`$, $`Y(x)=2z(x)-z(1-x)`$ and $`\Delta_d z(x)=z(x)-z(x+d)`$,

$$
 \begin{aligned}
 R(d,t)&=\int_0^{1-w}(\Delta_dz)^2dx-\int_t^{1-d}(\Delta_dz)^2dx,\\
 J(d,t)&=F(d)F(t)F(w)
 \left[(2t+d)\{z(1-d)-z_1-R(d,t)\}+d\{Y(t)-Y(w)\}\right],\\
 D(r)&=CF(r)F(1-r)+2P(r)\left[\lambda(r)-\frac IA(z(1-r)-1-z_1)
 -\int_0^{1-r}\Delta_rz\,\Delta_r\lambda\,dx\right]\\
 &\quad+\int_0^{1-r}(J(r,t)+J(t,r))dt+\int_0^r J(t,r-t)dt .
 \end{aligned}
 \tag{2}
$$

Here $`J(d,t)`$ denotes the integrand in this section and $`I=\int T`$ is unchanged. Since $`C\ne1`$, multiply the first direct-variation term by $`C`$. [Breakpoint differentiation and cubic homogeneity](../../ratio_wave/variation/README.en.md) give $`C^3 S_F(u)=3H+(u/b)H_u=0`$.

Define $`D_0`$ by replacing only $`z,z_1,\lambda`$ in (2) by the [previous trial functions](../../ratio_surf/upper/derivation.en.md), centering the adjoint. Only differences of $`z`$ enter, so constant shifts are immaterial. The [error proof](constants.en.md) gives for any interval $`E`$

$$
 \left|\int_E(D-D_0)\right|<3\cdot10^{-5},
 \qquad
 \left|\int_E(D-D_0)\right|\le10^{-5}\sqrt{|E|}
 \quad(E\subset[0.65,0.68]).
 \tag{3}
$$

**Interior.** Set $`h=1/8192`$. The [cell check](mesh.en.md) gives $`D_0>1.5`$ almost everywhere on $`[0.65,0.68]`$. Elsewhere in $`r\in[2h,1-3h]`$, over the interval joining $`r,u`$ in increasing order the integral of $`D_0`$ exceeds $`0.01`$. Even at the center, if $`|r-u|\ge10^{-10}`$ the right side of (3) is at most $`|r-u|`$, so the true integral of $`D`$ is positive. For the remaining $`|r-u|\le10^{-10}`$ the [previous slope estimate](../../ratio_surf/local/README.en.md) gives $`D(u)>1.12C^3`$ and [quantitative continuity](constants.en.md) gives $`|D(r)-D(u)|\le0.05`$. Thus the required strict signs hold off the breakpoint.

## 3. Explicit signs at the endpoints

For both true solutions of (2) and their trial functions write $`v`$ for the main solution and $`l`$ for the adjoint. Use trial $`v`$ before centering. The [error proof](constants.en.md) and [cell check](mesh.en.md) give

$$
 \|v\|_2\le2.1,\quad\|l\|_2\le3.1,\quad |v(1)|\le2,\qquad
 |v(x)|\le M+0.6x^{-0.46}
$$

with $`M=4`$ for the trial functions and $`M=10`$ for the true solutions. We have $`A<2,\ \|P\|_2<4,\ I/A<0.6`$. The three $`J`$ integrals of (2) have sum of absolute values at most

$$
 F(r)\{450+8(|v(r)|+|v(1-r)|)\}
 \tag{4}
$$

Indeed $`|R|\le4\|v\|_2^2<18`$. After removing the fixed factor of the triple, the remaining product integrates to at most $`A`$. With one additional variable factor $`v`$, Hölder gives $`\|F\|_4^2\|v\|_2\le8.4`$. Each variable has slope $`\pm1`$. Across all three terms, contributions other than fixed $`v(r),v(1-r)`$ are bounded by $`3(2\cdot2\cdot20+8\cdot8.4)<450`$. For the fixed terms $`4|v(1-r)|+4|Y(r)|`$ suffices. The integral of the product of differences is bounded by $`4\|v\|_2\|l\|_2\le26.04`$.

**Right endpoint.** Let $`1-3h<r<1`$ and $`y=1-r`$. The trial adjoint satisfies $`l(r)\le6+X/2-0.3X^2<7`$ with $`X=y^{-b_0}`$ and $`b_0=0.22963485289499074`$, by the [trial coefficients](mesh.en.md) and regular-part bound. Since $`v(1-r)\ge-4`$,

$$
 D_0(r)\le1.1(530+4.8 y^{-0.46})+100+2y^{-0.23}.
$$

The right side integrates over $`0<y<3h`$ to at most $`0.42`$. Meanwhile the [previous endpoint formula](../../ratio_wave/variation/README.en.md) gives $`C^3 S_F(1-)=2IC^2/A-B>0.44`$. The [constant estimates](constants.en.md) give $`B<0.93`$. Thus by (3), $`S_F(r)>0`$.

**Left endpoint.** For $`0<r\le2h`$ the trial function satisfies $`l(r)\le6+r^{-b_0}-0.6r^{-2b_0}`$. Using $`2b+2b_0>0.918,\ v(1-r)\ge-4`$ and (4) gives

$$
 D_0(r)\le -1.2 r^{-0.918}+7r^{-0.69}+80r^{-0.46}+600r^{-0.23}.
$$

The right side integrated from $`0`$ to $`r`$ is, for $`10^{-24}\le r\le2h`$, below $`-0.1`$. Indeed multiplying the right side by $`r^{0.918}`$ gives an increasing function, so its antiderivative before multiplication attains its maximum at an endpoint. The [endpoint calculations](verify.py) and (3) prove negativity here too.

For $`0<r<10^{-24}`$ use the true solution directly. In the main equation let $`m(r)=\int P(|r-y|)dy`$. Then $`|z(r)-P(r)/A|<10`$. The [earlier row bound](../../ratio_break/upper/README.en.md) gives for $`w(r)=\int W(r,y)dy`$ the estimate $`|w(r)-I|\le20r^{1-b}`$. Since $`|W|\le2F(|r-y|)`$,

$$
 |U_W z(r)-I P(r)/A|<100.
$$

Indeed $`|w|\le4`$ and the row $`L^2`$ norm $`<4`$ give $`40+20r^{1-b}P(r)/A+4\cdot2.1<100`$. Returning to the adjoint equation, use $`|T|\le2F(1-r),\ |e|\le2F(r)`$, the $`P`$ kernel's row $`L^2`$ norm at most $`6`$, and $`0\le m-A\le2r^{1-s}`$ to get

$$
 \lambda(r)\le-\frac{2I}{A^2}P(r)+1000r^{-b}
            \le-0.6P(r)+1000r^{-b}.
$$

The error in replacing $`m`$ by $`A`$ in the leading term is $`2I P(r)(m-A)/(mA^2)<5`$. Thus (2) and (4) imply $`D(r)\le-1.2r^{-4b}+6000r^{-3b}<0`$, covering the entire left end.

## 4. A uniform first-variation constant in all directions

Retaining the margins of the proof above gives

$$
 \boxed{|S_F(r)|\ge \frac1{150}r\,|r-u_{\ast}| \qquad(0<r<1).}
 \tag{5}
$$

Indeed on $`[0.65,0.68]`$ we have $`|C^3S_F(r)|\ge0.5|r-u_{\ast}|`$. Elsewhere for $`10^{-24}\le r<1`$ we have $`|C^3S_F(r)|\ge0.01-3\cdot10^{-5}`$ and $`C^3<1.331`$. Further left $`D(r)\le-0.2r^{-4b}`$ gives $`|C^3S_F(r)|\ge0.2r`$.

Construct $`G_\theta`$ from $`\alpha_\theta=(1-\theta)\alpha_{\ast}+\theta\alpha`$. Without restricting the distance $`d`$,

$$
 \boxed{\left.\frac{d}{d\theta}H[G_\theta]\right|_{0+}
 =\int_0^1 S_F(r)(\alpha-\alpha_{\ast})(r)\frac{dr}r
 \ge\frac{d^2}{600b}\ge\frac{d^2}{140}.}
$$

The exponent difference is at most $`b`$, so the difference mass within $`|r-u_{\ast}|\le t`$ is at most $`2bt`$. Using (5) and the sign we applied $`\int_0^\infty(d-2bt)_+dt=d^2/(4b)`$. First differentiate with changes restricted away from zero. In the interpolation integral remove the restriction using the [previous uniform density bound](../../ratio_surf/middle/approx.en.md) (3) and log-amplitude difference bound $`b\log(1/x)`$. Joint density continuity yields the formula as $`\theta\downarrow0`$.

This lower bound applies at the start of interpolation. The derivative may change sign later.
