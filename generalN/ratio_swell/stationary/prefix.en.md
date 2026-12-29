# A pure power from the origin to at least $`2^{-12}`$ at every nonconstant stationary point

**English** · [日本語](prefix.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Combining the sensitivity formula here with an [amplitude-dependent partition](window.en.md) extends the interval beyond $`1/1600`$ in the exponent range below.

Assume $`0.2296\le b\le0.230`$. By the [comparison at the origin and terminal end](README.en.md) a nonconstant stationary point diverges at the origin. It therefore has an initial pure-power interval. Here we extend the [previously established length](../../ratio_peak/stationary/extend.en.md) of $`2^{-16}`$ by a factor of 16. **This extension applies to stationary points.** The earlier range remains the one directly available for restoring the initial exponent in arbitrary profiles.

Set $`u=\sup\{x:F(x)>1\}`$ and $`P=F^2,\ k=\int P-1`$. Consider a profile satisfying

$$
  \left(V_4=\int(P-4)_+^2>0.35u\ \text{or}\ F(a)\ge2\right),\qquad
 F(x)=M(a/x)^b\quad (0<x\le a),\qquad
 0<a\le 2^{-12}.
$$

Here $`M=F(a)`$ differs from a cap at the origin. We show

$$
 \boxed{\displaystyle S(a)<-0.1\,a M^4} \tag{1}
$$

At a nonconstant stationary point the [moment condition](moments.en.md) applies. If the maximal initial pure-power length were at most $`2^{-12}`$ then (1) would give $`S<0`$ there. Continuity and stationarity would extend the pure-power interval farther. Thus the maximal length exceeds $`2^{-12}`$.

**Distance from the constant profile.** This extension alone gives, for every nonconstant stationary point in the same exponent range,

$$
 k>0.000207,\qquad \|P-1\|_2>0.048
$$

Indeed for $`R=2^{-12}`$ and $`x\le R`$ we have $`P(x)\ge(R/x)^{2b}`$, giving by integration $`k\ge R(1/(1-2b)-1)`$ and $`\int(P-1)^2\ge R(1/(1-4b)-2/(1-2b)+1)`$. Both estimates use $`b=0.2296`$.

**Amplitude alone.** For $`R=2^{-12}`$ with $`F(R)\ge2`$, regardless of the condition on $`V_4`$, let $`a\le R`$ and replace the exponent on $`(0,a)`$ alone by $`b`$. The resulting profile $`F_a`$ satisfies $`F_a(a)=F(a)\ge 2`$. Integrating (1) as in §1 of the [initial replacement procedure](../../ratio_peak/stationary/README.en.md) gives

$$
 H[F]-H[F_R]\ge0.1\int_0^R(b-\alpha(x))F(x)^4dx .
$$

We may replace $`V_4`$ by $`F(a)\ge2`$ because the check of §4 needs no moment condition in the range $`X\le1/2`$.

## 1. Variation at short distances

Set $`h=\mathbf1_{x<a}`$, $`p_i=\int_0^aF^i=aM^i/(1-ib)`$ and $`A=1+k`$. Let $`L_j`$ be the Laplacian with distance kernel $`j=Ph`$. Denote the mean-zero solution of $`Lv=j-p_2`$ by $`v`$ and set $`V=v-v(1)`$. The dots in $`\dot B,\dot T,\dot e,\dot Q`$ differentiate only the weights in log-amplitude direction $`h`$. By the [variation formula](../../ratio_wave/variation/README.en.md) or $`L\dot z=2(Lv-L_jz)`$,

$$
 \begin{aligned}
 S(a)={}&\dot B+\langle\dot T,Z\rangle+\langle2\dot e-R\dot e,z\rangle-\dot Q(z,z)\\
 &+2\langle T,V\rangle+2\langle 2e-Re,v\rangle-4Q(z,v)\\
 &-2\langle\lambda,L_jz\rangle+\frac{2I}A(L_jz)(1).
 \end{aligned} \tag{2}
$$

By monotonicity in §1 of the [terminal proof](terminal.en.md), $`v`$ is nonincreasing. Even for unbounded $`P`$ one can truncate the function at the left end and pass to the limit in $`L^2`$. The row equations give $`-v(1)\le p_2`$ and $`-z(1)\le k`$. For a nonnegative nonincreasing $`L^2`$ function $`f`$,

$$
 \int fZ\le\int f(P-1),\qquad \int fV\le\int fj
$$

Indeed, lower the kernel to 1 and use $`\langle f,z\rangle\le\langle f,Lz\rangle`$. The same applies to $`v`$. Thus we get $`\langle T,V\rangle\le I p_2`$ and $`\langle2e-Re,v\rangle\le 2Jp_3+B p_2`$. Here $`J=\int xP(x)dx`$ and we used the upper bound on $`e`$ from §3 of the [origin estimate](origin.en.md).

Since $`z(1)`$ is the minimum, $`(L_jz)(1)\le0`$. Extend $`\Delta_d z(x)=z(x)-z(x+d)`$ by zero outside its interval and use

$$
 \|\Delta_d z\|_2^2\le\int_0^d Z^2\le\int_0^d(P-1)^2
$$

The second inequality follows by choosing $`f=(Z+P-1)\mathbf1_{x<d}`$ in the preceding comparison. By the [adjoint norm bound](../../ratio_peak/stationary/tail.en.md) $`\|\lambda\|_2\le8.04`$ and $`\Delta_d z\ge0`$,

$$
 \begin{aligned}
 2|\langle\lambda,L_jz\rangle|
 &\le2\sqrt2\|\lambda\|_2\int_0^a P(d)\|\Delta_d z\|_2\,dd\\
 &\le\frac{2\sqrt2\cdot8.04}{\sqrt{1-4b}(3/2-4b)}\,a^{3/2}M^4
 <139\,a^{3/2}M^4.
 \end{aligned} \tag{3}
$$

In the first inequality the weight multiplying $`\lambda`$ is the difference between $`\Delta_d z`$ and its translate, with norm at most $`\sqrt2\|\Delta_d z\|_2`$.

## 2. Main quadratic term

For $`x<a<y\le1-a`$, by (2) of the [lower bound on the decrease](terminal.en.md),

$$
 z(x)-z(y)\ge\frac{P(x)-M^2}{A+p_2},\qquad
 v(x)-v(y)\ge\frac{P(x)}{A+p_2}.
$$

Indeed, on $`(0,a]`$ we have $`m_L(t)\le A+p_2`$. For $`v`$ the estimate includes the jump in $`j`$. In this interior region $`W`$ is nonnegative and, as in §3 of the [short-distance row estimate](../../ratio_tide/branch/README.en.md),

$$
 \int_a^{1-a} W(x,y)dy\ge I-4.4a^{0.77}-3.4a .
$$

This row estimate requires only the local exponent cap. Specifically, dividing distance by $`1-x`$ shows that the full row integral of the first term is at least $`(1-x)^3I`$. In the same comparison the loss from removing both ends of the row at the origin is at most $`2a^{0.77}/0.77^2`$ by integration of the pure-power upper bound. The integral of the second term is at most $`a^{0.77}(2a/0.54+1/1.54)/0.77`$. Together with $`I<1.122`$ this suffices.

On the negative part, §3 of the [origin estimate](origin.en.md) bounds the row sum of the positive part of $`-W`$ by $`1.18x`$. Hence the loss here is at most $`1.18\int xZV`$. On $`x\le a`$ we have $`xZ(x)\le p_2`$ and throughout the domain $`xZ(x)\le k`$. The lower bound on differences above gives $`\int_0^a V\ge p_2/(A+p_2)`$. Combining these estimates,

$$
 Q(z,v)\ge
 \frac{(I-4.4a^{0.77}-3.4a)a M^4}{(A+p_2)^2}
 \left(\frac1{1-4b}-\frac1{1-2b}\right)
 -1.18p_2\left[p_2+k\left(1-\frac1{A+p_2}\right)\right].
 \tag{4}
$$

## 3. Weight derivatives

Since $`F(1-a)\le1.001`$ we have $`\dot B\le1.001 p_1`$. Below we use $`\int F\le1.3,\ \int F RZ\le1.3 k`$. The latter follows from monotonicity in opposite directions.

* For $`T(x)=F(d)G(d,x),\ d=1-x`$ the derivative contribution from $`d<a`$ is at most $`1.31kp_1`$ by $`G\le1.3`$ and $`Z(1-d)\le k/(1-a)`$. Inside $`G`$ use $`(2t+d)F(t+d)\le1+a`$ for $`t<a`$ and $`2a^{0.77}`$ for $`t+d<a`$. Thus the remainder satisfies $`(1+a+2a^{0.77})1.3kp_1\le1.31kp_1`$ and the total satisfies $`\langle\dot T,Z\rangle\le2.62kp_1`$.
* To differentiate $`E`$ take $`0<x<y<1,\ d=y-x`$. Bound the coefficient from the solution differences by $`2Z(x)+Z(1-y)`$. For the derivative on $`x<a`$, the bound $`dF(d)\le yF(y)`$ gives $`2J\int_0^a FZ\le 2J(p_3-p_1)`$ for the first term and $`dF(d)F(y)\le1`$ gives $`kp_1`$ for the next. The derivative contribution from $`y<a`$ is bounded by $`a^{0.77}p_1(2p_3+1.01kp_1)`$. For $`d<a`$, the bounds $`\|P\|_2\le3.54,\ \|Z\|_2\le2.5`$ and Cauchy–Schwarz give the upper bound $`26.6a p_1`$.
* For $`-\dot Q`$ retain only $`x+y>1`$. For $`d<a`$ we have $`x>(1-a)/2`$ and $`Z(x)\le2.01k`$. Bounding the square of the difference by the difference of squares gives an integral in $`x`$ of at most $`4.05k^2a`$. Since $`G\le1.3`$ the contribution is at most $`5.3ak^2p_1`$. After cancellation of the common interval the two derivatives inside $`G`$ occur only on $`1-y<t<x`$ with $`t<a`$ or $`t+d<a`$. Thus $`y>1-a`$. The same upper bound on $`(2t+d)F(t+d)`$ as above gives the contribution

$$
  (1+a+2a^{0.77})p_1\int_{x<y,\ y>1-a}F(y-x)Z(x)^2dxdy
  \le 8.25 a^{0.77}p_1
$$

  In the last step integrate first in $`y`$ and use $`a^{0.77}/0.77`$ and $`\|Z\|_2^2\le6.25`$.

From $`p_2<0.021,\ a^{0.77}<0.0017,\ a^{0.31}<0.077`$ and $`k<0.852`$ we obtain $`2p_3+1.01kp_1<0.51`$. Combined with $`2J\ge1`$ this gives the following upper bound for the first line of (2).

$$
 2Jp_3+(0.04+3.65k)p_1 .
$$

## 4. The two variables to check

Put $`X=1/M`$. Since $`P\le\min(M^2,x^{-0.46})`$ for $`x\ge a`$ we have

$$
 k\le(23/27)(1-X^{54/23})+p_2\le0.852(1-X^3)+0.021.
$$

If $`X>1/2`$ then $`M\le2`$, so only $`x<a`$ contributes to $`V_4`$. Raising $`F(x)`$ to $`M(a/x)^{0.23}`$ and integrating directly gives

$$
 V_4\le16a(2X)^{-100/23}\left(\frac1{0.08}-\frac2{0.54}+1\right)
 <160a(2X)^{-4}.
$$

Thus in this case we have the additional upper bound $`k\le0.852u<0.852\cdot160\cdot2^{-12}(2X)^{-4}/0.35`$. This is where the necessary condition for stationarity enters.

Use (1) of the [amplitude distribution comparison](origin.en.md) with $`m=\infty`$ to get $`I\ge I_0=0.5+0.525k`$. Also, $`J\le J_0=\min(0.65,0.5+0.5k)`$ follows from monotonic decrease of $`P`$ and the pure-power bound. Set $`D=1+k+0.021`$. By $`B\le I`$ and (2)–(4),

$$
 \begin{aligned}
 \frac{S(a)}{aM^4}
 &\le-\frac{4(I_0-0.009)}{D^2}
       \left(\frac1{0.0816}-\frac1{0.54}\right)
 +\frac{6J_0 X}{0.31}+\frac{(0.04+3.65k)X^3}{0.77}\\
 &\quad+\frac{X^2}{0.54}\left[4I_0+4.72(0.021+k(1-1/D))\right]+2.18 .
 \end{aligned}
$$

The coefficient of $`I`$ is negative by $`D<1.88,\ X\le1`$. The [first_switch function in the check](check.cpp) divides the interval for $`X`$ and the interval for $`k`$ normalized by the upper bound above into 1,024 equal parts each. On every box the right side is less than $`-0.1`$. This proves (1).

## 5. Extension to $`2^{-10}`$ for amplitude at least 3

For the amplitude criterion alone, assume $`0<a\le 2^{-10}`$, $`M=F(a)\ge3`$ and a pure power to the left. Without further conditions we obtain

$$
 S(a)<-0.7a M^4
$$

Thus for $`R=2^{-10}`$ with $`F(R)\ge3`$ we may use coefficient $`0.7`$ in the opening bound on the decrease of $`H`$.

Indeed, since $`p_2<0.044,\ a^{0.77}<0.005,\ a^{0.31}<0.117`$ we have $`4.4a^{0.77}+3.4a<0.026`$ and $`2p_3+1.01kp_1<0.77`$. In §3 use the upper bound $`2.63kp_1`$ for $`\dot T`$ by $`1.3/(1-a)<1.31`$ and $`1.3(1+a+2a^{0.77})<1.32`$. For $`-\dot Q`$ the constant $`8.25`$ is unchanged since $`(1+a+2a^{0.77})6.25/0.77<8.25`$. Hence the upper bound on the first line in §3 may be taken as $`2Jp_3+(0.1+3.65k)p_1`$.

With $`D=1+k+0.044`$ replace the right side of §4 by

$$
 -\frac{4(I_0-0.026)}{D^2}
 \left(\frac1{0.0816}-\frac1{0.54}\right)
 +\frac{6J_0 X}{0.31}+\frac{(0.1+3.65k)X^3}{0.77}
 +\frac{X^2}{0.54}[4I_0+4.72(0.044+k(1-1/D))]+\frac{139}{32}
$$

Since $`(I_0-0.026)/D^2`$ is nonincreasing in $`k`$, substituting $`X=1/3,\ k=0.852`$ gives an overall upper bound below $`-0.75`$.
