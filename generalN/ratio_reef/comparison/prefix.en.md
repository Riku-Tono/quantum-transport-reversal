# Using the decrease beyond the cut in the origin comparison

**English** · [日本語](prefix.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Overall test](README.en.md) · [Earlier sensitivity formula](../../ratio_swell/stationary/prefix.en.md) · [Earlier extension theorem](../../ratio_swell/stationary/window.en.md)

Set $`t=2^{-10}`$ and $`\beta=b_*`$. Flatten the right tail and take $`F(1)=1`$. Consider local exponents $`0\le\alpha\le b\le\beta`$ for $`b=.229`$ or $`b=\beta`$. Assume $`F(t)>4`$. Replacing only the exponent on $`(0,r)`$ by $`\beta`$ gives $`F_r`$. Set $`M=F(r)`$. For $`0<r\le t`$ we have $`M>4`$.

## 1. Sensitivity of the pure power segment

Use the [notation for variation of the initial power law](../../ratio_swell/stationary/prefix.en.md). Put $`P=F_r^2,\ A=1+k=\int P,\ p_2=rM^2/(1-2\beta),\ e=4.4r^{.77}+3.4r`$. Then $`k\le.852,\ p_2\le r^{.54}/.54\le.052,\ e<.032`$. We improve the quadratic lower bound in (4) of the preceding chapter.

Take $`x<r<y<1-r`$. By [solution differences for monotone right-hand sides](../../ratio_swell/stationary/terminal.en.md),

$$
 z(x)-z(y)\ \ge\ \frac{P(x)-M^2}{A+p_2}+\frac{M^2-P(y)}{2.55},
 \qquad v(x)-v(y)\ge\frac{P(x)}{A+p_2}.
$$

The first inequality adds the lower bounds from $`x`$ to $`r`$ and from $`r`$ to $`y`$. For the latter use the row-sum bound $`2^{.46}/.54<2.55`$. Here $`v`$ is the mean-zero solution of $`L v=P\mathbf1_{x<r}-p_2`$. In this region $`W\ge0`$ and

$$
 \int_r^{1-r}W(x,y)\,dy\ge I-e,\qquad
 \int_r^{1-r}W(x,y)P(y)\,dy\le \frac{1}{.77}\int_0^1 F_r(d)^3\,dd <4.19 .
$$

The latter uses $`d=y-x`$, $`P(y)\le P(d)`$ and $`W\le F_r(d)/.77`$. Thus we can augment the right side of the earlier (4) by

$$
 \frac{p_2}{2.55(A+p_2)}\{M^2(I-e)-4.19\}
$$

The bound $`I\ge I_0=.5+.525k`$ follows from the [amplitude distribution estimate](../../ratio_swell/stationary/origin.en.md). Since $`(I-e)/(A+p_2)\ge.468/1.052`$ and $`1/(A+p_2)\le1`$, after reversing the sensitivity sign and dividing by $`r`$ the additional contribution is at least

$$
 \frac{4\cdot.468}{.541\cdot2.55\cdot1.052} M^4-
 \frac{4\cdot4.19}{.54\cdot2.55}M^2\ \ge\ 1.27 M^4-12.2 M^2
$$

For the original leading term use $`\Gamma=1/.0816-1/.54`$ and the bound $`4\Gamma(I_0-e)M^4/(1+k+p_2)^2`$. The coefficient of $`I`$ has its stated sign by $`\Gamma>(1+.852+.052)^2/(.54\cdot4^2)`$. This leading coefficient is nonincreasing in $`k`$, so we may use $`K=.852,\ A_+=1+K,\ J=.5+.525K`$. By $`(1+x)^{-2}\ge1-2x`$,

$$
 \frac{4\Gamma(J-e)}{(A_++p_2)^2}
 \ge \frac{4\Gamma J}{A_+^2}-31\sqrt r .
$$

Indeed, after dividing the difference by $`\sqrt r`$ the upper bound
$`4\Gamma(4.4t^{.27}+3.4\sqrt t+2J t^{.04}/(.54 A_+))/A_+^2`$
is below 27. We retain the previously fixed short-distance error as a function of the integration variable.

For $`j`$ in (1) of the [earlier extension theorem](../../ratio_swell/stationary/window.en.md) also use, at each $`r`$, the value $`139\sqrt r`$. For the direct term use $`.16+3.65K<3.4`$. Hence

$$
\begin{aligned}
 c_4&=4\Gamma J/A_+^2+1.27,\quad c_3=-3.9/.31,\quad c_1=-3.4/.77,\\
 c_2&=-[4J+4.72(.052+K(1-1/(A_++ .052)))]/.54-12.2,\\
 \frac{-S_{F_r}(r)}r&\ge G(r,M)=\sum_{j=1}^4 c_j M^j-170\sqrt r M^4 >2M^4 .
\end{aligned}
$$

## 2. Integrating the exponent difference

Set $`\Delta=\beta-b`$ to obtain

$$
 V(r,M)=\Delta\left[\sum_{j=1}^4\frac{c_j M^j}{1-jb}
 -\frac{170\sqrt r M^4}{1.5-4b}\right].
$$

Only $`c_4`$ is positive and the positive term has the largest multiplier in $`MV_M`$. Thus $`0\le MV_M\le4\Delta c_4 M^4/(1-4b)<G(r,M)`$. As in the earlier [integral comparison](../../ratio_swell/global/gap.en.md), integrate

$$
 \frac{d}{dr}(r V(r,F(r)))=
 \Delta G(r,F(r))+(b-\alpha(r))F(r)V_M(r,F(r))
 \le(\beta-\alpha(r))G(r,F(r))
$$

and apply the [derivative for restoring the left endpoint](../../ratio_peak/stationary/README.en.md) to obtain

$$
 H[F]-H[F_t]\ge t V(t,F(t))
$$

The boundary term at the origin vanishes by $`r F(r)^4\le r^{1-4b}\to0`$.

In the [main notation](README.en.md) let $`D=\max(L,P)`$, where only here $`P`$ denotes the right exponent integral. If $`\tanh D\le m_+`$ and $`v=(u/t)^\beta \exp(-\operatorname{arctanh}m_+)>4`$ then $`F(t)=e^{P-L}(u/t)^\beta\ge e^P v`$. Since $`V(t,M)/M^4`$ is nondecreasing,

$$
 e^{-3P} tV(t,F(t))\ge e^P tV(t,v).
$$

This is the left endpoint gain used in the main calculation.
