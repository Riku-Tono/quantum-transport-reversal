# Interval enclosures for the residuals

**English** · [日本語](cells.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Quadratic remainder](method.en.md) · [Initial data](meshprep.py) · [Interval calculation](residual.cpp) · [Verification table](pairs.txt)

## 1. Fixed data

Use $`N=2048,\ \ell=1/N,\ B_i=[i\ell,(i+1)\ell]`$ for integration. Replace the reference profile's $`z,\lambda`$ by the [earlier trial functions](../../ratio_crest/sensitivity/mesh.en.md) $`v,l`$ with their means subtracted. Further divide $`l`$ by $`u^{-\beta}`$. Thus the [previous error estimates](../../ratio_crest/sensitivity/constants.en.md) give

$$
 \|z-v\|_2\le2\cdot10^{-9},\quad |z(1)-v(1)|\le10^{-8},\quad
 \|\lambda-l\|_2\le4\cdot10^{-7}.
$$

By $`\|L_h\|\le2.2`$ and $`\|U_h\|\le1.5\cdot.715\cdot2.2`$ the effect on the norm of $`X`$ is below $`10^{-6}`$ and on $`d`$ below $`10^{-7}`$. For the constant direction the formula below cancels $`L_h\lambda`$.

The [initial data script](meshprep.py) uses 140-bit Arb to read the [trial coefficients and formulas](../../ratio_crest/sensitivity/mesh.py) and rounds interval endpoints outward to multiples of $`2^{-38}`$. For endpoint cells pass the regular range and singular coefficients separately. For $`i=0`$ use $`X_0=x^{-b_0}`$ and for $`i=N-1`$ use $`X_0=(1-x)^{-b_0}`$, expanding in $`1,X_0,X_0^2`$. Compute means and squared norms with $`\operatorname{avg}X_0^j=\ell^{-jb_0}/(1-jb_0)`$. Here $`b_0=0.22963485289499074`$.

For singular terms of $`F_*(x),P(x)`$ in endpoint cells substitute $`u^\beta X_0,u^{2\beta}X_0^2`$ **only for factors at the fixed row variable**. For argument $`1-x`$ do the same at the right end. The difference in $`L^2`$ norm for $`j=1,2`$ satisfies

$$
 j|b_0-\beta|\sqrt{2/(1-2jb_0)^3}<2\cdot10^{-15}
$$

Differentiate powers with respect to the exponent and integrate the square of $`x^{-jb_0}|\log x|`$ to obtain this bound. The coefficient of $`\dot T`$ is at most $`1.5/(1-\beta)`$ and that of $`\dot e`$ likewise at most $`1.5/(1-\beta)`$. For coefficients of $`P`$ use $`C<.532,\ |c|\le2.5 C`$. Even accounting for effects on $`I_h`$ the errors in $`X,c`$ are each below $`10^{-11}`$. When reading the final table increase the upper endpoint for the norm of $`X`$ by $`10^{-5}`$ and expand both endpoints of $`c,d`$ by $`10^{-6}`$. This allows absolute addition of errors for up to three steps.

## 2. Primitives for three factors

Set $`F=F_*, q=1-\beta, y=x+D`$. In this section alone denote distance by $`D`$. Write $`g(x)=xF(x)`$ and $`M=\beta u^\beta(u-D)_+^{2-\beta}/[(2-\beta)q]`$. Normalizing the earlier primitive to $`F(1)=1`$ gives

$$
 G(D,x)=\begin{cases}
 g(x)g(y)/q & y\le u,\\
 M+g(x)(2x/(2-\beta)+D/q)& x\le u<y,\\
 M+xy+\beta u^2/(2-\beta)+\beta uD/q & u<x.
 \end{cases}
$$

Extend $`F=1`$ even when node ranges require $`y>1`$. For example, for $`D\in[(j-1)\ell,j\ell]`$,
$`G(D,1-D)/F(D)\le G(j\ell,1-(j-1)\ell)/F(j\ell)`$. Check this is below $`.715`$ at every node.

For $`h_t(x)=\mathbf1_{x>t}`$ the three-factor derivative after removing the outer factor $`F(D)`$ is

$$
 G_t(D,x)=\tfrac12\big[h_t(D)G(D,x)
 +\{G(D,x)-G(D,\min(x,t))\}
 +\{G(D,x)-G(D,\min(x,(t-D)_+))\}\big].
$$

In the integral $`(2v+D)F(v)F(v+D)`$ is nondecreasing in $`D`$ because the differentiated coefficient is $`1-\alpha(v+D)(2v+D)/(v+D)>0`$. The factors $`h_t(D),h_t(v),h_t(v+D)`$ are also nonnegative and nondecreasing in $`D`$. Thus $`G`$ and $`G_t`$ are nondecreasing in $`D,x`$ and $`G_t`$ is nonincreasing in $`t`$. Bound the whole interval by one-sided endpoint values. At a node exactly equal to $`t`$ take the one-sided boundary limit, which leaves the integral unchanged. Both $`T_h`$ and $`U_h`$ use the same bounds for $`G_t`$.

## 3. Row integration

For $`h_t`$ use step-location intervals $`[1,2],[2,4],[4,8]`$ followed by increments of 8, all in units of $`\ell`$. When $`x\in B_i,y\in B_j`$ the distance $`D`$ lies in $`[(|i-j|-1)_+\ell,(|i-j|+1)\ell]`$. The kernel of $`L_{h_t}`$ vanishes for $`D<t`$, so for cells carrying positive weight the lower distance bound may be raised to the lower endpoint of $`t`$. For the derivative of $`W`$ remove $`F(D)`$ and compute

$$
 G_t(D,1-\max(x,y))-G_t(D,\min(x,y))
$$

by interval subtraction, using nonnegativity for $`x+y\le1`$ and nonpositivity for $`x+y\ge1`$. In differentiating $`e`$ enclose $`(y-x)F(D)`$ by monotonicity of $`g(D)`$. In rows multiplying the weights by $`v(x)-v(y),l(x)-l(y)`$ take the $`x`$ term outside and integrate separately from the $`y`$ term.

* For singular $`y`$ cells with bounded weight multiply the mean of the fixed-sign singular function by the weight interval. On the first cell $`v`$ is positive and $`l`$ negative. In the last cell $`l`$ is negative. Even adding the absolute means to the [endpoint coefficients'](../../ratio_crest/sensitivity/mesh.en.md) bounds $`4,6`$, the inequality $`N^{b_0}>5.75`$ and the negative quadratic coefficient verify these signs.
* If $`|i-j|=1`$ the cell mean of $`F(D)`$ is at most the first-cell mean of $`F`$, namely $`a_F`$. For $`i=j`$ split left and right to obtain at most $`2a_F`$. Use the value at maximum distance for a lower bound.
* In either case with $`j=0`$ bound $`F(D)v(y)`$ above by Cauchy–Schwarz using $`\sqrt{2a_P a_{v^2}}`$, where $`a_P,a_{v^2}`$ are first-cell means. For the lower bound multiply $`F`$ at maximum distance by the mean of $`v`$.

In the constant direction $`h_0`$ the identities $`D=0,\ c=C/2,\ d=0`$ and $`R=-L\lambda/2`$ hold exactly. The program uses the factor $`1.5`$ in the triple-product derivative, dividing $`-T_h-2e_h+\mathcal R e_h+2U_h z+(C+c)\mathcal RP`$ by 3 to evaluate $`R`$. The direction $`h_1`$ vanishes identically including the endpoint. Finally for all position combinations compatible with $`r\le u\le s`$ calculate

$$
 X(2\mathbf1_{r<x\le s}-1)=2X(h_r)-2X(h_s)-X(h_0)
$$

row by row before taking the mean square. Use the same linear combination for $`c,d`$.

## 4. Computing environment

As in the [previous check](../../ratio_swell/stationary/README.en.md) use IEEE 754 binary64 round-to-nearest and expand both endpoints by $`10^{-15}|x|+10^{-300}`$ after each arithmetic operation. Apart from integers and simple dyadic fractions the comparison margins substantially exceed final rounding errors. Recheck proposed square-root upper bounds by interval squaring. The final table gives integer endpoints of $`r,s`$, an upper bound on $`\|X\|_2`$ and both endpoints for $`c,d`$. The last five columns are rounded outward to integers scaled by $`10^6`$.
