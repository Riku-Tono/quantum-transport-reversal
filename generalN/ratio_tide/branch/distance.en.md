# Simultaneous coverage of neighborhoods of all breakpoints at exponent 0.229

**English** · [日本語](distance.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`R=9/2^{20},\ a_0=499/500,\ b=0.229`$. Write $`\log G(x)=\int_x^1 \alpha_G(t)\,dt/t`$ and, for $`R\le v\le a_0`$, define

$$
 d_v=\int_R^{a_0}|\alpha_G(t)-b\mathbf1_{t<v}|\frac{dt}{t}
 = b\log(v/R)-\log G(R)+2\log G(v)-\log G(a_0).
$$

**Theorem.** If $`d_v\le0.00017`$ for some $`v`$, then $`H[G]>0.001`$. The exponents at the two ends can be chosen freely. On a finite lattice, if the profile $`G`$ from [interpolation and transfer](../../ratio_crest/upper/cutoff.en.md) satisfies this condition, then $`H_n>0.001`$ for every size. Thus even with arbitrarily many switches, **it suffices that the amplitudes at three points satisfy the condition for a single breakpoint position**.

## 1. Reference height

Use the verified values of the [derivative with respect to the exponent](README.en.md) for each position. On $`[v_i,v_{i+1}]=[i/200,(i+1)/200]`$, let $`m_i`$ be a lower bound for $`-\partial_b h(b',v)/v`$ over $`b'\in[0.229,0.230]`$. The [comparison over all positions](../global/README.en.md) and $`b_*>0.2296348`$ give

$$
 h(0.229,v)\ge0.04\operatorname{dist}([v_i,v_{i+1}],[0.666197,0.666198])^2
              +0.0006348 v_i m_i >0.01107.
$$

The final inequality was [verified in rational arithmetic](check.py) on all 200 intervals.

## 2. Sensitivity at small heights

For a general admissible profile with $`0\le b\le0.230,\ 0\le H\le0.018`$,

$$
 \boxed{|S_G(t)|<59\qquad (0<t<1).} \tag{1}
$$

First, the bound $`\|z\|_2^2\le\int(JP/m_0)^2`$ from [§4 of the one-breakpoint proof](README.en.md) requires only that $`P=G^2`$ be admissible. Monotonicity of $`z`$ follows from the fact that $`P`$ is nonincreasing on the original full interval. Convexity on the half interval is unnecessary here. With $`s=0.46,\ a=1-s,\ r=1-2s,\ K=s/a,\ q=0.77`$ we have $`-JP\le KP`$ and

$$
 m_0\ge P(x)\{x+x^s(1-x^a)/a\}=P(x)x^s(1-sx^a)/a .
$$

Using $`1/(1-sx^a)\le1+Kx^a`$ gives

$$
 \|z\|_2^2\le s^2(1/r+(2K+K^2)/(r+a))<1.864^2 .
$$

Thus combining the [adjoint estimate in the previous chapter](../../ratio_peak/stationary/tail.en.md) with the [mixed-term estimate](../../ratio_peak/slope/README.en.md) gives

$$
 \|\lambda\|_2\le\|\lambda\|_L
 \le4.25+\frac{2\cdot1.864}{q\sqrt{1+2q}}<7.29 .
$$

For the last number, the [check](check.py) also uses the square-root upper bound before rounding up to $`1.864`$.

Set $`Z=z-z(1)`$ and split the quadratic term by sign as $`Q=Q_+-Q_-`$. In the region $`x<y,\ x+y>1`$ where the weight is negative,

$$
 |W(x,y)|\le G(y-x)(xy)^q/q,\qquad
 \int_{\max(x,1-x)}^1|W(x,y)|dy\le x^{2q}/q^2 .
$$

Indeed, bounding the absolute value of the primitive on the negative side by that for the pure power gives the first inequality, and the integration interval has length at most $`x`$. Since $`xZ(x)\le\int Z\le A-1<0.86`$ and $`2q>1`$,

$$
 Q_-\le\frac{(A-1)^2}{q^2},\qquad
 Q_+=Q+Q_-\le0.605\cdot2.332^2+(0.86/q)^2 .
$$

The second bound uses $`\|z\|_L\le2.332`$ from the previous chapter and the row theorem.

Consider the direct variation of $`H`$ with the solution held fixed. Write $`P_+`$ for the sum of the three nonnegative integrals from $`B,T,e`$. In the $`e`$ term use the pairwise differences of the monotone solution. In an indicator direction the logarithmic derivative of each product lies between 0 and 3. For $`W`$, remove the common interval before applying the same estimate. Thus the direct variation lies in $`[-3Q_+,3(P_++Q_-)]`$. Using $`P_++Q_-=H+Q_+`$ and adding the same adjoint and endpoint terms as in [§4 of the sensitivity estimate for general profiles](../global/exclusion.en.md) gives

$$
 |S_G|\le3(0.018+Q_+)+(3.54+2.332)\cdot7.29+2\cdot1.122<59.
$$

## 3. Comparing admissible profiles

Perform the [replacement at the origin](../../ratio_peak/stationary/extend.en.md) followed by the [replacement at the terminal end](../../ratio_peak/stationary/tail.en.md). If $`H[G]\le0.001`$, then $`H\le0.001`$ still holds after the replacements. Interpolate the local exponent linearly between the resulting profile and the one-breakpoint profile $`F_v`$. On a segment where $`H`$ drops from $`0.01107`$ to $`0.001`$, (1) bounds its change by $`59d_v`$. This contradicts $`59\cdot0.00017<0.01107-0.001`$.

**Sharper bound at the critical candidate.** At $`b=b_*`$, define $`d_v`$ with $`R=2^{-16}`$ instead. Suppose a profile other than the candidate satisfies $`H\le0`$. The same replacements and (1) then strengthen the last term of the [necessary condition for all positions](../global/exclusion.en.md) to

$$
 d_v\ \ge\ (v-u_*)^2/1475
$$

Indeed, since $`0.04(v-u_*)^2\le0.04\cdot0.667^2<0.018`$, we need (1) only from this height down to zero. Near $`v=u_*`$ the earlier requirement $`d_{u_*}>10^{-4}`$ still applies.
