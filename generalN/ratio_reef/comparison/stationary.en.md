# Necessary sensitivity integral bounds including stationary points of positive value

**English** · [日本語](stationary.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Notation and nonpositive case](balanced.en.md) · [Residual identity](method.en.md) · [Check](balanced.py)

Set $`b=\beta=b_*`$. As in the [two-sided comparison](balanced.en.md), $`J_0`$ integrates the local exponent difference weighted by absolute reference sensitivity. Put $`m=\tanh\max(L,P)`$. **Every first-order stationary point, regardless of the sign of its value, satisfies**

$$
 \boxed{\displaystyle
 (1-9.5m)(1-m)J_0\le (12.16+280.6m)m^2,\qquad m\le.05 .}
$$

Thus on the three ranges $`m\le.01,.02,.05`$ we require respectively $`J_0\le17m^2,23m^2,53m^2`$. This alone leaves uniqueness of general stationary points undecided.

For $`H\le0`$ a [stronger necessary condition](balanced.en.md) holds, so take $`H>0`$. If $`m=0`$ then $`J_0=0`$. For $`0<m\le.05`$, $`F(t)\ge e^{-\operatorname{arctanh}m}(u/t)^\beta>4`$ makes the profile nonconstant. By [exclusion of bounded stationary points](../../ratio_swell/stationary/README.en.md) it begins with a pure power. By [short-distance sensitivity](prefix.en.md) the interval extends beyond $`t`$. Indeed, if its first endpoint were $`r\le t`$ then $`F_r=F`$ and $`S_F(r)<0`$ would allow further extension. By [tail sensitivity](../../ratio_peak/stationary/tail.en.md) the right end is constant on $`[a,1]`$. Thus [normalization for interval averages](README.en.md) alone yields $`\widetilde F`$.

## 1. Interpolating squared amplitudes between the candidate and current profile

Set $`F_s=F_*\sqrt{1+sh},\ 0\le s\le m`$. Endpoint normalization gives an admissible profile $`F_s/F_s(1)`$. Indeed, positive linear combinations preserve the conditions that squared amplitude is nonincreasing and its product with $`x^{2\beta}`$ is nondecreasing. The local exponent averages the two endpoint exponents with weights proportional to squared amplitudes. Since $`1+sh\ge.95`$ and the two local exponents agree on $`(0,t),(a,1)`$, first-order stationarity permits the left derivative. Specifically, for every $`s<m`$ the first variation in the direction of its local exponent minus the current exponent is nonnegative. Divide by $`m-s`$ and pass to the limit.

For $`f(s)=H[F_s]`$ we obtain

$$
 0\ge f'(m)-\frac{3h(1)}{2(1+mh(1))}f(m)
       \ge f'(m)-\theta f(m),\qquad \theta=\frac{1.5}{1+m}
$$

The last step uses $`f(m)>0`$ and $`h(1)\le1`$.

In the [basic identity](method.en.md) replace $`m`$ by $`s`$ and write $`f(s)=sJ(h)+s^2 q(s)`$. Hold $`h`$ and its interval distribution fixed. Section 1 of the [linear estimate](balanced.en.md) depends only on the support, so for each $`s`$ too,

$$
 q(s)\ge -6.08-22.3s-4J(h).
$$

The next section proves $`|q'(s)|\le236`$. Consequently,

$$
 \begin{aligned}
 0&\ge (1-\theta m)J(h)+(2-\theta m)m q(m)+m^2 q'(m)\\
  &\ge (1-9.5m)J(h)-(12.16+280.6m)m .
 \end{aligned}
$$

The conclusion follows from $`mJ(h)\ge(1-m)J_0`$.

## 2. Rate of change of the quadratic coefficient

Use the [basic identity's](method.en.md) $`D,R,c,d,a`$. Here $`a=A_h/A`$ denotes a ratio, distinct from the right endpoint location. Write $`\widetilde R=s R+s^2 R_2(s)`$ and $`w_s=L_s^{-1}D`$. The quantity $`q`$ sums the following three terms.
* The triple products at fixed primal solution, each multiplied by $`\kappa(s)`$.
* $`d(c+s j(s))/(1+sa)`$.
* $`\langle R+sR_2(s),w_s\rangle-\langle w_s,U_s w_s\rangle`$.

The absolute third derivative of a triple product is at most $`4.125\cdot1.05^{3/2}/.95^3`$. This follows from the coefficient sum $`3\cdot.375+18\cdot.125+6\cdot.125`$ over derivatives concentrated on one factor, split two and one, or split across all three. The integral remainder gives $`|\kappa'(s)|\le4.125\cdot1.05^{3/2}/(6\cdot.95^3)<1`$. Thus the first term changes at rate at most $`2\cdot.832(1.71^2+.554^2)<5.38`$, with $`|j'|\le C<.532`$. Averaging upper bounds in the [interval table](pairs.txt) gives $`|c|\le.358,\ |d|\le2.397,\ \|1.84D-R\|_2\le8.49`$. Hence the rate for the second term is bounded by

$$
 2.397\left(\frac{.346+.05\cdot.532}{.95}
       +\frac{.358+.05\cdot.346}{.95^2}\right)<1.94 .
$$

Write $`\|\cdot\|_L`$ for the reference energy norm and $`\|\cdot\|_{L,*}`$ for its dual. Since $`L\ge1`$ on the mean-zero space, the latter is bounded by the $`L^2`$ norm. By $`L_s\ge.95L,\ -L\le L_h\le L`$,

$$
\begin{gathered}
 \|D\|_{L,*}\le 2.92+\sqrt{2.48\cdot1.71}<4.98,\quad
 \|R\|_{L,*}\le 8.49+1.84\cdot4.98<17.66,\\
 \|w_s\|_L\le4.98/.95<5.25,\qquad
 \|w'_s\|_L=\|L_s^{-1} L_h w_s\|_L\le5.25/.95
\end{gathered}
$$

In the final step use the unrounded $`4.98/.95^2<5.52`$. The reference bound $`|W|\le.715 P`$ puts the operator norm of $`U_s`$ from $`L`$ to $`L,*`$ at most $`.715\cdot1.05^{3/2}<.77`$. For $`U'_s`$ multiply this by $`1.5/.95`$ to obtain at most $`1.22`$.

We have $`\|R_2\|_2\le B(.358)<8.5`$. In §3 of the [basic identity](method.en.md) use the remainder before subtracting the constant when differentiating. Use $`|\kappa'|\le1`$ for the triple products and the quotient rule for the term $`P[j(1+sh)+c(h-a)]/(1+sa)`$ arising from endpoint elimination to get

$$
 \|R_2'\|_2\le 8.76+
  2.92\left(\frac{.532\cdot1.05+.346}{.95}
  +\frac{.346\cdot1.05+2\cdot.358}{.95^2}\right)<15.1 .
$$

Combining bounds the total rate by

$$
 5.38+1.94+(8.5+.05\cdot15.1)5.25+1.22\cdot5.25^2
 +(17.66+.05\cdot8.5+1.54\cdot5.25)5.52<236 .
$$

The upper and lower bounds on $`F_s/F_*`$ and absolute triple-product integral bounds justify these differentiations.
