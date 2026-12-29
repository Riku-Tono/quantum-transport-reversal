# A short-distance condition that removes the amplitude-ratio restriction at exponent 0.229

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`b=0.229,\ s=2b,\ r=1-2s,\ a=1-s,\ \xi=2^{-20},\ \delta=2^{-10}`$. Let $`F\in\mathcal A_b,\ F(1)=1,\ k=F^2,\ Z(x)=x^s k(x)`$. The following quantity lies between $`0`$ and $`1`$.

$$
 \mathcal M(F)=\frac{r}{\xi^r Z(\delta)^2}\int_0^\xi F(x)^4dx
 =\int_0^\xi\left(\frac{Z(x)}{Z(\delta)}\right)^2
          \frac{r x^{r-1}}{\xi^r}\,dx .
$$

**Theorem.** Even for unbounded amplitudes, $`\mathcal M\le0.81`$ implies $`H[F]>0.001`$. In particular,

$$
 Z(\xi)\le0.9 Z(\delta)
 \quad\Longleftrightarrow\quad
 F(\xi)/F(\delta)\le\sqrt{0.9}\,1024^{0.229}
$$

is sufficient. No assumptions on the intermediate local exponents or the number of switches are needed.

On a finite lattice the same condition applies to $`F`$ obtained by [log-log linear interpolation and extension to the origin](../../ratio_crest/upper/cutoff.en.md). If $`f(1)/f(n)\ge180`$, then $`H_n>H[F]`$. Below that ratio, the existing all-lattice theorem again gives $`H_n>0.001`$. Thus, together with the [amplitude-ratio proof](../cap/README.en.md), any instance of $`H_n\le0`$ requires **an amplitude ratio greater than 10,000 and $`\mathcal M>0.81`$**. Moreover, for every $`0<t\le\xi`$,

$$
 (Z(t)/Z(\delta))^2>1-0.19(\xi/t)^r .
$$

This follows because $`1-(Z/Z(\delta))^2`$ is nonincreasing. For a one-breakpoint profile that starts as a pure power and then becomes constant, if the breakpoint is to the right of $`\delta`$ then $`\mathcal M=1`$. Thus this condition alone cannot cover all profiles.

## Proof

Use the [main check at exponent 0.229](../cap/verify.py) and the [saved-weight check](../cap/results.txt) unchanged. The amplitude cap of 10,000 enters only through the upper bound for $`x<\xi`$ in the final integral. We show that the same bound remains valid under the new condition.

On each leaf set $`t=u_1\ge Z(\delta)`$ and $`h=t x^{-s}`$. Then $`k\le h`$. Assuming $`H\le0.001`$, the portion over $`x<\xi`$ of the final cost to be bounded above, including the constant term, is

$$
 \Phi(k)=e k^2-f k^{3/2}-m k+j\sqrt{k}+C,\qquad f,j\ge0 .
$$

With the usual tangent from the [short-distance correction in the previous chapter](../../ratio_peak/positive/short.en.md), $`e=\bar c/A_0-\zeta,\ f=\kappa,\ j=\kappa K,\ m=2\bar c+V_1+g-\kappa B_1-\eta`$. Without the correction, $`f=j=\zeta=\eta=0`$. Here $`V_1`$ is the dual coefficient for the first cell, and the two additional linear corrections vanish at this position.

[check.py](check.py) directly verifies $`V_1\le5,\ t\ge0.125`$ before correction on all 20,896 nonempty leaves. Since $`g\le5,\ \bar c\le0.600,\ A_0\le2,\ \bar c\ge0.52`$, $`m\le12`$. For the usual tangent we have $`0\le\zeta\le0.05,\ t\ge0.3,\ e\ge0.21,\ f\le1`$. Without correction $`e\ge0.26`$. The coefficients of the finer tangent are unnecessary for this comparison.

Since $`k\le h`$,

$$
 \Phi(h)-\Phi(k)\ge e h^2(1-k^2/h^2)
 \left(1-\frac{f}{e\sqrt h}-\frac{12}{eh}\right).
$$

Under the normalized measure proportional to $`x^{r-1}dx`$, both of the last two factors are nonincreasing. The mean of their product is at least the product of their means. The mean of the first factor is $`1-(Z(\delta)/t)^2\mathcal M\ge1-\mathcal M\ge0.19`$. The mean of the second factor is

$$
 1-\frac{fr}{e\sqrt{h(\xi)}(1-3b)}
 -\frac{12r}{e h(\xi)(1-2b)}>0.83 .
$$

Indeed, $`\xi^{-s}>560`$ gives $`h(\xi)\ge168`$ when using the tangent and $`h(\xi)\ge70`$ otherwise. Thus with $`J=e t^2\xi^r/r`$,

$$
 \int_0^\xi\Phi(k)\le\int_0^\xi\Phi(h)-0.19\cdot0.83J .
$$

On the other hand, when using the tangent, the usual cost upper bound in the [main amplitude-ratio check](../cap/verify.py) is at least $`\int\Phi(h)`$ less a deduction of at most

$$
 J\,2s\,(10^{-8})^{r/s}/\xi^r<0.102J
$$

This counts only the reduction of the quadratic term from truncation. The two negative terms give nonnegative compensation. The condition $`m\ge0`$ is required to use this branch. Even when splitting cases, the quantity used for comparison is either at least the usual tangent bound with $`t`$ replaced by $`0.97t`$, or is the bound before splitting. Reducing $`t`$ increases the two negative terms. We account for the decrease in the positive square-root term jointly as follows.

$$
 -f h^{3/2}+j\sqrt h=-f\sqrt h(h-K).
$$

We have $`0.97h\ge K`$. Indeed, $`K`$ is at most the first-cell lower bound and at most $`25`$, while $`0.97h\ge0.97\cdot168`$. Thus the right-hand side increases as $`h`$ decreases. Consequently, every upper bound used is at least

$$
 \int_0^\xi\Phi(h)-\{1-0.97^2(1-0.102)\}J
$$

The uncorrected branch also checks $`m\ge0`$. Dropping the negative linear term increases the upper bound further. All rounding is upward. Since $`1-0.97^2(1-0.102)<0.19\cdot0.83`$, every leaf remains valid under the new condition. This completes the proof.

~~~sh
python -B generalN/ratio_tide/moment/check.py
~~~

This check supplements the [full verification of the original certificate](../cap/README.en.md).
