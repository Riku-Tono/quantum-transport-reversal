# 06. Double scaling and the sign

**English** · [日本語](06_double_scaling.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Let $`p=1-4\beta_*=0.08078689068588\ldots`$ and $`X=n^{-p}`$.
Uniformly for real $`x`$ in any bounded closed interval,

$$
 \boxed{\displaystyle
 n^p\, C_n(\beta_*+x X)\ \longrightarrow\
 \mathcal F(x)=A_1(\beta_*)+K'(\beta_*)x .}
$$

Indeed, $`K(\beta_*+xX)=K'_* xX+O(X^2)`$. Dividing the first correction by $`X`$ gives
$`A_1(\beta_*+xX)\exp(4xX\log n)`$.
The exponent shift tends uniformly to zero. The remaining terms are $`o(X)`$ by the [uniform expansion](02_asymptotic_expansion.en.md).
The equivalent normalization $`c_{n+1}(\infty,\beta_*+xX)/n^{5\beta_*}`$ gives the same limit since $`e^{xX\log n}\to1`$.

## Surviving terms on the boundary

Set $`c=-A_{1,*}/K'_* =0.0250871681\ldots`$.
For fixed $`x<c`$ the sign is eventually positive, and for $`x>c`$ it is eventually negative. This classification holds uniformly on any bounded closed set a positive distance from $`c`$.
Even exactly at $`x=c`$, the Taylor expansion of [05](05_finite_size_scaling.en.md) gives

$$
 C_n(\beta_*+cX)
   =4 A_{1,*} c X^2\log n+O(X^2)>0
$$

for sufficiently large $`n`$. At the next finer scale,

$$
 \frac{C_n(\beta_*+cX+y X^2\log n)}{X^2\log n}
 \longrightarrow K'_* y+4 A_{1,*} c
$$

uniformly for bounded $`y`$. The new boundary is $`y=4c^2`$.

## Order of limits

Since $`C_n`$ itself converges uniformly near $`\beta_*`$, the limits $`b\to\beta_*`$ and $`n\to\infty`$ commute and give zero.
The sign behaves differently. For fixed finite $`n`$ it is positive as $`b\downarrow\beta_*`$, whereas taking $`n\to\infty`$ first gives a negative sign at fixed $`b`$ to the right.
This distinguishes the critical window of width $`n^{-p}`$.

Conversely, for fixed $`b>\beta_*`$ the first size $`N_c(b)`$ with a negative sign satisfies, as $`b\downarrow\beta_*`$, $`N_c(b)\sim[c/(b-\beta_*)]^{1/p}`$.
This agrees with [§9 of the earlier proof](../beta_positivity/proof.md). Again we have used no monotonicity of the coefficient in $`N`$.
