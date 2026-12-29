# 05. First loss of positivity at each size

**English** · [日本語](05_finite_size_scaling.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

> **Correction.** The [revised proof](../ratio_threshold/review/05_revised.en.md) replaces the uniform row-norm estimate for the exit term in §1 with a two-variable integral estimate. The text below is the original, uncorrected version.

$$
 \beta_c(N)=\inf\{b>0:c_N(\infty,b)\le0\}
$$

If the set is empty, take the value $`+\infty`$. For example, at $`N=3`$ we have $`f_2=2^{-b}\le1`$, so the [three-site formula](../general_coupling/experiments/README.en.md) is always positive.

## 1. Existence and local uniqueness

For sufficiently large $`N`$ the first zero exists, is unique in a fixed neighborhood of $`\beta_*`$ and has negative slope.

Indeed, besides $`C_n\to K`$ we have $`C_n'\to K'`$ uniformly on $`[0.22,0.23]`$. The latter requires the following argument.
Choose a sufficiently small complex neighborhood of this interval preserving $`\Re b<1/4`$. On the real axis, $`L_h`$ has lower bound 1 on the mean-zero subspace.
The absolute integral of each row of the differentiated kernel is bounded independently of $`n`$.
For example, bound the right-endpoint sums on either side by $`\int_0^1 2x^{-2\Re b}|\log x|dx`$. The derivative of $`A_h`$ is similarly bounded.
Hence by shrinking the neighborhood we obtain an inverse of norm at most 2 on the mean-zero subspace and $`|A_h|\ge1/2`$.
The $`L^2`$ norms of $`f_h,b_h`$ and the $`L^2`$ norm of the endpoint row are uniformly bounded. The endpoint equation also bounds $`z_h(1)`$ since $`m_h(1)`$ has lower bound 1 on the real axis.
For $`W_h`$ the absolute triangular sum is bounded by two copies of $`G`$ with real exponent $`\Re b`$, and the row $`L^2`$ norm is bounded.
The same applies to $`E_h`$, so $`C_n`$ is holomorphic and uniformly bounded in a common neighborhood.
Convergence on the real axis, the normal family theorem and the identity theorem give locally uniform convergence in the complex neighborhood. Cauchy's formula then gives convergence of derivatives without termwise differentiation of a real-axis asymptotic expansion.

By [04](04_critical_sign.en.md), $`K'<-28`$ and the endpoint signs differ. Thus for sufficiently large $`N`$ the function $`C_n`$ is strictly decreasing on this interval with exactly one simple root.
Positivity at every size up to $`\beta_*`$ shows this is the first root.
Defining the first occurrence of negativity by a strict inequality gives the same infimum.

## 2. Leading convergence term and logarithmic correction

Put $`p=1-4\beta_*`$, $`X=n^{-p}`$ and $`L=\log n`$. A star on a coefficient denotes evaluation at $`\beta_*`$.
For $`\delta=\beta_c(N)-\beta_*`$ we have

$$
 \boxed{\displaystyle
 \delta=cX+
 \left[4c^2 L-\frac{K''_*c^2/2+A'_{1,*}c}{K'_*}\right]X^2
 +o(X^2),\qquad c=-\frac{A_{1,*}}{K'_*}.}
$$

$`0.02508716808<c<0.02508716814`$.
Apply the mean value theorem between $`\beta_*`$ and the zero. By $`C_n(\beta_*)\sim A_{1,*} X`$ and convergence of the derivatives above we have $`\delta\sim cX`$.
Since $`1-3\beta_*>2p`$, the second and higher corrections are $`o(X^2)`$ in this calculation.
Expanding $`X\exp(4\delta L)`$ in the first correction first gives $`\delta-cX=O(X^2 L)`$. Substituting back yields the displayed formula.
The logarithm arises from the dependence of the exponent on $`b`$.

## 3. Recursion through the order of the third correction

Set $`Y=n^{-(1-3\beta_*)},\ Z=n^{-(1-2\beta_*)}`$.
Assign $`X,Y,Z`$ the respective weights $`p,1-3\beta_*,1-2\beta_*`$.
Treat $`L`$ as part of the coefficients. Set the following expression to zero in order of increasing weight.

$$
 K(\beta_*+d)+\sum_{j=1}^3 A_j(\beta_*+d)
              X_j e^{(5-j)d L},\qquad (X_1,X_2,X_3)=(X,Y,Z).
$$

Retain only the monomials $`X,\ldots,X^6,\ Y,XY,X^2Y,\ Z`$.
Starting with $`d=0`$, divide the current coefficient of each monomial by $`-K'_*`$ and add the result as its coefficient in $`d`$.
Only $`K'_*d`$ introduces the new term at the same weight, so each step determines the coefficient.
The functions $`K,A_j`$ are locally analytic. The integrals defining $`A_3`$ are also holomorphic in a small neighborhood with $`\Re b<1/4`$.
Each of $`7p,\ 3p+1-3\beta_*,\ 2(1-3\beta_*)`$ exceeds $`1-2\beta_*`$.
Thus the Taylor truncation remainder for $`d=O(X)`$ is $`o(Z)`$ even after multiplication by a fixed power of the logarithm.
The uniform remainder of [02](02_asymptotic_expansion.en.md) is also $`o(Z)`$ by $`e^{2d L}=1+o(1)`$.
The lower bound on the magnitude of the derivative near the zero implies that the resulting polynomial $`d`$ differs from the true $`\delta`$ by $`o(Z)`$.
