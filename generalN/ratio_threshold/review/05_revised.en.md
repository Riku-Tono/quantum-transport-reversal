# 05. First loss of positivity at each size, revised after review

**English** · [日本語](05_revised.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

This revision of [volume 2, chapter 05](../../research_zeta_asymptotics/05_finite_size_scaling.en.md) corrects the exit-term estimate in §1 and explains the interval computation in §2. Notation and asymptotics follow the original chapter. Define

$$
 \beta_c(N)=\inf\{b>0:c_N(\infty,b)\le0\}
$$

with value $`+\infty`$ for an empty set. For example at $`N=3`$, $`f_2=2^{-b}\le1`$ so the [three-site formula](../../general_coupling/experiments/README.en.md) is always positive.

## 1. Existence and local uniqueness

For sufficiently large $`N`$ the first zero exists, is unique within a fixed neighborhood of $`\beta_*`$ and has negative slope.

Indeed, on $`[0.22,0.23]`$ both $`C_n\to K`$ and $`C_n'\to K'`$ hold uniformly. For derivative convergence, choose a sufficiently small complex neighborhood of this interval with $`\Re b<1/4`$. On the real axis $`L_h`$ has lower bound one on the mean-zero space. The absolute integral of each row of the kernel derivative is bounded independently of $`n`$. For example, bound the right-endpoint sums on each side by $`\int_0^1 2x^{-2\Re b}|\log x|dx`$. The derivative of $`A_h`$ is likewise bounded. Shrinking the neighborhood gives an inverse norm at most two on the mean-zero subspace and $`|A_h|\ge1/2`$.

The $`L^2`$ norms of $`f_h,b_h`$ and the $`L^2`$ norm of the endpoint row are uniformly bounded, so the endpoint equation bounds $`z_h(1)`$ as well. The real-axis lower bound for $`m_h(1)`$ is one. For $`W_h`$, bound the absolute triangle sum by two values of $`G`$ at the real exponent $`\Re b`$ to obtain bounded $`L^2`$ row norms.

**Correction to the exit term.** The same assertion fails for all rows of $`E_h`$. At real $`b>0`$ in the row with $`X=h\le1/4`$, taking $`Y\ge1/2`$ gives a lower bound by a positive constant times $`h^{-b}`$. Here $`X,Y`$ are the right endpoints of the cells of $`x,y`$. Instead put $`\sigma=\Re b`$ and choose the complex neighborhood with $`0<\sigma<1/4`$. With zero on diagonal cells,

$$
 |E_h(x,y)|=|X-Y|^{1-\sigma}(XY)^{-\sigma}\le (XY)^{-\sigma},
 \qquad
 \|E_h\|_{L^2([0,1]^2)}
 \le h\sum_{j=1}^n (jh)^{-2\sigma}
 \le \frac1{1-2\sigma}.
$$

For $`\Delta v=v(x)-v(y)`$ we have $`\|\Delta v\|_{L^2([0,1]^2)}\le2\|v\|_2`$. Thus Cauchy–Schwarz bounds the absolute value of $`\mathcal E_h(v)`$ on the triangle by $`2\|v\|_2/(1-2\sigma)`$. This also applies to bounded linear combinations of solutions including reflections. The single endpoint row $`Y=1`$ needed separately in $`B_h`$ is bounded by $`X^{-\sigma}`$.

Hence $`C_n`$ is holomorphic and uniformly bounded on a common neighborhood. Real-axis convergence, the normal family theorem and the identity theorem imply locally uniform convergence in the complex neighborhood. Cauchy's formula then gives convergence of derivatives without termwise differentiation of real-axis asymptotics.

By [04](../../research_zeta_asymptotics/04_critical_sign.en.md) we have $`K'<-28`$ and opposite endpoint signs. For sufficiently large $`N`$, $`C_n`$ therefore decreases strictly on this interval and has a unique simple root. Positivity at all sizes up to and including $`\beta_*`$ makes this the first root. Defining the onset of negativity by strict inequality gives the same infimum.

## 2. Leading convergence term and logarithmic correction

Set $`p=1-4\beta_*`$, $`X=n^{-p}`$ and $`L=\log n`$. A star on a coefficient means evaluation at $`\beta_*`$. For $`\delta=\beta_c(N)-\beta_*`$,

$$
 \boxed{\displaystyle
 \delta=cX+
 \left[4c^2 L-\frac{K''_*c^2/2+A'_{1,*}c}{K'_*}\right]X^2
 +o(X^2),\qquad c=-\frac{A_{1,*}}{K'_*}.}
$$

Here $`0.02508716808<c<0.02508716814`$.

**Interval justification.** Dividing only the displayed endpoints of $`A_{1,*}`$ and $`-K'_*`$ and rounding outward gives merely $`0.02508716804<c<0.02508716816`$. The narrower interval uses the balls before display rounding in the [original certificate](../../beta_positivity/root/critical.py). The [recheck](critical_check.py) evaluated the derivative and numerator over the entire previously reported root enclosure and verified directly that the quotient ball lies inside the stated open interval. See the [record](../verification.txt). The value at the midpoint of the root interval provides a separate comparison.

Apply the mean value theorem between $`\beta_*`$ and the zero. By $`C_n(\beta_*)\sim A_{1,*} X`$ and derivative convergence above, $`\delta\sim cX`$. Since $`1-3\beta_*>2p`$, the second and subsequent corrections are $`o(X^2)`$ here. Expanding $`X\exp(4\delta L)`$ in the first correction first gives $`\delta-cX=O(X^2 L)`$. Substitution yields the displayed formula. The logarithm comes from dependence of the exponent on $`b`$.

## 3. Recursion through the order of the third correction

Set $`Y=n^{-(1-3\beta_*)},\ Z=n^{-(1-2\beta_*)}`$. Assign to $`X,Y,Z`$ the respective weights $`p,1-3\beta_*,1-2\beta_*`$ and absorb $`L`$ into the coefficients. Set successive terms of the expression below to zero in increasing weight order.

$$
 K(\beta_*+d)+\sum_{j=1}^3 A_j(\beta_*+d)
              X_j e^{(5-j)d L},\qquad (X_1,X_2,X_3)=(X,Y,Z).
$$

Keep only $`X,\ldots,X^6,\ Y,XY,X^2Y,\ Z`$. Starting with $`d=0`$, divide the current coefficient of each monomial by $`-K'_*`$ and add the result as the coefficient of that monomial in $`d`$. Only $`K'_*d`$ introduces the new term at the same weight, so each step fixes one coefficient.

The functions $`K,A_j`$ are locally analytic. The integrals defining $`A_3`$ are also holomorphic in a small neighborhood with $`\Re b<1/4`$. Each of $`7p,\ 3p+1-3\beta_*,\ 2(1-3\beta_*)`$ exceeds $`1-2\beta_*`$. Thus for $`d=O(X)`$ the Taylor truncation remainder is $`o(Z)`$ even after multiplying by any fixed power of the logarithm. The uniform remainder in [02](../../research_zeta_asymptotics/02_asymptotic_expansion.en.md) is also $`o(Z)`$ since $`e^{2d L}=1+o(1)`$. The lower bound on derivative magnitude near the zero implies that the polynomial $`d`$ and true $`\delta`$ differ by $`o(Z)`$.
