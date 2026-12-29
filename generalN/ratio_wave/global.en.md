# Necessary conditions for a worst-case profile in the continuum limit

**English** · [日本語](global.md) · [Project overview](../../README.md) · [Appendix index](../../APPENDICES.md)

> **Later result.** The [final comparison](../ratio_current/README.en.md) proves that the one-breakpoint profile is the unique normalized global minimizer at the critical exponent. The bounds and open questions below record the results at this earlier stage.

**Conclusion.** Let $`b_\infty`$ be the first exponent at which the continuum minimum reaches zero. A global minimizer exists at that exponent. Every global minimizer follows an exact power law at sufficiently short distances and is exactly constant at sufficiently long distances. This chapter leaves the intervening profile undetermined. In particular, a profile whose local exponent keeps decreasing throughout the full range of distances cannot be optimal.

## 1. The limit of the finite-size minima

Let $`0\le b\le0.230`$. Normalize by $f(n)$ and let $`m_n(b)`$ be the minimum of the [finite-size expression](positive/README.en.md) $`H_n=\rho^2f(n)c_{n+1}[f]/(2n)`$. This is a minimization over a closed box of adjacent ratios of $f$ up to length $n$. We can extend the sequence by a constant thereafter. The coefficient depends continuously on the positive amplitudes. Parametrizing the logarithmic ratios by variables in $[0,1]$ also gives continuity of $`m_n`$ in $b$.

For the continuum problem, normalize by $F(1)=1$ and define

$$
 \mathcal A_b=\{F:(0,1]\to(0,\infty):\
 1\le F(x)/F(y)\le(y/x)^b\quad(0<x\le y\le1)\},\qquad
 m_\infty(b)=\min_{F\in\mathcal A_b} H[F]
$$

Here $H$ is the [continuum quantity](variation/README.en.md) of §2. For a general normalization the corresponding expression is $H[F]/F(1)^3$. The function $`\log F(e^{-t})`$ vanishes at $t=0$, is nondecreasing and has Lipschitz constant at most $b$. Thus $`\mathcal A_{0.230}`$ is compact for uniform convergence on compact intervals. The constraints pass to the limit even as $b$ varies.

The [convergence lemma for rescaled profiles](../general_coupling/oscillation.en.md), §1, applies with a common dominating function because $4b<1$. As $`n\to\infty`$, if the normalized grid sequences interpolated linearly in log–log coordinates converge locally uniformly to $F$, then

$$
 \rho\longrightarrow\int F^2,\qquad H_n\longrightarrow H[F].
 \tag{1}
$$

Extend the profiles by a constant for $x<1/n$. Conversely, sampling a continuum profile at $j/n$ always gives an admissible grid sequence. In particular, $H$ itself is continuous. Indeed, given $`F_j\to F`$, choose for each $`F_j`$ a grid size $`n_j\ge j`$ with sampling error at most $1/j$, then apply (1) again. This establishes existence of the minimum.

More generally, for any $`b_j\to b,\ n_j\to\infty`$,

$$
 \boxed{m_{n_j}(b_j)\longrightarrow m_\infty(b)} .
 \tag{2}
$$

For the lower limit, interpolate the minimizing sequences and take a convergent subsequence. For the upper limit when $b>0$, take a minimizer $F$ and sample $`F^{b_j/b}`$. For $b=0$, use the constant profile. The same argument within the continuum class gives continuity of $`m_\infty`$. Hence (2) holds uniformly for $`b\in[0,0.230]`$.

Each minimum is nonincreasing in $b$. The [positivity proof](positive/README.en.md) gives $`m_\infty(61/271)\ge1/1000`$, and the [negative example](upper/README.en.md) gives $`m_\infty(0.230)<0`$. Writing $`b_\infty`$ for the first zero, we obtain

$$
 \frac{61}{271}<b_{\rm sup}\le b_\infty .
$$

The strict inequality on the left deserves attention. By continuity and (2), all sufficiently large sizes have positive minima in a neighborhood of $61/271$. We can shrink the neighborhood to keep the remaining finitely many $`m_n`$ positive simultaneously. Section 4 proves the right-hand inequality. The proof on the left supplies no explicit width for the neighborhood.

## 2. Endpoint conditions for continuum minimizers

Fix any $b$ such that $`m_\infty(b)=0`$ and take an arbitrary global minimizer $F$. Its local exponent $`\alpha(x)=-d\log F(x)/d\log x`$ satisfies $`0\le\alpha\le b`$ almost everywhere. The derivation of the [adjoint formulas](variation/README.en.md) (2)–(3) is independent of the number of breakpoints. Keep the notation $`P=F^2,\ A=\int P,\ I=\int T,\ z,\lambda`$ and write

$$
 S(r)=DH[\mathbf1_{x<r}],\qquad
 \alpha=b\ \text{a.e. on }\{S<0\},\qquad
 \alpha=0\ \text{a.e. on }\{S>0\}.
 \tag{3}
$$

Indeed, if there is a set of positive measure where the sensitivity is negative and $`\alpha`$ can increase, perturb in the direction $`b-\alpha`$ on a subset away from the origin. This gives $`\int S\,\delta\alpha\,dr/r<0`$, a contradiction. The argument for positive sensitivity is analogous.

**Long distances.** We have $S(1-)=3H-B+2I/A$. This expression comes from the value at the junction $x=1$. On the triangle $`t,d>0,\ t+d\le1`$, interchange $t$ and $d$, average the two expressions and put $w=t+d$. Then

$$
 I=\frac32\int_0^1 w^2 F(w)
              \int_0^1 F(wv)F(w(1-v))\,dv\,dw
 \ \ge\ 3B\int_0^1w^2dw=B .
$$

Since $F$ is nonincreasing and $`A\le1/(1-2b)<2`$, we have $S(1-)>0$. Thus $F$ is constant on an open interval adjoining $1$.

**Short distances when $`F(0+)=\infty`$.** Since $`D(x)=\int P(|x-y|)\,dy\to A`$ and $`P\in L^2`$, the principal equation gives $`z(x)\sim P(x)/A`$. We have $W(0,y)=T(1-y)$, and $`|W|\le d^{-b}/(1-b)`$ gives $`\int W(x,y)\,dy\to I`$. The rows of $W$ and of $P(d)$ have uniformly bounded $L^2$ norms. Moreover, $e(x)=O(F(x))=o(P(x))$, and the functions $Re,T,RP$ are bounded near the origin. The adjoint equation therefore yields

$$
 \lambda(x)\sim -2I P(x)/A^2,\qquad
 S(r)\sim-\frac{4I}{A^2}\int_0^r F(x)^4\,dx .
 \tag{4}
$$

To check the second equivalence, the leading term in the adjoint formula is $`2\int_0^r P\lambda`$. The endpoint term and the term involving $`\Delta z\Delta\lambda`$ are $`O(\int_0^r P)`$. The direct variations of $B,T,W$ are $`O(\int_0^r F)`$. Indeed, for the integral over $t<r$ in $G$, use $`(2t+d)F(t+d)\le2`$. For the outer region $d<r$, at fixed $d$ use $`\int|\Delta z|^2\,dx\le4\|z\|_2^2`$.

The direct variation of $E$ is $`O(\int_0^r F^3)`$ when $x<r$ or $y<r$ and $`O(\int_0^r dF(d)\,dd)`$ when $d<r$. For the first bound use $z=O(P)$ near the origin and boundedness of $Rz$. For the second use $`\|F(x)F(x+d)\|_{L^2(dx)}\le\|P\|_2`$. All these terms are of lower order than the leading term because $`F(r)\to\infty`$. Thus (3) implies $`\alpha=b`$ at short distances.

## 3. Excluding a finite limit at short distances

Suppose $`M=F(0+)<\infty`$. The [proof with a cap on the amplitude ratio](cap/README.en.md) requires $M>50$. Under the boundedness assumption, we can take $`F,z,\lambda`$ continuous up to both endpoints. Indeed, monotonicity and the logarithmic Lipschitz condition give a continuous extension of $F$. For $`z,\lambda`$, divide each integral equation by its row degree.

Set $`J=\int_0^1 yP(y)\,dy\le1/(2-2b)<1`$ and $`z_0=z(0),\ \lambda_0=\lambda(0)`$. In the adjoint formula take $`h=\mathbf1_{x<r}`$, divide by $r$ and let $`r\downarrow0`$. This gives

$$
 \begin{aligned}
 \lim\frac{S(r)}r={}&
 M\left(1+2J(z_0-z_1)-2\int_0^1 yP(y)(z(y)-z(1-y))\,dy\right)\\
 &+2M^2(\lambda_0+I/A).
 \end{aligned}
 \tag{5}
$$

To see the contributions separately, $B$ gives $M$. The region $t<r$ inside $T$ gives $`M\int yP(y)(z(1-y)-z_1)\,dy`$. The region $x<r$ in $E$ gives $`M\int yP(y)(2z_0-z_1-2z(y)+z(1-y))\,dy`$. In $G$, the region $t+d<r$ has area $O(r^2)$. In the outer part of $T$, the contribution from $1-x<r$ vanishes because $`z(x)-z_1\to0`$. Inside $W$, the range $t<r$ contributes only in the strips $x<r$ or $1-y<r$, so its contribution is $O(r^2)$. The same holds for $y<r$ in $E$. For the terms with $d<r$, either the distance factor or the difference in solution values vanishes. Combining the remaining terms in the adjoint formula gives (5).

The following coarse bounds suffice.

$$
 1\le A<2,\quad 1/2\le B\le I,\quad
 \|P\|_2<4,\quad\|z\|_2<4,\quad
 \|T\|_2<2,\quad I<2,\quad \|e\|_2<2,\quad\|\lambda\|_2<80 .
$$

Bounding the integrand by a pure power gives $`G(d,p)\le[p(p+d)]^{1-b}/(1-b)`$. We also have $`|e|\le F/(1-b)`$, and the row integrals of $`|W|`$ are bounded by $2/(1-b)^2<4$. Thus the operator norm of $`U_W`$ is less than $8$. The inverse norm bound of $1$ on the mean-zero subspace and the adjoint equation give the last estimate.

At the origin, $`Az_0=M^2-A+\int Pz`$ and $`\int Pz=\langle z,Lz\rangle\ge0`$, so $`z_0\ge M^2/A-1`$. We also have $`z_0-z_1\le(M^2+32)/A`$. Evaluating the adjoint equation at the origin gives

$$
 \begin{aligned}
 A\lambda_0
 &= 2MJ+B-2Iz_0+2\int (RT)z-I/A+\int P\lambda\\
 &\le -M^2/2+2M+341 .
 \end{aligned}
$$

Here we used $`e(0)=MJ,\ e(1)=-B,\ B\le A/2<1,\ 2I/A>1/2`$ and $`1+4+2\cdot2\cdot4+4\cdot80=341`$. The last integral in (5) has absolute value at most $64$ including its factor of $2$, so

$$
 \lim\frac{S(r)}r\le\frac{2M^2}{A}
 \left(-\frac{M^2}2+3M+343+\frac{129}{M}\right)<0\qquad(M>50).
$$

Equation (3) therefore requires $`\alpha=b`$ near the origin. Since $b>0$, this forces $`F(0+)=\infty`$, a contradiction.

## 4. How the worst-case profile relates to finite sizes

The preceding argument shows that if $`m_\infty(b)=0`$, then for every minimizer $F$ there exist $`0<r_0\le r_1<1,\ c>0`$ such that

$$
 F(x)=c x^{-b}\quad(0<x<r_0),\qquad
 F(x)=1\quad(r_1<x\le1)
$$

Continuity of $S$ gives at least one interior point with $S=0$. If $S$ has only one zero, the minimizer has a single breakpoint. The argument here does not prove uniqueness of the zero.

Take $`b_\infty<b'\le0.230`$. For a minimizer at $`b_\infty`$, increase $`\alpha`$ slightly on a closed interval of short distances where $S<0$, leaving it unchanged elsewhere. The first variation in (3) gives $H<0$ while the constraint at $b'$ still holds. By (1), every sufficiently large finite size admits a sequence with a negative coefficient. Thus $`b_{\rm sup}\le b_\infty`$, and $`b_\infty`$ is also the only zero of the continuum minimum in this exponent range.

On the other hand, suppose $`b_{\rm sup}<b_\infty`$. By (2), every sufficiently large size has a positive minimum in a neighborhood of $`b_{\rm sup}`$. The remaining finitely many minima are continuous and all positive to the left of the supremum, so at least one must reach zero at the supremum itself. The [amplitude-ratio condition](cap/README.en.md) forces that size to satisfy $`N\ge24\,368\,350`$. At this stage two questions remained. What happens in the middle of the continuum minimizer? Can a finite size reach zero first? The [later transfer proof](../ratio_crest/upper/cutoff.en.md) answers the second question.

## 5. Arbitrary endpoint changes to the optimized one-breakpoint profile

Even before establishing global minimality, we can compare profiles directly when changes are confined to the two ends. Use the [one-breakpoint critical exponent](variation/convexity.en.md) $`b_c=\beta(u_*)`$ and define

$$
 F_*(x)=\frac{\min(x,u_*)^{-b_c}}{u_*^{-b_c}}
$$

In this section $`u_*`$ is the unique minimizer on $[0.666179,0.666216]$.

**Theorem.** There exists $`\epsilon>0`$ such that every $`G\in\mathcal A_{b_c}`$ satisfies

$$
 \alpha_G=\alpha_{F_*}\quad\text{a.e. on }[\epsilon,1-\epsilon],
 \qquad G\ne F_*
 \quad\Longrightarrow\quad H[G]>H[F_*]=0 .
$$

A change at the long-distance end may rescale the amplitude in the middle. We place no further restriction on the size of changes to the local exponent at the two ends or on the number of breakpoints. The proof gives existence of $`\epsilon`$ without computing its value.

**Stability of the endpoint signs.** Suppose $`F_j\to F_*`$ locally uniformly, with $`F_j\in\mathcal A_{b_c}`$ and $`r_j\downarrow0`$. Then

$$
 \frac{S_{F_j}(r_j)}{\int_0^{r_j} F_j^4}\longrightarrow
 -\frac{4I_*}{A_*^2}<0,\qquad
 S_{F_j}(1-r_j)\longrightarrow -B_*+2I_*/A_*>0 .
 \tag{6}
$$

We do not require each $`F_j`$ to diverge at the origin. For any fixed $x>0$, eventually $`F_j(r_j)\ge F_j(x)`$. Hence $`F_j(r_j)\to\infty`$. Applying the estimates of §2 along the sequence gives, uniformly for $`0<x\le r_j`$,

$$
 \frac{z_j(x)}{P_j(x)}\to1/A_*,\qquad
 \frac{\lambda_j(x)}{P_j(x)}\to-2I_*/A_*^2 .
$$

Here $`D_j(x)-A_j=O(x^{1-2b_c})`$. The squared row norms of $`P_j(d), W_j(x,y)`$ and the integrals of the squares of $`z_j,\lambda_j`$ have a common upper bound. To prove uniformity in $`\int W_j(x,y)\,dy\to I_*`$, make the strip where $y$ is close to zero uniformly negligible using $`|W_j|\le d^{-b_c}/(1-b_c)`$, then use $`x\to0`$ and local uniform convergence on the remainder. At the lower integration endpoint in $G(d,p)$, the dominating function $`2t^{-b_c}`$ suffices. For the remainders in §2, whenever $`1\le q\le3`$ we have $`\int_0^{r_j}F_j^q/\int_0^{r_j}F_j^4\le F_j(r_j)^{q-4}`$. This proves the first limit.

For the second limit, use the complementary-set representation of the adjoint formula. Row estimates for the two equations give $`|z_j(x)|\le C_1 x^{-2b_c}`$ and $`|\lambda_j(x)|\le C_2(x^{-2b_c}+(1-x)^{-2b_c})`$. With $`h=\mathbf1_{x>1-r_j}`$, all terms that do not involve $h(1)$ thus admit a common integrable majorant and tend to zero. For example, $`P_j(d)|\Delta z_j\Delta\lambda_j|`$ is bounded by a constant times $`d^{-2b_c}\sum_{v=x,y}(v^{-4b_c}+(1-v)^{-4b_c})`$. In the remaining triple products, to bound the variation of $`|W|`$ add the absolute values of the two $G$ terms. For $E$ use $`dF_j(d)\le1`$. Combining these observations with $`H[F_j]\to0`$ gives (6).

**Proof of the comparison.** As $`\epsilon`$ tends to zero, all profiles whose local exponents agree on the middle interval of the theorem converge locally uniformly to $`F_*`$. Indeed, to the right of any fixed $x>0$, if $`\epsilon<x`$ the log amplitudes differ by at most $`b_c\log(1/(1-\epsilon))`$. By (6), fixing a sufficiently small $`\epsilon`$ therefore gives the following signs **simultaneously for every such profile**.

$$
 S<0\quad(0<r<\epsilon),\qquad S>0\quad(1-\epsilon<r<1)
$$

Otherwise, we could take $`\epsilon_j\downarrow0`$ and choose points where the signs were reversed or the sensitivity vanished, contradicting (6).

Take $`\epsilon<\min(u_*,1-u_*)`$. The exponent of $`F_*`$ equals $`b_c`$ on the left and $0$ on the right. Any change to $G$ must therefore be nonpositive on the left and nonnegative on the right. First select a subset away from the origin where the change is nonzero on a set of positive measure. Vary only that part by linear interpolation of the exponent. Throughout the interpolation the exponent on the middle interval is unchanged, and the adjoint integral $`\int S\,\delta\alpha\,dr/r`$ is strictly positive at every step. Hence $H$ increases strictly. Adding the remaining changes restricted to $`r\ge1/j`$ cannot decrease it by the same argument. Finally, let $`j\to\infty`$ and use continuity from §1. The initial strict increase persists.

Let $`\kappa>0`$ be half the smaller absolute value of the two limits in (6). Shrinking $`\epsilon`$ if necessary, the same contradiction argument guarantees both $`-S(r)\ge\kappa\int_0^r F^4\ge\kappa r`$ on the left and $`S(r)\ge\kappa`$ on the right. Integrating along the exponent interpolation gives

$$
 H[G]\ge \kappa\left(\int_0^\epsilon(b_c-\alpha_G(r))\,dr
            +\int_{1-\epsilon}^1\alpha_G(r)\,\frac{dr}r\right).
$$

This comparison excludes changes confined to the two ends. Allowing arbitrary changes to the exponent in the middle, including near the breakpoint, exceeds the scope of (6).
