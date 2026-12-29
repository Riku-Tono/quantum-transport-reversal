# Amplitude bound for bounded stationary points and a three-point test

**English** · [日本語](amplitude.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

## 1. An upper bound on the amplitude of bounded stationary points

Normalize the endpoint by $`F(1)=1`$. For **every admissible profile** with $`0\le b\le0.23`$,

$$
 F(x)\ge11.5\quad\Longrightarrow\quad D_F(x)<0 . \tag{1}
$$

Consequently, once a first-order stationary point reaches amplitude $`11.5`$, we have $`S_F<0`$ everywhere to the left, and the exponent equals $`b`$ almost everywhere there. Every bounded first-order stationary point must satisfy $`\sup F\le11.5`$. This requires no assumption on a pure power law at the left end or on the sign of $`H`$.

Use the notation of [the density formula (2)](../../ratio_crest/sensitivity/README.en.md) and [the right endpoint estimate](../stationary/tail.en.md). Let $`P=F^2`$, $`Z=z-z(1)`$, $`K_x(y)=P(|x-y|)`$, $`m=\int K_x`$ and $`\mu=\int W(x,y)dy`$. Suppose $`F(x)\ge11.5`$ and set $`p=P(x)`$ at that point. Since $`F(x)\le x^{-0.23}`$, we have $`x<2^{-15}`$. These estimates and [the row-sum bound](../../ratio_crest/upper/transfer.en.md) yield

$$
 \begin{gathered}
 \|Z\|_2\le2.5,\quad\|\lambda\|_2\le8.04,\quad
 A\le m\le A+x^{0.54}/0.54<A+0.007<1.86,\\
 \|K_x\|_2\le\sqrt{(1+x^{0.08})/0.08}<4.3,\qquad
 \mu\ge I-20x^{0.77}>0.443A .
 \end{gathered}
$$

The last estimate uses $`I\ge0.45A`$. Indeed, for $`A\le10/9`$ we have $`I\ge1/2`$. Above this range use the estimate [in §1 of the right endpoint proof](../stationary/tail.en.md), $`I\ge1.5\sqrt{0.54 A}/0.77-1`$, and concavity to reduce the check to the endpoints $`10/9,50/27`$.

**Negative leading term.** Each row of the primal solution satisfies $`mZ(x)=p-A+\langle K_x,Z\rangle`$. Hence

$$
 (p-A)/m\le Z(x)\le(p+11)/A,\qquad 2\mu Z(x)>0.86p .
$$

The second inequality follows from $`2\cdot0.443(1-1.86/11.5^2)/1.01>0.86`$. The same upper bound applies for $`0<y\le x`$. By the log-slope constraint and monotonicity, setting $`g(y)=Z(y)-Z(y+x)`$ to zero outside $`(0,1-x)`$ yields

$$
 \|g\|_2\le\|Z\|_{L^2(0,x)}
 \le \sqrt x(3.54p+11)/A<0.0203p/A .
$$

Here we used $`g^2\le Z(y)^2-Z(y+x)^2`$ and $`P(y)\le p(x/y)^{0.46}`$.

**Combining the two adjoint terms.** Let $`\Delta_x`$ denote the difference over a distance $`x`$ and put $`k=K_x/m-1-g+g(\cdot-x)`$. Since $`g\ge0`$,

$$
 \begin{aligned}
 \|k\|_2^2&\le(4.3/m)^2+2\|g\|_2^2+2(4.3/m)\|g\|_2,\\
 m\left(\lambda(x)-\int\Delta_x z\,\Delta_x\lambda\right)
 &=T(x)+2e(x)-e(1-x)-(I/A)P(1-x)\\
 &\quad-2\mu Z(x)+2\int W(x,y)Z(y)dy+m\langle k,\lambda\rangle .
 \end{aligned}
$$

Thus $`m|\langle k,\lambda\rangle|<0.46p`$. Also $`|W|\le1.3F(|x-y|)`$ gives $`2\int |W|Z\le2\cdot1.3\sqrt{2.6}\cdot2.5<10.5`$.
The row estimates in §3 of [the proof at the origin](../stationary/README.en.md) give $`T(x)\le2,\ e(x)\le0.65 F(x),\ -e(1-x)\le2`$. None requires a pure power law. For $`e`$ use $`\int yP(y)dy<0.65`$. The parenthesis multiplying $`2p`$ in the density, times $`m`$, is

$$
 \le(-0.86+0.46)p+14.5+1.3\sqrt p+1.86\cdot0.605
 <(-0.86+0.46+0.232)p .
$$

**Direct variation.** In [the proof at the origin](../stationary/README.en.md) §4, for $`\mathcal J`$, $`|R_0|\le6.25`$ and $`Y(t)-Y(w)\le2Z(t)+Z(1-w)`$. Factoring out the fixed amplitude $`F(x)`$ leaves a product with $`L^1,L^2`$ norms at most $`2,4`$. Integrating against $`Z`$ at a variable argument gives at most $`10`$, and $`Z(1-x)<2.51`$. Dividing each of the three directional integrals by $`F(x)`$ gives the upper bounds

$$
 \begin{array}{c|l}
 d=x & 4(2.51+6.25)+30x\\
 w=x & 2(10+12.5)+x(20+2\cdot2.51)\\
 t=x & 2(10+12.5)+10+1.3Z(x)
 \end{array}
$$

For the coefficient of the last fixed argument $`2Z(x)`$ we used $`\int dF(d)F(d+x)\,dd\le0.65`$. Including $`F(1-x)\le2`$ gives the direct variation bound

$$
 D_{\rm dir}(x)\le F(x)(140+1.3Z(x)),\qquad
 m D_{\rm dir}(x)/(2p^2)<0.15 .
$$

Thus $`mD_F(x)/(2p^2)<-0.86+0.46+0.232+0.15<-0.01`$, proving (1). In the check each normalized positive error ratio is a nonnegative combination of $`p^{-1/2},p^{-1},p^{-3/2}`$ and a constant, so it suffices to evaluate at $`p=11.5^2`$. [Rational check](amplitude.py)

## 2. Excluding competitors using three points

Take $`b=b_{\ast},\ u=u_{\ast},\ R=2^{-16},\ a=499/500`$. For any admissible profile $`G`$ put

$$
 \tau=\log G(a),\quad
 \delta=\int_R^a|\alpha_G-\alpha_{\ast}|\frac{dr}r
 =b\log(u/R)-\log G(R)+2\log G(u)-\log G(a)
$$

Only the three values $`G(R), G(u), G(a)`$ are needed. If $`\delta\le6\cdot10^{-6}`$ then

$$
 \boxed{\displaystyle
 H[G]\ge 0.06e^{3\tau}\delta^2+
 \frac2{1155}(e^{3\tau}-1)+
 0.31\int_0^R(b-\alpha_G)G^4\,dr .} \tag{2}
$$

Indeed, [the extension at the origin](../stationary/extend.en.md) restoring exponent $`b`$ from the left retains the integral term in the lower bound because $`2.17 I/A^2>0.31`$. Next make the right end constant by [the right endpoint replacement](../stationary/tail.en.md). The [two-point distance](README.en.md) after replacement equals $`\delta`$, so substituting the corresponding lower bound gives (2). Equality with $`H[G]=0`$ requires $`G=F_{\ast}`$.

Also, if $`\delta\le6\cdot10^{-6}`$ then

$$
 G(R)\ge G(a)(u/R)^b e^{-\delta}\ge
 (0.666\cdot 2^{16})^{0.2296}(1-6\cdot10^{-6})>11.5 .
$$

Thus for a first-order stationary point $`G`$, (1) forces a pure power law on $`(0,R)`$ and (2) gives $`H[G]\ge0`$, forcing a constant right end. Therefore $`d(G)=\delta`$, and [uniqueness in the center](README.en.md) forces $`G=F_{\ast}`$. **This excludes every other stationary point in this range, including bounded solutions.**

Any other profile tying or beating the candidate must have $`\delta>6\cdot10^{-6}`$. In particular, for $`E(x)=\log(G(x)/(G(a)F_{\ast}(x)))`$ we have $`\delta=2E(u)-E(R)`$, so $`|E|>2\cdot10^{-6}`$ at one or both points. This necessary condition leaves open the existence of distant stationary points.

## 3. Unweighted distance and the number of stationary points

For the distance used in [the preceding global sensitivity analysis](../../ratio_crest/sensitivity/README.en.md), namely $`D_1=\int_0^1|\alpha_G-\alpha_{\ast}|\,dr`$, we also obtain the following explicit range.

$$
 \boxed{D_1\le\frac{6\cdot10^{-6}}{65536}=9.1552734375\cdot10^{-11}
 \quad\Longrightarrow\quad H[G]\ge0.06D_1^2.}
$$

The only first-order stationary point in this range is $`F_{\ast}`$. Indeed $`\delta\le D_1/R`$. For the two ends $`(0,R)\cup(a,1)`$ let the contribution to $`D_1`$ be $`e`$. Then $`0\le e\le0.23(R+1-a)<0.00047`$. We have $`D_1\le\delta+e`$, and since $`G\ge1,\ e^{3\tau}-1\ge3\tau`$ the last two terms of (2) sum to at least $`2e/385`$. As $`0.06(2\delta+e)<2/385`$, the claim follows.

Any other tie or improvement requires **at least two** distinct nonconstant stationary points in addition to $`F_{\ast}`$.

1. By [existence of a minimum and the variational conditions](../../ratio_wave/global.en.md), there is a global minimizer with $`H\le0`$ distinct from $`F_{\ast}`$. If the minimum is negative any minimizer qualifies, and if it is zero another tying profile qualifies. By [the amplitude-ratio theorem](../../ratio_crest/cap/README.en.md), a first-order stationary point with $`H<0.001`$ must be unbounded. Otherwise (1) gives $`\sup F\le11.5<180`$ and hence $`H\ge0.001`$, a contradiction.
2. The [mountain-pass stationary point](README.en.md) satisfies $`H\ge2.16\cdot10^{-12}`$ and follows a pure power law on $`(0,R)`$. Thus this point too is unbounded and distinct from the minimizer above. Its right end is constant by [the right endpoint theorem](../stationary/tail.en.md).

Both satisfy $`\delta>6\cdot10^{-6}`$. If the first minimizer has $`H<-2/1155`$, flattening the right end can still test the sign, though it need not preserve the minimizer itself.
