# Combining errors by differentiating the adjoint equation

**English** · [日本語](errors.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Results and verification procedure](README.en.md) · [Quadrature for the new residual](source.py) · [Error constants](errors.py) · [Enclosure calculation](certify_tide.py)

## 1. Residuals under a change in height

Set $`b=b_c=0.22963485289499073204934`$, $`v=0.66619729175`$ and $`F(x)=\min(x,v)^{-b}`$. Multiply only the amplitude for $`x>v`$ by $`e^t`$ and denote differentiation at $`t=0`$ by a dot. Then $`H_u=-(b/v)\dot H`$. Use $`L,U,P,A,B,T,I,e,R`$ from [continuous quantities and the adjoint equation](../../ratio_surf/upper/derivation.en.md). In particular, $`R`$ is reflection, $`I=\int T`$, $`P=F^2`$, $`A=\int P`$, $`C=F(1)`$, $`s=2b`$ and $`q=1-b`$. Take the mean-zero solution of $`Lz=P-A`$.

Write $`a,w`$ for the [two trial functions from the previous chapter](../../ratio_peak/upper/derivation.en.md) and $`V=La-P+A`$ and $`D=Lw+\dot L a-\dot P+\dot A`$ for their residuals. Set $`\rho=-\dot A/A`$. Use $`a(t)=a+tw`$ in the interior, replacing only the endpoint by $`a(t,1)-V(t,1)/A(t)`$. Subtract a constant to obtain the mean-zero function $`a_*(t)`$. Writing $`e_0=a_*(0)-z`$ and $`e_1=\dot a_*-\dot z`$ gives

$$
 L e_0=V,\qquad L e_1=D-\dot L e_0 .
$$

Denote the energy norm induced by $`L`$ by $`\|\cdot\|_L`$. Since $`c=1.09<C`$ and $`\|\dot L\|_{2\to2}<1.18`$, for $`\epsilon\ge\|V\|_2`$ and $`\delta\ge\|D\|_2`$ the quantities

$$
 X=\epsilon/c^2,\qquad Y=(\delta+1.18X)/c^2
$$

bound the $`L^2`$ norms of $`e_0,e_1`$ respectively, and $`cX,cY`$ bound the energy norms.

After eliminating the endpoint equation, write the function corresponding to the first variation as

$$
 A_a=T+2e-Re-2Ua-(I/A)RP
$$

For the residual $`\mathcal R=L\lambda-A_a`$ of the adjoint trial function $`\lambda`$, the expression immediately preceding (1) in the [adjoint correction identity](../../ratio_surf/upper/derivation.en.md) reads

$$
 H-\left(H[a]+\frac{I V(1)}A-\langle\lambda,V\rangle\right)
   =\langle\mathcal R,e_0\rangle-\langle e_0,Ue_0\rangle.
$$

In $`H[a]`$ on the left, use the trial function before correcting the endpoint.

**New correction.** Let $`M=\dot I+2\rho I`$ and $`\gamma=M/I`$, and vary the adjoint as $`\lambda(t)=(1+\gamma t)\lambda`$. The derivative of $`A_a`$ includes the derivative $`w`$ of $`a`$. Then

$$
 \chi_\lambda=\dot A_a-\gamma A_a-\dot L\lambda,\qquad
 \dot{\mathcal R}=\gamma\mathcal R-\chi_\lambda .
$$

The operators and right-hand sides involving $`L,U`$ are differentiable along this bounded height variation. As in §3 of the [derivation of the variation](../../ratio_surf/local/README.en.md), triple products have an integrable majorant and the inverse is bounded on the mean-zero subspace. Differentiating the identity gives the computed center and its error bound

$$
 \begin{aligned}
 h_t&=\dot H[a,w]+\{I D(1)+(\dot I+\rho I)V(1)\}/A
                  -\langle\lambda,D\rangle-\gamma\langle\lambda,V\rangle,\\
 |\dot H-h_t|&\le(\|\chi_\lambda\|_2+\gamma\eta)X+\eta Y
                  +2\cdot0.94 c^2 X(X+Y),\qquad \eta\ge\|\mathcal R\|_2 .
 \end{aligned}
$$

Here we used $`\gamma>0`$, $`|\langle x,Uy\rangle|\le0.94\|x\|_L\|y\|_L`$ and twice the same bound for $`\dot U`$. See [justification of the constants](../../ratio_crest/upper/README.en.md), §1.1. Previously we bounded $`\dot A_a`$ and $`\dot L\lambda`$ term by term. This expression allows integration of the difference, preserving cancellation.

For the center of the derivative use the [earlier adjoint](../../ratio_crest/upper/target.py) $`\lambda_o`$, with $`\eta_o<4.525\cdot10^{-8}`$. For the center of $`H`$ itself use the [updated adjoint](../../ratio_peak/upper/refined.py) $`\lambda_n`$, for which the reevaluation below gives $`\eta_n<5.3\cdot10^{-13}`$. Compute $`\chi`$ with $`\lambda_n`$. Since $`\dot L`$ annihilates constants, we need only add

$$
 \|\chi_{\lambda_o}-\chi_{\lambda_n}\|_2\le1.18(\eta_o+\eta_n)/c^2
$$

For the variational error in $`H`$ retain the bound $`\epsilon(\eta_n+C\epsilon/q)/C^2`$.

## 2. Quantities enclosed by the new quadrature

Set $`\theta=\min(x,1-x)`$ and let $`I_0=1.098951342678496402107562`$ be the constant defining $`\lambda_n`$. We integrated the square of the following function.

$$
 \begin{aligned}
 \chi_0={}&\dot T-\gamma T+(2-R)(\dot e-\gamma e)
      -2\{\dot U a+U(w-\gamma a)\}\\
 &+(\rho I/A)RP-(I/A)R\dot P-\dot L\lambda_n\\
 &-\rho(I-I_0)(2x^{-s}+(1-x)^{-s})/A .
 \end{aligned}
$$

Before adding the final line, this expression is $`\chi_{\lambda_n}`$. Thus adding $`3|\rho(I-I_0)|/(A\sqrt{1-2s})`$ suffices to recover a bound for its norm. For $`I`$ and $`M`$ we used fixed balls verified to contain the [sums from the previous chapter](../../ratio_peak/upper/README.en.md).

In this expression the strong singularities at both ends of the real interval cancel. Indeed, as $`x\to0`$, the coefficient of $`x^{-s}`$ in $`-2\{\dot Ua+U(w-\gamma a)\}`$ is $`-2(\dot I+(\rho-\gamma) I)/A=2\rho I/A`$. At the right endpoint $`(\rho I/A)RP`$ contributes $`\rho I/A`$. Since the singular coefficients of $`\lambda_n`$ at the two ends are $`-2I_0/A^2,-I_0/A^2`$, the contributions from $`-\dot L\lambda_n`$ are $`-2\rho I_0/A,-\rho I_0/A`$.

We verify the numerical bounds as well. The row integral $`m_W`$ of $`W`$ satisfies $`|m_W|\le6`$, $`|m_W-I|\le20x^q`$ and $`\int|W a(y)|\,dy\le208`$, with the same estimate for $`w`$. For $`\dot W`$ use three times each bound. See [proof of the row integral](../../ratio_break/variation/certificate.en.md), §4.2. Since $`|a-x^{-s}/A|,|w-\rho x^{-s}/A|\le14`$, after removing the leading term in braces above, the remainder has magnitude at most $`5(6\cdot14+20+208)`$. Removing only the two powers of exponent $`-s`$ from $`\lambda_n`$ leaves a remainder bounded by $`35\theta^{-b}`$. For $`\dot m=\int\dot P(|x-y|)dy`$ use $`|\dot m|\le1`$ and $`|\dot m-\dot A|\le3\theta`$, and for the off-diagonal part use $`2\cdot1.21\cdot26\int\theta(y)^{-s}dy<260`$. Combining $`|T|\le2\theta^{-b}, |e|\le3\theta^{-b}`$, a factor 2 for their derivatives, and $`|RP-(1-x)^{-s}|<1`$ gives $`|\chi_0|\le10^5\theta^{-b}`$. If $`\mu`$ is the distance to the nearer endpoint in local coordinates, then $`\theta\ge0.33\mu`$, so the square is bounded by $`4\cdot10^{10}\mu^{-s}`$.

The [new program](source.py) sets $`J=e/F`$ and evaluates $`\dot J+(\mathbf1_{x>v}-\gamma)J`$, $`\dot U a+U(w-\gamma a)`$ and the off-diagonal integral of $`\dot L`$ in the inner quadrature. Combining each row before squaring gives the [finite sum](source.txt) $`0.553193577730054721\pm7.32\cdot10^{-19}`$. The error analysis below yields $`\|\chi_{\lambda_o}\|_2<0.744`$.

## 3. Constants on the complex strip and tails on the real axis

Use the triangular subdivision of §4 of the [infinite trapezoidal rule with the logistic transformation](../../ratio_break/variation/certificate.en.md). Let $`M_s`$ bound the absolute integral on the boundary of the strip $`|\Im z|\le2.4`$ and $`B_s\mu^{-p}`$ be the bound before transformation at omitted real nodes. With step $`h`$ and index limit $`n`$ the error is at most

$$
 2M_s/(\exp(4.8\pi/h)-1)+4B_s \exp(-(1-p)nh)/(1-p)
$$

as given by that rule.

**Coefficient table bounds.** For $`\sigma(z)=e^z/(1+e^z)`$ we have $`|\sigma|,|1-\sigma|\le1/\sin(2.4)<1.5`$. This follows from the minimum of $`|1+r e^{i\phi}|`$ over $`r\ge0`$. Because only one variable is complexified, $`\tau+(1-\tau)l`$, $`\tau(1-l)`$ and their complements are convex combinations of the real values $`0,1`$ and the transformed variable, with the same absolute bound. The earlier factors of 3 relative to the real coordinates and 9 for the derivative of the transformation still apply. Multiply each absolute coefficient by $`1.5^j`$ and sum within each row. For integer powers take the degree as $`j`$. For noninteger powers take $`j`$ to be the polynomial degree plus 2. The [check](errors.py) verifies sums below 100 for the coefficient tables of the main trial function, the height derivative, both adjoints and the additional point. Including singular terms gives $`|a|,|w|\le120x^{-s}`$ and $`|\lambda_n|\le120\theta^{-s}`$. In formulas on the complex strip, $`x,y,d,\theta`$ denote the corresponding real-axis coordinates.

Use $`|G|\le40`$, $`|\dot G|\le80`$, $`|W|\le160d^{-b}`$, $`|\dot W|\le500d^{-b}`$ and the known row integral bounds. Before including the factor 9 for the derivative of the transformation, the off-diagonal integrals in the main equation and its derivative are bounded by $`3\cdot2\cdot3\cdot120\cdot19<42000`$, and those in the adjoint by $`3\cdot2\cdot120\cdot38<28000`$. For the rows of $`U,\dot U`$ use $`3\cdot500\cdot120\cdot(4+8)x^{-s}<2.2\cdot10^6 x^{-s}`$. Thus $`M_s=4\cdot10^7`$ suffices for each inner row. The combined row of $`\chi_0`$ contains both $`\dot U`$ and $`U`$. We can bound them jointly by $`|\dot W|+1.08|W|\le(500+1.08\cdot160)d^{-b}`$ without applying $`500`$ separately to each.

As before, cancellation of the origin singularity bounds both the main residual and the derivative residual in magnitude by $`60000`$. For the outer integral of their squares take $`M_s`$ equal to $`5\cdot10^{10}`$. The strip integral of the quadratic terms in $`H,\dot H`$ is at most $`9\cdot3\cdot120\cdot2.2\cdot10^6\cdot13`$. Each other term is at most $`10^{11}`$. For $`\lambda_n V`$ the strip integral is bounded by $`9\cdot120\cdot60000\cdot4<10^9`$. For the adjoint residual, §4 of the [previous estimate](../../ratio_peak/upper/derivation.en.md) and the row bound on $`U`$ above give $`6\cdot10^6\theta^{-s}`$. For $`\chi_0`$ use $`16\cdot10^6\theta^{-s}`$. For each square use the factor 9 and $`\int\theta^{-2s}<26`$.

**Inner integral on the real axis.** On a subinterval of width $`\Delta`$ we have $`\Delta d^{-s}y^{-s}\le3x^{-s}\mu^{-s}`$ and, allowing reflection, $`\Delta d^{-s}\theta(y)^{-s}\le6\theta(x)^{-s}\mu^{-s}`$. See the [earlier derivation](../../ratio_surf/upper/derivation.en.md), §3. Use 600 for the main equation and 2000 for the height derivative. For the off-diagonal adjoint part use $`6\cdot1.21\cdot26\cdot6<1500`$, twice this for $`\dot L`$ in $`\chi_0`$, and $`2\cdot2000+600<5000`$ for the combined row of $`U`$. The errors for terms of type $`J`$ use just this constant. For the other rows multiply additionally by $`x^{-s}`$, or by $`\theta^{-s}`$ for the adjoint and $`\chi_0`$.

**Outer integral on the real axis.** Subtract $`I x^{-2s}/A^2`$ from the quadratic term of the main trial value and $`M x^{-2s}/A^2`$ from its derivative, restoring their exact integrals at the end. Replacing 12 by 13 in §4.2 of the [quadratic estimate](../../ratio_break/variation/certificate.en.md) bounds the corrected quadratic term and its derivative by $`3\cdot10^4 x^{-s}`$. At omitted nodes $`\mu\le10^{-54}`$. Near an actual singularity, where $`\theta\le10^{-54}`$, if $`x`$ is on the left then $`|a|,|w|\le0.56x^{-s}`$ and the reflected values are at most 13. Thus $`|2a-Ra|,|2w-Rw|\le1.13x^{-s}`$. Since $`|J|\le2`$, the leading parts of $`E`$ and its derivative at this end are bounded by $`2\cdot1.13x^{-3b}`$ and $`3\cdot2\cdot1.13x^{-3b}`$ respectively. Using $`T\le2(1-x)^{-b}`$ as well, the other terms together are bounded by $`10^5\theta^{-s}`$. On the right, $`F(x)`$ is bounded, so this remainder bound covers the entire expression. Near interval boundaries away from the physical endpoints, $`\theta>0.3`$ gives uniform boundedness and the same local bound applies. From $`\theta\ge0.33\mu`$, the bounds for the main trial value and height derivative are $`8\mu^{-3b},20\mu^{-3b}`$ respectively. At omitted nodes in the inner product we have $`|V|\le750`$ and, near the ends, $`|\lambda_n|\le\theta^{-s}`$, allowing the bound $`1500\mu^{-s}`$.

|Quantity|$`h`$|$`n`$|$`M_s`$|$`B_s`$|$`p`$|Error bound|
|---|---:|---:|---:|---:|---:|---:|
|Main trial value, inner|0.155|900|$`4\cdot10^7`$|600|$`s`$|$`7.8\cdot10^{-30}`$|
|Main trial value, outer|0.122|1805|$`10^{13}`$|8|$`3b`$|$`1.9\cdot10^{-28}`$|
|Inner product with new adjoint, inner|0.157|890|$`4\cdot10^7`$|600|$`s`$|$`6.9\cdot10^{-30}`$|
|Inner product with new adjoint, outer|0.143|940|$`10^9`$|1500|$`s`$|$`3.1\cdot10^{-28}`$|
|New adjoint residual, inner|0.205|371|$`4\cdot10^7`$|1500|$`s`$|$`1.6\cdot10^{-14}`$|
|New adjoint residual squared|0.130|882|$`10^{16}`$|$`10^8`$|0|$`8.5\cdot10^{-35}`$|
|Height derivative, inner|0.202|475|$`4\cdot10^7`$|2000|$`s`$|$`4.4\cdot10^{-19}`$|
|Height derivative, outer|0.150|1075|$`10^{13}`$|20|$`3b`$|$`4.3\cdot10^{-20}`$|
|Height derivative residual squared|0.150|1075|$`5\cdot10^{10}`$|$`10^7`$|0|$`2.2\cdot10^{-33}`$|
|$`\chi_0`$, inner|0.270|210|$`4\cdot10^7`$|5000|$`s`$|$`1.8\cdot10^{-9}`$|
|$`\chi_0^2`$, outer|0.195|448|$`10^{17}`$|$`4\cdot10^{10}`$|$`s`$|$`9.2\cdot10^{-10}`$|
|Additional point, inner|0.211|430|$`4\cdot10^7`$|2000|$`s`$|$`7.4\cdot10^{-18}`$|
|Additional point, outer|0.142|895|$`10^{13}`$|20|$`3b`$|$`1.8\cdot10^{-15}`$|
|Additional point residual squared|0.142|895|$`5\cdot10^{10}`$|$`10^7`$|0|$`7.7\cdot10^{-36}`$|
|Additional point $`I,\dot I`$|0.142|895|$`10^{13}`$|$`10^5`$|$`b`$|$`2\cdot10^{-33}`$|

For the squared main residual, $`I`$, $`M`$, $`\lambda_o D`$ and the endpoint, we retain the [previous chapter's](../../ratio_peak/upper/derivation.en.md) bounds.

## 4. Error propagation in weighted finite sums

Write $`S`$ for the outer quadrature sum with positive weights. The [calculation](errors.py) directly verifies $`S[x^{-2s}+(1-x)^{-2s}]<25`$ on each grid. With $`d`$ the inner error bound and $`d_2`$ the outer error bound for the squared residual, we obtain, for example,

$$
 \|\chi_0\|_2\le
 \sqrt{(\sqrt{S[\widehat\chi_0^2]}+5(3C+2+1)d)^2+d_2}.
$$

Here $`3C`$ comes from the errors in terms of type $`J`$, 2 from those of type $`U`$ and 1 from $`\dot L`$. The squared adjoint residual uses the same coefficients. For $`V,D`$ the bound $`5d`$ suffices.

For the error in the main trial value the coefficient of $`d`$ uses $`S[|a|x^{-s}+F(2|a|+|Ra|)]<9.38`$. For the inner product we have $`S[|\lambda_n|x^{-s}]<6.10`$. For the height derivative,

$$
 S\left[(2|w|+|a|+|\lambda_o|)x^{-s}
 +F\left((1+\mathbf1_{x>v})(2|a|+|Ra|)+2|w|+|Rw|\right)\right]<28.07 .
$$

In this finite sum the exponent for $`\lambda_o`$ is as previously defined. Errors in $`I,M`$ use the same factor 113 as [before](../../ratio_peak/upper/derivation.en.md). We added endpoint errors directly to the balls. The quadrature error for the main trial value is below $`6.17\cdot10^{-28}`$ and the variational error is below $`7.63\cdot10^{-28}`$.

## 5. Additional point for curvature

At $`w_0=0.66619734175=v+5\cdot10^{-8}`$ use the [new integer coefficient table](anchor.json) and [new quadrature sums](anchor.txt). For the center of $`\dot H`$ apply the endpoint correction in §1 and omit the adjoint correction. Define $`X,Y`$ as in §1. The [energy estimate in the previous chapter](../../ratio_peak/upper/derivation.en.md) and the triangle inequality give $`\|a_*\|_L<2.81,\|\dot a_*\|_L<4.11`$. Set $`U_0=0.94`$, $`Z=2.81,\ D_0=4.11`$ and

$$
 \ell=6.5+3.05I/A,\qquad
 \ell'=13+(2.5\cdot3.05+1.4)I/A
$$

Then the variational error is bounded by

$$
 \{\ell'+2U_0c(2Z+D_0)\}X+(\ell+2U_0cZ)Y
 +2U_0 c^2X(X+Y)
$$

This follows by differentiating the identity in §1 with $`\lambda=0`$ and bounding $`\dot A_a,A_a`$ term by term. We used 6.5 and twice that for the coefficients of the interior linear terms, 3.05 for the norm of reflected $`P`$ after subtracting its mean, 1.4 for $`\dot P`$, and $`|\dot I+\rho I|\le2.5I`$. Removing the adjoint term from the last expression in §4 gives a multiplier below $`21.98`$ for the inner error.
