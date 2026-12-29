# Positivity for every size even at $`b=0.230`$ with amplitude ratio at most 50

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Verification code](verify.py) · [Certificate](witness.csv) · [Separate calculation](crosscheck.py) · [Both execution records](results.txt)

## 1. Theorem and constraints on counterexamples

Take $`n=N-1\ge2`$ and $`0\le b\le23/100`$. Suppose a positive sequence satisfies

$$
 \left(\frac j{j+1}\right)^b\le\frac{f_{j+1}}{f_j}\le1\quad(1\le j<n),
 \qquad \frac{f_1}{f_n}\le50
$$

Set $`a_j=f_j/f_n,\ k_j=a_j^2,\ \rho=\sum_j k_j/n`$. Then

$$
 \boxed{\displaystyle H_n=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},
 \qquad c_N[f]>\frac{(1-2b)^2}{500}\frac n{f_n}.}
$$

The second inequality follows from $`\rho\le\int_0^1 x^{-2b}\,dx`$.

Even without the amplitude-ratio assumption we have $`f_1/f_n\le n^b`$. Comparing integer powers gives

$$
 24\,368\,348^{23}\le50^{100}<24\,368\,349^{23}.
$$

Thus **if $`b\le0.230`$ and $`c_N[f]\le0`$, then necessarily $`N\ge24\,368\,350`$ and $`f_1/f_n>50`$**. No sufficiency claim is made.

## 2. Connecting to the previous large-size proof

The [finite-size theorem](../../ratio_break/finite/README.en.md) covers $`2\le n\le2^{24}`$ without any amplitude-ratio restriction. Assume $`n\ge2^{24}`$ below. Since the allowed range of adjacent ratios widens with $`b`$, take $`b=23/100`$.

Use the notation and procedure of §§1–4 of the [previous large-size proof](../../ratio_break/large/README.en.md). Set $`h_0=2^{-24},\ m=1024,\ \delta=1/m,\ \eta=2^{-20},\ Y_1=\delta,\ Y_2=17/32`$. Interpolate $`a`$ linearly in log–log coordinates between grid points, extending it constantly before the first point. Write $`Z(x)=x^s a(x)^2`$ and partition the region by $`\ell_i\le Z(Y_i)\le u_i`$. The changed constants are

$$
 \begin{gathered}
 s=2b=23/50,\quad \alpha=1-s=27/50,\quad r=1-2s=2/25,\quad t=1-b,\\
 c=613/1000,\quad e_0=1/700,\quad \gamma=1/30000.
 \end{gathered}
$$

For the row constant $`c`$ take the value at $`b=23/100`$ for $`n\ge8192`$ from the [row lemma](../../ratio_threshold/finite/row.en.md). A common constant covers the entire region, so the present improvements using triangles and moving averages are unnecessary. The checker verifies

$$
 \begin{gathered}
 h_0^\alpha<1/7000,\qquad bmh_0\le\gamma,\qquad
 2\gamma+h_0^\alpha\le0.00025,\qquad s\,2^{1+s}<2,\\
 \frac{2^b s}{t^2\alpha\sqrt r}<7,\qquad
 7 h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0
 \end{gathered}
$$

Replace the earlier positive-term factors $`0.9998`$ and $`0.9998-mh_0`$ by $`0.99975`$ and $`0.99975-mh_0`$ respectively. Since $`1-2\gamma\ge0.9999`$, the factor for the squared-amplitude lower bound remains valid. As in equation (5) of the previous chapter, the origin correction to the cut sum is

$$
 E=\frac{c u_1u_2 s^2\,\delta^{\alpha+r}}{\alpha^2(\alpha+r)(1-\delta)}
$$

Recompute the distance-band integrals, interpolation errors and cut ratios at the current exponent. During initialization the main checker verifies that the factor including the interpolation error from §3 of the preceding chapter is below $`1+1/25000`$.

Thus, assuming $`H_n\le1/1000`$, equations (6)–(7) of the previous chapter give

$$
 H_n\ge B_0-e_0-\int_0^1\Phi_x(k_h(x))\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g_0(w-A).
$$

Here $`k_h(x)=k_{\lceil nx\rceil}`$, $`B_0`$ bounds the exit constant from below after subtracting the origin correction $`E`$, $`V`$ is a step function built from nonnegative dual weights and $`A`$ is a positive lower bound on $`\rho`$. Take $`D_0\le B_0-e_0-1/1000+\int V k_h`$ and use $`0\le g_0\le\max(0,D_0)/A`$. On $`[\eta,1]`$ use convexity of the quadratic on the same dyadic intervals as before. On $`[\delta,1/8]`$ also use the monotonicity bound from the previous equation (8).

## 3. Using the amplitude ratio in the integral near the origin

Set $`M=50`$ and $`u=u_1`$. The cap on $`k_h`$ is **$`M^2=2500`$**. For $`0<x\le\eta`$ we have $`X=\lceil nx\rceil/n\le\eta+h_0\le\delta`$ and hence

$$
 k_h(x)\le U(x)=\min(M^2,u x^{-s}),\qquad
 x_0=(u/M^2)^{1/s}\le\eta.
$$

The last inequality uses $`\eta^{-s}<600<M^2`$. The function $`U`$ is constant on $`0<x\le x_0`$ and a power law on $`x_0<x\le\eta`$. Thus

$$
 \int_0^\eta U=\frac{u}{\alpha}\bigl(\eta^\alpha-sx_0^\alpha\bigr),\qquad
 \int_0^\eta U^2=\frac{u^2}{r}\bigl(\eta^r-(1-r)x_0^r\bigr).
$$

On this interval $`V`$ is a constant $`V_1\ge0`$. Use zero for the contribution here when forming a lower bound for $`D_0`$. With $`J=2c+V_1+g_0`$, if we verify

$$
 c u\eta^{-s}\ge A J
$$

the maximum of the convex function $`\Phi_x`$ over $`[0,U(x)]`$ occurs at the right endpoint. Thus

$$
 \int_0^\eta\Phi_x(k_h)\,dx
 \le(c+g_0)A\eta+\frac cA\int_0^\eta U^2-J\int_0^\eta U.
$$

If the condition cannot be verified, discard the last negative term. Round $`x_0^r`$ downward and $`x_0^\alpha`$ upward to bound the right-hand side from above.

## 4. Integer arithmetic and verification results

Following §5 of the previous chapter, use the amplitude scale $`1280`$ in convolutions. Use $`10^9`$ for cuts, $`10^8`$ for dual weights and $`S=10^5`$ for scalar quantities. On $`[\eta,1]`$ the squared-amplitude upper bound is less than $`600`$ and $`|V|\le2000,\ 1\le A\le2,\ 0\le g_0\le5`$. The quadratic numerator $`613(600S)^2`$ and linear product $`2000\cdot600S^2`$ are both below $`2^{63}`$. For band sums and weighted sums over switching intervals, check storage limits using the maximum absolute value and length. The integral near the origin uses arbitrary-precision integers and rationals. The main checker estimates the floor of each fractional power in floating point and confirms both sides by integer power comparisons. Verification is independent of the accuracy of the linear systems solved to generate the certificate.

Of 514 regions, 18 are empty. Over the other 496, the smallest lower bound obtained under $`H_n\le1/1000`$ exceeds $`0.00100810`$. Hence every region contradicts the assumption, proving $`H_n>1/1000`$.

The [separate calculation](crosscheck.py) shares amplitude and cut computations with the main check. It verifies coverage of the 500,500 ordered unit cells, 1,194,864 distance-band integrals, power enclosures for 14,336 monotone switching intervals and weighted sums of products with Python integers. It reevaluates the integral with a switch near the origin by bisecting to enclose each power within an interval of width $`10^{-20}`$, using a common dyadic denominator for the final sum.

~~~sh
python -B generalN/ratio_wave/cap/verify.py
python -B generalN/ratio_wave/cap/crosscheck.py
~~~

Add `--generate` to the first command only to rebuild the certificate. See the [end of the finite-size proof](../../ratio_break/finite/README.en.md) for the finite-size and row-lemma checks.

## 5. Consequence in the continuum limit

Let $`F:(0,1]\to(0,\infty)`$ be nonincreasing, $`x^b F(x)`$ nondecreasing and $`b\le23/100`$. Write $`C=F(1)`$. For $`H[F]`$ as defined in §2 of the [continuum formulation](../../general_coupling/extremal/README.en.md),

$$
 \boxed{\displaystyle F(0+)/C\le50\quad\Longrightarrow\quad
                  \frac{H[F]}{C^3}\ge\frac1{1000}.}
$$

Thus a candidate with nonpositive continuum value also requires $`F(0+)/C>50`$. The limiting lower bound allows equality.

Indeed, the two monotonicity conditions make $`a=F/C`$ continuous at positive points, and the finite right limit extends it continuously to the origin. The sequence $`a_j=a(j/n)`$ satisfies the hypotheses. We verify $`H_n\to H[a]`$ as follows.

Set $`k=a^2`$ and let $`L`$ be the continuum Laplacian with kernel $`k(|x-y|)`$. The mean-zero solution of $`Lz=k-\int k`$ has a continuous representative. Indeed, the coefficient $`\int k(|x-y|)\,dy`$ of $`z(x)`$ is continuous and at least one, and the right-hand side and integral term $`\int k(|x-y|)z(y)\,dy`$ are continuous. Let $`L_h`$ be the corresponding grid Laplacian and $`\mathcal P_h`$ the projection onto the grid mean. Denote the right-endpoint samples of $`z`$ by $`z^*`$. Uniform convergence of Riemann sums for continuous functions gives

$$
 \|(L_h+\mathcal P_h)z^*-(k_j-\rho)_{j=1}^n\|_\infty\longrightarrow0 .
$$

The diagonal terms have zero difference. Since $`L_h+\mathcal P_h=I+L_{h,k-1}`$ and $`k-1\ge0`$, the maximum principle bounds the uniform norm of the inverse by one. Thus the difference between the grid solution $`z_h`$ and $`z^*`$ tends uniformly to zero.

In §1 of the [reflection identity](../../ratio_threshold/large/README.en.md) we may take $`U=\lambda(ne_n+\mathcal R z_h+Dv)`$. Since $`v_p=k_{n-p}-k_{n+1-p}`$ for $`p<n`$ and $`v_n=0`$, uniform continuity gives $`\|Dv\|_\infty\le\|v\|_\infty\to0`$ and $`\lambda\to1`$. The reflection $`\mathcal R z_h`$ tends uniformly to $`z(1-x)`$. The weights $`J_{pq},W_{pq}`$ approach the sampled values of the continuum quantities $`E,W`$ uniformly. The endpoints of the inner sum for $`W`$ differ by at most one grid spacing, with bounded uniformly continuous integrand. Thus terms without $`ne_n`$ converge to double integrals. The two terms involving $`ne_n`$ are

$$
 -\mathcal E(ne_n)=h\sum_{p<n}J_{pn},\qquad
 Q(z_h,ne_n)=-h\sum_{p<n}W_{pn}(z_{h,p}-z_{h,n})
$$

They converge respectively to $`B`$ and $`\int T(x)(z(x)-z(1))\,dx`$. Combining this with $`Q(z_h,\mathcal R z_h)=0`$ gives $`H_n\to H[a]`$. Finally cubic homogeneity yields $`H[a]=H[F]/C^3`$.
