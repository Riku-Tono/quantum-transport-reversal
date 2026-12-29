# Lowering the counterexample exponent again

**English** · [日本語](extra.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Decrease the exponent of the [piecewise coupling in the preceding chapter](README.en.md) slightly and verify that the coefficient stays negative with the same single breakpoint. Fix the numerical search value $`0.666`$ at exactly $`2/3`$ and take

$$
 b=\frac{11481743}{50000000}=0.22963486,\qquad m=2^{1024},
 \qquad f(j)=\left(\min\left(j,\frac{2m}{3}\right)\right)^{-b}\quad(j\ge1)
$$

Here $`m`$ is an integer, but $`2m/3`$ remains real. Extend the finite sequence through $`m`$ by the same formula thereafter. This example also differs in size from the one at the target $`0.229635`$.

## 1. Rechecking with the same error proof

Since $`0.22963\le b\le0.22964`$, the analytical estimates of §§2–4 in the preceding chapter apply. For the [table of trial-function coefficients](profile.py) use the second integer table selected by `--sharp` and check that each absolute row sum is less than $`7\cdot10^{12}`$. Reevaluate the fractional exponents, integrals, residuals and error tests directly, without extrapolating the earlier trial values or quadrature results. Rounding upper bounds on magnitudes in the [execution record](../verification.txt) outward gives

$$
 \begin{aligned}
 S_h[\widehat D^2]&<6.49\cdot10^{-17},\qquad
 |\widehat D(1)|<1.89\cdot10^{-9},\\
 \epsilon&<8.13\cdot10^{-9},\qquad
 |H-H[v]|<1.95\cdot10^{-7}.
 \end{aligned}
$$

The quadrature value lies between $`-9.054\cdot10^{-7}`$ and $`-9.053\cdot10^{-7}`$. Even after adding the error $`2\cdot10^{-8}`$ for the outer and inner integrals,

$$
 H<(-9.053+1.95+0.2)\cdot10^{-7}
   <-6.5\cdot10^{-7}.
$$

In this calculation $`H`$ is a continuum quantity. For the positive normalization $`H_m=A_m^2 c_{m+1}[f]/(2mF(1/m))`$ of the finite sum, we have

$$
 |H_m-H|
 \le427704\,m^{-0.04073028}<1.20\cdot10^{-7}.
$$

It follows that

$$
 \boxed{c_{2^{1024}+1}[f]<0,\qquad b_{\rm sup}<0.22963486 .}
$$

Indeed, as the exponent changes, $`f(j)`$ continues to satisfy the adjacent-ratio condition at that exponent. At fixed $`m`$ the finite sum depends continuously on the exponent because the matrix inverted on the mean-zero subspace is nonsingular. The value therefore remains negative at a slightly smaller exponent, giving strict inequality for the supremum.

~~~sh
python -B generalN/ratio_next/upper/certify.py --sharp
~~~

## 2. Using a plateau to obtain infinitely many reversals

We can lower the exponent in the [subsequence realization theorem of the first chapter](../../general_coupling/oscillation.en.md) to the present $`b`$. For any prescribed sign sequence $`\sigma_j`$ we can choose one strictly decreasing log-convex positive sequence $`f`$ satisfying $`f(1)=1,\ f(j)\to0`$, the adjacent-ratio lower bound $`(j/(j+1))^b`$ and simultaneously

$$
 \operatorname{sgn}c_{n_j+1}[f]=\sigma_j\qquad (n_1<n_2<\cdots)
$$

The construction uses a sequence distinct from the fixed counterexample above.

Directly joining $`F(x)=\min(x,2/3)^{-b}`$ would make the logarithmic derivative zero. Instead, for a candidate integer $`n`$ ending the next piece use the following profile when the desired sign is negative.

$$
 G_n(x)=F(x)+n^{-1}x^{-b},
$$

For a positive sign take $`G_n(x)=x^{-1/5}`$. By Hölder's inequality a sum of positive log-convex functions is log-convex. Both profiles are strictly decreasing, with both one-sided logarithmic derivatives at least $`-b/x`$ and strictly negative.

At the previously fixed endpoint $`R`$ let the left logarithmic derivative be $`-\kappa<0`$. Fix $`D\ge0`$ such that $`b/(R+D)\le\kappa`$. Initially take $`R=1,\ f(1)=1,\ D=0`$. Define

$$
 f(x)=f(R)\frac{G_n((x+D)/(n+1+D))}
                  {G_n((R+D)/(n+1+D))}\qquad(R\le x\le n)
$$

Then the logarithmic derivative does not decrease at the junction and is at least $`-b/x`$ throughout the interval, preserving all conditions at integer points.

With $`R,D`$ fixed, let $`n`$ increase. If $`p_n/n\to x>0`$, then $`f(p_n)/f(n)`$ tends to $`F(x)/F(1)`$ in the negative case and $`x^{-1/5}`$ in the positive case. Since $`4b<1`$, the convergence lemma in §1 of the first chapter's theorem applies. In the negative case §1 above and sign invariance under scaling determine the limiting sign. In the positive case use the quantitative lower bound for every size. Taking $`n`$ sufficiently large gives both the prescribed sign and $`f(n)\le f(R)/2`$. Repeat without altering the previously fixed portion.
