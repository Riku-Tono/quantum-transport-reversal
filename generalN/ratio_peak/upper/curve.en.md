# Interval excluding other single-breakpoint stationary points

**English** · [日本語](curve.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Take $`b_{\ast}= \beta(u_{\ast})`$ and $`v=0.66619729175`$. Use $`F(x)=\min(x,u)^{-b}`$ before endpoint normalization and write $`g(u)=H_u(b_{\ast},u)`$. On $`J=[0.666179,0.666216]`$, existence and uniqueness of $`u_{\ast}`$ and the identity $`H(b_{\ast},u_{\ast})=g(u_{\ast})=0`$ follow from [known convexity](../../ratio_wave/variation/convexity.en.md). [Check](curve.py) · [Results](curve.txt)

We obtain the following.

$$
 \begin{aligned}
 0.902 &<H_{uu}(b_{\ast},u)<1.017 &&(u\in J),\\
 0.951 &<H_{uu}(b_{\ast},u)<0.969 &&(|u-v|\le 10^{-10}),\\
 0.039 &<\frac{H_u(b_{\ast},u)}{u-u_{\ast}}<2.01
  &&(u\in K\setminus\{u_{\ast}\}),\qquad K=[0.66591,0.66688].
 \end{aligned}
$$

The endpoint-normalized quantity $`\widehat H=u^{3b_{\ast}}H(b_{\ast},u)`$ also has a unique stationary point on $`K`$. Indeed $`0\le H(b_{\ast},u)\le1.005(u-u_{\ast})^2`$ and

$$
 \widehat H'=u^{3b_{\ast}}\left(g+\frac{3b_{\ast}}u H\right),\qquad
 \frac{\widehat H'}{u-u_{\ast}}>0.02\quad(u\ne u_{\ast},\ u\in K)
$$

Here we used $`|u-u_{\ast}|<0.001,\ 3b_{\ast}/u<1.04,\ u^{3b_{\ast}}>0.66`$. Infinitesimal motion of the breakpoint is possible in either direction. By the [relation between sensitivity and breakpoint differentiation](../../ratio_wave/variation/README.en.md), no other single-breakpoint profile in $`K`$ satisfies general-coupling stationarity. This proof leaves open positions outside $`K`$ and profiles with multiple breakpoints.

## 1. Doubling the complex disk radius

Around $`w\in K`$ consider a complex variable $`u`$ with $`|u-w|\le R=0.08`$. We prove

$$
 |H(b_{\ast},u)|<3000
$$

and holomorphy in a neighborhood of this closed disk. Use the weak formulation, mean-zero space under the real-axis measure and real-kernel energy norm from §1 of the [earlier holomorphy proof](../../ratio_wave/variation/convexity.en.md). Let $`b=b_{\ast},\ s=2b,\ q=1-b`$. Denote real-axis quantities $`F,P,k,A`$ and the like by subscript $`w`$ and deformed ones by $`u`$.

**Coercivity.** The three widths $`1-w,2w-1,1-w`$ lie in $`[0.3318,0.3341]`$. At fixed local coordinates let the deformed-to-original width ratio be $`j(x)`$. On both outer intervals it is $`j_l=1-(u-w)/(1-w)`$ and in the middle $`j_h=1+2(u-w)/(2w-1)`$. For $`a=0.2412,\ h=2a`$ we have $`|j_l-1|\le a,\ |j_h-1|\le h`$. Each nonzero base of a power in a distance or primitive is a nonnegative linear combination of widths. Its ratio therefore also lies within $`h`$ of 1. The kernel ratio $`k_u/k_w`$ has modulus at least $`(1+h)^{-s}`$ and absolute argument at most $`s\arcsin h`$.

- If $`x,y`$ both lie in the middle, $`j(x)j(y)k_u/k_w=j_h^{2-s}`$. The real part is at least $`(1-h)^{2-s}>0.35`$. Indeed, for $`z=1+h e^{i\phi}`$ and $`0<\phi<\pi`$ we have $`0\le\arg z\le h\sin\phi/(1-h)<\pi-\phi`$, so the derivative of $`\Re z^{2-s}`$ with respect to $`\phi`$ is negative. The minimum principle extends the result to the full disk.
- If both lie outside the middle the real part is at least $`(1-a)^2(1+h)^{-s}\cos(2\arcsin a+s\arcsin h)>0.35`$.
- If one lies in the middle, cancellation of linear coefficients gives $`|j_l j_h-1|\le m=h-0.08/0.3341+ha<0.361`$. The real part is at least $`(1-m)(1+h)^{-s}\cos(\arcsin m+s\arcsin h)>0.35`$.

**Solution.** We have $`1.09<C_w=w^{-b}<1.1,\ 1.8<A_w<1.91`$. For the two factors of $`A_u=u^{-s}(1+su/(1-s))`$ we have $`|u/w-1|\le0.121`$ and the second factor ratio is within $`0.044`$ of 1, so $`1.62<|A_u|<2.12`$. Also $`|F_u|/F_w<1.17,\ |C_u|/C_w<1.031`$.

The respective interval bounds for $`|jP_u|/P_w`$ are $`1.13,1.70,1.33`$. In the first use $`|j_l|^{1-s}`$. In the second the coordinate varies by at most $`0.08`$, so the ratio varies by at most $`a`$. In the third use $`|j_l|(1-0.121)^{-s}`$. Real-axis integrals $`\int P_w^2`$ are respectively below $`11.4,1,0.49`$. Thus $`\|jP_u\|_2<4.3`$, also for reflected values. Since $`\|j-1\|_2<0.343`$, the test function has mean zero and on the real axis $`\|\cdot\|_L\ge1.09\|\cdot\|_2`$, we obtain

$$
 \|z\|_L<\frac{4.3+0.343\cdot2.12}{0.35\cdot1.09}<13.3,\qquad
 \|z\|_2<12.2,\qquad
 |z(1)|<\frac{1.21\cdot1.031^2+2.12+4.3\cdot12.2}{1.62}<35.
$$

This proves existence and holomorphy of the inverse.

**Functional.** All three [primitive formulas](../../ratio_next/upper/README.en.md) have positive coefficients, giving $`|G_u|\le1.49^2\cdot1.031^2G_w<2.4G_w`$ (both vanish if $`G_w=0`$). The real-axis bound in [the preceding §1.1](../../ratio_crest/upper/README.en.md) gives $`F_w(d)G_w(d,p)\le0.94 k_w`$ for every $`0\le p\le1-d`$. Throughout $`K`$ we may use the same upper bounds for $`b,C_w,A_w`$. After deformation bound the two terms of the difference separately and include the measure factors to obtain $`|j(x)j(y)W_u|\le 2\cdot1.49^2\cdot1.17\cdot2.4\cdot0.94 k_w<12 k_w`$.

Likewise use the real-axis bounds $`2`$ on the constant term and $`6.5\|z\|_2+1.5|z(1)|`$ on the linear term. The multipliers for $`B`$ are bounded by $`1.49\cdot1.17^3`$, for $`T`$ by $`1.49\cdot1.17\cdot2.4`$ and for $`E`$ by $`(1.49\cdot1.17)^3`$. Thus

$$
 |H|\le5+35\cdot12.2+6.3\cdot35+12\cdot13.3^2<3000 .
$$

## 2. Interpolation and signs on closed intervals

At $`u_i=0.66619,v,0.66620,2/3`$ enclose $`g`$. Except at $`v`$ transfer the [three derivatives](../../ratio_break/variation/verification.txt) from exponent $`0.229634852896`$ to $`b_{\ast}`$, a shift smaller than $`1.01\cdot10^{-12}`$. Use the [mixed derivative](../../ratio_crest/upper/README.en.md) bound $`3740`$ for points in $`J`$, and for $`2/3`$ use the [known bound](../../ratio_break/variation/branch.en.md) $`24000`$. At $`v`$ the [previous location and curvature bounds](../../ratio_crest/upper/README.en.md) give $`|g(v)|\le0.985\cdot 8\cdot10^{-11}<8\cdot10^{-11}`$. This chapter is independent of the new derivative quadrature.

Let the cubic interpolant of $`g`$ be $`p`$. With $`\omega(u)=\prod_i(u-u_i)`$ the divided-difference formula and Cauchy estimates yield

$$
 |g-p|\le\frac{15000}{R^5}|\omega|,\qquad
 |g'-p'|\le\frac{15000}{R^5}|\omega'|+\frac{18000}{R^6}|\omega| .
$$

See §2 of [four-point divided differences](../../ratio_wave/variation/convexity.en.md) for details. Set $`t=10^6(u-v)`$ and interpolate $`10^6g`$ after subtracting $`0.96t`$. The [ball computation](curve.py) bounds each subdivision as a closed interval and restores the linear term at the end.

| Range of $`t`$ | Subdivisions | Guarantee |
|---|---:|---|
| $`[-18.29175,18.70825]`$ | 1000 | $`0.902<g'<1.017`$ |
| $`[-0.0001,0.0001]`$ | 1 | $`0.951<g'<0.969`$ |
| $`[-287.29175,-18]`$ | 1500 | $`0.04<g/(u-v)<2`$ |
| $`[18,682.70825]`$ | 3000 | $`0.04<g/(u-v)<2`$ |

In the last two rows $`|u_{\ast}-v|<8\cdot10^{-11}`$ places $`(u-v)/(u-u_{\ast})`$ between $`0.99999`$ and $`1.00001`$. In the first apply the mean value theorem using $`g(u_{\ast})=0`$. This proves the claim on all of $`K`$.
