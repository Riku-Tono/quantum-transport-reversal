# Positivity at exponent 0.228 for every chain length and the global question

**English** · [日本語](README.md) · [Project overview](../../README.md) · [Appendix index](../../APPENDICES.md)

> **Later result.** The [final comparison](../ratio_current/README.en.md) proves that the one-breakpoint profile is the unique normalized global minimizer at the critical exponent. The bounds and open questions below record the results at this earlier stage.

**At $b=0.228$, every $`N\ge3`$ and every admissible coupling satisfy $`c_N[f]>0`$.** The critical exponent for general couplings lies in the interval

$$
 \boxed{\displaystyle
 0.228004147192143559< b_{\rm sup}=b_\infty
 \le b_{\ast} < 0.22963485289499073204934400884 .}
$$

The width fell from $0.002573865$ in the [previous chapter](../ratio_crest/README.en.md) to about $0.001630706$, a reduction of **approximately 36.64%**. Here $`b_{\ast}`$ is the critical exponent of the one-breakpoint candidate. **Whether this profile is the worst among all admissible couplings, giving $`b_{\rm sup}=b_{\ast}`$, remained open at this stage.** This chapter excludes other stationary points near the candidate and derives necessary conditions for more distant competitors.

[Typeset report (English)](report.en.html) · [Verification record](verification.txt) · [Positivity proof](positive/README.en.md) · [Lower bound](slope/README.en.md) · [Upper bound](upper/README.en.md) · [Three-point test for stationary points](global/amplitude.en.md)

![The left panel shows the enclosure of the threshold for general couplings. The right panel plots the integrated exponent differences on either side of the breakpoint. The sloping boundary is included.](bounds.en.svg)

## 1. Covering every finite chain length

For a positive sequence of amplitudes $f$, write $`f\in\mathcal F_b`$ if the following inequalities hold for every $`j\ge1`$.

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
$$

Denote the [transport coefficient](../general_coupling/audit/README.en.md) by $`c_N[f]`$ and define

$$
 b_{\rm sup}=\sup\{b\ge0:\ \forall N\ge3,\ \forall f\in\mathcal F_b,\ c_N[f]>0\}
$$

With $`n=N-1,\ \rho_n=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$, we obtain

$$
 \boxed{\displaystyle H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}>10^{-3},\qquad
 c_N[f]>0.000591872\,\frac{n}{f(n)}
 \quad(0\le b\le0.228).}
$$

The result extends over the stated interval of exponents by inclusion of the admissible classes. No assumption on log-convexity or the number of breakpoints is needed.

The continuum class consists of all profiles satisfying $`F(1)=1,\ \log F(x)=\int_x^1\alpha(r)\,dr/r,\ 0\le\alpha\le b`$. Write $H[F]$ for the [continuum functional](../ratio_wave/variation/README.en.md), $`m_\infty(b)`$ for its minimum and $`b_\infty`$ for the first zero of that minimum.

| Step | Result |
|---|---|
| [Continuum proof](positive/README.en.md) | At $b=57/250$, we have $H[F]>1/1000$. We partitioned the class using the values of the monotone function $x^{2b}F(x)^2$ at up to four points and verified inequalities shared by every profile in each region. |
| [Transfer to the lattice](../ratio_crest/upper/cutoff.en.md) | If the amplitude ratio satisfies $`f(1)/f(n)\ge180`$, interpolating linearly in log–log coordinates between grid points and using a pure power to the left of the first grid point gives $`H_n>H[F]`$. For ratios at most $180$, the [earlier bound for all sizes](../ratio_crest/cap/README.en.md) directly gives $`H_n>1/1000`$. |
| [Varying the exponent](slope/README.en.md) | For every profile, holding $`\ell=(\log F)/b`$ fixed gives $`dH[\exp(b\ell)]/db>-241.127`$ throughout $`0.228\le b\le0.2281`$. Thus $`b_{\rm sup}=b_\infty>0.228+1/241127=13744489/60281750`$. |

We establish continuum positivity before transferring the bound to the grid. The previous chapter's assumption $`b\le b_\infty`$ is used only in the final step that needs the continuum sign. The same conclusion also follows because $`b_\infty`$ is the first zero and the present proof gives a positive continuum bound.

## 2. A small shift in the breakpoint changes the sign

Set $`F_u(x)=(u/\min(x,u))^b`$. Let $`\beta(u)`$ be the branch solving $`H[F_u]=0`$. On the interval $[0.666179,0.666216]$ where [convexity is known](../ratio_wave/variation/convexity.en.md), denote the unique minimizing position by $`u_{\ast}`$ and set $`b_{\ast}=\beta(u_{\ast})`$. The [refined enclosure](upper/README.en.md) gives

$$
 \begin{aligned}
 0.666197291756451 &<u_{\ast}<0.666197291756648,\\
 0.22963485289499073204934399949 &<b_{\ast}<0.22963485289499073204934400884.
 \end{aligned}
$$

In this argument the left endpoint of the second line cannot serve as a lower bound for $`b_{\rm sup}`$. At $`b=b_{\ast}`$, when [only the breakpoint moves](upper/curve.en.md), there is no other stationary point in $[0.66591,0.66688]$.

Now take $`\bar b=0.2296348528949907320493440089`$ and define $`f_{u,n}(j)=\min(j,un)^{-\bar b}`$. For every integer $`n\ge 2^{1150}`$ we have

$$
 c_{n+1}[f_{0.66619729175655,n}]<0<
 c_{n+1}[f_{0.66619729175,n}].
$$

The exponent and size are the same in both cases. Moving the breakpoint to the right by $`6.55\cdot10^{-12}`$ changes the sign. The breakpoint is left unrounded. The size condition suffices to separate the signs, and the smallest counterexample size remains undetermined.

## 3. Exclusion region for general couplings

Set $`b=b_{\ast},\ u=u_{\ast},\ F_{\ast}=F_{u_{\ast}}`$. A first-order stationary point is a profile whose log-amplitude sensitivity $`S_F(r)=DH_F[\mathbf1_{x<r}]`$ satisfies the following conditions almost everywhere. Where it is negative, $`\alpha=b`$. Where it is positive, $`\alpha=0`$. With $`R=2^{-16},\ a=499/500`$, measure the deviation of any profile $G$ by

$$
 \begin{aligned}
 \delta_L&=\int_R^u(b-\alpha_G)\frac{dr}{r}
 =b\log(u/R)-\log G(R)+\log G(u),\\
 \delta_R&=\int_u^a\alpha_G\frac{dr}{r}=\log G(u)-\log G(a),\qquad
 \delta=\delta_L+\delta_R
 \end{aligned}
$$

The right panel of the figure shows these two nonnegative quantities. The [three-point test](global/amplitude.en.md) gives

$$
 \boxed{\delta\le6\cdot10^{-6},\ G\ne F_{\ast}
 \quad\Longrightarrow\quad H[G]>0\ \text{and}\ G\ \text{is not a first-order stationary point.}}
$$

This result includes bounded profiles and profiles with infinitely many switches. We impose no restriction on the exponent differences in the two endpoint intervals. For the unweighted distance $`\int_0^1|\alpha_G-\alpha_{\ast}|\,dr`$ over the full interval, an upper bound of $`9.1552734375\cdot10^{-11}`$ suffices.

- The [initial pure-power interval](stationary/extend.en.md) and [constant tail](stationary/tail.en.md) reduce the search for a tie or improvement to profiles with exponent $b$ on $(0,R)$ and $0$ on $(a,1)$.
- By the [amplitude bound](global/amplitude.en.md), every bounded first-order stationary point satisfies $`\sup G\le11.5`$. By [isolation of the constant profile](stationary/isolation.en.md), every nonconstant stationary point satisfies $`\|G^2-1\|_2>0.0015`$.
- A tie or improvement would require [at least two additional nonconstant stationary points](global/amplitude.en.md). One would be another global minimizer with $`H\le0`$. The other, obtained by the [mountain-pass argument](global/README.en.md), would satisfy $`H[V]\ge2.16\cdot10^{-12}`$. Both would diverge at the origin and satisfy $`\delta>6\cdot10^{-6}`$.

The task left by this chapter was to exclude distant stationary points in the middle interval or construct another profile with $`H\le0`$. A second profile with $H=0$ alone would defeat uniqueness at the candidate value. A strict improvement $H<0$ would imply $`b_{\rm sup}<b_{\ast}`$.

## 4. Replaying the proof checks

This computer-assisted proof combines analytical inequalities, integer and rational arithmetic and Arb interval calculations. It has not undergone formal verification in a proof assistant. Run the following commands from the project root using Python, NumPy and python-flint. Pandoc is needed only to rebuild the HTML.

~~~sh
python -B generalN/ratio_peak/check.py
python -B generalN/ratio_peak/check.py --list
python -B generalN/ratio_peak/check.py --group global --group stationary
python -B generalN/ratio_crest/check.py --group cap --group constants --group finite
python -B generalN/ratio_peak/build.py
~~~

The [combined check](check.py) uses the analytical lemmas and the lattice proof from the previous chapter. For the new positivity argument, we replayed all 19,887 regions using [21 parts of the weight certificate](positive/replay.txt). Of these regions, 33 were empty and 18,560 used four points. A separate calculation cross-checked 887,172 [row suffix sums](positive/rows.txt). The smallest conditional lower bound rounded down was $0.00100005$. This value leads to a contradiction under the assumption $`H\le0.001`$. The unconditional lower bound claimed here is $0.001$.

The [sensitivity table check](global/recompute.py) recomputes all 8,187 cells and compares every entry. We also include the [sensitivity and amplitude results](global/results.txt) and [replay of the earlier finite-size and transfer checks](transfer.txt). For the upper bound, the original calculation ran four new quadratures and used the previous chapter's saved sums for the main trial values and related quantities. The combined check uses stored sums to verify residuals, curvature and signs. Section 3 of the [upper-bound chapter](upper/README.en.md) explains how to regenerate the four new sums.
