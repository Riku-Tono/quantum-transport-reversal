# Arbitrarily many sign changes with one decaying sequence

**English** · [日本語](oscillation.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

## Theorem

Let $`b=2297/10000`$. For any sign sequence $`\sigma_1,\sigma_2,\ldots\in\{+,-\}`$ there exist a **single** infinite sequence $`f`$ and a strictly increasing integer sequence $`n_j\ge2`$ satisfying

$$
 f(1)=1,\quad f(r)\downarrow0,\qquad
 (r/(r+1))^b\le f(r+1)/f(r)<1,\qquad
 \operatorname{sgn}c_{n_j+1}[f]=\sigma_j
$$

We may choose $`f`$ log-convex and hence convex. In particular the prescribed signs can alternate.
We prescribe signs along a subsequence. Signs at intervening sizes and the minimum separation between reversals are unspecified.

## 1. Reading the sign from the rescaled profile

We may choose a different admissible sequence for each $`n`$. Set $`u_{n,p}=f(p)/f(n)`$ and assume that for a continuous $`U:(0,1]\to(0,\infty)`$

$$
 1\le u_{n,p}\le(p/n)^{-b},\qquad
 u_{n,p_n}\longrightarrow U(x)\quad(p_n/n\to x>0)
$$

the displayed convergence holds. Then

$$
 \frac{f(n)c_{n+1}[f]}{n}\longrightarrow
 \mathscr K[U]:=\frac{2H[U]}{(\int U^2)^2}.
$$

Here $`H[U]`$ is obtained by substituting amplitude $`U`$ and the corresponding solution in §2 of the [continuum definitions](extremal/README.en.md).
Indeed, §§2–3 of the [proof for regularly varying sequences](regular.en.md) apply directly with $`F=x^{-\alpha}`$ there replaced by $`U`$.
The assumption gives convergence on every cell, convergence of the distance kernel off the diagonal and convergence of the endpoint rows.
The dominating function from $`4b<1`$ and the bound $`L_h\ge I`$ apply throughout. For the final identification use $`U(1)=1`$.
In particular $`\mathscr K[x^{-1/5}]>0`$ follows from the quantitative bound in the [adjacent-ratio theorem](ratio/README.en.md).

Conversely the [counterexample profile](extremal/README.en.md) $`F=x^{-b}P(x)`$ satisfies $`\mathscr K[F/F(1)]<0`$.
Rescaling by $`F\mapsto\lambda F`$ multiplies both $`L`$ and the right-hand side by $`\lambda^2`$, leaves the solution $`z`$ unchanged and scales all weights in $`H`$ by $`\lambda^3`$. Thus the sign from the [interval proof](extremal/results.txt) applies.

## 2. Choosing the next sign while fixing any finite prefix

Construct a positive continuous function piecewise in the real variable $`r\ge1`$ and sample only integers.
Suppose the function is fixed up to $`r=R`$, with $`\log f`$ convex up to this point and left derivative $`-\kappa<0`$.
Initially take $`R=1,f(1)=1`$ and omit the derivative matching condition.
For a positive next sign take $`G(x)=x^{-1/5}`$ and for a negative one take $`G(x)=F(x)`$.
Both profiles are log-convex on $`0<x<1`$ and satisfy $`0<-xG'(x)/G(x)\le b`$.

Choose $`D\ge0`$ once so that $`b/(R+D)\le\kappa`$, taking $`D=0`$ only at the first step.
For a candidate integer $`n>R`$ fill in $`R\le r\le n`$ by

$$
 f(r)= f(R)\frac{G((r+D)/(n+1+D))}{G((R+D)/(n+1+D))}.
$$

At the join the right derivative of the logarithm is at least $`-b/(R+D)`$ and thus at least the left derivative.
Log convexity holds inside the interval as well. Moreover $`0<-r(\log f)'(r)\le br/(r+D)\le b`$.
Hence the adjacent-ratio constraints continue across joins. Choosing denominator scale $`n+1+D`$ keeps the terminal left derivative strictly negative even in the negative case.

Holding $`R,D`$ fixed and increasing $`n`$ gives, for $`p_n/n\to x>0`$, eventually $`p_n>R`$ and
$`u_{n,p_n}\to G(x)/G(1)`$. Thus by §1 all sufficiently large candidates have the desired sign.
Since $`G(0+)=\infty`$ we can also arrange $`f(n)\le f(R)/2`$.
Fix such an integer as $`n_j=n`$ and start the next step from $`R=n`$.
Previously fixed $`c_{n_i+1}`$ depends only on amplitudes up to distance $`n_i`$ and stays unchanged.
Iteration gives one strictly decreasing sequence tending to zero, since each step at least halves the amplitude.

For alternating signs we may also keep the deviations from the respective positive and negative limits below $`1/j`$ at each step.
The normalized coefficient then has two distinct subsequential limits, so the sequence cannot be regularly varying by the [regular variation theorem](regular.en.md).
This proves existence. An [explicit integer guaranteeing one negative value](finite_negative.en.md) serves a separate purpose.

## 3. Reversals at the critical index of regular variation

Relaxing the cap to any $`B>\beta_*`$ allows arbitrary subsequence signs even for a strictly decreasing sequence with regular variation index exactly $`-\beta_*`$.
We impose no log convexity here.
Let $`0<d<\min(\beta_*,B-\beta_*,0.23-\beta_*)`$.
At stage $`j`$ use $`\alpha_j=\beta_*-d/j`$ for a positive sign and $`\alpha_j=\beta_*+d/j`$ for a negative sign.
Temporarily extend the sequence beyond the fixed $`R`$ indefinitely by $`f(r)=f(R)(r/R)^{-\alpha_j}`$.
By the [regular variation theorem](regular.en.md) and the [sign near the zero](../research_zeta_asymptotics/04_critical_sign.en.md), a sufficiently distant integer $`n_j>R`$ gives the desired sign.
Fix the sequence up to that point and extend it using the next power.

The local exponent $`-r(\log f)'(r)`$ of the resulting single function converges to $`\beta_*`$ away from joins and satisfies $`0<\alpha_j<B`$ everywhere.
For fixed $`x>0`$ integrate the logarithmic derivative from $`n`$ to $`\lfloor xn\rfloor`$. The contribution of the exponent deviation is bounded by its supremum on this interval times $`|\log(\lfloor xn\rfloor/n)|`$ and tends to zero.
Hence $`f(\lfloor xn\rfloor)/f(n)\to x^{-\beta_*}`$.
The normalized coefficient tends to zero but may alternate in sign. Regular variation alone cannot extend the all-sizes positivity theorem for the critical pure power law.
