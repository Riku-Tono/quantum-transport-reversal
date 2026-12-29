# A sharper one-breakpoint upper bound and the sizes admitting counterexamples

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

For the [earlier one-breakpoint family](../../ratio_surf/upper/README.en.md) set $`F(x)=\min(x,u)^{-b}`$, $`H(b,u)=H[F]`$ and $`H(\beta(u),u)=0`$. Denote the unique minimizer on $`J=[0.666179,0.666216]`$ of $`\beta`$ by $`u_{\ast}`$. Our finite example is

$$
 v=0.66619729175,\qquad n=N-1,\qquad
 f_{n,b}(j)=\min(j,vn)^{-b}
$$

Leave $`vn`$ unrounded. Fixing $`n`$ specifies one positive coupling sequence satisfying the adjacent-ratio constraints for every $`j`$.

## 1. Tightening the breakpoint enclosure again

Improving the [previous derivative bounds](../../ratio_surf/upper/location.en.md) yields

$$
 \boxed{0.666197291683<u_{\ast}<0.666197291830,\qquad
       0\le\beta(v)-\beta(u_{\ast})<2.22\cdot10^{-23}}
$$

[Check](location.py) · [Results](location.txt)

### 1.1. Mixed derivative

Take $`|b-0.229634852896|\le4\cdot10^{-5},\ u\in J`$ and multiply only the amplitude on $`x>u`$ by $`e^t`$. Differentiate in $`t`$ at $`t=0`$. With the previous §1 notation set $`C=u^{-b},\ c=1.09,\ P=F^2,\ q=1-b,\ s=2b`$. We make the following improvements.

- The bound $`V=\sqrt{M_4-A^2}\le3.05`$ follows from $`M_4=C^4(1-u+u/(1-4b))`$, $`1-4b>0.0813`$ and $`A>1.8`$. The kernel of $`L_b`$ is nonincreasing, so twice the central row integral bounds the operator norm. Thus $`\|L_b\|\le8(1/2)^{0.54}(\log2/0.54+1/0.54^2)<26`$.
- The kernel of $`L_t`$ is $`2C^2\mathbf1_{|x-y|>u}`$. It acts only on the two endpoint intervals of length $`l=1-u`$. Take absolute values so off-diagonal entries become positive. In units of $`l`$ let endpoint distance be $`x\in[0,1]`$. Use positive weight $`w(x)=1-1.6x+0.7x^2`$. Dividing the weighted row sum by $`2C^2l`$, with $`y=1-x`$, gives

$$
 y+\frac{\int_0^y w(t)dt}{w(x)}<1.45.
$$

Divide $`[0,1]`$ into 1000 equal parts, using upper bounds for $`y`$ and lower bounds for $`w(x)`$ in rational arithmetic. Symmetry and weighted Cauchy–Schwarz give $`\|L_t\|\le2C^2l\cdot1.45<1.18`$.
- We have $`\langle P_b-A_b,L_b z\rangle\ge0`$. Indeed $`P_b`$ and $`z`$ are nonincreasing, and $`L_b`$ has nonnegative weights. Monotonicity of $`z`$ follows from the [discrete gradient minimum principle](../../general_coupling/ratio/README.en.md) and [solution convergence](transfer.en.md) (2). Thus the right side of $`L z_b=P_b-A_b-L_b z`$ has norm at most $`\sqrt{126^2+(26\|z\|_2)^2}<143`$.
- Reduce the previous linear bound $`D_i`$ to $`6.5 X_i+1.5Y_i`$ and the bound on the quadratic term $`Q_{ij}`$ to $`0.94 E_i E_j`$. Indeed $`|y-x|F(|y-x|)\le1.1|y-x|^q`$ gives $`\int|y-x|F(|y-x|)F(y)dy\le1.1\sqrt{A/(1+2q)}`$, hence $`\|T\|_2+3\|e\|_2\le 2.25+3\cdot1.1 A/\sqrt{1+2q}<6.5`$. At distance $`d`$ the quadratic weight satisfies

$$
 |W|/P(d)\le C^2(1-d)^q/(q F(d))
     \le (C^2/q) d^b(1-d)^q
     \le (1.21/0.77)0.229^{0.229}0.771^{0.771}<0.94.
$$

Here we used $`G(d,p)\le C^2[p(p+d)]^q/q`$ and $`p\le1-d`$. In $`W`$ cancel the common range of the two $`G`$ terms before writing their difference as a single integral. The same bound applies after height differentiation with a factor of two on the triple product.

Let $`E_i`$ bound the energy norm of $`z_i`$, $`X_i=E_i/c`$ bound the $`L^2`$ norm and $`Y_i`$ bound the absolute endpoint value. Thus we may take

$$
 cE_0=3.05,\quad cE_t=1.4+1.18X_0,\quad cE_b=143,\quad
 cE_{bt}=1.2+2X_0+1.18X_b+26X_t
$$

For $`Y_i`$ use the previous formula with $`V=3.05`$, otherwise following the previous §1, to obtain $`|H_t|<131,\ |H_{bt}|<10254`$. By $`H_u=-(b/u)H_t`$ we get $`|H_{bu}|<3740`$.

### 1.2. Converting to a location

Use $`u_-=0.6661972915,\ u_+=0.666197292,\ u_0=0.6661973,\ b_d=0.229634852894985`$ from the previous §2. At $`b_d`$ the [earlier curvature argument](../../ratio_wave/variation/convexity.en.md), §4.1, gives $`|H_{uuu}|<220000`$. Taking the secant over $`[u_+,u_0]`$ at this same $`b_d`$ gives on $`[u_-,u_0]`$

$$
 H_{uu}(b_d,u)\le
 \frac{(7.9572-0.1876)10^{-9}}{8\cdot10^{-9}}
     +220000\cdot8.5\cdot10^{-9}<0.974 .
$$

Since $`H_u(\beta(u_{\ast}),u_{\ast})=0`$, we have $`|H_u(b_d,u_{\ast})|<3740\cdot5.733\cdot10^{-15}`$. The endpoint derivatives satisfy $`H_u(b_d,u_-)<-2.002\cdot10^{-10}`$ and $`H_u(b_d,u_+)>1.876\cdot10^{-10}`$, so $`u_{\ast}-u_->1.83\cdot10^{-10}`$ and $`u_+-u_{\ast}>1.70\cdot10^{-10}`$. This gives the location. From the earlier $`H_{uu}(\beta(u_{\ast}),u)<0.985`$ and [exponent slope](../../ratio_surf/upper/README.en.md) $`-H_b(b,v)>142`$,

$$
 \beta(v)-\beta(u_{\ast})\le\frac{0.985}{2\cdot142}(8\cdot10^{-11})^2
 <2.22\cdot10^{-23} .
$$

## 2. Repeating quadrature closer to the root

$$
 b_0=0.22963485289499074,\qquad
 b_c=0.22963485289499073204934,\qquad
 0<b_0-b_c<8\cdot10^{-18}.
$$

Use the [previous residual estimates](../../ratio_surf/upper/derivation.en.md), §§1–3. At $`u=v`$ update the main trial powers at $`b_c`$ and hold the adjoint trial function fixed at $`b_0`$. Denote the upper bound on the main residual's $`L^2`$ norm by $`\epsilon`$ and the adjoint residual bound by $`\eta`$. After endpoint and adjoint inner-product corrections the remaining variation error is at most $`\epsilon(\eta+C\epsilon/q)/C^2`$. At $`b_c`$ the norm comparison in the preceding §4 bounds the adjoint residual by

$$
 \eta_c\le\eta_0+20000|b_0-b_c|+16(\epsilon_0+\epsilon_c).
$$

The preceding calculation moved the argument in the positive direction. The proof integrates absolute derivative values, so all constants remain valid along the present segment. We also recomputed $`\epsilon_0<2.6\cdot10^{-13}`$ from the [earlier main quadrature](../../ratio_surf/upper/first.txt).

The logistic trapezoidal rules use the steps and maximum indices below. Apply the same strip error formula on $`|\Im z|\le2.4`$ and the same constants $`M,B`$ for each integral, taking real-axis singular exponents from the larger $`b_0`$.

|Quantity|Step|Maximum index|Error bound|
|---|---:|---:|---:|
|Inner main equation|0.155|900|$`5.6\cdot10^{-29}`$|
|Outer squared main residual and $`I`$|0.122|1805|$`8.4\cdot10^{-33}`$|
|Outer corrected $`H`$|0.122|1805|$`4.6\cdot10^{-25}`$|
|Outer adjoint inner product|0.122|1805|$`4.2\cdot10^{-34}`$|
|Inner adjoint residual|0.207|346|$`2.3\cdot10^{-12}`$|
|Outer squared adjoint residual|0.145|750|$`2.2\cdot10^{-17}`$|

Inner errors precede multiplication by the weights specified for each term in the preceding chapter. Including the correction to $`I`$ and all propagated inner errors in the main equation, the combined quadrature error for $`H`$ and the adjoint inner product is bounded by

$$
 4.6\cdot10^{-25}+5.6\cdot10^{-29}(100(11+33C)+26\cdot200)
       +113\cdot8.4\cdot10^{-33}+4.2\cdot10^{-34}<1.1\cdot10^{-24}.
$$

Add the inner endpoint error separately. We reintegrated the adjoint residual involving $`I`$ at $`b_0`$. [Main quadrature](target.py) · [Adjoint quadrature](dual.py) · [Decision](certify.py) · [Output](results.txt)

After obtaining $`H(b_c,v)`$ use the [earlier slope](../../ratio_surf/upper/results.txt) $`142.13485<-H_b(b,v)<142.13504`$. This bound applies over $`0.229634852894\le b\le0.229634852896`$. Thus

$$
 \beta(v)\ \in\ b_c+\frac{H(b_c,v)}{[142.13485,142.13504]}.
$$

For other exponents enclose $`H(b,v)`$ by $`H(b_c,v)+(b_c-b)[142.13485,142.13504]`$.

## 3. Transfer to finite size

By the [leading transfer term](transfer.en.md), $`H_h=A_h^2 c_{n+1}[f_{n,b}]/(2n F(1/n))`$ satisfies

$$
 H_h=H(b,v)+K n^{-r}+R_n,\qquad
 K=\frac I{A^2}Z(4b),\quad r=1-4b,\quad
 |R_n|\le151000\,n^{-(1/2-b)}
$$

The leading coefficient $`K`$ is positive. For $`I`$ widen the quadrature at $`b_c`$ by $`27|b-b_c|`$, using the previous $`|I'|<27`$. For $`Z(p)`$ take $`M=512`$ and use

$$
 Z(p)=\frac{M^{1-p}}{1-p}-\sum_{j=1}^M j^{-p}+\frac{M^{-p}}2-E,
 \qquad 0\le E\le\frac p8 M^{-p-1}
$$

On the remaining unit intervals the differences between the trapezoidal rule and right-endpoint sums total $`M^{-p}/2`$. The trapezoidal error is at most $`1/8`$ times the integral of the second derivative of $`x^{-p}`$. On $`[j-1,j]`$ this follows by multiplying the second derivative by $`(x-j+1)(j-x)/2`$ and integrating by parts.

For $`u\in J`$ and $`b=\beta(u)`$ we obtain from $`0.2296<b<0.2297`$ the bound $`r<0.0816`$, and from the [pure-power lower bound](../../ratio_wave/variation/README.en.md) we get $`I>0.84`$. Thus $`K>(0.84/4)(1/0.0816-1)>2.36`$. Since $`3b-1/2>0.1888`$, for $`n\ge2^{86}`$ we have $`151000 n^{-(3b-1/2)}<2.1`$. Hence **at each critical exponent on this branch, every $`n\ge2^{86}`$ has a strictly positive one-breakpoint coefficient**.

The [finite sign check](sizes.py) regards the lower bound for $`H_h`$, namely $`H+Kn^{-r}-151000n^{-(1/2-b)}`$, as a function of $`n^{-r}`$. Concavity reduces verification to the endpoints. The upper bound decreases with $`n`$. We substituted finite integers into these inequalities without building enormous matrices. [Results](sizes.txt)

## 4. New upper bound and comparison of signs

For unnormalized $`H`$ the main residual norm is below $`1.775\cdot10^{-15}`$, the adjoint residual norm below $`4.525\cdot10^{-8}`$ and the variation error below $`6.664\cdot10^{-23}`$. Ball arithmetic gives

$$
 \begin{aligned}
 5.2755\cdot10^{-22}&<H(b_c,v)<6.6302\cdot10^{-22},\\
 0.229634852894990732049343711&<\beta(v)<0.229634852894990732049344665,\\
 0.229634852894990732049321511&<\beta(u_{\ast})\le\beta(v).
 \end{aligned}
$$

The lower endpoint applies only to one-breakpoint comparisons within the stated interval. A separate argument covering all couplings must give the lower bound on $`b_{\rm sup}`$.

|Exponent $`b`$|Sizes $`n`$ certified positive|Sizes $`n`$ certified negative|
|---|---|---|
|$`0.22963485289499073204994`$|$`2^{86}\le n\le9.35\cdot10^{240}`$|$`n\ge9.55\cdot10^{240}`$|
|$`0.2296348528949907320493447`$|$`2^{86}\le n\le2^{913}`$|$`n\ge2^{1000}`$|
|$`0.229634852894990732049344665`$|$`2^{86}\le n\le2^{913}`$|$`n\ge2^{1060}`$|

The first row uses the previous upper-bound exponent. Here we also certify positivity at $`n=2^{800}`$ and negativity at $`n=2^{801}`$ for that exponent. Each sequence is defined afresh with $`v=0.66619729175`$. The table leaves uncovered sizes and the first negative size undetermined.

Over the negative range of the third row $`H_h<-6\cdot10^{-27}`$. Continuity at fixed size implies negativity for a slightly smaller exponent. Hence

$$
 \boxed{b_{\rm sup}<0.229634852894990732049344665 .}
$$

Applying the same signed correction to general couplings gives the [large-size asymptotic formula for the critical exponent](critical.en.md).

## 5. Reproduction

Use Python and python-flint 0.9.0, plus NumPy for the auxiliary check. Run from the repository root. First compute enclosures and signs using [main sum 0](fine0.json), [main sum 1](fine1.json), [main sum 2](fine2.json) and the [adjoint sum](dual.txt). This also reads the earlier trial functions, main sum and exponent slope.

~~~sh
python -B generalN/ratio_crest/upper/location.py
python -B generalN/ratio_crest/upper/certify.py
python -B generalN/ratio_crest/upper/sizes.py
python -B generalN/ratio_crest/upper/audit.py
~~~

The [auxiliary check](audit.py) uses interval differences of the previous antiderivative and direct polynomial summation to check 99 folded inner sums, 33 fixed adjoint values and four kinds of outer sums over 10,833 points. For ten small sizes we compared two discrete representations in floating point. This tests the formulas only and plays no role in rigorous sign decisions. [Log](audit.txt)

To recompute the main and adjoint sums as well, run the following before the commands above. The `--save` option overwrites the target files. Omitting it only displays results. The three main sums split outer indices $`k`$ according to $`|k|\bmod3`$. All three are required.

~~~sh
python -B generalN/ratio_crest/upper/target.py 0 --save
python -B generalN/ratio_crest/upper/target.py 1 --save
python -B generalN/ratio_crest/upper/target.py 2 --save
python -B generalN/ratio_crest/upper/dual.py --save
~~~
