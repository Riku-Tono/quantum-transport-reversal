# The single-breakpoint upper bound and finite-size counterexamples

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md)

Write $H(b,u)$ for the [continuum functional](../../ratio_surf/upper/derivation.en.md) evaluated at $`F(x)=\min(x,u)^{-b}`$. On $J=[0.666179,0.666216]$, let $`u_*`$ be the unique minimizer of the [critical exponent branch](../../ratio_wave/variation/convexity.en.md) defined by $`H(\beta(u),u)=0`$, and set $`b_*=\beta(u_*)`$. Then $`H(b_*,u_*)=H_u(b_*,u_*)=0`$.

$$
 \boxed{\begin{aligned}
 0.66619729175654992 &< u_* <0.66619729175655111,\\
 0.229634852894990732049344004111 &< b_* <0.229634852894990732049344004181.
 \end{aligned}}
$$

The enclosure for $`b_*`$ has width $`7\cdot10^{-29}`$, roughly one 134th of the [previous width](../../ratio_peak/upper/README.en.md). By [equality of the finite and continuum thresholds](../../ratio_crest/upper/cutoff.en.md), for general couplings

$$
 b_{\rm sup}=b_\infty\le b_* <0.229634852894990732049344004181 .
$$

**The lower endpoint above bounds only $`b_*`$ in this argument.** At this stage, equality $`b_{\rm sup}=b_*`$ remained open for global minimization over all admissible profiles, including those with more than one breakpoint. The [subsequent global proof](../../ratio_current/README.en.md) establishes that equality.

**Range with a unique stationary point.** Let $v=0.66619729175$ and $K=[v-0.015,v+0.015]=[0.65119729175,0.68119729175]$. At fixed $`b=b_*`$, both $`H(b_*,u)`$ and the endpoint-normalized quantity $`u^{3b_*}H(b_*,u)`$ are strictly decreasing on $K$ to the left of $`u_*`$ and strictly increasing to its right. Moreover,

$$
 0.4145(u-u_*)^2\le H(b_*,u)\le 0.55(u-u_*)^2 .
$$

The [proof using derivatives at eight points and bounds on the entire interval](wide.en.md) expands the width of the range with a unique stationary point by a factor of about 31.

**Critical exponent branch.** For each $`u\in K`$ there is also a unique solution $`\beta(u)`$ to $H(b,u)=0$ in $`0.22963\le b\le0.22964`$. It satisfies

$$
 0.002<\frac{\beta(u)-b_*}{(u-u_*)^2}<0.0072,\qquad
 0.002<\frac{\beta'(u)}{u-u_*}<0.02\qquad(u\ne u_*)
$$

The [mixed-derivative and implicit-function argument over the wider interval](wide.en.md) extends the interval with a unique minimizer of the critical exponent itself from $J$ to $K$, more than 810 times as wide.

## 1. Sizes separating positive and negative signs on finite grids

Let $n=N-1$, $`0<u\le1`$ and $`f_{b,u,n}(j)=\min(j,nu)^{-b}`$ for $`1\le j\le n`$. Take a constant sequence for $u=0$. Keep the real breakpoint $nu$ unrounded. We define the sequence separately at each size. At every size it satisfies $`(j/(j+1))^b\le f_{b,u,n}(j+1)/f_{b,u,n}(j)\le1`$.

In each row **the coefficient is positive for every $`0\le b\le\bar b`$ and $`0\le u\le1`$ when $`2\le n\le 2^a`$**. For the negative examples, fix the exponent at $`b=\bar b`$ and let

$$
 Y=[0.66619729175655,0.666197291756551]
$$

Then **the coefficient is negative for every $u$ in this interval when $`n\ge2^d`$**. The coefficient in question is $`c_{n+1}[f_{b,u,n}]`$. At the earlier position $v$ it is positive at every size in every row.

|Exponent $`\bar b`$|Positive through $2^a$ (value of $a$)|Negative from $2^d$ (value of $d$)|
|---|---:|---:|
|$0.2296348528949907320493440089$|1008|1009|
|$0.229634852894990732049344007$|1017|1018|
|$0.22963485289499073204934400585$|1026|1027|
|$0.22963485289499073204934400419$|1080|1119|
|$0.229634852894990732049344004181$|1083|1169|

In the first row we reduce the size guaranteeing negativity from $2^{1150}$ to $2^{1009}$ at the same exponent and the same location $u=0.66619729175655$ as in the [previous chapter](../../ratio_peak/upper/README.en.md). For the first three rows, if $n$ is restricted to powers of two, this identifies the first $n$ admitting a counterexample over all positions in the single-breakpoint family and all $`0\le b\le\bar b`$. The argument leaves open the signs at general integers $2^a<n<2^d$ and the first counterexample size among arbitrary admissible profiles.

## 2. Enclosing the critical exponent

[Error bounds and new quadrature](errors.en.md) · [Calculation](certify_tide.py) · [Output](results.txt)

Set $`b_c=0.22963485289499073204934`$ and $`w_0=v+5\cdot10^{-8}`$. We differentiated the adjoint residual, integrated it in a form that retains cancellation and evaluated the derivative at the additional point $`w_0`$ by quadrature. Outward rounding gives

$$
 \begin{aligned}
 5.8971738\cdot10^{-22}&<h=H(b_c,v)<5.8972021\cdot10^{-22},\\
 -6.286844\cdot10^{-12}&<H_u(b_c,v)<-6.286065\cdot10^{-12},\\
 4.7978099\cdot10^{-8}&<H_u(b_c,w_0)<4.7978200\cdot10^{-8}.
 \end{aligned}
$$

Subsequent calculations use the balls before this rounding.

Let $`g(u)=H_u(b_*,u)`$. The [previous enclosures](../../ratio_peak/upper/README.en.md) give $`|b_*-b_c|<2\cdot10^{-23}`$ and $`|u_*-v|<7\cdot10^{-12}`$. By the [mixed-derivative bound](../../ratio_crest/upper/README.en.md), adding $`3740\cdot2\cdot10^{-23}`$ to the radii of the two derivatives above encloses $`g(v),g(w_0)`$. We include the [two earlier points](../../ratio_break/variation/verification.txt) $0.66619,2/3$, adding $`3740\cdot1.01\cdot10^{-12}`$ and $`24000\cdot1.01\cdot10^{-12}`$, respectively, for the change from $b=0.229634852896$.

Let $p$ interpolate $g$ at these four points by a cubic, and let $`\omega`$ denote the nodal product. Subtract $0.96(u-v)$ before interpolation and restore it afterward. The [regularity and divided-difference estimates](../../ratio_peak/upper/curve.en.md) give, with $R=0.08$,

$$
 |g'(u)-p'(u)|\le \frac{15000}{R^5}|\omega'(u)|+\frac{18000}{R^6}|\omega(u)|.
$$

Applying this for $`|u-v|\le10^{-11}`$ encloses $`H_{uu}(b_*,u)`$ in an interval $`[m,M]\subset(0.95966,0.95972)`$.

The mean value theorem and the quadratic upper and lower bounds give

$$
 u_*\in v-\frac{g(v)}{[m,M]},\qquad
 \frac{g(v)^2}{2M}\le L=H(b_*,v)\le\frac{g(v)^2}{2m}.
$$

Indeed, evaluate the lower quadratic bound about $v$ at $`u_*`$ and the upper quadratic bound at $v-g(v)/M$. Both points lie in the interval above. This yields $`2.0586621\cdot10^{-23}<L<2.0592881\cdot10^{-23}`$.

At position $v$, the [slope with respect to the exponent](../../ratio_surf/upper/README.en.md) satisfies $`-H_b\in D=[142.13485,142.13504]`$. Hence

$$
 \beta(v)\in b_c+\frac hD,\qquad
 b_*\in b_c+\frac{h-L}D .
$$

This gives the enclosure at the start of this chapter.

## 3. Transfer to finite grids

**All positions and exponents in the stated ranges.** The [all-sizes theorem for a single breakpoint](../branch/README.en.md) gives positivity at all positions for $`0\le b\le b_*`$. We now take $`b_*\le b\le\bar b`$ in each row. For $`u\in K`$, the [slope bound](wide.en.md) $`-H_b>77`$ gives $`H(b,u)\ge H(\bar b,u)`$ in the continuum. On a finite grid, the exponent in the correction term varies with $b$.

For $`u\notin K`$ set $`G(x)=(u/\min(x,u))^b`$ and $h(b,u)=H[G]$. Take $G=1$ at $u=0$. The [comparison over all positions](../global/README.en.md) gives $`h(b_*,u)\ge0.04(u-u_*)^2`$. The uniform estimate below therefore implies

$$
 h(b,u)\ge0.04\cdot0.0149^2-16000\cdot10^{-25}>8\cdot10^{-6}.
$$

Indeed, when $u>0$ take $`\ell(x)=\max(0,\log(u/x))\le-\log x`$. Since $P=G^2$ and $`P_b=2\ell P`$, we have $`\|P\|_2<4`$, $`\|P_b\|_1\le2/0.54^2<7`$, $`\|P_b\|_2^2\le8/0.08^3<126^2`$ and $`\|L_b\|\le4\|P_b\|_1<28`$. The solution thus satisfies $`\|z\|_L<4`$ and $`\|z_b\|_L<126+28\cdot4<240`$. The endpoint identity $`Az(1)=1-A+\langle RP,z\rangle`$ with $`1\le A<2`$ gives $`|z(1)|<17`$ and $`|z_b(1)|<7+4\cdot240+126\cdot4+7\cdot17<1600`$.

In §2 of the [triple-product estimate](../../ratio_break/variation/branch.en.md), raising the exponent of $G$ to $b+0.1$ still gives $`G_{b+0.1}\le P`$ and $`G_{b+0.1}(x)\le x^{-(b+0.1)}`$. The absolute values of the constant term, linear term and quadratic form are therefore at most $`2,2(2Y+8X),2X_1X_2`$, respectively. Here $X$ is the energy norm of the argument and $Y$ its absolute endpoint value. Let $`\Lambda`$ be the sum of $`\ell`$ over the three factors. Using $`\Lambda\le10 e^{0.1\Lambda}`$ gives

$$
 |\partial_b h|
 <10\{2+2(2\cdot17+8\cdot4)+2\cdot4^2\}
 +2(2\cdot1600+8\cdot240)+4\cdot4\cdot240<16000.
$$

At $u=0$ this derivative vanishes.

**Uniform continuum bounds on $K$.** For each tabulated $`\bar b`$, the value $`h_T=H(\bar b,v)\in h+(b_c-\bar b)D`$ exceeds $`1.9\cdot10^{-23}`$. Write $`A_T=h_T-L`$ and $`x=u-u_*`$. Applying the [mixed-derivative bound over the wider interval](wide.en.md) $`|H_{bu}|<3800`$ and $`|\bar b-b_*|<10^{-25}`$ to the integral for the four-corner difference gives

$$
 H(\bar b,u)=A_T+H(b_*,u)+E,\qquad |E|\le3.8\cdot10^{-22}|u-v|
             \le3.8\cdot10^{-22}(|x|+7\cdot10^{-12}).
$$

We have $`0.34x^2-3.8\cdot10^{-22}|x|\ge-(3.8\cdot10^{-22})^2/(4\cdot0.34)`$, and $`u\in Y`$ implies $`|x|<1.11\cdot10^{-15}`$. Hence

$$
 \begin{aligned}
 H(\bar b,u)&\ge A_T-8\cdot10^{-31}>-10^{-23} &&(u\in K),\\
 H(\bar b,u)&\le A_T+8\cdot10^{-31}<0 &&(u\in Y).
 \end{aligned}
$$

For $`|x|\ge10^{-10}`$ the quadratic lower bound dominates the error and $10^{-23}$, giving $`H(\bar b,u)>0`$. Negativity is possible only within $`|u-v|\le1.1\cdot10^{-10}`$.

**Small sizes and nonnegative continuum values.** When the amplitude ratio $`\tau=\max(1,nu)^b\le180`$, use [all-sizes positivity](../../ratio_crest/cap/README.en.md). If $`\tau\ge180`$ then $`n\ge4`$. Let $`F(x)=\min(x,u)^{-b}`$, $C=F(1)$ and $G=F/C$. Since $1/n<u$, the first cell is exactly a power law. The [amplitude-ratio estimates](../../ratio_crest/upper/cutoff.en.md) (1), (2) give

$$
 H_h[G]>H[G]+7962\tau^2/n=C^{-3}H(b,u)+7962\tau^2/n .
$$

Here $h$ denotes the grid spacing $1/n$. The two cited inequalities require only $`0.226\le b\le0.23`$. For the final positivity test insert the continuum estimate for the specific profile. The result is positive if $`H(b,u)\ge0`$ or $`n\le 2^{86}`$, since $`7962\cdot180^2/2^{86}>10^{-23}`$.

**Large sizes.** In the remaining range $`|u-v|\le1.1\cdot10^{-10}`$, even before endpoint normalization $F$ satisfies $C<1.1$, $`A=\int F^2<2`$ and $`\int F^4<16`$. The [transfer theorem](../../ratio_crest/upper/transfer.en.md) (3) gives

$$
 \begin{aligned}
 H_h[F]&=\frac{A_h^2 c_{n+1}[f_{b,u,n}]}{2nF(1/n)}
      = H(b,u)+B n^{-r}+R_n, \qquad |R_n|\le151000 n^{-s},\\
 B&=\frac{I Z(4b)}{A^2},\qquad r=1-4b,\quad s=1/2-b,\qquad
 A_h=n^{-1}\sum_{j=1}^n F(j/n)^2.
 \end{aligned}
$$

The quantity $Z(p)$ is the difference between the integral of $t^{-p}$ and its right endpoint sum. We use [512 terms and a trapezoidal estimate for the remainder](../../ratio_crest/upper/sizes.py). At $v$, varying the exponent changes $I$ by [at most](../../ratio_surf/upper/derivation.en.md) $`27|b-b_c|`$. Subsequently moving the position changes the log amplitude by at most $`0.23\cdot1.1\cdot10^{-10}/0.66`$. Since we integrate a product of three amplitudes, the total change is less than $`2\cdot10^{-10}`$. Combining this with $`A=C^2(1-u+u/(1-2b))`$, we compute with a tighter interval lying inside $`3<B<4`$ throughout $`|b-b_c|\le2\cdot10^{-23}`$.

The lower bound $`A_T-8\cdot10^{-31}+B n^{-r}-151000 n^{-s}`$ is a concave function of $n^{-r}$ since $s>r>0$. We verified positivity at both endpoints $n=2^{86},2^a$. For $`b=\bar b,\ u\in Y`$ the upper bound $`A_T+8\cdot10^{-31}+B n^{-r}+151000 n^{-s}`$ decreases monotonically, so checking negativity at $n=2^d$ suffices. This proves the table without assuming monotonicity of the coefficient itself.

## 4. Verification and recomputing the quadrature

Run the following commands from the repository root with Python and python-flint.

~~~sh
python -B generalN/ratio_tide/upper/certify_tide.py
python -B generalN/ratio_tide/upper/stationarity.py
python -B generalN/ratio_tide/upper/audit.py
~~~

[Location, exponent and finite signs](results.txt) · [Stationary-point range](stationarity.txt) · [Implementation checks](audit.txt)

The first command encloses the critical exponent from saved quadrature sums and error bounds and checks the finite-size sign conditions. The second adds interval checks for the extension to all of $K$. Positivity over all positions and exponents also uses the [position checks](../global/README.en.md) and [exponent checks](../branch/README.en.md). The third command cross-checks representative nodes without reflecting the triangle. This supplementary check complements the analytical error estimates and Arb ball arithmetic used in the computer-assisted proof. No large matrix needs to be generated.

To recompute and overwrite the additional quadrature sums, run the following commands first. Omit `--save` to display the results only.

~~~sh
python -B generalN/ratio_tide/upper/source.py --save
python -B generalN/ratio_tide/upper/anchor.py --save
python -B generalN/ratio_tide/upper/wide.py --save
~~~

These commands cover the [adjoint derivative residual](source.txt), the [additional point](anchor.txt) and the eight points over the wider interval. For earlier primal and adjoint quadrature sums we use the saved values from [the preceding chapter, §3](../../ratio_peak/upper/README.en.md) and [the chapter before that, §5](../../ratio_crest/upper/README.en.md). Only the [candidate search](propose.py) uses NumPy. The verification uses the saved integer tables.
