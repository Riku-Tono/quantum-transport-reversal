# The critical exponent and global minimizer for general couplings

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md)

**The critical exponent for general couplings equals the single-breakpoint value $`b_*`$, with no cap on the amplitude ratio or the number of switches in the local exponent.** The continuum problem has a unique normalized global minimizer at the threshold. Every finite chain still has a strictly positive coefficient there.

$$
 \boxed{b_{\rm sup}=b_\infty=b_*},\qquad
 \begin{aligned}
 0.229634852894990732049344004111&<b_*\\
 &<0.229634852894990732049344004181 .
 \end{aligned}
$$

[Typeset report](report.en.html) · [Short-distance test](short/README.en.md) · [Endpoint estimates](far/README.en.md) · [Central region](central/README.en.md) · [Neighborhood of the candidate](near/README.en.md) · [Lower](near/distance.en.md) and [upper](far/depth.en.md) bounds for other stationary points · [Verification script](run.py)

This computer-assisted proof combines analytical inequalities, interval arithmetic and integer certificates. Earlier chapters record the open questions at each stage. **It remains open whether other unbounded first-order stationary points with positive functional value exist.** Section 3 gives necessary conditions for any such profile.

![The upper panel shows the two overlapping ranges used to prove global minimality. The lower panel bounds the oscillation for any other nonconstant stationary point. The panels use different distances.](bounds.en.svg)

## 1. The continuum theorem and its proof

Normalize $F(1)=1$. Allow any measurable local exponent with $`0\le\alpha\le b`$ almost everywhere and define

$$
 \mathcal A_b=\left\{F:\ \log F(x)=\int_x^1\alpha(r)\frac{dr}r,\quad 0<x\le1\right\}
$$

Here $H$ is the functional in §2 of the [continuum variation analysis](../ratio_wave/variation/README.en.md). The profile $F$ may diverge at the origin. At $`b=b_*`$ we have

$$
 \boxed{H[F]\ge0\quad(F\in\mathcal A_{b_*}),\qquad
 H[F]=0\ \Longleftrightarrow\
 F(x)=F_*(x):=\left(\frac{u_*}{\min(x,u_*)}\right)^{b_*}.}
$$

The critical location and exponent on the [single-breakpoint branch](../ratio_tide/upper/README.en.md) are $`u_*,b_*`$. That analysis establishes $`0.66619729175654992<u_*<0.66619729175655111`$ and $`H[F_*]=0`$. Without normalization, all positive multiples of this profile also give equality.

### Fixing both ends

Assume $`H[F]\le0`$. No stationarity assumption is needed at this stage. Set $`b=b_*,\ \delta=1/1024,\ a_0=.998,\ R=.01`$.

1. Set the exponent to zero on $`(a_0,1)`$ and leave it unchanged to the left. Call the resulting profile $F^0$. For $`\tau=\log F(a_0)`$ the [right endpoint inequality](../ratio_peak/stationary/tail.en.md) gives

$$
 H[F^0]\le e^{-3\tau}H[F]-(1-e^{-3\tau})\,2/1155\le0.
$$

2. The [two-point test at short distances](short/README.en.md) gives $`\delta^{2b}F^0(\delta)^2>.561`$. This allows us to replace the exponent on $(0,R)$ by $b$. For the resulting profile $G$, §7 of the [first-switch estimate](far/README.en.md) gives

$$
 H[G]\le H[F^0]-.01\int_0^R (b-\alpha_{F^0}(x)) F^0(x)^4\,dx\le0.
$$

3. Write $Z(x)=x^{2b}G(x)^2$. Applying the short-distance test again to the modified profile gives

$$
 Z(\delta)>.561,\qquad Z(\delta)\le.66\ \Longrightarrow\
 Z(1/4)-Z(\delta)<.114.
$$

The two sets of integer certificates have 640 and 1,014 leaves, respectively. Both tests hold for all $`H\le10^{-4}`$.

If $H$ was negative initially, it remains negative. A change in the exponent on a set of positive measure in either step also makes the final value strictly negative.

### Covering all profiles in the central region

Measure the following quantities on the **same modified profile**.

$$
 L=\int_\delta^{u_*}(b-\alpha_G)\frac{dx}x,\qquad
 P=\int_{u_*}^{a_0}\alpha_G\frac{dx}x,\qquad
 \Delta=L+P.
$$

- If $`\Delta\ge.029`$, the [central-region theorem](central/README.en.md) gives $H[G]>0$, a contradiction. The proof divides the range of $`V=Z(\delta)^{1/(2b)}`$ into 31 intervals. For a tabulated location $u$ to the left of $V$, each superlevel set of $`G^2/F_u^2-1`$ is a single interval. Two comparisons, one at the tabulated location and one at $V$, give a lower bound on the integral over levels, including residuals for the primal and adjoint solutions. The argument covers the entire class of admissible profiles.
- If $`\Delta\le.0319`$, the [local theorem](near/README.en.md) gives $`H[G]\ge0`$, with equality only for $`G=F_*`$. The proof matches the leading coefficient at the origin to that of the candidate, then expresses the change in squared amplitude as a superposition of steps of opposite signs. It covers every possible split of mass between the left and right and retains the sign of the quadratic cross term.

The two ranges overlap on $[.029,.0319]$. Hence $`H[G]=0,\ G=F_*`$. Strictness of the endpoint inequalities forces the original $F$ to coincide with this profile. This proves the continuum theorem.

## 2. The threshold for general couplings at all finite sizes

Let $`m_\infty(b)=\min_{\mathcal A_b}H`$. [Compactness and continuity](../ratio_wave/global.en.md) ensure that the minimum is attained. For $`b<b_*`$ we have $`\mathcal A_b\subset\mathcal A_{b_*}`$ and $`F_*\notin\mathcal A_b`$, so uniqueness of the equality case gives $`m_\infty(b)>0`$. Since $`m_\infty(b_*)=0`$, the first zero is $`b_\infty=b_*`$.

Take $`n=N-1\ge2`$. For the [general-coupling coefficient](../general_coupling/audit/README.en.md) $`c_N[f]`$, impose the adjacent-ratio condition and define the normalized quantities below.

$$
 \left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
 \quad (1\le j<n),\qquad f(j)>0,\qquad
 \rho_n=\frac1n\sum_{j=1}^n\big(f(j)/f(n)\big)^2,\qquad
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}.
$$

Let $`b_{\rm sup}`$ be the supremum of exponents for which $`c_N[f]>0`$ for every admissible sequence at every size. The [finite-to-continuum transfer theorem](../ratio_crest/upper/cutoff.en.md) gives $`b_{\rm sup}=b_\infty`$ and strict positivity at the supremum. In detail, let $`\tau=f(1)/f(n)`$. At $`b=b_*`$,

$$
 \begin{array}{ll}
 \tau\le180 & H_n>.001,\\[2pt]
 \tau\ge180 & H_n>H[F]+7962\,\tau^2/n>0 .
 \end{array}
$$

The first line follows from the [direct finite-grid estimate](../ratio_crest/cap/README.en.md). For the second line, interpolate the normalized grid values linearly in log-log coordinates and use $`\tau(nx)^{-b_*}`$ on the first cell. Apply Section 1 to this profile $F$. Consequently,

$$
 \boxed{0\le b\le b_*,\quad N\ge3\quad\Longrightarrow\quad c_N[f]>0 .}
$$

For $`b>b_*`$, §4 of the [continuum upper bound](../ratio_wave/global.en.md) and monotonicity of the admissible sets give a finite example with negative coefficient. Sampling $`F_*`$ at the critical exponent gives $`H_n\to0`$, so at $`b=b_*`$ no positive lower bound for $`H_n`$ holds uniformly in the size.

## 3. Necessary conditions for other first-order stationary points

Write $`S_F(r)=DH_F[\mathbf1_{x<r}]`$ for the sensitivity to a change in log amplitude. First-order stationarity requires, almost everywhere, that $`S_F<0`$ imply $`\alpha=b`$ and $`S_F>0`$ imply $`\alpha=0`$. In this section let $`F\ne F_*`$ be a nonconstant first-order stationary point at $`b=b_*`$. Section 1 gives $H[F]>0$. The [sign of the sensitivity](../ratio_peak/stationary/tail.en.md) then forces a constant profile at the right end. The [estimate at the origin](far/README.en.md) forces exponent $b$ on an initial interval of length greater than $.01$, making the profile unbounded. Define

$$
 u=\sup\{x:F(x)>1\},\qquad
 v=\left(\lim_{x\downarrow0}x^b F(x)\right)^{1/b},\qquad
 d=\log F(v).
$$

Here $d$ is the minimum oscillation of $`\log(F/F_r)`$ as the breakpoint varies freely. The exponent distance $`\Delta`$ in Section 1 uses the fixed breakpoint $`u_*`$. Combining the [exclusion of small oscillations](near/distance.en.md), the [bound on the terminal distribution](far/README.en.md) and the [exclusion of large oscillations](far/depth.en.md) yields

$$
 \boxed{\begin{gathered}
 .000055<d<.39,\qquad v/u>1/8,\qquad
 2d+b|\log(v/u_*)|\ge\Delta>.00348,\\
 \int_0^1|\alpha(x)-b\mathbf1_{x<u_*}|\,dx>.00055 .
 \end{gathered}}
$$

### A positive gap in the stationary values

We also have

$$
 \boxed{H[F]>6\cdot10^{-6}.}
$$

It suffices to consider $`H[F]\le10^{-4}`$. Both endpoint exponents are already fixed, so the tests in Section 1 apply with $G=F$. Set $s=e^{2L}-1+e^{2L}(1-e^{-2P})$. The [local stationarity condition](near/stationary.en.md) excludes $`s\le.007`$. If $s>.066$, the inequality $`s\le e^{2\Delta}-1`$ implies $`\Delta>.029`$. The [central verification](central/replay.txt) then gives $`H[F]>9\cdot10^{-6}`$.

In the remaining range $`.007<s\le.066`$ let $`\widetilde F=e^{L-P}F`$. Cubic homogeneity of $H$ and the lower bound $`q_0\le H[\widetilde F]/s^2`$ from the [local verification](near/results.txt) give

$$
 H[F]\ge (1-1.5s)s^2q_0.
$$

We used $`2L\le s`$ and $`e^{3(P-L)}\ge1-3L`$. In each verification interval use the right endpoint in the first factor and the larger of the left endpoint and $.007$ in the second. The [rational check](gap.py) gives $`10^6 H[F]\ge6.117111`$, proving the required bound.

Thus **the only first-order stationary point with $`H\le6\cdot10^{-6}`$ is $`F_*`$**. The constant profile has $H=1/2$. The existence of another stationary point with positive value satisfying the necessary conditions above remains open. The proofs of Sections 1 and 2 are independent of that question.

### Stability without stationarity

For any $`F\in\mathcal A_{b_*}`$ with $`H[F]\le6\cdot10^{-6}`$, the central portion of the original profile already satisfies

$$
 \int_\delta^{a_0}|\alpha_F(x)-b_*\mathbf1_{x<u_*}|\,\frac{dx}x<.007 .
$$

Indeed, the replacements in Section 1 give $`0\le H[G]\le H[F^0]\le H[F]`$. The arguments for $s>.066$ and $`.007<s\le.066`$ apply to the modified profile $G$ without stationarity. Thus $`s\le.007`$ and $`\Delta_G\le s/(2(1-s))`$. For $`x\in[\delta,R]`$ we have $x^{2b}F^0(x)^2>.561$, so $`x F^0(x)^4>.561^2\,\delta^{.0816}>.175`$. By the left endpoint replacement inequality in Section 1, restoring the original exponent at that end increases the central integral by at most $`6\cdot10^{-6}/(.01\cdot.175)`$. The right endpoint replacement leaves the central exponent unchanged. Adding the two bounds proves the claim.

## 4. Replaying the checks

[Runner](run.py) · [All central intervals](central/replay.txt) · [Central trial functions](central/trial.en.md) · [Local row checks](near/cells.en.md) · [Certificate verification record](replay.txt)

Run the following commands from the repository root using CPython 3.13, NumPy, python-flint and MSVC x64. Use IEEE 754 binary64 with rounding to nearest. Disable reassociation and contraction into fused multiply-add instructions. These checks cover the current chapter and rely on the cited earlier proofs. The two programs under `far` may produce warning C4715 for an unused earlier version of `main`.

~~~powershell
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/central/verify.cpp /Fe:central.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/far/check.cpp /Fe:far.exe
cl /std:c++17 /O2 /fp:precise /EHsc generalN/ratio_current/far/depth.cpp /Fe:depth.exe
python -B generalN/ratio_current/run.py --central .\central.exe --far .\far.exe --depth .\depth.exe --jobs 3
~~~

By default the runner reads saved quadrature sums, trial-density tables and local row tables. It checks the stored integer dual weights for the short-distance test. Add `--audit` to check a second implementation of the triangle calculation. To recompute the tables, compile the [quadrature](central/sums.cpp), [trial density](central/joint.cpp) and [local row](near/rows.cpp) programs with the same flags and pass their executable paths to `--sums`, `--joint` and `--rows`, respectively. The `--quick` smoke test checks a single central interval and skips the large short-distance checks.
