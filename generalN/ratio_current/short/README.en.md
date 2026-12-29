# A two-point test at short distances for the candidate critical exponent

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md)

[Integer certificate checker](verify.py) · [Independent coverage check](check.py) · [Reference constants for rows](rowref.py) · [Triangle check](triangle.py)

Set $`b=b_*,\ \delta=1/1024,\ T=1/4,\ Y=17/32`$. Consider all profiles with $F(1)=1$ and $`1\le F(x)/F(y)\le(y/x)^b`$ for $`0<x\le y\le1`$. Write $Z(x)=x^{2b}F(x)^2$. We require no bound on the amplitude ratio, stationarity or pure power law near the origin.

$$
 \boxed{\quad H[F]\le 10^{-4}\quad\Longrightarrow\quad
 Z(\delta)>.561,\qquad
 Z(\delta)\le .66\ \Longrightarrow\ Z(T)-Z(\delta)<.114 .\quad}
$$

Both conclusions assume $`H[F]\le10^{-4}`$. The bound on the increase applies only when $`Z(\delta)\le.66`$. For $`Z(\delta)>.66`$ we make no claim about the increase.

## 1. Checking a slightly larger admissible set

Take $`\beta=203/884=0.229638009\ldots>b_*`$ and use $`s=2\beta,\ a=1-s,\ q=1-\beta,\ Z'(x)=x^sF(x)^2`$ in the calculations below. The prime denotes the value at the new exponent. By inclusion of admissible sets, $Z'$ is also nondecreasing for the same profile. We prove $H[F]>10^{-4}$ in both regions below.

$$
 \begin{array}{ll}
 \mathrm{I}& Z'(\delta)\le .561,\\
 \mathrm{II}&.561\le Z'(\delta)\le .66,\qquad Z'(T)-Z'(\delta)\ge .114 .
 \end{array}
$$

This proves the opening claim. Indeed, $`Z'(\delta)\le Z(\delta)`$. With $`x=4^{-2(\beta-b_*)}`$ we have $Z'(T)=xZ(T)$ and $`Z'(\delta)=x^5 Z(\delta)`$. The [enclosure of the critical candidate](../../ratio_tide/upper/README.en.md) gives $`2(\beta-b_*)<10^{-5}`$, so $x>.99$. After excluding region I we have

$$
 Z'(T)-Z'(\delta)-Z(T)+Z(\delta)
 =(1-x)\{(1+x+\cdots+x^4)Z(\delta)-Z(T)\}\ge0
$$

The last inequality uses $`5\cdot.99^4\cdot.561>1`$ and $`Z(T)\le1`$.

## 2. Recomputing the rows and triangles

For $`N_0,D_0`$ in the [proof for tail integrals](../../ratio_tide/positive/rows.en.md), we evaluate the weighted sum of squares in §5 of that proof at exponent $`\beta`$. We check upper bounds $u$ at position $Y$ in increments of one thousandth, with $`1000u=749,\ldots,1000`$. We use $K=8192$, $`p_0=950,1000,1025`$ and $`3/(2q)=2652/(2\cdot681)`$. The resulting [43 pairs of upper endpoints and coefficients](rowref.txt) guarantee $`N_0(z)\le c_{\rm ref}D_0(z)`$. The range of $`c_{\rm ref}`$ is $[.559,.601]$.

For the three-factor secant comparison in Sections 1–4 of that proof we allow lower bounds $`\ell\le Z'(\delta)`$ starting at $.50$. The [coefficient table](coefficients.csv) has 272 pairs satisfying

$$
 1000u=750,760,\ldots,1000,\quad
 1000\ell=500,525,\ldots,850,\quad
 100\le1000(u-\ell)\le400
$$

Even for the newly added pairs with smaller upper endpoints, $`Y^s\le u`$ and the lower bound on the secant ratio lies in $(0,1]$. We can bound $`\Psi`$ above by $`.091(u-\ell)<.04`$. Each row passes the check $`C-(\theta+.091)(u-\ell)\ge.52`$. The extension to $`z\le\delta`$ uses $`F(\delta)^2\ge .5\delta^{-s}>9`$. For $`z\ge3/4`$ we use $(1/4)^q/[q(1+q)]<.26$. For the remaining starting points we use the same partition and signed forward sums as in the earlier proof.

The [replay](triangle.txt) fixes the coefficients and recomputes the [margins at both endpoints](suffix.npz) on 4,096 cells. A [separate implementation](check_triangle.py) checks the powers at all endpoints, direct sums of integrals for 1,044 rows and 35,496 pairs of slopes. A recurrence using Python integers also checks 843,744 suffixes and 1,687,488 saved values, including both ends of every interval for all 272 pairs. Since $4096^s<46$ and $`1000(u-\ell)\le400`$, the integer ranges in §6 of the earlier proof apply to the main computation.

## 3. A four-point dual inequality

We use the proof in Sections 1–6 of the [four-point continuum cuts](../../ratio_swell/lower/README.en.md). The domains are closed intervals for the values of $Z'$ at $`(\delta,Y,T,D)`$. The main check directly uses the modules `inner`, `margin`, `extra`, `bonus`, `cutx`, `boostx`, `tangent` and `shift` from that chapter. All preparation stages use the new rational exponent. The tables in Section 2 supply the reference constants and row coefficients.

Assume $`H\le 10^{-4}`$ in each region. Write $`\int Vk`$ and $`B_0`$ for the linear and constant terms obtained from the lower bounds on the cuts and the nonnegative integer weights. With $`k=F^2,\ \rho=\int k`$, we can use a lower bound on $`B_0+\int Vk-10^{-4}`$ for $`D_1`$ in §5 of the earlier chapter. With $`c_*\le c`$ bounding the row coefficient, substitute $`\operatorname{Var}(k)/\rho\ge\max(0,D_1)/c`$. Convexity of the final cost and monotonicity of $Z'$ then reduce the calculation to integration with one switch. We impose no amplitude cap and integrate the cost for $x<2^{-20}$ using antiderivatives of powers.

**Changes to the exponent and first cell.** We use Sections 1–4 of the [first-cell estimate](../../ratio_swell/lower/first.en.md). The [present calculation](refine.py) branches on $Z'(2^{-20})$ starting at $`\ell_1\ge.50`$. The required [short-distance sign estimate](../../ratio_peak/positive/short.en.md) in §3 already holds for $`\ell_1\ge.30`$. Indeed,

$$
 .5\sqrt{.3}\,\delta^{-\beta}>1.3>\frac{2}{2-s},\qquad
 .227\cdot.5\sqrt{.3}\cdot16>.75 .
$$

Thus we can discard the quadratic term at distances shorter than the chosen distance. The [window check](check.py) handles the bands extending beyond $`\delta`$ and the tests on the left and right.

For the shortest distance band we change the tangent parameter to $`K_c=3400`$. For $`0\le Y_j\le600`$ we have $`2Y_j(3400-Y_j)/3400<1000`$, so the same integer range suffices. The other tangent parameter remains 95. Convexity uses $1/(2-s)<.65$. The midpoint estimate uses $`\beta/[2(2-\beta)]<27/400`$ and $`2(1-\beta)/(2-\beta)>.86`$. On the distance bands $`k\le600`$ and the linear coefficient is at most 270. We check these constants, upper bounds on the main accumulations and the full coordinate ranges of the cuts using integers or fractions.

**Coverage.** The stored weights for [region I](parts/witness_00.csv.gz) and [region II](gap/witness_00.csv.gz) start at part 0. The same 21 intervals as in §6 of the earlier chapter cover $1000 Z'(Y)$. In region II we restrict $`1000 Z'(\delta)`$ to $[561,660]$ and raise the lower endpoint for $1000 Z'(T)$ to at least the lower endpoint for $`1000Z'(\delta)`$ plus 114. Conversely, we lower the upper endpoint for $`1000 Z'(\delta)`$ to at most the upper endpoint for $1000 Z'(T)$ minus 114. This retains every point satisfying the condition. Section 6 also specifies the fourth position, axes of subdivision, shared endpoints of closed intervals and scale of the dual weights.

The table summarizes the results with the stored weights and the [separate coverage check](check.txt). The fourth-point column counts leaves where the subdivision actually used that point.

|Region|Leaves|Empty leaves|Fourth point|Smallest floor of $10^8$ times the conditional lower bound|
|---|---:|---:|---:|---:|
|[I](verify.txt)|640|28|83|11240|
|[II](gap.txt)|1014|1|805|11249|

In the empty leaves the upper and lower amplitude bounds were incompatible. On every other leaf the lower bound exceeded $10^{-4}$, contradicting the assumption.

## 4. Reproduction

Run these commands from the repository root with Python and NumPy. Weight generation uses floating-point linear systems to select candidates. The checks below verify each cut inequality with the stored integers. Comparisons of integer powers certify the proposed bounds for noninteger powers and square roots.

~~~powershell
python -B generalN/ratio_current/short/rowref.py
python -B generalN/ratio_current/short/triangle.py
python -B generalN/ratio_current/short/check_triangle.py
python -B generalN/ratio_current/short/verify.py
python -B generalN/ratio_current/short/verify.py --gap
python -B generalN/ratio_current/short/check.py
~~~

To regenerate weights add `--generate` to both `verify.py` commands. To generate the triangle tables from scratch run `triangle.py --generate` followed by `triangle.py --record`.
