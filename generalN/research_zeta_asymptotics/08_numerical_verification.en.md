# 08. Independent computation of finite sums and zeta corrections

**English** · [日本語](08_numerical_verification.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

## 1. Quantities compared

Let $`n=N-1`$ and $`C_n=c_N/n^{1+\beta}`$.
We compared $`C_n`$ obtained by directly solving the finite system with the continuum coefficient $`K`$ and the following three terms computed in a separate implementation.

$$
\begin{aligned}
 p_1&=1-4\beta,& A_1&=-\frac{2(1-2\beta)^4\mathrm B(2-\beta,1-\beta)}{1-\beta}\zeta(4\beta),\\
 p_2&=1-3\beta,& A_2&=\frac{2(1-2\beta)^3}{1-\beta}\zeta(3\beta),\\
 p_3&=1-2\beta,& A_3&=-\frac{2\zeta(2\beta)}{A^3}
 [B+\mathcal T(z)+\mathcal E(2z-\mathcal Rz)+2(w_0h_0-W_0z)],\\
 e_0&=C_n-K,& e_j&=e_{j-1}-A_j n^{-p_j},\qquad j=1,2,3.
\end{aligned}
$$

Here we set $`s=2\beta,\ A=1/(1-s),\ t=1-\beta,\ B=\mathrm B(t+1,t),\ w_0=B/t`$.
For $`z,\mathcal R,\mathcal T,\mathcal E`$ we use coordinates measured from the exit as in [§2 of the earlier report](../beta_positivity/proof.md).
$`h_0=(\int_0^1 y^{-s}z(y)\,dy-A)/A`$,
We have $`W_0z=\int_0^1 y^{-\beta}(1-y)^t z(y)\,dy/t`$.

The [numerical tables](results/comparison.csv) give the sign and absolute value of each error, its real-ball enclosure and the effective exponent for neighboring sizes $`m<n`$,
defined by $`q_j=\log|e_j(m)/e_j(n)|/\log(n/m)`$.
We used a sequence doubling $`n`$ at seven values of $`\beta`$. At the midpoint of the root bracket we added a sequence doubling $`N`$. Both sequences use the actual $`n/m`$ in the exponent denominator.
No coefficient was fitted to finite-lattice data. We also recorded $`n^{1-2\beta}e_2`$ to show how the third correction appears.

## 2. Near criticality

The exact decimal rational $`\widehat\beta=0.22980327732852945`$ is the midpoint of the certified interval.
The enclosure of $`K`$ there is $`[-3.122,-2.878]\cdot10^{-15}`$, which excludes zero.
The calculation distinguishes this value from the true $`\beta_*`$.

|$`n`$|$`C_n`$|$`e_1`$|$`e_2`$|$`e_3`$|$`n^{1-2\widehat\beta}e_2`$|
|---:|---:|---:|---:|---:|---:|
|16|1.15228943|−0.54029150|−0.07859685|−0.51433091|−0.35164|
|32|1.19519164|−0.40521435|−0.03294448|−0.33254797|−0.21437|
|64|1.20416988|−0.30908084|−0.00891524|−0.21491761|−0.08437|
|128|1.19162092|−0.23922086|+0.00280623|−0.13883758|+0.03862|
|256|1.16550238|−0.18741830|+0.00773101|−0.08966092|+0.15475|
|512|1.13096617|−0.14827685|+0.00907435|−0.05789072|+0.26417|
|1024|1.09137382|−0.11820391|+0.00867023|−0.03737384|+0.36709|
|2048|1.04893764|−0.09476864|+0.00753149|−0.02412765|+0.46377|

![Finite sums and absolute errors at each order on logarithmic axes](figures/errors.en.svg)

At $`n=2048`$ the absolute error after one correction is about 12.6 times that after two corrections.
However, $`e_2`$ changes sign between $`n=64`$ and $`128`$, after which its absolute value initially increases.
At $`n=2047`$ the value is also close to $`e_2=0.00753240\ldots`$. This range does not settle whether there is a parity effect.
The third correction is $`A_3=1.94948569002\ldots`$, but at $`n=2048`$ the value of $`n^{p_3}e_2`$ is still about $`0.46`$.
Subtracting the third term here actually increases the absolute error. The quantity $`n^{2-6\widehat\beta}e_3`$ equals $`-2.88`$ at $`n=16`$ and $`-2.75`$ at $`n=2048`$.
This suggests competition with a slowly decaying next term near $`2-6\widehat\beta=0.62118\ldots`$, but the table determines neither its coefficient nor any logarithmic factor.

The signs of $`K(0.2298)\approx2.7658111\cdot10^{-4}`$ and $`K(0.2298033)\approx-1.9136174\cdot10^{-6}`$ differ.
Yet at $`n=2048`$ both values of $`C_n`$ are positive, around $`1.05`$.
In computing $`K`$ at the midpoint, individual integral contributions of order 1 cancel to leave a sum of order $`10^{-15}`$.
We propagated errors using [real balls for the coefficients](results/coefficients.csv) to avoid judging signs from rounded output.
Ordinary decimals in the tables are rounded for readability. The intervals used for decisions are in the real-ball columns of each CSV.

## 3. Observed convergence rates

We compare the last two points $`n=1024,2048`$.
Compare $`q_0,q_1,q_2`$ with $`p_1,p_2,p_3`$, respectively. The observed exponent after subtracting the third term is $`q_3`$.

|$`\beta`$|$`p_1`$|$`q_0`$|$`p_2`$|$`q_1`$|$`p_3`$|$`q_2`$|$`q_3`$|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.1|0.60|0.51340|0.70|0.72803|0.80|0.83151|0.89959|
|0.2|0.20|0.13387|0.40|0.42051|0.60|1.42433|0.76276|
|0.22|0.12|0.08375|0.34|0.35288|0.56|0.01353|0.68500|
|$`\widehat\beta`$|0.08079|0.05722|0.31059|0.31880|0.54039|0.20314|0.63134|
|0.23|0.08|0.05667|0.31|0.31811|0.54|0.20497|0.63017|

At $`\beta=0.1,\ n=2048`$ we obtain
$`|e_0|\approx0.000298,\ |e_1|\approx0.00623,\ |e_2|\approx0.00128,\ |e_3|\approx0.000396`$.
For this pair, adding corrections falls short of the accuracy of the leading term alone. We have $`e_0<0`$ at $`n=1024`$ and $`e_0>0`$ at $`2048`$, with cancellation between orders.
The asymptotic expansion cannot guarantee successive improvements at finite sizes.

**Assessment.** Under the assumptions below, real balls enclose each finite-lattice value and the differences after subtracting corrections. The convergence trends inferred from these points are numerical observations.
Justification of the asymptotic expansion, uniqueness of the zero and positivity for all chains require analytical arguments.

## 4. Independent implementations and accuracy guarantees

### Finite sums

[direct.py](src/direct.py) counts $`i=1,\ldots,n`$ from the entrance without invoking the earlier lattice solver.
Set $`t_j=(n/j)^\beta,\ k_j=t_j^2,\ \rho=\sum_{j=1}^n k_j/n`$.
Let $`\mathcal L`$ be the Laplacian with edge weights $`k_{|i-j|}/n`$ and put $`a_i=k_{N-i}/\rho`$. Then
solve $`\mathcal L U=ne_1-a,\ \mathcal L V=\mathbf1-a`$.
The relation to the original unnormalized solution is $`U=n^{2-2\beta}u,\ V=n^{1-2\beta}v`$.
With $`d=j-i`$ and $`G_d(M)=\sum_{m=1}^M(2m+d)t_m t_{m+d}`$, set

$$
 C_n=\frac2{n^2}\sum_{i<j}\left[
 \frac{t_d}{n^2}\{G_d(n-j)-G_d(i-1)\}\Delta_{ij} U\,\Delta_{ij} V
 +\frac{d\,t_d t_{N-i}t_{N-j}}{n\rho}(\Delta_{ij}U+\Delta_{ij}V)
 \right].
$$

where $`\Delta_{ij}g=g_i-g_j`$. For each $`d`$ form partial sums of $`G_d`$ and compute every pair without coarse graining.
The iterative solver uses real-ball polynomial products for Toeplitz matrix products and periodically retains only midpoints to construct a candidate.
For verification, fix the candidate and recompute the residual $`b-\mathcal L z`$ using real balls.
On the mean-zero subspace $`\mathcal L\ge I`$ follows from $`k_j\ge1`$.
Thus $`\|b-\mathcal L z\|_2`$ bounds the distance between the centered candidate and the mean-zero solution.
Adding this radius to every component encloses all terms formed from solution differences.
Component differences are unchanged if we omit the actual subtraction of the candidate mean.

[direct.csv](results/direct.csv) contains 64 cases computed at 55 digits, 30 of which were recomputed at 90 digits.
In every case the radii of the balls for $`C_n`$ during computation were below $`10^{-34},10^{-69}`$, respectively. Every recomputed ball overlapped the original.
Rounding for CSV output widens the recorded radii slightly.
An [independent test](tests/test_numerics.py) also solved the unnormalized dense system directly with mpmath at 100 digits and evaluated the interior triple sum without distance-based partial sums.
In 16 cases the maximum difference from the ball midpoint was below $`4.52\cdot10^{-43}`$. This is a multiprecision cross-check.
We also checked the exact value at $`\beta=0`$ and the rationals at $`\beta=1,N=14`$.

### Continuum coefficient and corrections

[expansion.py](src/expansion.py) uses no finite-lattice data. For $`K`$ it reuses the [earlier residual certificate](../beta_positivity/root/certify.py).
This dependency is shared with the earlier proof and independent of the lattice solution.
The trial functions used level 4, normally with 110 digits and with 180 digits at two points shifted to avoid resonance.
At $`\beta=0.1,0.2`$ the upward shift is $`10^{-20}`$.
The [earlier holomorphy result and complex-disk bound](../beta_positivity/root/README.en.md) apply on disks of radius $`0.01`$ centered at any point of this displacement interval.
Thus we add a radius of $`1.2\cdot10^{-15}`$ using the Cauchy estimate $`|K'|\le1200/0.01`$.
We compute the first two corrections involving zeta and beta functions and the prefactor of the third correction at the original exact rational $`\beta`$.
Arb evaluates $`\zeta(4\beta)`$, $`\zeta(3\beta)`$ and $`\zeta(2\beta)`$ by analytic continuation without summing divergent series.
For the comparison table [compare.py](src/compare.py) uses unrounded coefficient balls and the finite-sum balls saved in the CSV.
Tests compared generalized harmonic numbers against zeta differences in 12 cases. At $`s=1`$ the difference was evaluated with the digamma function.

## 5. The third correction coefficient vanishes exactly once

**Computer-assisted proof.** The function $`A_3`$ defined in §1 has exactly one zero on $`0<\beta\le0.23`$, and it is simple. Denoting the zero by $`\beta_3`$, we have

$$
 0.1756465071294765<\beta_3<0.1756465071294767 .
$$

To the left of $`\beta_3`$ we have $`A_3<0`$ and to the right $`A_3>0`$.
At the true zero of the continuum coefficient we also have

$$
 1.9494856899<A_3(\beta_*)<1.9494856902 .
$$

This result concerns the function $`A_3`$. The appearance of $`A_3`$ in the expansion depends on the lattice error analysis. The finite-size comparison plays no part in that proof.

### Error at real points

Set $`S=B+\mathcal T(z)+\mathcal E(2z-\mathcal Rz)+2(w_0h_0-W_0z)`$.
For $`0<2\beta<1`$, $`-\zeta(2\beta)>0`$ follows by summing differences between integrals and right-endpoint sums. Thus $`S`$ and $`A_3`$ have the same sign.
In the notation of [§§1–2 of the earlier residual certificate](../beta_positivity/root/README.en.md),
$`\varphi=-z/A`$, $`F_1=\mathcal T(z)/A,\ F_3=\mathcal E(2z-\mathcal R z)/A`$.
Adding a constant to the trial function leaves $`S`$ unchanged. Indeed, adding $`c`$ to $`z`$ increases $`h_0`$ by $`c`$ and $`W_0z`$ by $`w_0c`$.
We may therefore take the trial function to have mean zero. Write $`\epsilon`$ for an upper bound on the $`L^2`$ norm of the residual. The $`L^2`$ solution error is at most $`\epsilon`$ for $`\varphi`$ and $`A\epsilon`$ for $`z`$.

Set $`d=\sqrt{1-2s},\ H=\sqrt A/t`$ and write $`D(1)`$ for the trial function residual at the endpoint $`1`$.
The earlier error bounds for $`F_1,F_3`$ are respectively

$$
 d_1=(|D(1)|+\epsilon/d)w_0/A+H\epsilon,\qquad d_3=3H\epsilon.
$$

Since $`\|y^{-s}\|_2=1/d`$, the error in $`h_0`$ is at most $`\epsilon/d`$. Since $`\|W(0,\cdot)\|_2\le H`$, the error in $`W_0z`$ is at most $`AH\epsilon`$. Thus the total error is bounded by

$$
 A(d_1+d_3)+2\epsilon(w_0/d+AH)
$$

The computation is performed by [third_bracket in expansion.py](src/expansion.py). For $`h_0,W_0z,F_1`$ use beta integrals for each trial basis term $`x^p(1-x)^q`$. Evaluate $`F_3`$ and the residual by convergent series with remainder bounds.

### Complex disks and interpolation

As in the [earlier complex-disk estimate, §3](../beta_positivity/root/README.en.md), map the real interval via $`\beta=c+hu,\ |u|\le1`$.
Setting $`h\le0.015,\ c-4h\ge-0.045,\ c+4h\le0.245`$, we have on the disk $`|u|\le4`$
$`\|\varphi\|_2<7,\ |F_1|\le128,\ |F_3|\le42`$, $`|A|<2`$.
In addition, $`|B|\le1/0.755<2,\ |w_0|\le1/0.755^2<2`$ and
$`|h_0|\le1+7/\sqrt{0.02}<51`$, $`|W_0z|\le14/(0.755\sqrt{0.51})<28`$.
Hence $`|S|<2+2(128+42)+2(2\cdot51+28)<1000`$.
All integrals are holomorphic in this region. In particular, $`\Re s\le0.49<1/2`$ gives the $`L^2`$ bound for the integration weight of $`h_0`$ including its derivatives.

On each interval [third_unique.py](src/third_unique.py) takes $`u_j=(2j+1-10)/10,\ 0\le j<10`$ as nodes and interpolates with $`\omega(u)=\prod_j(u-u_j)`$.
At $`|w|=4`$ the integrand of the Cauchy interpolation error formula is
$`S(c+hw)\omega(u)/[(w-u)\omega(w)]`$.
Since $`|w-u|\ge3,\ |\omega(w)|\ge3^{10}`$ on the real interval,
with $`C=4000/3^{11}`$ the error is at most $`C|\omega(u)|`$,
and the error in the $`u`$ derivative is at most $`C(|\omega'(u)|+|\omega(u)|/3)`$.
Add the errors at the nodes multiplied by the absolute value of the corresponding basis polynomial or its derivative. Finally divide the derivative by $`h`$.
We used ball arithmetic on 256 closed subintervals covering each interval.
The [record for 11 intervals](results/third_unique.csv) gives
$`S<0`$ on $`[0,0.14]`$ and $`S'>1.87`$ on $`[0.14,0.23]`$.

[third_zero.py](src/third_zero.py) uses the secant method only to propose candidates, then independently computes the sign of $`A_3`$ at [both rational endpoints](results/third_zero.csv).
This establishes existence and uniqueness of the simple root.
On the previously certified interval for $`\beta_*`$, the distance from the midpoint is at most $`5\cdot10^{-17}`$.
Using $`|S'|\le10^5`$ from the disk of radius $`0.01`$, we enlarged the midpoint ball by $`5\cdot10^{-12}`$ and evaluated the prefactor over the entire interval.
[This enclosure](results/third_critical.csv) bounds $`A_3`$ at the true zero.
For the shift of $`\beta=0.1,0.2`$ in §4 the same estimate adds a radius of $`10^{-15}`$ to the ball for $`S`$.

## 6. Independent computation on both sides of the pole

An [additional direct computation](src/pole_lattice.py) solves the lattice at each point $`b=0.24,0.25,0.26`$ and combines the result with the harmonic sum of [04 §5](04_critical_sign.en.md).
These 12 cases are stored in a [separate CSV](results/pole_lattice.csv) apart from the 64 above. The columns for $`b=1/4`$ alone give the following table.

|$`n`$|$`C_n`$|$`C_n+D(1/4)H_n^{(1)}`$|$`C_n+D(1/4)\log n`$|
|---:|---:|---:|---:|
|32|1.187083|1.760152|1.676453|
|128|1.158397|1.925569|1.843514|
|512|1.058243|2.020750|1.939108|
|2048|0.922786|2.080937|1.999399|
|Proved limit|$`-\infty`$|$`2.225918\pm10^{-6}`$|$`2.144414\pm10^{-6}`$|

The finite sum stays positive throughout this range. Even the logarithmic leading term plus the constant term leaves a gap of about $`0.145`$ at $`n=2048`$.
The negative sign in the limit follows from analysis independently of any extrapolation of this table.

## 7. Reproduction

We used Python 3.13, python-flint 0.9.0 and mpmath 1.3.0.
Run the following commands in order from the repository root.

~~~sh
python -B generalN/research_zeta_asymptotics/src/pole.py
python -B generalN/research_zeta_asymptotics/src/pole_lattice.py
python -B generalN/research_zeta_asymptotics/src/sample.py
python -B generalN/research_zeta_asymptotics/src/compare.py
python -B generalN/research_zeta_asymptotics/src/third_zero.py
python -B generalN/research_zeta_asymptotics/src/third_unique.py
python -B generalN/research_zeta_asymptotics/tests/test_numerics.py
~~~

To regenerate only the coefficients and figure from saved direct computations, run compare.py.
Checks include residual bounds and overlaps of real balls in addition to the number of matching floating-point digits.
