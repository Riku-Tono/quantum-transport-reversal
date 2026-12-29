# Uniform finite-size positivity under the adjacent-ratio constraint

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Row lemma proof](row.en.md) · [Integer check of the row lemma](row.py) · [Interval checks](finite.py) · [Earlier definitions and starting formula](../../general_coupling/ratio/README.en.md)

## Result

Let $`n=N-1\ge2`$ and $`f_j>0`$. If $`(j/(j+1))^b\le f_{j+1}/f_j\le1`$ holds for every $`1\le j<n`$, then in each range below,

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000}.
$$

| Cap on $`b`$ | Range of $`n`$ |
|---|---|
| 0.230 | $`2\le n\le32\,768`$ |
| 0.225 | $`2\le n\le131\,072`$ |
| 0.222 | $`2\le n\le393\,216`$ |
| 0.221 | $`2\le n\le589\,824`$ |
| 0.220 | $`2\le n\le1\,048\,576`$ |

These ranges describe proof coverage. The actual sign boundary may lie farther away. Each row covers the whole admissible class without sampling local exponents on a grid.

## 1. Common estimates

Use the notation of [§§1–4 of the earlier adjacent-ratio proof](../../general_coupling/ratio/README.en.md). Set $`h=1/n,\ t=1-b,\ s=2b,\ a_j=f_j/f_n,\ k_j=a_j^2,\ \rho=h\sum k_j`$. Then $`z_j=(jh)^b a_j`$ is nondecreasing and $`0<z_j\le1`$. The earlier reflection identity and variation estimate remain valid with $`b`$ substituted as given. Indeed, the sign change of the integrand derivative in (2) holds for $`2b<1`$, and the minimum principle uses only monotonicity of $`k`$. For the constants in (3) use

$$
 \begin{aligned}
 B&=h\sum_{q<n}(1-qh)a_q a_{n-q}=\tfrac h2\sum_{q<n} a_q a_{n-q},\\
 0\le\mu&\le M(n)=(n^s-1)/n,\qquad
 \lambda=\rho/(\rho+\mu),\\
 C&=2\,\mathrm{sd}\big(((ph)^{-s})_{p=1}^n\big)
 \le 2\sqrt{\frac1{1-4b}-\frac1{(1-2b)^2}}
 \end{aligned}
$$

We chose the factor $`2`$ because $`2^b/t^2<2`$. Sampling each cell at the same relative position minimizes every pairwise difference at the right endpoint. Thus the variance of right-endpoint samples is bounded by that of the continuous uniform distribution.

Take $`c`$ from the [row lemma](row.en.md), any $`\ell>c`$ and set $`A=1/[4(\ell-c)]`$. For $`p<q`$ put $`y=q/n,\ r=p/q,\ d=q-p`$ and

$$
 \phi_u(r)=\ell(r^{-s}-1)-2u(1-r)r^{-b},\qquad
 \Psi_u(r)=[\phi_u(r)]_+^2,\qquad
 R_q(u)=q^{-1}\sum_{p<q}\Psi_u(p/q)
$$

In the square completion of the earlier §4, $`a_d\ge a_q\ge r^b a_p`$ implies $`(k_p-k_q)/a_d\le a_p(r^{-b}-r^b)`$. Write $`a_p`$ as $`z_p(ry)^{-b}`$ and retain the factor $`z_p`$ to obtain

$$
 \begin{aligned}
 [\ell(k_p-k_q)/a_d-2dh\,a_pa_q]_+^2
 &\le y^{-s}z_p^2 \Psi_{ya_q}(r),\\
 H&\ge\lambda(B-C\mu)-
 A h\sum_{q=1}^n y^{1-s}\,\frac1q\sum_{p<q}z_p^2\Psi_{ya_q}(p/q).
 \tag{1}
 \end{aligned}
$$

## 2. $`2\le n\le384`$

Use $`b=23/100`$. For $`n<128`$ take $`(c,\ell)=(77/100,28/25)`$. The Jensen upper bound in the previous §3 satisfies $`2^{-t}/t<77/100`$, and $`1/t<2c`$ holds as well. For $`128\le n\le384`$ use the row lemma with $`(c,\ell)=(31/50,24/25)`$.

By $`B\ge(1-h)/2`$, $`z_p\le1`$ and decreasing monotonicity and convexity of $`\Psi_u`$ in $`u`$, we check the following with rational arithmetic.

$$
 \frac{(1-h)/2-CM(n)}{1+M(n)}
 -Ah\sum_q y^{1-s}\big[(1-y)R_q(0)+y R_q(1)\big]
 \gt  2287\cdot10^{-6}.
$$

This inequality itself gives positivity of the numerator, permitting $`\lambda\ge1/(1+M(n))`$. For $`C`$ use the discrete sample variance, rounding mean squares up and means down. The smallest verified lower bound occurs at $`n=127`$.

## 3. Interval estimates for $`384\le n\le1\,048\,576`$

Fix an integer interval $`n_0\le n\le n_1`$ and $`\ell=49/50`$. Put $`\alpha=1/128`$, $`D=\lceil\alpha n\rceil`$, $`z=z_D`$ and $`a_*=\alpha+1/n_0`$. For $`v\in[0,1]`$ define

$$
 G_v(y)=\max(1,v\max(y,a_*)^{-b}).
$$

Because $`z_q`$ is nondecreasing and $`a_q`$ is nonincreasing, $`a_q\ge G_z(q/n)`$ holds for both $`q\ge D`$ and $`q<D`$. Also $`z_p\le z`$ for $`p\le D`$ and $`z_p\le1`$ for $`p>D`$. Thus over the interval $`z_-\le z\le z_+`$ the inner sum in (1) is at most

$$
 z_+^2 R_q(u)+(1-z_+^2)\,\frac1q\sum_{D<p<q}\Psi_u(p/q),
 \qquad 0\le u\le y G_{z_-}(y)
 \tag{2}
$$

The multiplier $`z_+^2`$ of the loss at small $`p`$ and the bound $`G_{z_-}`$ used in the positive term $`B`$ come from the same $`z`$.

### 3.1. Integral upper bound retaining the first term

The function $`\Psi_u`$ is nonincreasing and convex in $`r`$. Indeed, where $`\phi_u>0`$, we have $`u r^b\le \ell(1-r^{2b})/[2(1-r)]\le\ell/2`$. Therefore

$$
 \phi_u''=2b\,r^{-2b-2}
 [ (1+2b)\ell-u r^b((1+b)+(1-b)r) ] >0 .
$$

Furthermore, the region $`\phi_u>0`$ is an interval starting at the left endpoint. This follows because the secant slope $`(1-r^{2b})/(1-r)`$ of the concave function $`r^{2b}`$ is nonincreasing. Since $`\phi_u=0`$ at the right endpoint of the positive interval, $`\phi_u`$ decreases there, and the square of the positive part joins zero convexly.

Set $`J_u(a)=\int_{\min(a,1)}^1\Psi_u(r)\,dr`$. Apply the midpoint rule with width $`1/q`$ starting at $`p=2`$ to get

$$
 R_q(u)\le T_u(1/q),\qquad
 T_u(x)=x\Psi_u(x)+J_u(3x/2).
$$

The function $`T_u`$ is nonincreasing. For $`x<2/3`$ the tangent inequality gives $`T_u'(x)\le-\Psi_u(x)/2+x\Psi'_u(x)/4\le0`$. For $`x>2/3`$ use $`0=\Psi_u(1)\ge\Psi_u(x)+(1-x)\Psi'_u(x)`$. Thus if $`y\le Y`$,

$$
 R_q(u)\le T_u(1/(n_1Y)),\qquad
 \frac1q\sum_{D<p<q}\Psi_u(p/q)\le J_u(\alpha/Y).
 \tag{3}
$$

The second bound follows from the left endpoint $`(D+1/2)/q\ge\alpha/Y`$ of the first midpoint cell. It also applies to empty sums.

### 3.2. Finitely many inequalities

Set $`z_-=j/k,\ z_+=(j+1)/k,\ 0\le j<k`$ and partition by $`i/m<y\le Y=(i+1)/m`$. Since $`G=G_{z_-}`$ is nonincreasing and $`yG(y)`$ nondecreasing, we can choose $`u=(i/m)G(i/m)`$. For each interval obtain the lower bound $`v_i`$ by rounding the following expression down.

$$
 \tfrac12 G(Y)G(1-i/m)
 -A Y^{1-s}
 \left[z_+^2 T_u(1/(n_1Y))+(1-z_+^2) J_u(\alpha/Y)\right].
$$

There is no $`B`$ term at $`q=n`$ corresponding to $`y=1`$, so deduct $`G(0)/(2n)`$ at the end. In the integer calculation use the same downward-rounded $`G`$ as in the table for this correction. Indeed, the last cell added the tabulated $`G(1/m)/2`$.

We have $`B\le\int_0^1(1-y)^t y^{-b}dy\le1/t`$ and $`1-\lambda\le\mu`$, and $`M(n)`$ decreases within each interval. The downward variation bounds the difference between the right-endpoint sum and the integral. Finally, for each $`j`$,

$$
 H\ge \frac1m\sum_i v_i
 -\frac{\sum_{i=0}^{m-2}[v_i-v_{i+1}]_+ + G(0)/2}{n_0}
 -\left[\frac1t+2\sqrt{\frac1{1-4b}-\frac1{(1-2b)^2}}\right]M(n_0).
 \tag{4}
$$

### 3.3. Rational upper bounds for the integral

Bound the right endpoint of the positive region of $`\Psi_u`$ from above by $`R`$. For candidate $`R=j/1024`$ verify $`R=1`$ or $`2u(1-R)R^b\ge\ell(1-R^{2b})`$. If $`R\le a`$ then $`J_u(a)=0`$. Otherwise remove the positive-part restriction and use $`\int_a^R \phi_u^2`$. Writing $`V_{k,j}(x)=x^k/[(x^b)^j(k-jb)]`$, the antiderivative is

$$
 \ell^2(V_{1,4}-2V_{1,2}+x)
 +4\ell u(-V_{1,3}+V_{2,3}+V_{1,1}-V_{2,1})
 +4u^2(V_{1,2}-2V_{2,2}+V_{3,2}).
$$

Round each coefficient up at the upper endpoint and down at the lower one, using scale $`10^9`$. Floating point supplies only candidates for floors of rational powers, always corrected by integer power comparisons. Use integer square roots. Explicit exception checks remain active even under optimization.

## 4. Reproduction and results

Run the following from the repository root using only the Python 3.10 or later standard library.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
~~~

The table gives results of checking (4) over every $`z`$ interval. The final column divided by $`10^6`$ is a strict lower bound for $`H`$.

| $`b`$ | $`n_0`$ | $`n_1`$ | $`c`$ | $`m`$ | $`k`$ | Lower bound on $`10^6 H`$ |
|---|---:|---:|---:|---:|---:|---:|
| .230 | 384 | 768 | .620 | 512 | 256 | 111810 |
| .230 | 768 | 3072 | .620 | 512 | 256 | 96165 |
| .230 | 3072 | 8192 | .620 | 512 | 256 | 99595 |
| .230 | 8192 | 16384 | .613 | 512 | 256 | 68824 |
| .230 | 16384 | 32768 | .613 | 1024 | 512 | 7308 |
| .225 | 32768 | 131072 | .610 | 1024 | 512 | 1904 |
| .222 | 131072 | 393216 | .610 | 1024 | 512 | 1054 |
| .221 | 393216 | 589824 | .610 | 1024 | 512 | 3430 |
| .220 | 589824 | 1048576 | .607 | 1280 | 640 | 1550 |

The class for smaller $`b`$ is contained in the class for larger $`b`$, allowing reuse of all preceding intervals. This proves the opening statement.
