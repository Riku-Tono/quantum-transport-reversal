# Verifying residuals and derivative signs over full position intervals

**English** · [日本語](interpolation.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Theorem](README.en.md) · [Quadrature errors](bounds.en.md) · [Check](check.py) · [Output](results.txt)

Consider $`[0.01,0.626697]`$ and $`[0.705697,0.998]`$. We show $`S_{F_u}(u)<0`$ on the first and $`S_{F_u}(u)>0`$ on the second. Outside two short intervals near $`u=1/3,1/2`$ use 23 intervals with fixed quadrature partition structure. We interpolate **the trial variation and two residuals**. This requires neither analytic continuation of the true solution nor higher regularity across a breakpoint.

## 1. Trial functions on each interval

Each [integer table](basis.txt) row gives two endpoints scaled by $`3\cdot10^8`$ followed by $`8\cdot150`$ coefficients. Parametrize the interval as $`u=u_c+r t,\ -1\le t\le1`$. Each trial coefficient is a Chebyshev polynomial in $`t`$ of degree at most seven. For each degree store 150 integers scaled by $`10^{15}`$. Check for each trial function and spatial interval that absolute coefficients over 25 components and eight degrees sum to at most 128.

Use $`n=52`$ nodes per interval. Check $`t`$ differs from $`\cos((2i+1)\pi/(2n))`$ by at most $`1.3\cdot10^{-6}`$. Nodal coefficients come from the [quadrature integer table](trials.txt). For each spatial interval their total absolute discrepancy from the exact polynomial values is at most $`10^{-11}`$. For $`t=p/q`$ the recurrence for $`q^j T_j(p/q)`$ permits all-integer checks. The [quadrature error](bounds.en.md) includes this discrepancy.

## 2. Holomorphy and bounds for the trial values

Let $`(l,h)`$ be the member of $`(0,1/3),(1/3,1/2),(1/2,1)`$ containing the verification interval. Check $`r\le0.42\min(u_c-l,h-u_c)`$. In each partition cell fix real local integration coordinates, first outer then inner. Widths, positions and distances serving as power bases, and numerators and denominators of local trial coordinates are nonnegative affine functions of $`u`$. Indeed the outer nodes are $`0,u,1-u,2u,1-2u,1`$ and the inner nodes $`0,u,1-u,x,x\pm u,1`$. Points where their order changes have been excluded. Discard cells of zero width.

On and inside the ellipse $`t=(z+z^{-1})/2,\ |z|=4`$ we have $`|t|\le2.125`$. Thus each affine quantity divided by its center value is within $`0.42\cdot2.125<0.9`$ of 1. Define complex powers by the logarithm on the right half-plane. The local trial coordinate $`y`$ uses two nonnegative affine quantities $`P_0,Q_0`$ in the form $`y=P_0/(P_0+Q_0)`$. Their absolute arguments are at most $`\arcsin(0.9)`$, so

$$
 |y|+|1-y|\le1/\sqrt{1-0.9^2}<2.3 .
$$

For fractional powers of local coordinates use differences of logarithms.

Here $`x,d`$ denote real coordinates at the center. We have $`|u|,|1-u|\le1,\ |A|\ge1`$, $`|F|\le 19^{0.23}x^{-b}<2x^{-b}`$ and $`|P|\le4x^{-s}`$. By $`|T_j(t)|\le4^j`$ and the local-coordinate estimates above,

$$
 |v|,|j|\le N x^{-s},\qquad N=3.5\cdot10^8,
$$

Indeed $`128\cdot4^7\cdot2.3^6+8<N`$. Also $`|G|\le40,\ |\dot G|\le120,\ |W|\le160d^{-b},\ |\dot W|\le480d^{-b}`$ follows from the [primitives](bounds.en.md).

**Residuals.** On each outer cell multiply the local functions $`V,D`$ by the square root of its width and embed them in the direct sum of copies of $`L^2(0,1)`$. On real intervals these norms are exactly $`\epsilon,\eta`$. The inner width factor is at most 1.9 and the center row integrals of $`d^{-s}, d^{-s}y^{-s},d^{-b}y^{-s}`$ are bounded respectively by $`4,19,8`$. Thus $`|m|\le1.9\cdot4\cdot4`$ and $`|Z|,|J|,|Y|\le1.9\cdot4\cdot19N`$. Using $`|m_p|\le2`$ gives $`|V|,|D|<3\cdot10^{11}x^{-s}`$. Including the width factor and $`\int x^{-2s}\le13`$ bounds each norm by $`2\cdot10^{12}`$.

**Variation.** We have $`|U_W v|\le1.9\cdot160\cdot12 N x^{-s}`$. For $`|U_{\dot W}v|`$ apply a further factor of three. Bound the quadratic term by

$$
 1.9\cdot5N\cdot1.9\cdot160\cdot12N\cdot13<6\cdot10^{22}
$$

The row estimates for residuals give the endpoint bounds $`|v_1|,|j_1|\le10^{12}`$ and $`|T|,|\dot T|\le320(1-x)^{-b},\ |e|,|\dot e|\le1000 x^{-b}`$. Including the remaining integrals gives $`|\mathscr S|\le10^{24}`$. The same estimates provide integrable majorants, proving holomorphy after inner integration and as maps into $`L^2`$. For example, compose with arbitrary bounded linear functionals, use Morera's theorem and return to the Cauchy formula.

## 3. Interpolation at rounded nodes

First estimate the ideal interpolation operator norm. For any polynomial $`p`$ of degree at most 51, $`q(\theta)=p(\cos\theta)`$ is a trigonometric polynomial satisfying

$$
 \sup_{\theta\in\mathbb R}|q'(\theta)|\le 51e\,\|p\|_{[-1,1]}<139\|p\|_{[-1,1]}
$$

Indeed, multiply $`p((z+z^{-1})/2)`$ by $`z^{51}`$, apply the maximum principle on the disk and use $`1/z`$ outside. Thus $`|q(\theta+i s)|\le e^{51|s|}\|p\|`$, giving the Cauchy estimate at radius $`1/51`$. Use a weak inequality for the zero polynomial.

Set $`\theta_i=(2i+1)\pi/(2n)`$ and on the grid $`\theta=\pi j/8192`$ evaluate

$$
 \frac{|\cos(n\theta)|}{n}\sum_i
 \frac{\sin\theta_i}{|\cos\theta-\cos\theta_i|}
$$

from above using Arb. This sums absolute Lagrange basis values at the roots of $`T_n`$. Grid points avoid the roots and reflection halves the grid. Dividing the grid maximum by $`1-139\pi/(2\cdot8192)`$ yields a global bound below $`3.6`$. Angular displacement from ideal to rounded nodes is at most $`1.3\cdot10^{-6}/0.029`$. Hence the bound for rounded nodes is

$$
 \Lambda=\frac{3.6}{1-3.6\cdot139\cdot1.3\cdot10^{-6}/0.029}<3.8 .
$$

Indeed, ideal nodal values are bounded by the rounded nodal bound plus the angular displacement times $`139\|p\|`$. The argument extends to vector values.

With ellipse bound $`M_0`$, truncating the Chebyshev series after degree 51 costs at most $`2M_0\,4^{-52}/(1-1/4)`$. Apply the transformation in $`p((z+z^{-1})/2)`$ to the holomorphic function and sum the Laurent coefficient bounds. Thus the function norm on the real interval is at most 3.8 times the largest nodal norm plus 4.8 times the error above. Round this additive allowance up to $`10^{-15}`$ for residuals and $`10^{-6}`$ for variation.

## 4. Signs and joining intervals

Let $`\sigma=\pm1`$ be the target sign and denote the [finite-sum values](sums.txt) by $`r_1,r_2,r_3`$. On each interval approximate $`\sigma r_3`$ by a degree-six Bernstein polynomial $`p`$. Use floating-point least squares only to propose coefficients, rounding to integers at ten decimal places. Evaluate polynomial values, the coefficient lower bound $`p_-`$ and absolute differences in exact rational arithmetic. For $`\sigma\mathscr S-p`$ the polynomial $`p`$ has no truncation error. The result above and the [trial error](bounds.en.md) give

$$
 \begin{aligned}
 E&=3.8\big(\max\sqrt{r_1}+4\cdot10^{-6}\big)+10^{-15},\\
 J&=3.8\big(\max\sqrt{r_2}+4\cdot10^{-6}\big)+10^{-15},\\
 \sigma S_{F_u}(u)&\ge p_- -3.8\big(\max|\sigma r_3-p|+0.009\big)-10^{-6}-87E-14J .
 \end{aligned}
$$

Take each maximum over the 52 nodes of its interval. Check $`E,J<0.01`$. In all 23 intervals the final lower bound exceeded $`0.0146`$.

Near the remaining positions $`1/3,1/2`$ evaluate $`S_{F_u}(u)`$ directly at a total of 152 points. Set $`\psi(t)=h(e^t)`$. Then $`\psi'(t)=b S_{F_u}(u)`$ and the [known second derivative estimate](../../ratio_tide/global/README.en.md) gives $`\psi''(t)<120`$. Between adjacent points $`x<y`$,

$$
 S_{F_u}(u)\le S_{F_x}(x)+\frac{120000}{229}\frac{y-x}{x}
 \qquad(x\le u\le y).
$$

Add the error directly to the left endpoint finite sum without interpolating positions. Across all 150 intervals the right side was below $`-0.1517`$. Compare integer endpoints to verify coverage.

## 5. Verification

Use Python, NumPy and python-flint from the repository root to check the saved finite sums.

~~~powershell
python -B generalN/ratio_reef/stationary/check.py
~~~

To recompute all finite sums run the following in a Visual Studio 2022 x64 development environment. Use IEEE 754 nearest rounding without fast math or multiply-add contraction. The original local run split input into three batches with this program and concatenated the output.

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_reef/stationary/sums.cpp /Fe:reef-sums.exe
python -B generalN/ratio_reef/stationary/check.py --run .\reef-sums.exe
~~~

[Trial function candidate generation](fit.py) is exploratory. No coefficient optimality or least-squares accuracy enters the proof. Replay uses the fixed integer tables and relies on the earlier analytical lemmas, central derivative signs and terminal estimates.
