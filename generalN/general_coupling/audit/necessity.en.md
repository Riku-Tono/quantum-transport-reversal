# Counterexamples to necessity. Two families positive at every size

**English** · [日本語](necessity.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

These independent sufficient conditions follow from [general formula (3)](README.en.md) without the earlier $`\beta_*`$.
Let $`N\ge3,\ n=N-1`$.

1. For any positive sequence satisfying $`0.99\le f(j)^2\le1.01`$ for all $`j`$, we have $`c_N[f]>n/10`$.
2. If $`f(3)=0`$ or $`-1/8`$, with $`f(j)=1`$ for the other $`j`$, then $`c_N[f]>n/20`$.

For instance, in case 1 use $`1`$ at odd indices and $`199/200`$ at even ones. This violates the upper bound $`1`$ on adjacent ratios.
Also $`f(j+1)/f(j)=199/200`$ for odd $`j`$, violating the lower bound $`(j/(j+1))^b`$ at sufficiently large odd indices for every fixed $`b>0`$.
Second differences of both the sequence and its logarithm alternate in sign. Hence neither discrete convexity nor log convexity holds. The sequence increases at some steps, ruling out complete monotonicity.
The two parity classes give distinct values of $`f(2j)/f(j)`$, ruling out regular variation too.
Case 2 gives a counterexample when we allow real couplings and drop positivity of the amplitudes.
In both cases $`f(1)=1`$. These examples do not apply if decay to zero at infinity is required.

## 1. Normalization identity

Index from the entrance as in the [general formula](README.en.md) and
put $`\rho=R/n,\ k_i=b_i^2,\ l_1=f(n)^2,\ l_i=f(i-1)^2\ (i>1)`$.
With $`\mathcal L=L/n`$ solve the mean-zero equations
$`\mathcal L x=\mathbf1-k/\rho,\ \mathcal L z=l/\rho-\mathbf1`$.
Then up to constants $`nv=x,\ n^2 u=x+z+(n/\rho)e_1`$. This follows
from $`\mathcal L(ne_1/\rho)=ne_1-l/\rho`$.

Set $`W'_{ij}=W_{ij}/n^2,\ E_{ij}=(j-i)T_{ij}b_i b_j/n`$. Then
applying $`\Delta g=g_i-g_j`$ to each pair yields

$$
\begin{aligned}
 \frac{c_N[f]}{2n}
 &=\frac1{n^2}\sum_{i<j}W'_{ij}\Delta x(\Delta x+\Delta z)
   +\frac1{n\rho}\sum_{j>1}W'_{1j}(x_1-x_j)\\
 &\quad+\frac1{n^2\rho}\sum_{i<j}E_{ij}(2\Delta x+\Delta z)
       +\frac1{n\rho^2}\sum_{j>1}E_{1j}. \tag{A}
\end{aligned}
$$

For $`\max|f|\le M^{1/2}`$ we have $`|W'|\le M^{3/2}`$.
Indeed, set $`d=j-i`$, cancel overlapping terms in the distance sum $`G_d(n-j)-G_d(i-1)`$ and
use $`\sum_{m=1}^k(2m+d)=k(k+1+d)\le n^2`$.
We also always have $`|E|\le M^{3/2}`$.

## 2. Arbitrary small oscillations

Set $`m=0.99,\ M=1.01,\ \epsilon=0.01`$. Denote projection onto the mean by $`\Pi`$. Then
$`\mathcal L+m\Pi`$ is the sum of $`mI`$ and the Laplacian with nonnegative weights $`(T_{ij}^2-m)/n`$.
The maximum and minimum components bound the infinity norm of the inverse by $`1/m`$. Hence

$$
 \|x\|_\infty,\|z\|_\infty\le H=2\epsilon/m^2.
$$

In (A), $`E_{1j}\ge m^{3/2}(j-1)/n`$ bounds the final term below by $`m^2/(4M^2)`$.
Bounding the first three terms in magnitude by $`|\Delta x|,|\Delta z|\le2H`$ and using $`M^{3/2}\le M^2`$ gives

$$
 \frac{c_N[f]}{2n}\ge
 \frac{m^2}{4M^2}-M^2\left(8H^2+\frac{4H}m+\frac{3H}m\right)>\frac1{20}.
$$

The first upper bound uses the relaxed estimate $`|W'|\le 2M^2`$. This proves claim 1.

## 3. Removing or reversing the sign of the coupling only at distance 3

Let $`n\ge40`$. Set $`\gamma=1-f(3)^2\in[0,1]`$, so $`\rho=1-\gamma/n`$.
Let $`D`$ denote the unweighted Laplacian retaining only interior edges of length 3.
For $`\mathcal L=I-\Pi-\gamma D/n`$ the absolute row and column sums of $`D`$ are at most $`4`$.
Hence for $`p=1,2,\infty`$ we have $`\|(I-\gamma D/n)^{-1}\|_{p\to p}\le V=n/(n-4)`$.
The right-hand sides for $`x,z`$ are respectively
$`\gamma(e_{n-2}-\mathbf1/n)/\rho,\ -\gamma(e_4-\mathbf1/n)/\rho`$.
In the ordinary sum norm,

$$
 \|x\|_1,\|z\|_1\le2V,\quad
 \|x\|_2,\|z\|_2\le V\sqrt{n/(n-1)},\quad
 \|x\|_\infty\le V,\quad |x_1|\le\frac1{n-1}+\frac{4V}n .
$$

The last estimate uses the first component of the right-hand side and the bound on $`\gamma(Dx)_1/n`$.
Apply $`\sum_{i<j}(\Delta x)^2=n\|x\|_2^2`$ and Cauchy–Schwarz to the first term of (A),
$`|x_1|+\|x\|_1/n`$ to the second and $`\sum_{i<j}|\Delta x|\le n\|x\|_1`$ to the third. Their absolute values sum to at most

$$
 \frac{2V^2}{n-1}+\frac{n}{n-1}\left(\frac1{n-1}+\frac{6V}n\right)
 +\frac{6V}{n-1}
$$

For the last term,
$`\sum_{d=1}^{n-1}d f(d) f(n-d)/(n^2\rho^2)`$, and at $`d=3,n-3`$ the loss in the numerator is at most $`9n/8`$.
Thus the final term is at least $`1/2-13/(8n)`$.
This lower bound increases and the upper bound on the loss decreases. At $`n=40`$ the difference is $`366449/13141440>1/40`$.

For $`2\le n\le39`$, [check_necessity.py](check_necessity.py) evaluates the finite sum directly in rational arithmetic.
The [76 recorded checks](defects.csv) give minimum $`c_N/(2n)`$ equal to $`664/5547>1/40`$. This proves claim 2.
