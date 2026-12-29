# Finite-size positivity at $`b=0.230`$ for $`n\le 2^{24}`$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Set $`n=N-1`$. Assume $`0\le b\le 23/100`$ and $`2\le n\le 2^{24}`$. For each $`1\le j<n`$ require
$`(j/(j+1))^b\le f_{j+1}/f_j\le1`$ on an otherwise arbitrary positive sequence. Set $`a_j=f_j/f_n`$, $`k_j=a_j^2`$ and $`\rho=n^{-1}\sum k_j`$. Then

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},\qquad
 c_N[f]>\frac{(1-2b)^2}{500}\frac n{f_n}.
$$

The second claim follows from $`\rho\le\int_0^1 x^{-2b}\,dx`$. Thus any negative counterexample at $`b\le0.230`$ must satisfy $`N\ge16\,777\,218`$. This theorem alone leaves positivity at $`b=0.230`$ over **all sizes** open.

By nesting of the classes it suffices to take the largest exponent $`b=23/100`$. For $`n\le2^{15}`$ the [existing finite-size proof](../../ratio_threshold/finite/README.en.md) already covers this exponent. The two new ranges are as follows.

| Certificate | $`n_0\le n\le n_1`$ | Boxes | Empty | Minimum conditional lower bound rounded down |
|---|---:|---:|---:|---:|
| [A](witness230a.csv) | $`2^{15}`$ to $`2^{20}`$ | 100 | 3 | 0.001542 |
| [B](witness230b.csv) | $`2^{20}`$ to $`2^{24}`$ | 342 | 4 | 0.001026 |

The final column gives a lower bound under the assumption $`H\le 0.001`$. Every nonempty box contradicts that assumption, proving $`H>0.001`$.

## 1. Two improvements for finite lattices

Use the same cut sums and variance as in the [previous large-size proof](../../ratio_next/large/README.en.md). Here $`h=1/n`$ has a positive lower bound $`d=1/n_1`$. Set $`s=2b=23/50,\ \alpha=1-s=27/50,\ r=1-2s=2/25,\ t=1-b`$.

First, the cuts have $`x=ih`$ with $`1\le i<n`$, so $`x\ge d`$. Thus the loss in the [cut-sum lemma (2b)](../../ratio_threshold/alternative/README.en.md) satisfies

$$
 \frac{A_i}x\le\frac{I_1(x)}x=\frac{s^2}{\alpha r}(1-x^r)
 \le\frac{s^2}{\alpha r}(1-d^r).
 \tag{1}
$$

Given the bound $`Z(Y)\le u`$, replace $`I_1`$ by $`u I_1+(1-u)(I_1-I_Y)`$. Here $`Z(x)=x^s a(x)^2`$, and we interpolate $`a`$ linearly in log–log coordinates, extending it constantly to the left of the first lattice point. The lemma for $`A_i`$ requires $`0<s<1/2`$ and $`h^s\le Z(h)\le u`$, which both hold. For $`x\le Y`$ the function $`(I_1-I_Y)/x`$ is constant, so on the first coarse cell we can bound $`I_1(x)/x`$ by the right side of (1). The loss at the initial node $`0`$ is zero. There are no cuts in $`0<x<d`$, so (1) also applies to linear interpolation on the first cell. On later cells use the previous bound on the ratio at each left endpoint.

Second, set $`X=h\lceil x/h\rceil`$ and $`k_h(x)=a(X)^2`$. Take $`\eta=2^{-20}`$ and $`Y_1=1/1024`$ and assume $`Z(Y_1)\le u_1`$. On $`0<x\le\eta`$ we have $`X\le Y_1`$ and $`X\ge\max(x,d)`$, so

$$
 k_h(x)\le u_1\max(x,d)^{-s}.
$$

Both ranges satisfy $`d\le\eta`$. Consequently

$$
 \int_0^\eta k_h^2\,dx
 \le u_1^2\left(d^r+\frac{\eta^r-d^r}{r}\right)
 =u_1^2 T,\qquad
 T=\frac{\eta^r-(1-r)d^r}{r}.
 \tag{2}
$$

Compared with the estimate without the upper limit $`n_1`$, the right side decreases by $`u_1^2 (1-r)d^r/r`$. Since $`r=0.08`$ is small, the reduction remains substantial even on a fine mesh.

## 2. Connecting to the existing cut inequality

Use [reflection and cut sums](../../ratio_threshold/large/README.en.md), §1, and the entry of the [row lemma](../../ratio_threshold/finite/row.en.md) for $`b=0.230,\ n\ge8192`$. For the mean-zero solution of $`LF=k-\rho`$ take $`\nu_i=F_i-F_{i+1}\ge0`$, $`c=613/1000`$, $`\mu=h(k_1-1)`$ and $`\lambda=\rho/(\rho+\mu)`$. Then

$$
 H\ge\lambda B-e_0-\frac{c\,\operatorname{Var}(k)}{\rho}
 +\sum_i\nu_i(2J_i+\lambda J_i^r+\lambda T_i-c A_i).
 \tag{3}
$$

The notation $`B,J_i,J_i^r,T_i`$ follows that section. Here $`T_i`$ is the entrance contribution, distinct from $`T`$ in (2). Replace the earlier exponent-dependent constants as follows. Set $`m=1024,\ \delta=1/m,\ h_0=1/n_0`$.

| Range | Upper bound $`\epsilon`$ for $`\mu`$ | Amplitude error $`\gamma`$ | Interpolation error $`\xi`$ | $`e_0`$ |
|---|---:|---:|---:|---:|
| A | $`1/250`$ | $`1/125`$ | $`1/1000`$ | $`1/25`$ |
| B | $`1/1000`$ | $`1/2000`$ | $`1/10000`$ | $`1/125`$ |

The [verifier](verify.py) checks all the following by integer power comparisons and rational arithmetic.

$$
 \begin{aligned}
 &\mu\le h_0^\alpha<\epsilon,\qquad
 \frac{2^b s}{t^2\alpha\sqrt r}<7,\qquad s\,2^{1+s}<2,\qquad bmh_0\le\gamma,\\
 &7h_0^\alpha+\frac{2h_0^\alpha+2h_0}{t^2}<e_0,\\
 &\max\left\{\frac{h_0^{1+\alpha}}{2\alpha\delta(1-\delta)},
 \frac{s h_0^2}{2(\delta/2-h_0)^{1+s}},
 \frac{s h_0^2}{4\delta(1/4-h_0)^{1+s}}\right\}<\xi .
 \end{aligned}
$$

The first two rows bound the two shift terms in (3). The third interpolates the second argument as in the [cut-sum lemma, §2.2](../../ratio_threshold/alternative/README.en.md), with a positive denominator since $`h_0<\delta/2`$. All $`y`$ are coarse nodes in $`[\delta,1-\delta]`$. This removes dependence on the numerical constants at the end of that lemma.

Set $`Y_2=3/8`$ and partition by $`\ell_j\le Z(Y_j)\le u_j`$. Use the amplitude enclosures, 21 distance-band corrections to the cut sums and checks of nonnegative weights $`v_y`$ from the [previous large-size proof](../../ratio_next/large/README.en.md), §§2–3. The changes are as follows.

- Let $`f'_j`$ bound the amplitude from below at a coarse cell's right endpoint. Use $`(1-\gamma)f'_j`$ for the lower amplitude bound including the shift to a lattice point, and $`\max(1,(1-2\gamma)(f'_j)^2)`$ for the lower bound on $`k_h`$.
- Multiply the positive sum for $`B`$ by $`1-2\gamma-\epsilon`$ and subtract the previous correction $`h_0(f'_1)^2/2`$ for the last missing term to obtain $`B_-\le\lambda B`$. Use the common factor $`1-2\gamma-\epsilon-mh_0`$ on the positive sums for $`J_i,J_i^r,T_i`$. These allow for relative losses on two amplitudes and $`\lambda`$ and, where needed, the distance factor.
- Apply (1) to $`A_i`$ and multiply the upper bound for pure-power cut sums by $`1+\xi`$. As before, form the 21 distance-band deductions from $`u_2`$ and each band's right endpoint. Recompute all powers with the present $`b`$.

Recheck the nonnegative weights in each box so that the last sum in (3) is at least $`\int_0^1 V(x) k_h(x)\,dx`$. We may round $`V(x)=\sum_y v_y(\mathbf1_{x\le y}-y)`$ down. Indeed, summing the first $`ny`$ rows of the lattice Laplacian with linear interpolation when necessary gives $`\sum_i\nu_i M_h(ih,y)=\int_0^y(k_h-\rho)`$. Multiply the upper bound on the weight $`M_h`$ crossing each cut by $`v_y`$ and compare their sum with the lower bound on the parentheses in (3). The claim follows from $`\nu_i\ge0`$.

## 3. Conditional lower bounds and verification

Set $`\tau=1/1000`$. Let $`A`$ be a positive lower bound on $`\rho`$ and $`D`$ a lower bound on $`B_--e_0-\tau+\int V k_h`$. Assuming $`H\le\tau`$ gives $`c\operatorname{Var}(k)/\rho\ge\max(0,D)`$. For $`0\le g\le\max(0,D)/A`$,

$$
 \frac{c\operatorname{Var}(k)}\rho
 =\frac{c\operatorname{Var}(k)}A-\frac{\rho-A}{A}\frac{c\operatorname{Var}(k)}\rho
 \le\int_0^1\frac cA(k_h-A)^2\,dx-g(\rho-A).
$$

Consequently, under this assumption,

$$
 H\ge B_--e_0-\int_0^1\Phi_x(k_h)\,dx,\qquad
 \Phi_x(w)=\frac cA(w-A)^2-V(x)w-g(w-A).
$$

Partition $`[\eta,1]`$ into 20 dyadic intervals with 2048 subdivisions each. By convexity of $`\Phi_x`$ compare both endpoints of the range of $`k_h`$. On $`(0,\eta]`$ check $`V\ge0`$ and use zero for the contribution to $`D`$. Since the linear coefficient of $`\Phi_x`$ is nonpositive, (2) gives

$$
 \int_0^\eta \Phi_x(k_h)\,dx\le\frac cA u_1^2 T+(c+g)A\eta.
$$

The integer scales are unchanged. In particular, on $`[\eta,1]`$ check that the upper bound on $`k_h`$ is less than $`600`$. From $`S=10^5`$ and $`|V|\le2000,\ g\le5,\ 1\le A\le2`$, the quadratic numerator $`613(600S)^2`$ and the linear product $`2000\cdot600S^2`$ are both below $`2^{63}`$. Before combining bands, check the sum of 2048 terms using their maximum absolute value times the count. For convolution use the [previous range check](../../ratio_threshold/large/README.en.md), §6, with $`F=1280,\ f'_j\le5,\ jf'_j\le m,\ \sum f'_j\le1.3m`$. Endpoint powers, $`T`$, band aggregation and the final comparison use arbitrary-precision integers and rationals.

The [cross-check](crosscheck.py) shares amplitude and cut lower bounds with the primary verifier. It additionally uses bisection for powers in (1) and (2), band integration via the distance distribution, weighted sums of products with Python integers and a final comparison on a common dyadic denominator. For each certificate it checks 500,500 unit boxes covering $`0\le Z(Y_1)\le Z(Y_2)\le1`$ and 1,568,259 distance-band components.

Run the following from the repository root with Python 3.10 or later and NumPy. See the [primary output](results.txt) and [cross-check output](crosscheck.txt). Add `--generate` to `verify.py` only to regenerate certificates. The floating-point linear solves propose candidates and play no part in accepting certificates.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_break/finite/verify.py
python -B generalN/ratio_break/finite/crosscheck.py
~~~
