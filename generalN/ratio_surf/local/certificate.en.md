# Enclosing the second variation in height with three trial solutions

**English** · [日本語](certificate.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

We compute $`H_{tt}`$ for (3) in the [position derivative formulas](README.en.md). Multiply only the constant part of $`F=\min(x,u)^{-b}`$ by $`e^t`$. At $`t=0`$, a single ball-arithmetic run covers the entire closed rectangle

$$
 |b-0.229634852895|\le10^{-12},\qquad
 |u-0.66619729175|\le2.5\cdot10^{-10}.
$$

**Conclusion.** Throughout this region, $`\ddot H-2\dot H<-0.4`$. Thus at $`(b_{\ast},u_{\ast})`$, where $`\dot H=0`$, we have $`\ddot H<-0.4`$.

[Trial functions and triangles](kernel.py) · [Finite-sum calculation](shape.py) · [Finite-sum enclosures](sums.txt) · [Error checks](verify.py) · [Results](results.txt)

## 1. Variations and trial solutions

Set $`s=2b,\ a=1-s,\ q=1-b,\ C=u^{-b}`$ and $`P=F^2,\ A=\int P,\ M_4=\int P^2`$. We have no need for $`\alpha`$ from the previous section. As in the [first variation two volumes earlier](../../ratio_break/variation/certificate.en.md), put $`\dot P=2P\mathbf1_{x>u},\ \dot A=2C^2(1-u),\ \rho=-\dot A/A`$. For each quantity write $`\widetilde X=\ddot X-2\dot X`$. The key simplification is that $`\widetilde P=\widetilde A=\widetilde L=0`$.

$$
 Lz=P-A,\qquad
 L\dot z+\dot L z=\dot P-\dot A,\qquad
 L\widetilde z+2\dot L\dot z=0 .
$$

Let $`V,D,O`$ denote the residuals obtained by substituting the trial solutions $`v,w,o`$, respectively. In local coordinates $`\tau`$ on $`[0,1-u],[1-u,u],[u,1]`$ each trial solution has the form

$$
 p(\tau)+\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
 [\tau^\lambda p_\lambda(\tau)+(1-\tau)^\lambda r_\lambda(1-\tau)]
$$

where $`p`$ has degree at most 10 and the other polynomials have degree at most 4. On the first interval alone we add $`x^{-s}/A`$ multiplied by $`1,\rho,2\rho^2`$, respectively. We have $`|\rho|,|2\rho^2|<1`$. We supplement the [two tables on the right in the previous volume](../../ratio_wave/variation/right.json) with a [third table](trial.json). Each row lists the coefficients of $`p,p_\lambda,r_\lambda`$ in that order, in ascending powers and multiplied by $`10^{15}`$. We check that after rescaling, the sum of absolute values in each row is below 30. At the endpoint we take the left limit from the last interval.

Suppose $`\|V\|_2\le e,\ \|D\|_2\le d_0,\ \|O\|_2\le o_0`$. We can shift each trial solution by a constant to give it zero mean. Using $`L\ge1,\ 0\le\dot L\le2L`$ on the mean-zero subspace, the error bounds in the energy norm are, respectively,

$$
 e,\qquad g=d_0+2e,\qquad j=o_0+4g .
$$

At the endpoint, the same derivation as for [(1) two volumes earlier](../../ratio_break/variation/certificate.en.md) gives

$$
 e_1=\frac{|V(1)|+\sqrt{M_4}e}{A},\quad
 g_1=\frac{|D(1)|+\sqrt{M_4}(g+2e)+\dot A e_1}{A},\quad
 j_1=\frac{|O(1)|+\sqrt{M_4}(j+4g)+2\dot A g_1}{A}
$$

The energy norms of the exact solutions are bounded by $`Z=\sqrt{M_4-A^2},\ Z_d=2C^2\sqrt{1-u}+2Z,\ Z_o=4Z_d`$, respectively.

## 2. Multipliers for the three arguments

In each triple product let $`l`$ count the arguments greater than $`u`$. The derivative multiplier is $`l`$ and the tilde multiplier is $`l(l-2)`$. Both have absolute value at most 3. For $`B,T,E`$ we count directly. For instance, the multiplier for $`\widetilde B`$ is $`-1`$ on $`1-u<x<u`$ and zero elsewhere. In the integral

$$
 G(d,p)=\int_0^p(2t+d)F(t)F(t+d)\,dt
$$

appearing in $`W,T`$, let $`G_0,G_1,G_2`$ denote the contributions for which the two arguments give counts $`0,1,2`$, respectively. If $`p+d\le u`$, all of the contribution belongs to $`G_0`$. Otherwise

$$
 G_0=[u(u-d)_+]^q/q,\qquad
 G_2=C^2[p(p+d)-u(u+d)]_+,\qquad
 \dot G=G-G_0+G_2,\qquad \widetilde G=G_0-G+G_2 .
$$

When multiplying by the outer factor $`F(d)`$, add $`2\dot G-G`$ inside the tilde expression if $`d>u`$. The antiderivative and the partition into triangles are the same as in [§3 two volumes earlier](../../ratio_break/variation/certificate.en.md).

Write the linear term as $`\mathcal L(z)`$ and the quadratic term as $`Q_W(z,z)`$, so that $`H=B+\mathcal L(z)-Q_W(z,z)`$. Let $`U_W(z)(x)=\int W(x,y)(z(x)-z(y))\,dy`$. At the trial solutions the value is

$$
\begin{aligned}
 \widetilde H[v,w,o]={}&\widetilde B+\widetilde{\mathcal L}(v)
  +2\dot{\mathcal L}(w)+\mathcal L(o)\\
 &-\int\{v U_{\widetilde W}(v)+4w U_{\dot W}(v)
          +2wU_W(w)+2oU_W(v)\}.
\end{aligned}
$$

Here $`\dot{\mathcal L},\widetilde{\mathcal L}`$ act on the weights alone. Bounds on each weight and its derivatives give the following upper bound on the difference from the exact value.

$$
\begin{aligned}
 \frac{C^3}q\Big\{&
 (j_1+6g_1+3e_1)/q+4(j+6g+3e)/\sqrt a\\
 &+3e(2Z+e)+12[g(Z+e)+Z_de]\\
 &+2g(2Z_d+g)+2[j(Z+e)+Z_oe]\Big\}.
\end{aligned}
\tag{1}
$$

For the linear term we use the [basic estimate](../../general_coupling/extremal/README.en.md) with separate endpoint and interior contributions. For each difference of quadratic terms, we compare $`|W|\le(C^3/q)|x-y|^{-2b}`$ with the actual kernel to obtain $`|W|\le(C^3/q)P(|x-y|)`$ and apply Cauchy–Schwarz in the corresponding energy norm. A factor of at most 3 covers derivatives of either weight.

## 3. Quadrature error bounds

As in [§4 two volumes earlier](../../ratio_break/variation/certificate.en.md), we apply the logistic transformation separately to the local coordinate $`\tau`$ of $`x`$ and to $`l`$ in the local coordinates $`\tau+(1-\tau)l,\ \tau(1-l)`$ of $`y`$ on each interval. Use $`(n,h)=(400,0.21)`$ for the outer integral and $`(225,0.28)`$ for the inner one, with indices $`-n,\dots,n`$. Suppose the absolute integral after transformation on the boundary lines $`|\Im z|=2.4`$ is at most $`M`$ and the original function on the real axis is bounded in absolute value by $`B_{\ast}\min(\tau,1-\tau)^{-\gamma}`$. The error is then at most

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+
 \frac{4B_{\ast} e^{-(1-\gamma)nh}}{1-\gamma}
$$

For the inner rows, include an additional factor $`x^{-s}`$ except for $`J,\dot J,\widetilde J`$. Here $`J`$ is the row integral of $`E`$ with $`F(x)`$ factored out. Only for this quantity do we also count $`F(x)`$ in the derivative multiplier.

| Quantity | $`M`$ | $`B_{\ast}`$ | $`\gamma`$ | Error bound |
|---|---:|---:|---:|---:|
| Each inner row | $`10^{14}`$ | $`10^5`$ | $`s`$ | $`4\cdot10^{-9}`$ |
| Outer $`V^2,D^2,O^2`$ | $`10^{23}`$ | $`10^{19}`$ | $`0`$ | $`2\cdot10^{-8}`$ |
| Outer trial value of $`\widetilde H`$ after correction | $`10^{23}`$ | $`10^7`$ | $`3b`$ | $`0.002`$ |
| Outer correction coefficient | $`10^{23}`$ | $`10^5`$ | $`b`$ | $`2\cdot10^{-8}`$ |

### 3.1. Complex strip

Complexify only one variable at a time. In the bounds, $`x,y,d`$ denote values on the real axis. As two volumes earlier, the ratio of the absolute values of each power base lies between $`1/3`$ and 3, and the factor for the logistic derivative is at most 9. Since $`30\cdot3^{10}+2<1.8\cdot10^6`$,

$$
 |v|,|w|,|o|\le1.8\cdot10^6 x^{-s},\quad
 |F(x)|\le2x^{-b},\quad |k|\le2d^{-s}.
$$

The [earlier antiderivative bound](../../ratio_next/upper/README.en.md) gives $`|G|\le40`$. The bound $`|G_0|\le4`$ follows from $`|u-d|\le3u`$, and $`|G_2|\le20`$ follows from $`|p|,|p+d|,|d|\le3`$. Thus $`|\dot G|,|\widetilde G|\le80`$. Including the derivatives of the outer $`F(d)`$, we bound the absolute values of $`W,\dot W,\widetilde W`$ by $`2000d^{-b}`$ and those of $`T,\dot T,\widetilde T`$ by $`1000(1-x)^{-b}`$.

Use $`\int d^{-s}\le4,\ \int d^{-s}y^{-s}\le19,\ \int d^{-b}y^{-s}\le8`$. Including the factor 3 for the inner width, but before the factor 9 for the derivative of the transformation, we obtain the following bounds on the absolute row integrals.

$$
 \begin{aligned}
 \int|k o+2\dot k w|&\le 3\cdot2\cdot5\cdot1.8\cdot10^6\cdot19<1.1\cdot10^9,\\
 |\widetilde J|&\le3\cdot3\cdot3\cdot 2^2/q<200,\\
 |U_{\widetilde W}(v)|&\le3\cdot2000\cdot1.8\cdot10^6(4+8)x^{-s}
                  <1.3\cdot10^{11}x^{-s}.
 \end{aligned}
$$

These bounds also apply to the other rows of each type. In the outer residuals, write $`m=\int k`$. Then $`|m|\le24,\ |\dot m|\le3`$. On the first interval $`m-A=x^a/a-C^2x,\ \dot m-\dot A=-2C^2x`$. In $`O`$ the coefficient of $`x^{-s}/A`$ is $`2\rho^2(m-A)+2\rho(\dot m-\dot A)`$, and the resulting term stays bounded because $`a>s`$. The same cancellation occurs in $`V,D`$. Using $`x>0.33`$ on the other intervals, we bound all three residuals in absolute value by $`2\cdot10^9`$. The quadratic terms in the outer integral are bounded by $`9\cdot1.8\cdot10^6\cdot1.3\cdot10^{11}\cdot13`$ and each other term, including the correction, by $`10^{15}`$. Here we used $`\int x^{-2s}<13`$ and Cauchy–Schwarz for reflected powers. The values of $`M`$ in the table suffice even after including the transformation factor 9.

### 3.2. Real-axis tails and correction

On the real axis, $`v,w,o`$ have absolute values at most $`32x^{-s}`$ and $`W,\dot W,\widetilde W`$ have absolute values at most $`6d^{-b}`$. Write $`\Delta`$ for the width of each inner region and set $`\mu=\min(l,1-l)`$. Since $`y,d\ge\Delta\mu,\ \max(y,d)\ge x/2`$, we have $`\Delta d^{-s}y^{-s}\le3 x^{-s}\mu^{-s}`$. Across all six regions the coefficient for $`ko+2\dot k w`$ is at most $`6\cdot2\cdot5\cdot32\cdot3`$ and that for $`U_{\widetilde W}(v)`$ is at most $`6\cdot6\cdot32\cdot4`$. Each row of $`J`$ is bounded by $`5 y^{-s}`$ before multiplication by the width. Thus the inner constants in the table apply. Cancellation of the singular terms also bounds the three real-axis residuals in absolute value by a quantity less than $`10^5`$.

Set $`M_R(x)=\int R(x,y)\,dy`$ and use $`M_W(0)=I_T=\int T`$ and its derivatives. The estimate from the difference of integration intervals in $`d`$ in [§4.2 two volumes earlier](../../ratio_break/variation/certificate.en.md) also applies to $`\widetilde W`$. Indeed, for fixed $`d`$ the tilde multiplier is determined by the three arguments $`t,t+d,d`$ associated with $`2t+d`$, independently of the interval endpoints, and its absolute value is at most 3. Thus, for each $`R=W,\dot W,\widetilde W`$,

$$
 |M_R(x)-M_R(0)|\le60x^q,\qquad |M_R|\le18,\qquad
 \int |R(x,y)v(y)|\,dy\le1536 .
$$

The last bound also applies to $`w,o`$. Before outer integration subtract

$$
 (\widetilde I_T+4\rho\dot I_T+6\rho^2 I_T)\,x^{-2s}/A^2
$$

from the quadratic terms, then restore it using the exact moment $`1/(1-2s)`$. Indeed, the difference between a product of any two of $`v,w,o`$ and the product of their singular parts is at most $`1100x^{-s}`$. On the first interval this follows from $`30^2+2\cdot30`$. On the other intervals it follows from $`x^{-s}<2`$ and the trial functions without singular parts. Hence the corrected quadratic terms are bounded in absolute value by

$$
 9(1100\cdot18+60+32\cdot1536)x^{-s}
$$

The remaining terms total at most $`10^5\min(x,1-x)^{-3b}`$. For example, in each row of $`E`$ we can use $`|FJ|\le 2F`$, or $`6F`$ including derivatives, and $`|2v-Rv|\le96\min(x,1-x)^{-s}`$. Each interval has width greater than $`0.33`$, so the constants in the table apply. The absolute value of the integrand for the correction coefficient is at most $`50(1-x)^{-b}`$.

### 3.3. Combining the errors

For the outer quadrature sum $`S`$ with positive weights we have

$$
 S[x^{-2s}]=S[(1-x)^{-2s}]\le(2/0.33)^{2s}(0.21+1+1/(1-2s))<100 .
$$

This follows from the exponential sum in §4.3 two volumes earlier. Thus, with $`\delta=4\cdot10^{-9}`$, we may use

$$
 e=\sqrt{(\sqrt{|S[\widehat V^2]|}+10\delta)^2+2\cdot10^{-8}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta
$$

The same applies to $`D,O`$, where hats indicate inner approximations. The error of replacing the inner integral in the quadratic terms is at most $`9\cdot32\cdot100\delta`$. For the linear terms it is at most $`1.1\cdot4\cdot3\cdot32\cdot100\delta`$. Here we used $`x^{-b}(1-x)^{-s}\le(x^{-2s}+(1-x)^{-2s})/2`$. The error from the correction coefficient is at most $`113\cdot2\cdot10^{-8}`$. Adding the outer error $`0.002`$ gives a total quadrature error below $`0.003`$.

## 4. Verification and reproduction

In the [verification results](results.txt) the finite sum lies in $`-0.743804\pm3.55\cdot10^{-7}`$ and (1) is less than $`0.189124`$. Including the total quadrature error above gives

$$
 -0.935929 < \ddot H-2\dot H < -0.551679 .
$$

An [independent calculation](check.py) at the center of the rectangle directly sums the triangles on both sides without reflection. It also computes $`G`$ by summing the integrals over the three parts. On a small grid, 330 sums were consistent with the enclosures obtained using reflection. This provides an auxiliary check of the indices and derivative multipliers.

Use Python 3.10 or later with python-flint 0.9.0 at the repository root. Run both commands below to use the saved balls.

~~~sh
python -B generalN/ratio_surf/local/verify.py --saved
python -B generalN/ratio_surf/local/check.py
~~~

Omit `--saved` from the first command to recompute the double quadrature. Passing `--save` also updates the [finite sums](sums.txt). [Trial-solution candidate generation](trial.py) uses NumPy. The proof fixes the saved integer tables and is independent of the accuracy of the floating-point candidate generation.
