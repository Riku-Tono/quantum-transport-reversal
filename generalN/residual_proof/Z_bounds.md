# Bounds for two matrices in the even flows

**English** · [日本語](../../ja/generalN/residual_proof/Z_bounds.md) · [Project overview](../../README.md)

## 1  Results and notation

Use $`C,X,G=[X,C],A,B,t,t',R=t^{\mathsf T}t`$ from Part I of `toeplitz_proof/report.md`. Here $B$ is the unnormalized solution and $`\mathbf1`$ is the column vector with all entries $1$.

$$
 Z_A=-\{G,A\},\qquad
 Z_B=\mathbf1(t+t')^{\mathsf T}+(t+t')\mathbf1^{\mathsf T}-\{G,B\}.
$$

**Lemma.** For $`n\ge500`$ the following hold.

$$
 \boxed{\quad\|Z_A-2I\|_F^2/n<2.56,\qquad
 \|Z_B/R-2I-1.778C\|_F^2/n<1.45.\quad} \tag{1}
$$

The latter also holds with $1.778$ replaced by $`2n u_0/\|C\|_F^2`$, where $`u_0=t^{\mathsf T}Ct/R`$. Terminating decimals below denote rationals. We checked the finite sums involving fractional values with the accompanying `Z_bounds.py`.

## 2  Formulas in the eigenbasis

Order the eigenvalues $`\lambda_i`$ from largest to smallest and choose the real orthonormal basis $`v_i`$ so that $`p_i=v_i^{\mathsf T}e_1>0`$. Let $`\sigma_i`$ be the reflection parity and put $`\ell_i=v_i^{\mathsf T}t`$, $`q_i=\ell_i/p_i`$ and $`\eta_j=H_{n-j}-H_{j-1}`$. Use $`x_i=v_i^{\mathsf T}\mathbf1`$ for even modes and $`x_i=v_i^{\mathsf T}\eta`$ for odd modes. By Part I, §§2–3, we have $`q_i>0`$ and $`x_i>0`$. Nonvanishing of the latter also follows from $`W_*p=(n-1)p/2`$ and (13) of that report. For entries in the eigenbasis write $`\delta=\lambda_i-\lambda_j`$. Between opposite parities we have

$$
 G_{ij}=\frac{x_i x_j}{\delta},\quad
 (W_*)_{ij}=\frac{x_i x_j}{\delta^2},\quad
 A_{ij}=\frac{2p_i p_j}{\delta},\quad
 B_{ij}=\frac{2\ell_i\ell_j}{\delta},\qquad W_*=(n+1)I/2-X .
$$

These entries vanish for equal parities. Put $`P_i=p_i/x_i,\ L_i=\ell_i/x_i`$.

$$
\begin{array}{lll}
 (Z_A)_{ii}=2(n-1)p_i^2,&
 (Z_A)_{ij}=2 x_i x_j (P_i^2-P_j^2)/\delta,\\
 (Z_B)_{ii}=2(n+1)\ell_i^2,&
 (Z_B)_{ij}=-2 x_i x_j (L_i^2-L_j^2)/\delta.
\end{array} \tag{2}
$$

The right column applies to $`i\ne j`$ of equal parity and vanishes between opposite parities. Indeed, let $h$ be either of $`e_1,t`$ and denote its eigenbasis components by $`h_i`$. The diagonal of the negative anticommutator is $`4h_i(W_*h)_i`$. For the off-diagonal part, partial fractions give

$$
 2(x_i h_j+x_j h_i)\big((Gh)_j/x_j-(Gh)_i/x_i\big)/\delta
$$

Using $`Ge_1=\mathbf1-e_1,\ Gt=C\mathbf1-\eta+t-H_n\mathbf1,\ Xt=\mathbf1`$ and adding the first two terms in the definition of $`Z_B`$ yields (2).

### 2.1  Representations of $P,L$

Set $`z=e^{-\lambda}\in(0,4),\ m=n+1`$. As before, write $`d(\theta)=2-2\cos\theta`$ and let the Toeplitz matrix with symbol $`w=(\log d-\log z)/(d-z)`$ be $W$ with inverse $U$. The index range is $`0,\dots,m`$, and for the shortened interval $`0,\dots,m-1`$ use the subscript “prev”.

$$
 r=U_{00},\quad \alpha=\mathbf1^{\mathsf T}U e_0,\quad
 \rho=\alpha/r,\quad q_\sigma=1/(r+\sigma U_{0m}).
$$

By §2.2 of the earlier report the off-diagonal entries of the inverse are nonpositive, its row sums are nonnegative and $`1=(WU)_{00}\ge W_0\alpha`$. Positivity of $`\alpha`$ also follows from the lower bound in §4. Below, evaluate the functions at the corresponding eigenvalues.

$$
 P_+=\frac{z}{2\rho_{\rm prev}},\qquad
 P_-=\frac{\alpha_{\rm prev}}2,\qquad
 L_+=\frac{z}{2\alpha},\qquad
 L_-=\frac\rho2 . \tag{3}
$$

Indeed, extend $`v_i`$ by zero to a sequence $v$. Its difference $`a_j=v_{j-1}+(z-2)v_j+v_{j+1}`$ satisfies $`Wa=\ell_i(e_0+\sigma_i e_m)`$ and $`a_0=p_i`$. For even modes, summing all entries gives $`z x_i=2\alpha\ell_i`$. For odd modes use the sign matrix $`\widetilde G`$ on the extended interval and
$`\xi_j=\sum_{k=1}^{m-j}W_k-\sum_{k=1}^{j}W_k`$. Since
$`[W,\widetilde G]=\mathbf1\xi^{\mathsf T}+\xi\mathbf1^{\mathsf T}`$, we have

$$
 W\widetilde G a=(\xi^{\mathsf T}a+2\ell_i)\mathbf1-\ell_i(e_0+e_m).
$$

Multiply on the left by $U$ and take component $0$ to obtain $`(\xi^{\mathsf T}a+2\ell_i)\alpha=2 r\ell_i`$. Using $`W_{j-1}+(z-2)W_j+W_{j+1}=1/j`$ gives $`\xi^{\mathsf T}a=x_i-2\ell_i`$. This yields $`L_\pm`$. The Schur complement gives $`r_{\rm prev}=r-U_{0m}^2/r,\ \alpha_{\rm prev}=\alpha(1-U_{0m}/r)`$, so $`P_\sigma=L_\sigma/q_\sigma`$ yields (3).

Within each reflection parity, the logarithmic slopes of $P,L$ with respect to $z$ lie between $0$ and $1$. We give the proof below.

**Logarithmic slopes.** Let $T$ denote bilateral convolution and $`\Pi`$ restriction to the interval. Set $f=1/w$.

$$
 h(y)=\frac1{\log y}-\frac1{y-1}
 =\int_0^\infty\frac{dt}{(t+y)(\pi^2+\log^2 t)} .
$$

To obtain this formula integrate $`h(\zeta)/(\zeta-y)`$ using the principal logarithm along the boundary of an annulus slit along the negative real axis. The singularity at $`\zeta=1`$ is removable. Both circular contributions tend to zero, and the difference across the cut gives the right-hand side. We have $`h(d/z)=\partial_{\log z}\log f`$, with Fourier coefficients given by a mixture of nonnegative geometric sequences summing to $h(0)=1$.

Set $`H=T(w)\Pi^{\mathsf T} U`$. Then $`\Pi H=I`$, $H$ is entrywise nonnegative and $`H\mathbf1\le\mathbf1`$. Indeed, replacing $f$ by $`f+\varepsilon`$ gives the corresponding $H$ as the harmonic extension to the exterior used in §2.2 of the earlier report. Let $`\varepsilon\downarrow0`$. Put $`M=\Pi T(h(d/z))H`$ and let a dot denote differentiation in $`\log z`$. Then

$$
 \dot U=U M=M^{\mathsf T}U.
$$

This follows from $`\dot w=-h(d/z)w`$ and differentiation of the inverse. For Fourier convolution the absolute sum of coefficients is $1$. The matrix $M$ is nonnegative and $`M\mathbf1`$ attains its minimum at the endpoints. Indeed, the contribution from the symmetric exterior points $-k,m+k$ with deficit $`1-(H\mathbf1)_{-k}`$ is, for each geometric sequence, proportional to $`b^{j+k}+b^{m-j+k}`$ with $`0<b<1`$, largest at the endpoints. Therefore

$$
 \dot\alpha=e_0^{\mathsf T}U M\mathbf1\le\alpha(M\mathbf1)_0\le\alpha,
 \qquad
 \dot\alpha=e_0^{\mathsf T}M^{\mathsf T}U\mathbf1\ge M_{00}\alpha,
 \qquad 0\le\dot r\le M_{00}r.
$$

The last nonnegativity follows from $`\dot W\le0`$. Thus $`0\le\dot\rho/\rho\le\dot\alpha/\alpha\le1`$. The same holds on shortening the interval by one, proving the claim by (3).

## 3  Diagonal coefficients

Set $`z_i=e^{-\lambda_i}=4\sin^2(\theta_i/2)`$. Restrict the Dirichlet–Neumann comparison in §1 of `codex_proof/small_gradient.md` to each reflection parity to obtain

$$
 (i-1)/n\le\theta_i/\pi\le i/(n+1),\qquad \sigma_i=(-1)^{i-1}.
$$

Indeed, under either endpoint condition, eigenfunction parities alternate starting with even. The intervals are disjoint. The central row sum also gives $`\lambda_1\le2\log(n/2)+1.2`$, hence $`n\sqrt{z_i}\ge1.097`$.
For every $i$ we have $`\lambda_i\le 2\log(n/i)`$. For $`i\ge2`$ this follows from $`\sin(\theta_i/2)\ge(i-1)/n`$.

Put $`c_i=v_i^{\mathsf T} S v_i`$, where $S$ is the unit lower shift. By Part I, §4.3 we have $`nq_i p_i^2=1+c_i`$. More precisely,

$$
 2-2c_i-z_i=2p_i^2 q'_{\sigma_i}(\lambda_i),\qquad
 \frac{n}{n+1}(2-z_i/2)\le n q_i p_i^2\le 2-z_i/2 . \tag{4}
$$

Here a prime denotes differentiation in $`\lambda`$. The sequence $a$ in §2.1 with endpoints fixed at $`p_i,\sigma_i p_i`$ minimizes the quadratic form of $W$, so
$`a^{\mathsf T} W'a=2p_i^2 q'_{\sigma_i}`$. On the other hand, $a$ has symbol $(z-d)v$ and $w'=(1-zw)/(d-z)$. By $`\langle(d-z)w|v|^2\rangle=0`$ the left-hand side is $`2-2c_i-z_i`$. Since $`0\le W'\le W`$ we have $`0\le q'_\sigma\le q_\sigma`$.

Write $`\phi(y)=y/(1-e^{-y})`$ and $`\Phi(z)=\phi(-\log z)=\log z/(z-1)`$. We use the following lower and upper bounds.

$$
 1/q_i\le r_*(z_i)=1.147/\Phi(z_i)+0.0024,
 \qquad q_i\le Q_*(z_i)=\Phi(z_i)+0.277 . \tag{5}
$$

They also apply to $1/r$ and $`1/r_{\rm prev}`$. Indeed, $`d w=\phi(\lambda+\log d)`$ and $`\langle\log d\rangle=0,\ \langle(\log d)^2\rangle=\pi^2/3`$. On the real axis $`\phi''\le1/6,\ (\log\phi)''\ge-1/12`$. For the first, put $`u=|y|/2`$ and prove $`3(u\cosh u-\sinh u)\le\sinh^3 u`$ by differentiation. The second is equivalent to $`1/u^2-1/\sinh^2 u\le1/3`$. For $`u^2<3`$ it follows by comparing series coefficients in $`\sinh^2 u\le u^2/(1-u^2/3)`$.

The mean logarithm lower bound in §2.2 of the earlier report gives
$`1/r\ge\exp\langle\log\phi(\lambda+\log d)\rangle\ge e^{-\pi^2/72}\Phi(z)`$.
Use $`W_m\le1/(mz)`$ and

$$
 W_0=\frac{\arccos(\sqrt z/2)}{\sqrt z\sqrt{1-z/4}}\ge1/\sqrt z
$$

For $`\sqrt z\le0.1`$ we have $`W_0\ge1.5/\sqrt z`$. The earlier endpoint inequality yields

$$
 |U_{0m}|\le\frac{W_m}{W_0(W_0-W_m)}\le1.2/m
$$

For the other direction use the trial polynomial $`(1-\xi)(1-\sigma\xi^{m-1})`$. For $dw$ the Fourier coefficient of index $`k\ge1`$ is $`zW_k-1/k\in[-1/k,0]`$, whence
$`q_\sigma\le\langle\phi(\lambda+\log d)\rangle+1/(m-1)\le\Phi(z)+\pi^2/36+1/n`$.
For $`1/r,1/r_{\rm prev}`$ the trial polynomial $`1-\xi`$ suffices. This proves (5).

## 4  Bounds for well-separated eigenvalues

For the leading block of $W$ of size $b$ denote $`\mathbf1^{\mathsf T}W_b^{-1}\mathbf1`$ by $c(b)$ and put $c(0)=0$.

$$
 c(b)-c(b-1)=\alpha_b^2/r_b,\qquad
 D_b=\frac{z r_b}{\alpha_b^2}.
$$

Here $b$ is the matrix dimension. The increment formula follows from the Schur complement at one end. The increments are nonincreasing. Indeed, if the endpoint entries of the inverse are $r,s$, shortening by one multiplies $`\alpha`$ by $1-s/r$ and $r$ by $`1-s^2/r^2`$, with $`-r<s\le0`$. Since the finite values $c(b)$ are unbounded as $`b\to\infty`$, each increment is positive. The following row sum bounds also show this.

Write $`t=\log n`$. For $b=n+1,n+2$,

$$
 D_b\le d_+ t,\quad 1/D_b\le d_-,
 \quad (d_+,d_-)=
 \begin{cases}
   (4,1/5)& z\ge1/4,\\
   (7,1/\sqrt z)& z<1/4.
 \end{cases} \tag{6}
$$

First, since $`W_b^{-1}\mathbf1`$ is nonnegative, if the minimum row sum of $`zW_b`$ is $`M_b`$ then $`1/D_b\le c(b)/(b z)\le1/M_b`$. We have $`M_b\ge zW_0\ge\sqrt z`$. For $`z\ge1/4`$ we also have $`M_b\ge t-1.2`$. Indeed, since $`W_j`$ is nonincreasing, the minimum row sum occurs at an endpoint. In the integral representation of $`W_j`$ use $`z/(z+2\cosh y-2)\ge1-(2\cosh y-2)/z`$ to obtain, for $`j\ge3`$,

$$
 zW_j\ge1/j-2/(z j(j^2-1)),\qquad
 M_b\ge \sqrt z+H_n-3/2-1/(6z).
$$

Use this together with $`H_n\ge t+0.575`$.

For every $`l\ge500`$ the variational lower bound with $`\mathbf1`$ gives

$$
 c(l)\ge\frac{l^2}{\mathbf1^{\mathsf T}W_l\mathbf1}
 \ge\frac{l z}{2H_l}\ge\frac{l z}{2\log l+1.16}.
$$

This uses $`zW_0\le2,\ zW_j\le1/j`$ for the mean row sum. Monotonicity of increments gives, for every integer $`k\ge2`$,

$$
 1/D_b\ge\frac{c(k b)-c(b)}{(k-1)bz}
 \ge\frac{k/(2\log(kb)+1.16)-1/M_b}{k-1}.
$$

For $`z\ge1/4`$ use $`k=14,\ 2\log(k b)+1.16\le2t+6.45,\ M_b\ge t-1.2`$. Since $`t\ge6.21`$, the right-hand side is at least $1/(4t)$. For $`z<1/4`$ use $`k=n^2,\ 2\log(kb)+1.16\le6t+1.2,\ M_b^{-1}\le n`$ to get at least $1/(7t)$.

Returning to (3) gives

$$
 4P_i^2\le z_i r_*(z_i)
   \begin{cases} d_+t&\sigma_i=+1,\\ d_-&\sigma_i=-1,\end{cases}
 \qquad
 4L_i^2\le z_i Q_*(z_i)
   \begin{cases} d_+t&\sigma_i=+1,\\ d_-&\sigma_i=-1.\end{cases} \tag{7}
$$

## 5  Norm bounds

### Diagonal

Use (4), (5) and $`1.642<R<1.645`$. With $`z=z_i,\ w_0=2-z/2,\ v_0=500 w_0/501`$ the respective bounds on the squared diagonal entries are

$$
\begin{aligned}
 a_0(z)&=4\max\{(0.998v_0/Q_*-1)^2,(w_0r_*-1)^2\},\\
 b_0(z)&=4\max\{(v_0/(1.645r_*)-1+0.889\log z)^2,\,
 (1.002w_0Q_*/1.642-1+0.889\log z)^2\}.
\end{aligned} \tag{8}
$$

### Nearby off-diagonal entries

Consider pairs of equal parity with $`0<|\delta|\le3`$. By the logarithmic slope estimates in (2) and (3), absolute entry values are at most

$$
 4h_i h_j \sinh(\delta)/\delta,\qquad h_i=p_i\ \text{or}\ \ell_i/\sqrt R
$$

With $`c=(10.02/3)^2`$ the estimate $`(\sinh\delta/\delta)^2\le1+(c-1)\delta^2/9`$ follows by positivity of the series coefficients. For each parity $`\sum p_i^2`$ equals $1/2$ and $`\sum p_i^2\lambda_i^2=\|Ce_1\|^2<1.645`$. Thus for ordered pairs of equal parity $`\sum p_i^2p_j^2\delta^2<1.645`$. Also for each parity $`\sum\ell_i^2/R`$ equals $`(1\pm 2H_n/((n+1)R))/2`$. Hence the respective sums of squares divided by $n$ have the following bounds.

$$
 8(1+3.3(c-1)/9)/500,\qquad 8(1.02)c/500 \tag{9}
$$

These bounds cover both parities.

### Distant off-diagonal entries

Take pairs with $`\lambda_i>\lambda_j+3`$, counting both orders later. By (2) and (3) the absolute entries of $`Z_A`$ are bounded by $`2x_i p_j P_j/\delta`$, and those of $`Z_B/R`$ by $`2x_i\ell_j L_j/(R\delta)`$. For odd modes $`\sum x_i^2=\|\eta\|^2=2nR-2H_n<3.3n`$ gives $`\sum_i x_i^2/\delta^2\le3.3n/9`$. For even modes $`\sum x_i^2=n`$. Under weights $`x_i^2/n`$ the mean and variance of $`\lambda_i`$ are

$$
 \mu=2H_n-2\ge2t-0.85,\qquad
 \operatorname{Var}=4-2R-2H_n/n<0.72 .
$$

These identities follow by expanding $`\sum_{i=1}^n H_{i-1}^2=nH_n^2-(2n+1)H_n+2n`$ and $`\sum_{i=1}^n H_{i-1}H_{n-i}=n(H_n^2-R)-2n(H_n-1)`$. For the latter group the reciprocal products of $rs$ by $r+s$.

Set $`D=2t-0.85+\log z_j`$ and define

$$
 M=\begin{cases}
 \displaystyle\min\{1/9,\,[1+0.72(1/9+2/(3D))]/D^2\}&D>0,\\
 1/9&D\le0 .
 \end{cases}
$$

The even-mode sum satisfies $`\sum_{i:\delta>3}x_i^2/\delta^2\le nM`$. Indeed, for $`d=\mu-\lambda_j\ge D>0`$ we have

$$
 1/\delta^2=1/d^2-2(\delta-d)/d^3+
 (\delta-d)^2(1/\delta^2+2/(\delta d))/d^2.
$$

Replacing the expression in parentheses by $1/9+2/(3d)$ gives a quadratic nonnegative on the entire real line. We can therefore average over all even modes.

Together with (7), these estimates give the following upper bounds for the sums of squares of distant off-diagonal entries divided by $n$.

$$
\begin{aligned}
 &\frac2n\sum_{\sigma_j=+1} a_+(z_j)+\frac2n\sum_{\sigma_j=-1}a_-(z_j),\\
 &\frac2n\sum_{\sigma_j=+1} b_+(z_j)+\frac2n\sum_{\sigma_j=-1}b_-(z_j),\\
 a_\pm(z)&=z w_0 r_*^2 K_\pm,\qquad
 b_\pm(z)=z w_0(Q_*/1.642)^2 K_\pm,\qquad
 K_+=d_+tM,\quad K_-=3.3d_-/9.
\end{aligned} \tag{10}
$$

We use these bounds below.

## 6  Finite sums valid for every size

For the diagonal average assign each interval $`s\in[(j-1)/n,j/n]`$ its term of index $j$. The difference between $s$ and $`\theta_j/\pi`$ is then at most $0.002$. For distant off-diagonal entries assign even modes to $`[(j-1)/n,(j+1)/n]`$ and odd modes to $`[(j-2)/n,j/n]`$. The difference is at most $0.004$. The right endpoint of the even cover is at most $1.002$ and that of the odd cover at most $1$.

**Small interval at the left endpoint.** In the diagonal case, for $`s\le0.012`$ we have $`\theta_j/\pi\le0.014`$ and hence $`\lambda_j\ge6.2`$. Since $`0\le(n-1)p_j^2\le 2`$ we may replace $`a_0`$ by $4$. The bounds $`q_j\ge\lambda_j/(1.147+1.2\lambda_j/n)`$ and $`\lambda_j\le 2\log n`$ imply $`q_j\ge0.849\lambda_j`$. Here the term rounded to $0.0024$ in (5) has been restored to $1.2/n$. We also have $`q_j\le\lambda_j+0.30`$. Thus

$$
 -1\le (n+1)\ell_j^2/R-1-0.889\lambda_j
 \le 0.333\lambda_j-0.5\le0.666\log(1/s)-0.5.
$$

The right-hand side exceeds $1$, so we integrate its square multiplied by $4$ over this small interval, using $`\log(1/0.012)<4.424`$.

For distant off-diagonal entries with $`s\le0.014`$, we have $`\theta_j/\pi\le0.018`$ and $`\lambda_j\ge5.74`$. We can use $`tM\le1.1\lambda_j/9`$. Indeed, for $`t\le1.1\lambda_j`$ this is immediate. Above this range $`D=2t-0.85-\lambda_j>4`$ and $`t[1+0.72(1/9+2/(3D))]/D^2`$ decreases with $t$ and is small enough at $`t=1.1\lambda_j`$. Since $`r_*<1,\ Q_*\le\lambda_j+0.32`$, the sum of the upper bounds for $`a_+,a_-`$ is at most $0.2$ and that for $`b_+,b_-`$ at most $2$. Specifically, consider

$$
 \frac2{9}\left[7.7\lambda e^{-\lambda}+3.3e^{-\lambda/2}\right]
$$

and this expression multiplied by $`((\lambda+0.32)/1.642)^2`$, both evaluated at $`\lambda=5.74`$. Every term in both expressions is nonincreasing in this range. The estimate allows different $`\lambda_j`$ for the two parities.

**Remaining finite sums.** Since $`\theta_j/\pi\ge0.01`$ we have $`D>4`$ and $tM$ is nonincreasing in $t$, so take its upper bound at $t=6.21$. Partition both $s$ and $`\theta/\pi`$ into intervals of width $1/2000$. For each interval of $s$ extend by $4$ intervals on each side for the diagonal and $8$ for off-diagonal entries. Sum the largest upper bound among the intervals of $`\theta/\pi`$ in this extension. Shared endpoints do not affect the integral. On each interval `Z_bounds.py` bounds the products and quotients of (8) and (10) from above. For squares of expressions changing sign it takes the larger endpoint square. Monotonicity of the coefficients uses that $`\Phi(z)`$ is decreasing.

For angles we enclose $`\pi`$ by a rational interval of width $`10^{-15}`$ and use a finite cosine series. For logarithms we use correctly rounded nearest values from Python’s `Decimal.ln`, adding an error of $`10^{-36}`$. We checked that the inputs admit exact terminating decimal representations. The remaining operations use rationals with directed rounding when shortening denominators. The constants in the proof can be checked, for example, for $`\pi`$ by Machin’s formula and the alternating series for arctangent, for exponentials by Taylor series and for logarithms by inverting the comparisons.

| Quantity | Diagonal | Distant off-diagonal | Nearby off-diagonal | Upper bound on total |
|---|---:|---:|---:|---:|
| $A$ | 1.726734 | 0.751002 | 0.075580 | 2.553316 |
| $B/R$ | 0.969651 | 0.293067 | 0.182060 | 1.444778 |

By (2), $`\langle Z_B/R,C\rangle=2(n+1)u_0`$. The difference in normalized squared norms between the best coefficient on the line $c C$ and the choice $`c=2nu_0/\|C\|_F^2`$ is at most $`4u_0^2/(n\|C\|_F^2)`$. By $`u_0<3`$ (the sum in §2 of the earlier `finite.md`) and $`\|C\|_F^2\ge2(n-1)`$ this is below $0.0001$. This proves (1).

## 7  Even diagonal correction

Pair $U=A$ with $`H=E_1,\ \varepsilon=-1`$ and $U=B/R$ with $`H=tt^{\mathsf T}/R,\ \varepsilon=1`$. Let $H'$ be the reflection and $`\mu_i=H_{ii}`$. With $x=X-(n+1)I/2$ define

$$
 V=\{x,U\}/(n+\varepsilon),\qquad
 M=H+H'+[C,V]-2I/n,\quad z_i=M_{ii}/2,\quad y_k=\sum_{i\le k}z_i.
$$

Here $`z_i`$ denotes a diagonal correction value. Set $`Y_{i,i+1}=y_i=-Y_{i+1,i}`$ with all other entries zero. We have $`y_0=y_n=0`$.
The matrix $M$ for $A$ equals $`Z_A/(n-1)-2I/n`$ and for $B/R$ equals $`Z_B/(R(n+1))-2I/n`$. In particular $`\operatorname{diag}(M+[C,Y])=0`$. Setting $`g_k=(k+\varepsilon/2)\sum_{i>k}\mu_i`$ gives

$$
 (n+\varepsilon)y_k=
 \varepsilon(1/2-k/n)-g_k+g_{n-k}
 +\sum_{i\le k<j}\frac{i+j-2k-1}{j-i}\,U_{ji}. \tag{11}
$$

Indeed, $`f_k=\sum_{i\le k}(\mu_i-\mu_{n+1-i})=2\sum_{i\le k<j} U_{ji}/(j-i)`$ is the sum of the diagonal of $`[C,U]=H-H'`$ through the specified index. From $`\sum_{i\le k}(-\{G,U\}_{ii})/2`$ subtract $`\sum_{l<k}f_l+f_k/2`$. Contributions of edges with both endpoints at most $k$ cancel, leaving the final sum of (11). Rearranging the other terms gives (11).

For $A$ we have $`g_k=0`$ and for $B/R$ we have $`0\le g_k\le1/R`$. The latter follows from the midpoint bound $`\sum_{i>k}i^{-2}\le1/(k+1/2)`$. Fixing $j-i=r$ in the last sum gives the convolution of each diagonal with the sequence of length $r$ given by $`((r-1-2l)/r)_{l=0}^{r-1}`$. For $r=1$ it vanishes, and otherwise the sum of absolute values is at most $r/2$. Thus, writing $`U_{\ge2}`$ for the matrix with the adjacent diagonals removed,

$$
 \|y\|_2\le\frac{\sqrt n}{n+\varepsilon}
 \left(\frac12+\frac{1+\varepsilon}{2R}
             +\frac{\|[X,U_{\ge2}]\|_F}{\sqrt8}\right).
 \tag{12}
$$

Here we used the triangle inequality for convolution, followed by Cauchy–Schwarz in $r$.

**Norm of the correction matrix.** We use the following estimate.

$$
 \boxed{\quad \|\operatorname{off}[C,Y]\|_F
 \le \frac{\pi}{\sqrt2}\|z\|_2,\qquad
 \|[X,Y]\|_F=\sqrt2\|y\|_2 .\quad} \tag{13}
$$

Extend the sequence $y$ by zero to all integers and set $`z_i=y_i-y_{i-1}`$. The upper diagonal of index $r$ is

$$
 [C,Y]_{i,i+r}=\frac{y_{i+r-1}-y_i}{r-1}+\frac{y_{i-1}-y_{i+r}}{r+1}
$$

where the first term vanishes for $r=1$. Bound the sum of squares by that of the bilaterally extended sequences and take Fourier transforms. Let the absolute frequency be $`2t,\ 0\le t\le\pi/2`$ and put $`f_0=0,\ f_j=\sin(jt)/j`$. The squared multipliers from $z$ to all diagonals sum to

$$
 \frac{2}{\sin^2 t}\sum_{r\ge1}(f_{r-1}-f_{r+1})^2
 =\frac{2}{\sin^2 t}
 \left[t(\pi-t)-\frac{\pi-2t}{2}\sin(2t)\right].
$$

This equality uses $`\sum f_j^2=t(\pi-t)/2`$ and $`\sum_{j\ge1} f_j f_{j+2}=-\sin^2 t/2+(\pi-2t)\sin(2t)/4`$. The latter follows from $1/(j(j+2))=(1/j-1/(j+2))/2$ and $`\sum_{j\ge1}\sin(2jt)/j=(\pi-2t)/2`$. With $`u=\pi/2-t`$ the upper bound $`\pi^2/2`$ on the right-hand side is equivalent to $`u^2\csc^2 u+2u\cot u\ge\pi^2/4`$. The derivative of the left-hand side of this last inequality is $`2\cot u(1-u^2\csc^2 u)\le0`$. Take limits at the endpoints and apply Parseval’s identity to obtain (13).
