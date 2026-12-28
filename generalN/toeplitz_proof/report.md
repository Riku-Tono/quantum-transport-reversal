---
title: "Reversal thresholds and commutators of Toeplitz matrices"
subtitle: "Weighted bounds for all sizes and residuals of even and odd parity"
lang: en
---

**English** · [日本語](../../ja/generalN/toeplitz_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

## Conclusions and scope

Assume $`\beta=1,\ N\ge14,\ J,d,\kappa>0`$. Write $`a=d/J,\ n=N-1`$.

**Conclusion combined with earlier results.** For $`a\ge1/10`$ and every sufficiently large finite exit noise ratio $r$, varying the internal noise reverses the ordering of the fluxes at least once. Thus there is no finite cutoff for reversals in this range. The lower bound on sufficiently large $r$ may depend on the parameters. For longer chains, §6 of Part II extends the guarantees as follows.

| Total sites $N$ | Gradients guaranteeing no finite cutoff |
|---:|---:|
| $`N\ge14`$ | $`d/J\ge0.10`$ |
| $`N\ge321`$ | $`d/J\ge0.09`$ |
| $`N\ge769`$ | $`d/J\ge0.08`$ |
| $`N\ge3073`$ | $`d/J\ge0.07`$ |

The table gives sufficient conditions. The numbers in each row need not be the actual thresholds for reversal.

We use two constructions.

| Construction | Result | Range |
|---|---|---|
| Exact commutator solution in Part I | Weighted squared norm $O(n)$ and mixed residual $`O(\lvert a\rvert(1+\lvert a\rvert n))`$ | $`n\ge2`$ |
| Explicit flows and $`K^2`$ in Part II | $`\Delta F/a>0.03`$ | For $`n\ge186`$, the interval $`0.11\le a\le19`$, for $`n\ge212`$, the interval $`0.10\le a\le19`$, and three further ranges in §6 |

Part I is an analytical proof. Part II (`finite.md`) is a computer-assisted proof using integer arithmetic to enclose some infinite sums at the edges, with no upper limit on chain length. The constructions work independently. Part II defines its notation afresh.

### Connection with earlier results

1. For $`14\le N\le213`$ we use the argument of Theorem 6 in `claude_final_proof/report.md` and the size-by-size checks recorded in `results/cert*.txt` in the same directory. The table in that report extends through $N=168$. We checked the additional sizes using `summarize_certs.py`. For $`13\le n\le152`$ we need certificates covering $`[1/(20n^3),2]`$ and for $`153\le n\le212`$ those covering $`[1/(20n^3),0.3]`$. We did not regenerate all those certificates for this report.
2. For $`N\ge213`$ and $`0.10\le a<2`$, Part II gives $`\Delta F>0`$. By the earlier Theorem 1, for sufficiently large finite $r$, downhill transport dominates at $`g_1=\Gamma_1/J=r^{-1/4}`$. For $`a\ge2`$ we use the earlier result (L) for downhill dominance.
3. At the same $r$, the earlier strong-noise result (S) gives uphill dominance for sufficiently large $`g_2>g_1`$. Continuity of the fluxes gives a reversal in between.

For small gradients we also have result (W) of `codex_proof/small_gradient.md`. Write $`a_0(N)`$ for the smallest applicable lower endpoint in the table. Combining these results confines possible unresolved cases to the following band. This includes some sizes already covered by additional individual proofs.

$$
 N>213,\qquad \frac{1}{20(N-1)^3}<\frac dJ<a_0(N).
$$

# Part I  Exact solutions of the commutator equations

## 1  Theorems

Let $`\beta=1,\ n=N-1\ge2`$. Write $`e_i`$ for the standard basis, $`E_i=e_i e_i^{\mathsf T}`$, $`J_0`$ for reversal of the order, $`t_i=1/i`$, $`t'=J_0t`$ and $`R=t^{\mathsf T}t`$.
Define the matrices, commutator and anticommutator by

$$
 C_{ij}=\begin{cases}1/|i-j|&i\ne j,\\0&i=j,\end{cases}
 \qquad X=\operatorname{diag}(1,\dots,n),\qquad
 [U,V]=UV-VU,\quad\{U,V\}=UV+VU
$$

Use $`\|\cdot\|_F`$ for the Frobenius norm and $`\|\cdot\|_{\mathrm{op}}`$ for the operator norm. The constants in $`\lesssim`$ and $O$ are independent of $n$ and the gradient $a=d/J$.

**Theorem 1 (odd right-hand sides).** Each of the following equations has a unique real skew-symmetric solution.

$$
 [C,A]=E_1-E_n,\qquad [C,B]=tt^{\mathsf T}-t't'^{\mathsf T}.
 \tag{1}
$$

There exists an absolute constant $c$ such that for every $`n\ge2`$,

$$
 \boxed{\ \|[X,A]\|_F^2+\|[X,B/R]\|_F^2\le c n\ }.
 \tag{2}
$$

Moreover, with $`G=[X,C]`$ we also have $`\|GA\|_F^2+\|GB\|_F^2\lesssim n`$.
This resolves §8.2 (i) and Problem 1 of §8.3 in `claude_final_proof/report.md`. The full lemma including the sign in §8.1 remains open here. The matrix $B$ is unnormalized in (1).

**Theorem 2 (even right-hand sides and residuals).** Put $`T=tt^{\mathsf T}/R,\ T'=t't'^{\mathsf T}/R`$. Define four sources by

$$
 s_f=T'+T,\quad s_e=E_1+E_n,\quad s_d=T'-T,\quad
 s_v=s_d+(E_n-E_1)/2
$$

With $K=C+aX$ and $`\mu_s=\operatorname{tr}(s)/n`$, independently of $a$ we can choose real skew-symmetric matrices $`A_s`$ satisfying

$$
 M_s=s+[K,A_s]-\mu_s I,\qquad
 \operatorname{diag}M_s=0
$$

and simultaneously

$$
 \begin{aligned}
 \|M_d\|_F+\|M_v\|_F&\lesssim |a|\sqrt n,\\
 \|M_e\|_F+\|M_f\|_F&\lesssim n^{-1/2}+|a|\sqrt n .
 \end{aligned}\tag{3}
$$

Thus for the decomposition in §3 of that report, $`\Delta F=m_1(n)a+\rho`$, we have

$$
 \boxed{|\rho|\lesssim |a|(1+|a|n)} .
 \tag{4}
$$

In particular, on the band $`|a|n\le L`$ the ratio $`\rho/a`$ is bounded independently of size. **This does not compare the constant in (4) with $`m_1(n)`$.** These two theorems alone establish neither $`\Delta F>0`$ for all gradients nor the absence of a finite cutoff for all parameters.

### Outline of the proof

1. Construct a positive definite matrix commuting with $C$, denoted by $Q$, and transform (1) into $`\{Q,A\}=P`$ and $B=QAQ$. The matrix $P$ takes differences between adjacent sites.
2. In the eigenbasis of $C$ take entrywise absolute values of $G$ to form $`|G|`$ and let the coordinates of the endpoint $`e_1`$ be $p$. Across any cut in the ordered eigenvalues the total crossing weight is at most $1$. Combining this with a rank-two identity gives $`\||G|p\|_2^2\lesssim n`$, the key estimate.
3. For $`\|[X,Q]\|_F`$ itself we use only $O(n)$. Multiplication by the adjacent difference reduces $`\|[X,Q]P\|_F`$ to $`O(\sqrt n)`$, giving (2). Finally we construct the even sources.

## 2  Spectral coefficients at the endpoints

Let $S$ be the lower shift $`Se_i=e_{i+1}`$ with $`Se_n=0`$. Set $`P=S-S^{\mathsf T}`$, $`D=2I-S-S^{\mathsf T}`$ and $m=n+1$. We also prove simplicity of every eigenvalue below.

### 2.1  Positive weight

Let $`\langle\cdot\rangle`$ denote the circular mean and put $`x=2-2\cos\theta`$. The Fourier coefficients of $`-\log x`$ give the diagonals of $C$. Indeed, expand $`-2\operatorname{Re}\log(1-r e^{i\theta})`$ and let $`r\uparrow1`$.
Every eigenvalue $`\lambda`$ satisfies $`-\log4<\lambda\le2H_{n-1}`$. The symbol’s quadratic form gives the lower bound and the row sums give the upper bound. Write $`H_k=\sum_{j=1}^k1/j`$ and $`H_0=0`$.

For $`z=e^{-\lambda}\in(0,4)`$ take the Toeplitz matrix indexed by $`0,\ldots,m`$, denoted by $W$, and its inverse $L$.

$$
 w(x)=\frac{\log x-\log z}{x-z}
 =\int_0^\infty\frac{db}{(x+b)(z+b)},\qquad
 W_{ij}=\langle w(x)\cos((i-j)\theta)\rangle,\qquad L=W^{-1}.
$$

Take the continuous extension at $x=z$. Since $`w\ge 1/4`$ we have $`0<L\le4I`$. Define the endpoint coefficients by

$$
 g(\lambda)=1/L_{00},\qquad
 q_\sigma(\lambda)=1/(L_{00}+\sigma L_{0m})\quad(\sigma=\pm1)
 \tag{5}
$$

Both are at least $1/4$.

Extend a real unit vector satisfying $`Cv=\lambda v,\ J_0v=\sigma v`$ by zero outside the interval and form
$`d_i=v_{i-1}-(2-z)v_i+v_{i+1}`$ for $`0\le i\le m`$.
Taking Fourier coefficients of $`(z-x)w=-\log x-\lambda`$ gives

$$
 Wd=(t^{\mathsf T}v)(e_0+\sigma e_m).
$$

Here only, $`e_0,e_m`$ denote the endpoints of the extended interval. If $`t^{\mathsf T}v=0`$ then $d=0$, and $`d_0=v_1`$ and the recurrence imply $v=0$. Hence

$$
 v_1\ne0,\qquad t^{\mathsf T}v=q_\sigma(\lambda)v_1 .
 \tag{6}
$$

A repeated eigenvalue of the same parity would admit a linear combination with $`v_1=0`$, a contradiction. A repetition of opposite parity is also excluded by

$$
 [C,P]=e_1t^{\mathsf T}+te_1^{\mathsf T}
             -e_nt'^{\mathsf T}-t'e_n^{\mathsf T}
 \tag{7}
$$

Indeed, evaluated between the two eigenvectors, the left side vanishes and the right side equals $`2v_1\widetilde v_1(q_++q_-)\ne0`$. Since $C$ commutes with reflection, this proves simplicity.

### 2.2  Parity differences and derivatives

On the whole interval $`-\log4<\lambda\le 2H_{n-1}`$ we establish the uniform bounds

$$
 \begin{aligned}
 &g,\ q_\sigma\lesssim 1+\lambda_+,\qquad
 |q_\sigma-g|\lesssim (1+\lambda_+)^2/m,\\
 &0\le g',\ q_\sigma'\lesssim 1 ,
 \qquad\lambda_+=\max(\lambda,0)
 \end{aligned}\tag{8}
$$

where differentiation is with respect to $`\lambda`$.

**Signs of the inverse.** The off-diagonal entries of $L$ are nonpositive and its row sums are nonnegative. To see this, consider

$$
 f(x)=1/w(x)=\int_0^1 x^s z^{1-s}\,ds
$$

For $`0<s<1`$ the function $`x^s`$ is a positive mixture of $x/(x+b)$, as seen by integrating $`x t^{s-1}/(x+t)`$ with the substitution $t=xu$. For $`(x+b)^{-1}`$ the Fourier coefficient of index $k$ is $`e^{-|k|y}/\sqrt{b(b+4)}`$, where $`b=2\cosh y-2`$. This follows by summing a geometric series. Thus the off-diagonal coefficients of $f$ are nonpositive. Since $f(0)=0$, their absolute sum equals the diagonal coefficient, by Abel means and monotone convergence.

Take the bilateral matrix with symbol $`f+\varepsilon`$ and eliminate the exterior of $`[0,m]`$. The exterior block is a positive multiple of the identity minus a nonnegative matrix with row sums strictly smaller than that multiple, so its inverse is entrywise nonnegative by the Neumann series. Extend the interior constant $1$ by solving the homogeneous exterior equations. The exterior values lie between $0$ and $1$. Thus the Schur complement has nonpositive off-diagonal entries and nonnegative row sums. It is the inverse of the finite compression with symbol $`1/(f+\varepsilon)`$. Integrability of $w$ allows us to take $`\varepsilon\downarrow0`$ and recover $L$.

**Influence of the distant endpoint.** Setting $`W_k=W_{0k}`$ and $`h=\sqrt z`$, the Fourier coefficients above give

$$
 W_k=\int_0^\infty\frac{e^{-ky}}{h^2+2\cosh y-2}\,dy .
$$

Since $`0<h<2`$, integration over $`h/2\le y\le h`$ and a lower bound of $`h^2`$ on the denominator give

$$
 W_0\gtrsim 1/h,\quad W_m\le1/(mh^2),\quad
 W_0-W_m\gtrsim \min(m,1/h).
$$

Writing $`Le_0=r e_0+\sum_{k=1}^m b_k(e_0-e_k)`$, the signs just proved give $`r,b_k\ge0`$.
Reading the two endpoint equations of $`WLe_0=e_0`$ gives $`W_0r\le1`$ and
$`(W_0-W_m)b_m\le W_m r`$. For $`mh\ge1`$ use the three estimates above, and for $`mh<1`$ use $`W_m/W_0\le1`$ to obtain

$$
 |L_{0m}|=b_m\lesssim 1/m .\tag{9}
$$

**Variational estimates.** For $W$ write the quadratic form using the coefficient polynomial $`U(\xi)`$ with $`\xi=e^{i\theta}`$ as $`\langle w|U|^2\rangle`$. Take degree at most $m$. Then $g$ is the minimum with the constant coefficient fixed at $1$, while $`q_\sigma`$ is half the minimum with the constant coefficient and coefficient of degree $m$ fixed at $`1,\sigma`$. The latter minimizing vector is $`q_\sigma L(e_0+\sigma e_m)`$.

With $`y=\lambda+\log x`$ and $`\phi(y)=y/(1-e^{-y})`$ we have $`xw=\phi(y)`$. The bounds $`\phi(y)\le 1+\max(y,0)`$ and $`0\le\phi'(y)\le1`$ hold. The lower derivative bound follows from $`e^y\ge1+y`$ and the upper bound from $`\phi'(y)+\phi'(-y)=1`$.
For $g$ try $`U=1-\xi`$ and for $`q_\sigma`$ try $`U=(1-\xi)(1-\sigma\xi^{m-1})`$. Both normalized trial values are at most $`\lambda_++1+\log4`$ and their derivatives at most $1$. Combining this with (9) gives $`|q_\sigma-g|=q_\sigma g |L_{0m}|\lesssim(1+\lambda_+)^2/m\lesssim 1`$.

To bound the gap between the trial value and the minimum uniformly, note that for polynomials with constant term $1$ we have $`\langle\log|U|\rangle\ge0`$. Indeed, each factor $`1-c\xi`$ has mean logarithm $`\log\max(1,|c|)`$. Since $`\langle\log x\rangle=0`$,

$$
 g\ge \exp\langle\log w\rangle=\exp\langle\log\phi(\lambda+\log x)\rangle
 \ge\lambda_+-O(1).
$$

To detail the last estimate assume $`\lambda\ge1`$ and set $`Y=(-\log x)_+`$. The bound $`\Pr(Y>s)\lesssim e^{-s/2}`$ follows from $`x=4\sin^2(\theta/2)`$. The derivative $`(\log\phi)'(y)=1/y-1/(e^y-1)`$ lies between $0$ and $1$, and for $`y>0`$ it is at most $1/y$. Thus the decrease of the mean logarithm from $`\log\phi(\lambda)`$ is at most

$$
 (2/\lambda)\langle Y\rangle+\langle (Y-\lambda/2)_+\rangle=O(1/\lambda)
$$

Since $`\phi(\lambda)\ge\lambda`$, this gives the desired lower bound. For $`\lambda<1`$ the lower bound is immediate. For $`q_\sigma`$ it follows from the bound on the difference from $g$.

Differentiating the integral representation of $W$ gives $`0\le W'\le W`$. The derivative of the minimum equals the quadratic form of $W'$ on the minimizer. Indeed, the minimizer’s derivative vanishes on the fixed entries, so the cross terms vanish. The squared $W$ norm of the difference between trial and minimizing vectors equals the gap between the trial value and the minimum by orthogonality at the minimum. For $`q_\sigma`$ divide both vectors by $`\sqrt2`$. This gap is $O(1)$, and the trial vector has $W'$ norm at most $1$. The triangle inequality gives the derivative estimate in (8).

### 2.3  Solution of the commutator equations

Denote the eigenvalues by $`\lambda_1>\cdots>\lambda_n`$, the corresponding real orthonormal eigenvectors by $`v_j`$ and their reflection parities by $`\sigma_j`$.
Define $`Qv_j=q_j v_j`$ with $`q_j=q_{\sigma_j}(\lambda_j)`$. Then
$`Q\ge I/4,\ Qe_1=t,\ Qe_n=t'`$. Writing $`\mathcal E=Q-g(C)`$ gives

$$
 \|Q\|_F\lesssim\sqrt n,\qquad
 \|\mathcal E\|_F+\|\mathcal E Q\|_F\lesssim n^{-1/2}.
 \tag{10}
$$

Indeed, for any fixed positive integer $k$ we have $`\sum_j(1+(\lambda_j)_+)^k=O_k(n)`$. Apply Jensen’s inequality with the squared modulus of the Fourier polynomial of each eigenvector as weight to the convex function $`(1+y_+)^k`$ and sum over the orthonormal basis. The weights sum to $n$ at each angle and $`(1+(-\log x)_+)^k`$ is integrable. Now (8) gives (10).

Equation (7) reads $`[C,P]=\{Q,E_1-E_n\}`$. Hence the choices

$$
 \boxed{\ \{Q,A\}=P,\qquad B=QAQ\ }
 \quad\Longleftrightarrow\quad
 A_{ij}=\frac{P_{ij}}{q_i+q_j},\quad
 B_{ij}=\frac{q_iq_j P_{ij}}{q_i+q_j}
 \quad\text{(in the eigenbasis)}
 \tag{11}
$$

satisfy (1). Indeed, take the commutator of the first identity with $C$ and use invertibility of $`\{Q,\cdot\}`$. Uniqueness among skew-symmetric matrices follows from the simple spectrum of $C$. Also,
$`A=\int_0^\infty e^{-sQ}P e^{-sQ}\,ds`$, so $`\|A\|_{\mathrm{op}}\le4`$.

## 3  A uniform estimate from sums across cuts

In this section let $`\mathbf1`$ be the column vector with every entry $1$ and set

$$
 \eta_i=H_{n-i}-H_{i-1},\qquad
 p_j=v_j^{\mathsf T}e_1,\quad u_j=v_j^{\mathsf T}\mathbf1,\quad b_j=v_j^{\mathsf T}\eta
$$

The matrix $`G=[X,C]`$ in the site basis has entries $`G_{ij}=\operatorname{sgn}(i-j)`$. Direct summation gives

$$
 [C,G]=\mathbf1\eta^{\mathsf T}+\eta\mathbf1^{\mathsf T},\qquad
 Ge_1=\mathbf1-e_1 .
 \tag{12}
$$

Unless stated otherwise, all matrix entries below are in **the eigenbasis of $C$** and $`|G|`$ denotes the matrix of entrywise absolute values in this basis.

### 3.1  Positive weights and a cut identity

The vectors $u$ and $b$ are supported only on the even and odd reflection modes respectively. Choose signs of the eigenvectors so that both vectors are entrywise nonnegative.
Put $`W_*=(m/2)I-X`$ and henceforth write the entries of $`W_*`$ as $`w_{ij}^*`$. Reflection makes the diagonal zero. With $`\delta_{ij}=\lambda_i-\lambda_j`$ we have for $`i\ne j`$

$$
 G_{ij}=\delta_{ij}w_{ij}^*,\qquad
 \delta_{ij}^2 w_{ij}^*=u_i b_j+b_i u_j .
 \tag{13}
$$

Thus $`W_*`$ is entrywise nonnegative. The eigenvector for its largest eigenvalue $(n-1)/2$, namely $p$, has entries of one sign by the Rayleigh quotient for a nonnegative matrix. Indeed, taking absolute values cannot decrease the quotient, the largest eigenvalue is simple and (6) excludes zero entries. Since $`p^{\mathsf T}u=1`$, we have $`p>0`$.

By $Gp=u-p$ and skew-symmetry, for any real $`x_0`$,

$$
 0\le \sum_{\lambda_i>x_0\ge\lambda_j}G_{ij}p_i p_j
 =\sum_{\lambda_i>x_0}p_i(u_i-p_i)\le 1 .
 \tag{14}
$$

The eigenvector for the largest eigenvalue can be chosen strictly positive since the off-diagonal entries of $C$ are positive. Thus $`u_1>0,\ b_1=0`$. With $`s_i=\lambda_1-\lambda_i`$ the first row of $Gp=u-p$ gives

$$
 \sum_{j>1}\frac{b_jp_j}{s_j}=1-p_1/u_1\le1 .
 \tag{15}
$$

### 3.2  Moments of the distance from the upper endpoint

For each fixed integer $`k\ge0`$,

$$
 \sum_i (1+s_i)^{2k}(u_i^2+b_i^2)\lesssim_k n .
 \tag{16}
$$

Here is a self-contained proof of this auxiliary estimate. Extend site vectors by zero to all integers, denote translation by $`\tau_h`$ and truncation to $`[1,n]`$ by $`\Pi`$. For $`0<\gamma\le1`$ consider sequences satisfying

$$
 \|f\|_2\lesssim \sqrt n,\qquad
 \|(\tau_h-I)f\|_2\lesssim\sqrt n (|h|/n)^\gamma
 \quad(1\le |h|\le n)
 \tag{17}
$$

The zero extension of $`\mathbf1`$ satisfies this with $`\gamma=1/2`$.

For arbitrary coefficients $`|c_r^\pm|\le 1`$ any operator of the form

$$
 U=\sum_{r=1}^{n-1}\frac{c_r^+(\tau_r-I)+c_r^-(\tau_{-r}-I)}r
$$

preserves (17) with exponent $`\gamma/2`$. The norm bound follows from $`n^{-\gamma}\sum_{r<n}r^{\gamma-1}=O_\gamma(1)`$. For differences, translations commute, so the norm of the double difference in each summand is $`O(\sqrt n\,(\min(r,|h|)/n)^\gamma)`$. The estimate for the sum thus acquires only a factor of $`1+\log(n/|h|)`$, absorbed by halving the exponent.

Truncation by $`\Pi`$ also preserves (17) with some positive exponent. Indeed, on any integer interval of length $h$, denoted by $`I_0`$, replace $f$ by its moving average over $`0,\dots,L-1`$ to obtain

$$
 \|1_{I_0} f\|_2\lesssim
 \sqrt n\big((L/n)^\gamma+\sqrt{h/L}\big).
$$

The first term comes from differences and the second from the pointwise bound $`\|f\|_2/\sqrt L`$ on the absolute moving average. Choose $`L=\lceil\sqrt{nh}\rceil`$. Truncation adds differences only on intervals of length $h$ at both ends, so we may use exponent $`\min(\gamma/2,1/4)>0`$.

The vector $`\eta`$ is obtained from $`\mathbf1`$ by applying the above operator $U$ with opposite coefficients for the left and right shifts, then truncating. On the interval, $`(1+\lambda_1)I-C`$ is the sum of $`(1+\lambda_1-2H_{n-1})I`$ and, with both coefficients equal to $-1$, the operator $`\Pi U`$. The first coefficient is bounded. Indeed, using the Rayleigh quotient of the vector with every entry $1$ gives
$`2H_{n-1}-2(n-1)/n\le\lambda_1\le2H_{n-1}`$.
Iterating a fixed number of times and changing to the eigenbasis gives (16).

### 3.3  Estimate after taking absolute values

We prove

$$
 \boxed{\ \||G|p\|_2^2\lesssim n\ }
 \tag{18}
$$

In each row $i$ put $`r=\lfloor s_i\rfloor,\ h_r=(1+r)^{-4}`$.

**Distant pairs.** For the columns with $`|\delta_{ij}|\ge h_r`$, equations (13), (15) and $`\sum_j u_jp_j=1`$ give the following contribution.

$$
 \sum_{|\delta_{ij}|\ge h_r}|G_{ij}|p_j
 \le u_i(1+s_i/h_r)+b_i/h_r .
$$

Indeed, use $`s_j\le|\delta_{ij}|+s_i`$. By (16) with $k=5$, the sum of the squares of these row contributions is $O(n)$.

**Nearby pairs.** Since $`W_*p=(n-1)p/2`$, applying Cauchy–Schwarz in each row gives

$$
 \left(\sum_{|\delta_{ij}|<h_r}|G_{ij}|p_j\right)^2
 \le\frac{n-1}{2}\sum_{|\delta_{ij}|<h_r}
       w_{ij}^*\delta_{ij}^2 p_i p_j .
 \tag{19}
$$

For any interval $I$ put $`U_I=\sum_{s_i\in I}u_i p_i,\ V_I=\sum_{s_i\in I}b_i p_i`$. For ordered pairs,

$$
 \sum_{s_i,s_j\in I} w_{ij}^*\delta_{ij}^2p_i p_j
 \le 2\min\{|I|,U_I V_I\}.
 \tag{20}
$$

For the first bound integrate the cut in (14) over $`\lambda_1-I`$. Each pair contributes over a length $`|\delta_{ij}|`$. Counting both orders gives the factor $2$. The second bound follows directly from the product form in (13).

Divide $`[r,r+1)`$ into equal intervals of length $`h_r`$, then extend each by $`h_r`$ on both sides to obtain intervals $I$. Each nearby pair belongs to the corresponding enlarged interval, and the overlap multiplicity is at most $4$. We have $`\sum_I U_I\le4`$ and, by (15), $`\sum_I V_I\le4(r+2)`$. Thus the sum of the right-hand sides in (20) is bounded by

$$
 \lesssim\sqrt{h_r}\sum_I\sqrt{U_I V_I}
 \lesssim (1+r)^{-2}\sqrt{r+2}.
$$

This is summable over $`r\ge0`$. Summing (19) gives $O(n)$, and together with the distant pairs this proves (18). **The argument uses no uniform lower bound on adjacent eigenvalue gaps.**

## 4  Proof of the weighted commutator bound

### 4.1  Effect of one difference factor

We continue to use the eigenbasis. For the off-diagonal entries of $`D=2I-S-S^{\mathsf T}`$,

$$
 |D_{ij}|\lesssim p_i p_j,\qquad i\ne j
 \tag{21}
$$

Entries of opposite parity vanish. For equal parity, $`[C,S]=e_1t^{\mathsf T}-t'e_n^{\mathsf T}`$ and its transpose give
$`D_{ij}=2p_i p_j(q_i-q_j)/(\lambda_i-\lambda_j)`$. Now apply (8) to the function of that parity.

In the site basis $D$ is the squared first-difference operator with zero boundary values. Each row of $G$ is a sign sequence, so

$$
 \operatorname{tr}(GDG^{\mathsf T})=O(n).
$$

Expanding this trace in the eigenbasis, (18) and (21) bound the sum of the absolute off-diagonal terms by $O(n)$. Hence

$$
 \sum_{ij}G_{ij}^2D_{jj}\lesssim n .
 \tag{22}
$$

Set $`M=[X,Q]`$. By (8), the absolute entries of $`[X,g(C)]`$ are bounded by a constant times $`|G|`$, and (10) gives $`\|[X,\mathcal E]\|_F\lesssim\sqrt n`$. Since $`\|p\|_2=1,\ \|D\|_{\mathrm{op}}\le4`$,

$$
 \|M\|_F\lesssim n,\qquad
 \||M|p\|_2^2+\sum_{ij}M_{ij}^2D_{jj}\lesssim n .
$$

Splitting the two-sided difference into two first differences in the site basis gives $`PP^{\mathsf T}\le4D`$. Using (21) again for the off-diagonal terms gives

$$
 \|MP\|_F^2\le4\operatorname{tr}(MDM^{\mathsf T})\lesssim n .
 \tag{23}
$$

### 4.2  Endpoint terms

Set $`L_A=[A,Q]`$. By (1), $`A_{ij}`$ vanishes for equal reflection parity and equals $`2p_i p_j/\delta_{ij}`$ for opposite parity. Hence

$$
 L_A=L_0+L_1,\quad L_0=[A,g(C)],\quad L_1=[A,\mathcal E],
 \qquad |(L_0)_{ij}|\lesssim p_i p_j,\quad
 \|L_1\|_F\lesssim n^{-1/2}.
$$

We used $`\|A\|_{\mathrm{op}}\le4`$ in the last estimate. By (11), $`2AQ=P+L_A`$, so $`\|AQ\|_{\mathrm{op}}\lesssim1`$. Also,

$$
 \|L_1Q\|_F
 \le\|A\|_{\mathrm{op}}\|\mathcal E Q\|_F+
 \|\mathcal E\|_F\|AQ\|_{\mathrm{op}}\lesssim n^{-1/2}.
$$

The absolute entries of $`M L_0`$ are bounded by a constant times $`(|M|p)p^{\mathsf T}`$. For $`M L_1`$ use $`\|M\|_{\mathrm{op}}\lesssim n`$. Together with (23) this gives

$$
 \|MAQ\|_F+\|MA\|_F\lesssim\sqrt n .
 \tag{24}
$$

Here we used $`\|Q^{-1}\|_{\mathrm{op}}\le4`$.

For $G$ we likewise have $`\|G L_A\|_F+\|G L_A Q\|_F\lesssim\sqrt n`$. For $`L_0Q`$ use $`\|Qp\|_2=\|t\|_2\le\sqrt2`$. In the site basis,

$$
 GP=-2I-S-S^{\mathsf T}+\mathbf1(e_1+e_n)^{\mathsf T}
$$

so (10) and $`Qe_1=t,\ Qe_n=t'`$ give $`\|GP\|_F+\|GPQ\|_F\lesssim\sqrt n`$. Using $`2AQ=P+L_A,\ 2B=(P-L_A)Q`$ yields

$$
 \|GA\|_F+\|GB\|_F\lesssim\sqrt n .
 \tag{25}
$$

### 4.3  Conclusion of Theorem 1

Set $`U=[X,A]`$. By (11),

$$
 \{Q,U\}=[X,P]-MA-AM .
$$

We have $`[X,P]=S+S^{\mathsf T}`$, and $M$ is skew-symmetric. Equation (24) bounds the norm of the right-hand side by $`O(\sqrt n)`$. In the eigenbasis divide by $`q_i+q_j\ge1/2`$ to get $`\|U\|_F\lesssim\sqrt n`$.

Moreover, $QUQ$ is obtained by multiplying the entries on the right by $`q_iq_j/(q_i+q_j)\le\min(q_i,q_j)`$. Hence

$$
 \|QUQ\|_F\le \|[X,P]Q\|_F+\|MAQ\|_F+\|QAM\|_F
 \lesssim\sqrt n .
$$

Combining $`[X,B]=MAQ+QUQ+QAM`$ and $`R\ge1`$ gives (2).

**Another endpoint identity.** With $`c_j=v_j^{\mathsf T}S v_j`$ we have $`n q_j p_j^2=1+c_j\le2`$. Indeed, from the preceding site-basis formula for $GP$ the diagonal entry of index $j$ is $`-2-2c_j+2u_jp_j`$. On the other hand, by (7) and (13) this equals
$`-2p_j\sum_k w_{jk}^*(q_j+q_k)p_k`$. Substitution of $`W_*p=(n-1)p/2`$ and $`Xt=\mathbf1`$ gives $`-2n q_j p_j^2+2p_j u_j`$. Equating the two expressions proves the identity.

## 5  Even sources and the reversal criterion

For odd sources choose $`A_d=B/R,\ A_v=B/R+A/2`$. Then (1) and (2) give the first line of (3). For the even source $`s_e`$ take $U=A$ and for $`s_f`$ take $U=B/R$. Set

$$
 x_c=X-(n+1)I/2,\qquad V=\{x_c,U\}/(n-1),\qquad
 Z=s+[C,V]-2I/n
$$

Then $V$ is skew-symmetric and $`\|[X,V]\|_F\le\|[X,U]\|_F`$.
Since $`[C,V]=(\{x_c,[C,U]\}-\{G,U\})/(n-1)`$, by (25) and transposition the second part contributes $`O(n^{-1/2})`$. Adding the first part to $s$ gives zero for $`s_e`$ and, for $`s_f`$,

$$
 \frac{\mathbf1t^{\mathsf T}+t\mathbf1^{\mathsf T}
 +\mathbf1t'^{\mathsf T}+t'\mathbf1^{\mathsf T}
 -2tt^{\mathsf T}-2t't'^{\mathsf T}}{R(n-1)}
$$

which is also $`O(n^{-1/2})`$. Hence $`\|Z\|_F\lesssim n^{-1/2}`$.

**Diagonal correction.** Set $`z_i=Z_{ii}/2,\ y_i=\sum_{k\le i}z_k`$. Since $`\operatorname{tr}Z=0`$ we have $`y_0=y_n=0`$.
Set all entries to zero except $`Y_{i,i+1}=y_i=-Y_{i+1,i}`$. Then $`[C,Y]_{ii}=-2z_i`$ and $`\|[X,Y]\|_F\le\sqrt2\,n\|z\|_2`$.
Put $`c_0=0,\ c_r=1/r`$. For $`r\ge1`$ we have

$$
 [C,Y]_{i,i+r}
 =(y_{i+r-1}-y_i)(c_{r-1}-c_{r+1})
 -(z_i+z_{i+r})c_{r+1}.
$$

The first term vanishes for $r=1$. For $`r>1`$ it is the sum of $r-1$ entries of $z$ multiplied by $`2/(r^2-1)`$, so the 2-norm of each upper diagonal, including both terms, is at most $`4\|z\|_2/(r+1)`$. Summing squares gives $`\|[C,Y]\|_F\lesssim\|z\|_2`$. Thus $`A_s=V+Y`$ yields the second line of (3).

**Criterion.** Denote the Frobenius orthogonal projection onto the off-diagonal parts of real symmetric matrices commuting with $K$ by $`\mathcal P_a`$. Remove the $C$ direction and call the resulting projection $`\mathcal P_a^\perp`$. For a traceless matrix commuting with $K$, denoted by $`Y_0`$, we have $`\langle s,Y_0\rangle_F=\langle M_s,\operatorname{off}Y_0\rangle_F`$. Both the inner product with $`[K,A_s]`$ and the contribution of the constant diagonal vanish. Thus the previous variational formulation gives

$$
 G^\perp(s,s')=\langle\mathcal P_a^\perp M_s,\mathcal P_a^\perp M_{s'}\rangle_F .
$$

Here $`G^\perp`$ denotes the bilinear form in the earlier report, distinct from the matrix $G$ of (12). With $`u_0=t^{\mathsf T}Ct/R,\ z_0=(n+1)/2-H_n/R`$ we get

$$
 \begin{aligned}
 \Delta F&=F(-a)-F(a)=m_1(n)a+\rho,\qquad
 m_1(n)=\frac{u_0(4z_0+n-1)}{\|C\|_F^2},\\
 \rho&=G^\perp(s_f,s_v)-\tfrac12G^\perp(s_e,s_d),\\
 |\rho|&\le\|M_f\|_F\|M_v\|_F+
              \tfrac12\|M_e\|_F\|M_d\|_F .
 \end{aligned}
$$

Equation (3) gives (4). Here $F$ is the exit-site Zeno limit criterion of §§2–4 of `claude_final_proof/report.md`.

## 6  Numerical cross-check

The table contains double-precision checks. None of these values serves as a constant in the proof. The fourth column uses $`A_v=A/2+B/R`$ and the last gives the maximum over all cuts in (14).

| $n$ | $`\|[X,A]\|_F^2/n`$ | $`\|[X,B/R]\|_F^2/n`$ | $`\|[X,A_v]\|_F^2/n`$ | Maximum in (14) |
|---:|---:|---:|---:|---:|
| 13 | 1.491650 | 0.245722 | 0.761929 | 0.638749 |
| 64 | 1.638037 | 0.314113 | 0.867900 | 0.662527 |
| 256 | 1.664596 | 0.338142 | 0.899086 | 0.683647 |
| 1024 | 1.670685 | 0.346909 | 0.909641 | 0.704162 |
| 2048 | 1.671566 | 0.348761 | 0.911791 | 0.713261 |

The accompanying `check.py` uses only NumPy. It recomputes the commutators, (14) and the even diagonal correction together.

~~~text
python -X utf8 -B check.py 13 64 256 1024 2048
~~~

This proof imposes no upper bound on $n$. The remaining task at this stage, particularly as $`a\downarrow0`$, is to bound the mixed term below $`m_1(n)a`$ in magnitude or determine its sign directly.
