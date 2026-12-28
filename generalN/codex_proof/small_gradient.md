# An analytical small-gradient bound uniform in chain length

**English** · [日本語](../../ja/generalN/codex_proof/small_gradient.md) · [Project overview](../../README.md)

## Claim

Assume $`n=N-1\ge30,\ m=n+1,\ a=d/J>0,\ \beta=1`$. In the notation of the accompanying report, set $`K(a)=C_n+a\,\mathrm{diag}(1,\ldots,n)`$, $`(C_n)_{ij}=1/|i-j|`$ with zero diagonal, and $`t_i=1/i`$. We have

$$
0<a n^3\le 1/20
\quad\Longrightarrow\quad
\frac{B(-a)-B(a)}{2a}>0.04\,n^3 .
$$

There are no dark states in either direction in this region. Combining this result with §3.3 and the strong-dephasing result in §2 of the supplementary report gives a reversal at every sufficiently large finite exit noise ratio for any $`J,d,\kappa>0`$ satisfying the stated gradient condition. We give an independent proof of the inequality for $B$ below.

## 1. Shift and spectrum

Let $`R_0`$ denote reflection and $S$ the unit down-shift. For a real unit eigenvector $v$ of $K(a)$, set

$$
p=v_1,\quad q=v_n,\quad L=t^\mathsf{T}v,\quad R=(R_0t)^\mathsf{T}v,\quad c=v^\mathsf{T}Sv.
$$

Since $`[K(a),S]=aS+e_1t^\mathsf{T}-(R_0t)e_n^\mathsf{T}`$,

$$
qR-pL=ac.
$$

We prove $`LR\ne0`$ for every mode below. Thus all eigenvalues are simple, and $`K(-a)=R_0 K(a)R_0-a(n+1)I`$ gives

$$
\frac{B(-a)-B(a)}{2a}
=-\sum_j c_j\,h_j,\qquad h_j=\frac{p_jL_j+q_jR_j}{2L_j^2 R_j^2}.
\tag{1}
$$

Order the indices $j$ by decreasing eigenvalue. Denote the eigenvalues of $`C_n`$ by $`\lambda_j^0`$. We have

$$
z_j=\exp(-\lambda_j^0)=4\sin^2(\theta_j/2),\qquad
\frac{(j-1)\pi}{n}\le\theta_j\le\frac{j\pi}{m},\quad 0<\theta_j<\pi .
\tag{2}
$$

To prove this estimate, let $D$ be the Laplacian of the doubly infinite chain, with symbol $`x=2-2\cos u`$. The Fourier coefficients of $`-\log x`$ are the values along the diagonals of $`C_n`$. Expand $`-2\operatorname{Re}\log(1-r e^{iu})`$ and take $`r\uparrow1`$ to see this. The compression of the inverse of $`D+bI,\ b>0`$ to an interval of length $n$ lies between the inverses for the finite chain with Dirichlet boundary conditions at both ends (lower bound) and Neumann boundary conditions (upper bound). The first bound follows from the Schur complement. For the second remove the edges connecting both endpoints to the exterior before taking the inverse.

Apply this comparison to $`-\log(x+\delta)=\int_0^\infty[(x+\delta+t)^{-1}-(1+t)^{-1}]\,dt`$ and let $`\delta\downarrow0`$. The min–max principle and the sine and cosine eigenvectors for the two boundary conditions give (2). The Neumann zero mode gives an infinite upper bound, so we also use the maximum row sum. For $`k\ge2`$ the harmonic number $`H_k=\sum_{i=1}^k1/i`$ satisfies $`H_k<\log(k+1/2)+0.6`$. Check $k=2$ directly, then use the midpoint estimate for the convex function $1/x$. The central row sum gives $`\exp(\lambda_1^0)\le e^{1.2}(n/2)^2<5n^2/6`$.

Combine this result with $`\sum_{i=1}^{b-1}[4\sin^2(i\pi/(2b))]^{-1}=(b^2-1)/6`$, obtained by differentiating the logarithmic derivative of the sine product for $`\sin(2b u)`$ and taking $`u\to0`$, to get

$$
\sum_j 1/z_j<n^2,\quad
\sum_j 1/(4-z_j)\le(m^2-1)/6,\quad
\sum_j 1/\sin^2\theta_j<1.2 n^2 .
\tag{3}
$$

The last estimate uses $`1/\sin^2\theta=1/z+1/(4-z)`$. At most $(n+1)/2$ modes satisfy $`z_j<2`$.

## 2. Positive weights and the endpoints of the inverse

Fix $`z=z_j`$ and $`\theta=\theta_j`$. Write $T$ for the Toeplitz matrix formed from Fourier coefficients. In particular, set

$$
w(x)=\frac{\log x-\log z}{x-z}=\int_0^\infty\frac{db}{(x+b)(z+b)},\qquad
f(x)=1/w(x)=\int_0^1 x^s z^{1-s}\,ds,
\quad W=T_{[0,m]}(w),\quad Q=W^{-1}.
$$

The function $w$ is integrable, and $Q$ is positive definite with $`\|Q\|_2\le4`$. The off-diagonal entries of $Q$ are nonpositive and all its row sums are nonnegative. Moreover, for $`s=\pm1`$ set $`D^{(s)}=Q(e_0+s e_m)`$. The first half of the interior entries satisfies

$$
D^{(s)}_1\le D^{(s)}_2\le\cdots\le D^{(s)}_{\lfloor m/2\rfloor}\le0 .
\tag{4}
$$

**Proof.** Write $`-b_k,\ k\ge1`$ for the off-diagonal coefficients of the doubly infinite $T(f)$. The sequence $`b_k`$ is nonnegative, decreasing and convex. Indeed, for $`0<s<1`$, $`x^s`$ is a positive mixture of $x/(x+t)$, as seen by substituting $t=xu$ in $`\int_0^\infty x t^{s-1}/(x+t)\,dt`$. The Fourier coefficient of $`(x+t)^{-1}`$ at index $k$ is

$$
\frac{\rho(t)^{|k|}}{\sqrt{t(t+4)}},\qquad \rho(t)=(2+t-\sqrt{t(t+4)})/2\in(0,1)
$$

so $`b_k`$ is a positive mixture of exponential sequences. Since $f(0)=0$, the sum $`2\sum b_k`$ equals the diagonal entry. This also follows using Abel means of the Fourier series.

First take $`T(f)+\delta I,\ \delta>0`$ and eliminate the coordinates outside $`[0,m]`$. The resulting Schur complement is $`Q_\delta=T_{[0,m]}(1/(f+\delta))^{-1}`$, which converges to $Q$ as $`\delta\downarrow0`$. The eliminated block has a nonnegative inverse. After extracting the diagonal we subtract a nonnegative matrix whose row sums are strictly less than the diagonal entries, so the Neumann series applies. Hence $`Q_\delta`$ has nonpositive off-diagonal entries and nonnegative row sums, since the exterior harmonic extension of the interior value 1 takes values between 0 and 1. Also $`Q_\delta\le T_{[0,m]}(f)+\delta I`$.

Prescribe $`e_0+s e_m`$ in the interior. Write the exterior harmonic extension as $`g_k`$ on the left at $-k$ and $`s g_k`$ on the right at $m+k$. For both signs $`g_k\ge0`$. We have shown the case $s=+1$ above. For $s=-1$ the left-half equations have off-diagonal entries $`-b_{|i-k|}+b_{m+i+k}\le0`$, increased diagonal entries and right-hand side $`b_i-b_{m+i}\ge0`$, so the same series applies. Therefore for $`1\le j\le m/2`$ the quantity

$$
-(Q_\delta(e_0+s e_m))_j
=b_j+s b_{m-j}+\sum_{k\ge1}g_k(b_{j+k}+s b_{m-j+k})
$$

is nonnegative and nonincreasing in $j$. We used convexity for $s=+1$ and monotonicity for $s=-1$. Taking the limit gives (4).

Set $`P=Q_{00}`$ and $`H=D^{(s)}_0=P+sQ_{0m}`$. The row-sum properties imply $`\|Qe_0\|_1\le 2P`$ and

$$
\sum_{j=1}^{\lfloor(m-1)/2\rfloor}|D^{(s)}_j|\le P-|Q_{0m}|\le H .
\tag{5}
$$

Here we used reflection symmetry of $Q$ and the triangle inequality. For the endpoint values we have

$$
\frac{z}{2+1/m}\le H\le F(z):=\int_0^1 2^s z^{1-s}\,ds\le 3,\qquad P\le3 .
\tag{6}
$$

For the upper bound evaluate $`Q\le T_{[0,m]}(f)`$ on $`(e_0+s e_m)/\sqrt2`$ and apply Jensen's inequality to the concave function $`x^s`$ with weight $`1+s\cos(mu)`$. The exponent is independent of the endpoint sign. The weighted mean of $x$ is 2. For the lower bound use $`H\ge1/(W_{00}+sW_{0m})`$ with the same unit vector. Substituting $`b=2\cosh y-2`$ into the Fourier coefficients above gives

$$
W_{0k}=\int_0^\infty\frac{e^{-ky}}{z+2\cosh y-2}\,dy .
$$

It follows that $`W_{0m}\le1/(mz)`$ and $`W_{00}=\int_0^1 2\,du/[z+(4-z)u^2]\le2/z`$.

## 3. Controlling the endpoint values under perturbation

Let $`\alpha=a n^3\le1/20`$ and denote the eigenvalue of the unit eigenvector $v$ by $`\lambda_j(a)`$. The ordering of the matrices gives $`\lambda_j^0+a\le\lambda_j(a)\le\lambda_j^0+na`$, so $`\|(C_n-\lambda_j^0)v\|_2\le\alpha/n^2`$. Extend $v$ by zero outside $`1,\ldots,n`$ and set

$$
d_i=v_{i-1}+v_{i+1}-2\cos\theta\,v_i\qquad(0\le i\le m)
$$

Since $`(z-x)w(x)=-\log x+\log z`$, convolution with the finite sequence gives the exact identity

$$
Wd=L e_0+R e_m+E,\qquad E_0=E_m=0,\qquad \|E\|_2\le\alpha/n^2.
$$

We have $`d_0=p,\ d_m=q`$. Solving the difference equation from the left gives

$$
v_i=\sum_{k=0}^{i-1}d_k\frac{\sin((i-k)\theta)}{\sin\theta}.\tag{7}
$$

The reflected formula holds as well. Compute each entry from the nearer end. With $`b=\lceil n/2\rceil`$ we use at most $b$ entries of $d$ at each end. The 1-norm of this part of $QE$ is at most $`4\sqrt b\,\alpha/n^2\le2.88\alpha n^{-3/2}`$. Also $`\sum_{i=1}^n\min(i,m-i)^2\le0.31^2n^3`$ follows by summing squares separately for even and odd lengths. Thus the 2-norm of the contribution of $QE$ in (7) is at most $`0.9\alpha`$.

Set $`\eta=\max(|L|,|R|)`$ and $`\Delta=||L|-|R||`$. The 1-norm of the portion of $`Q(Le_0+Re_m)`$ used at each end is at most $`2P\eta`$. Indeed the endpoint contributes at most $`(P+|Q_{0m}|)\eta`$, and the sum of absolute values over the following half is at most $`(P-|Q_{0m}|)\eta`$ by the same argument as (5). Thus

$$
1\le0.62 n^{3/2}P\eta+0.9\alpha,\qquad P\eta\ge1.53 n^{-3/2}.
$$

In $qR-pL=ac$ the terms containing $`Q_{0m}`$ cancel. Hence

$$
P\Delta\le\frac{\alpha}{n^3(|L|+|R|)}+\frac{4\alpha}{n^2}.
$$

Using $`P\le3`$ and $`|L|+|R|\ge\eta`$ here gives $`\Delta<0.09\eta`$. Applying $`|L|+|R|\ge1.91\eta`$ once more gives $`\Delta<0.06\eta`$ and $`P\Delta\le1.76\alpha n^{-3/2}`$. In particular both endpoint denominators are nonzero for every mode.

Choose $`L>0`$ and write $`s=\operatorname{sign}R`$ and $`A=(|L|+|R|)/2`$. Split $d$ into the two reflection parities. The terms other than $QE$ give $`A D^{(s)}+[(|L|-|R|)/2]D^{(-s)}`$. By (5) the 1-norm at each end is at most $`2HA+P\Delta`$. Thus $`1\le0.31 n^{3/2}(2HA+P\Delta)+0.9\alpha`$ implies $`HA\ge1.48n^{-3/2}`$. We obtain

$$
0.97H/A^2\le h_j\le1.10F(z)/\eta^2,\qquad
\eta^{-2}\le\frac{4(13/18)P^2n}{(1-0.9\alpha)^2\sin^2\theta}.
\tag{8}
$$

For the first lower bound, the quadratic form in $(pL+qR)/2$ excluding $QE$ equals $`H A^2+(P-sQ_{0m})\Delta^2/4`$. The error is at most $`4\alpha A/n^2`$, and $`L^2R^2\le A^4`$. For the upper bound use $F(z)$ to bound both eigenvalues $`P\pm Q_{0m}`$ from above. With $`t_*=\min(|L|,|R|)/\eta\ge0.94`$, the coefficient multiplying $`F(z)/\eta^2`$ is

$$
\frac{1+t_*^2}{2t_*^2}\left(1+\frac{4\alpha}{1.53\,t_*\sqrt n}\right)<1.10 .
$$

For the final upper bound in (8), estimate the 2-norm at each end using the convolution in (7). The triangle inequality for the part excluding $QE$ gives

$$
(1-0.9\alpha)^2\le 2(2P\eta)^2 \frac{\sum_{i=1}^b\sin^2(i\theta)}{\sin^2\theta}.
$$

Writing $`\phi=\min(\theta,\pi-\theta)`$, the sum in the numerator equals $`(2b+1)/4-\sin((2b+1)\phi)/(4\sin\phi)`$. When the second term increases the sum, $`\phi\ge\pi/(2b+1)`$ and hence $`\sin\phi\ge3/(2b+1)`$. In either case the sum is at most $`(2b+1)/3\le(n+2)/3`$, and $`2(n+2)/(3n)\le13/18`$.

## 4. Comparing the lowest eigenmode with all other modes

Jensen's inequality for $`\exp(-x)`$ gives

$$
2-2c=\int (2-2\cos u)\left|\sum_{k=1}^n v_k e^{\mathrm{i}ku}\right|^2\frac{du}{2\pi}
\ge\exp(-v^\mathsf{T}C_n v)\ge z\,e^{-\alpha/n^2}.
\tag{9}
$$

First consider $j=n$. Equation (2) gives $`\pi/m\le\epsilon=\pi-\theta\le\pi/n`$. Since $`z\ge4-\pi^2/n^2`$, we have $`c\le-0.99`$ and, by (6), $`H\ge2n/m`$ using $`\pi^2/n^2\le 2/m`$. Project $v$ orthogonally onto the subspace with reflection parity $s$ and use $`v^{(s)}=(v+sR_0 v)/2`$. The corresponding $d$ becomes $`A D^{(s)}+Q(E+sR_0 E)/2`$. Here $`R_0`$ denotes reflection at the appropriate length, and projection cannot increase the error norm.

For $`i\le m/2`$ multiply the main term in (7) by $`(-1)^{i-1}`$ to obtain

$$
A\left[H\frac{\sin(i\epsilon)}{\sin\epsilon}
+\sum_{k=1}^{i-1}(-1)^k D^{(s)}_k\frac{\sin((i-k)\epsilon)}{\sin\epsilon}\right].
$$

The sum in brackets is nonnegative. For $`k\ge1`$ we have $`(i-k)\epsilon\le\pi/2`$. By (4) this is an alternating sum starting with a positive term and with nonincreasing absolute values. Set $`u_n=1-\pi^2/(8n^2)`$. The bound $`i\pi/m\le i\epsilon\le\pi/2+\pi/(2n)`$ gives $`\sin(i\epsilon)\ge u_n\sin(i\pi/m)`$. Applying the same estimate from both ends and using $`\sum_{i=1}^n\sin^2(i\pi/m)=m/2`$ yields

$$
1\ge \|v^{(s)}\|_2\ge A H\frac{nu_n}{\pi}\sqrt{m/2}-0.9\alpha .
$$

Hence by (8) this single term of (1) satisfies

$$
-c_n h_n\ge\frac{0.99\cdot0.97}{(1+0.9\alpha)^2}\frac4{\pi^2}
\left(\frac{n u_n}{m}\right)^2 n^3>0.331\, n^3 .
\tag{10}
$$

To bound the magnitude of the remaining negative contributions we use the scalar inequality

$$
\frac{1-z/2}{1-z/4}F(z)^3\le0.04+2.5 z\qquad (0<z\le2).
\tag{11}
$$

Indeed, let $`t=(z/2)^{1/16}`$. The trapezoidal upper bound on the integral of a convex function gives $`F(z)\le G(t)/16`$ with $`G(t)=(1+t)\sum_{j=0}^{15}t^j`$. It therefore suffices to prove nonnegativity of

$$
P_*(t)=16^3(2-t^{16})(1+125t^{16})-50(1-t^{16})G(t)^3
$$

All 65 coefficients of $`(1+x)^{64}P_*(x/(1+x))`$ are positive, with minimum 8142. The included integer verification script checks this. The case $t=1$ follows directly.

By (9), $`c_j\le (1-z_j/2)_++z_j\alpha/(2n^2)`$. When $`c_j>0`$ we have $`z_j\le2e^{\alpha/n^2}<2.001`$, and $`F(z_j)\le(2+z_j)/2`$ yields $`F(z_j)^3/[2(1-z_j/4)]<9`$. Combining (3), (6), (8) and (11) with $`\sin^2\theta=z(1-z/4)`$ gives

$$
\frac{\sum_{c_j>0} c_jh_j}{n^3}
\le \frac{4(13/18)\cdot1.10}{(1-0.9\alpha)^2}
\left(0.04+2.5\frac{n+1}{2n^2}+\frac{9\alpha}{n^3}\right)
<0.290 .
$$

In the error term we counted all $n$ modes. Together with (10), this shows that the right-hand side of (1) exceeds $`0.041\,n^3`$, proving the claim.
