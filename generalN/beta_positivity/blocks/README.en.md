# A lemma for verifying intermediate sizes in blocks

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html)

Start with §1 of the [finite-sum formula](../../claude_beta_star/report.en.md). Set $`n=N-1,\ s=2\beta`$.
Using the finite set of inequalities checked in [check_blocks.py](check_blocks.py), we prove the following result.

$$
2^{10}\le n\le 2^{34},\quad 0\le s\le 236/512
\quad\Longrightarrow\quad
\frac{c_N(\infty,\beta)}{n^{1+\beta}}>\frac1{32}.
$$

Each check covers an entire rectangle in $`n`$ and $`s`$. We avoid approximation errors from matching a piecewise function to grid points by defining both the grid function and the piecewise function on the same interval and proving their ordering.

## 1. Two monotone solutions and the jump at the entrance

Count from the exit, with $`p=N-i=1,\ldots,n`$, and put the original $`u,v`$ in this order as well.
Set $`\eta=1/n,\ A_p=(p\eta)^{-s},\ B_p=(\max(1,p-1)\eta)^{-s}`$,
with $`r=\eta\sum_p A_p,\ t=\eta\sum_p B_p=r-\eta+\eta^{1-s}`$.
Define the mean-zero functions $`f,z`$ by

$$
(\mathcal L_n f)_p=\eta\sum_{q\ne p}(|p-q|\eta)^{-s}(f_p-f_q),
\qquad
\mathcal L_n f=1-A/r,\qquad \mathcal L_n z=1-B/t
$$

The Laplacian of a complete graph has a unique solution with zero mean for these data. With $`\bar p=n+1-p`$, up to additive constants we have

$$
n^{1-s}v_p=f_p,\qquad
n^{1-s}n u_p=f_p-z_{\bar p}+\frac n t\,\mathbf 1_{p=n}.
$$

Apply $`\mathcal L_n`$ to the second right-hand side.
At $`p<n`$ the term $`B_{\bar p}/t`$ cancels the jump contribution.
At $`p=n`$ we have $`B_1+n(r-\eta)=nt`$, giving $`n\mathbf 1_{p=n}-A_p/r`$ overall.

Both $`f,z`$ are nondecreasing. In fact, take $`\Delta f_i=f_{i+1}-f_i`$ and write
$`a_j=\eta(j\eta)^{-s},\ H_i=\sum_{j=1}^i a_j`$. Taking differences and rearranging the sum gives

$$
\Delta(\mathcal L_n f)_i=(H_i+H_{n-i})\Delta f_i
-\sum_{k<i}(a_{i-k}-a_i)\Delta f_k
-\sum_{k>i}(a_{k-i}-a_{n-i})\Delta f_k .
$$

The matrix $`M`$ on the right has nonpositive off-diagonal entries. Since $`\Delta`$ is an isomorphism from the mean-zero subspace onto $`\mathbb R^{n-1}`$, all eigenvalues of $`M`$ are positive. Choosing $`\lambda`$ larger than both the largest eigenvalue and the largest diagonal entry makes $`I-M/\lambda`$ entrywise nonnegative with spectral radius below 1. Hence the geometric series gives $`M^{-1}\ge0`$ entrywise. Both right-hand sides are nondecreasing, proving the claim.

## 2. Enclosing the grid solution on the same interval

Write the rectangle as $`\ell=2^{-b}\le\eta\le h=2^{-a},\ \sigma\le s\le S`$. Take $`x,y\in(0,1]`$ and $`p=\lceil nx\rceil,\ q=\lceil ny\rceil,\ X=p\eta,\ Y=q\eta`$. Extend the functions by $`f(x)=f_p,\ z(x)=z_p`$ and similarly for the others. We use the following coefficient bounds.

$$
r_-=\frac1{1-\sigma}
-\left(\frac1{1-\sigma}-\frac12\right)h^{1-\sigma}
\le r\le r_+=\frac1{1-S},\qquad
r_-\le t\le t_+=r_++h^{1-S}.
$$

The upper bound follows by comparing a right-endpoint sum with the integral. For the lower bound use $`r(s)\ge r(\sigma)`$ and bound the integral of the convex function $`x^{-\sigma}`$ on $`[\eta,1]`$ from above by the trapezoidal sum. This gives
$`r(\sigma)\ge\int_\eta^1 x^{-\sigma}dx+\eta(\eta^{-\sigma}+1)/2`$.
Also, by $`x\le X\le\min(1,x+h)`$ and $`\max(\eta,X-\eta)\ge\max(\ell,x-h,x/2)`$,

$$
\begin{split}
\min(1,x+h)^{-\sigma}&\le A_p\le\max(\ell,x)^{-S},\\
\max(h,x)^{-\sigma}&\le B_p\le\max(\ell,x-h,x/2)^{-S}.
\end{split}
$$

Substitution gives the lower and upper bounds $`g_+,g_-`$ for the right-hand side $`g=1-A/r`$ or $`1-B/t`$. Both bounds are nondecreasing functions of $`x`$.

Consider the following operator on all piecewise functions.

$$
(TF)(x)=F(x)+\int_0^1 K(x,y)(F(x)-F(y))\,dy,\qquad
K(x,y)=\big(\max(1,|p-q|)\eta\big)^{-s}-1\ge0.
$$

For a mean-zero grid solution we have $`Tf=1-A/r,\ Tz=1-B/t`$. Use the same formula for $`K`$ within a single grid cell. Taking the minimum on the common refinement of the grid and the verification partition shows that $`TF\ge0`$ implies $`F\ge0`$. Thus piecewise functions satisfying $`TU\ge g,\ TV\le g`$ bound the true solution between $`V`$ and $`U`$.

Setting $`d=|x-y|,\ D=\max(1,|p-q|)\eta`$, even within a single cell we have

$$
\max(d/2,d-h)\le\max(\eta,d-\eta)\le D\le\min(1,d+h).
$$

This gives lower and upper bounds on $`K`$.

$$
K_-(d)=\min(1,d+h)^{-\sigma}-1,\qquad
K_+(d)=\max(d/2,d-h)^{-S}-1.
$$

Treat the upper bound at $`d=0`$ as an integrable singularity. Both bounds are nonincreasing in distance. For the integrals from 0 to $`d`$, take $`v=\min(d,1-h)`$ to obtain

$$
P_-(d)=\frac{(v+h)^{1-\sigma}-h^{1-\sigma}}{1-\sigma}-v,\qquad
P_+(d)=
\begin{cases}
2(d/2)^{1-S}/(1-S)-d & d\le2h,\\
(h^{1-S}+(d-h)^{1-S})/(1-S)-d & d\ge2h .
\end{cases}
$$

Let $`I_i=(L_i,H_i]`$ be the verification partition. The proposed upper barrier $`U`$ is a nondecreasing step function. For every $`i`$ verify

$$
U_i+\sum_{j<i}(U_i-U_j)\int_{I_j}K_-(|H_i-y|)\,dy
+\sum_{j>i}(U_i-U_j)\int_{I_j}K_+(|H_i-y|)\,dy
\ge g_+(H_i)
$$

For $`x\in I_i`$ the positive terms on the left are bounded below by $`H_i`$ and the negative terms on the right by $`H_i`$. Within a block the difference vanishes, giving $`TU\ge g`$. For the lower barrier $`V`$ replace $`H_i`$ by $`L_i`$, replace $`K_-,K_+`$ by $`K_+,K_-`$ respectively and use $`g_-(L_i)`$ for the right-hand side. Reverse the inequality. This gives $`TV\le g`$. At $`x=0`$ use the right limit.

In the code, weights computes these integrals and barriers checks $`f^-\le f\le f^+,\ z^-\le z\le z^+`$. Candidate generation can stop after finitely many iterations. No convergence rate is assumed.

## 3. Normalizing the coefficient and bounding the weights

For $`X<Y`$ set $`D=Y-X,\ B=1-\beta,\ e=1-S/2,\ E=1-\sigma/2`$ and define

$$
G(u)=\frac{[u(u+D)]^B}{B},\qquad
g_D(u)=G'(u)=(2u+D)[u(u+D)]^{-\beta},\qquad
J(X,Y)=D^B(XY)^{-\beta}.
$$

By the [triangle-sum identity](../../claude_beta_star/report.en.md) in §2, the positive and negative parts $`W^+,W^-`$ of the normalized interior weight $`W=W_{N-q,N-p}/n^{2-3\beta}`$ satisfy

$$
W^+=D^{-\beta}\eta\sum_{m=n-q+1}^{p-1}g_D(m\eta),\qquad
W^-=D^{-\beta}\eta\sum_{m=p}^{n-q}g_D(m\eta),\qquad W=W^+-W^- .
$$

Empty sums are zero. For $`X=Y`$ put $`W=J=0`$.
With $`F=f(y)-f(x),\ Z=z(1-x)-z(1-y)`$ both are nonnegative away from the endpoints, and $`1-x`$ falls in the cell of $`\bar p`$. Thus the finite sum equals the following integral exactly.

$$
\begin{aligned}
\frac{c_N}{2 n^{1+\beta}}
={}&\int_{0<x<y<1} \left(WF(F+Z)+\frac{J}{r}(2F+Z)\right)\,dx\,dy\\
&+\frac1t\int_0^1 W(X,1)(f_n-f(x))\,dx
+\frac1{rt}\int_0^1 J(X,1)\,dx .
\end{aligned}
$$

Choose a symmetric partition about $`x\mapsto1-x`$. For $`i\le j`$ with $`x\in I_i,\ y\in I_j`$, the lower bound on $`F`$ is $`\max(0,f^-_j-f^+_i)`$ and the upper bound is $`f^+_j-f^-_i`$. Bound $`Z`$ similarly by reversing the indices and the order of subtraction.

### 3.1. Interior weights

For $`u\in[m\eta-\eta,m\eta]`$ we have $`g_D(m\eta)\le g_D(u)+2h u^{-s}`$. For $`u\in[m\eta,m\eta+\eta]`$ we have $`g_D(m\eta)\ge g_D(u)-2h u^{-s}`$. Both follow from monotonicity of the denominator and the range of the numerator. With $`C=2h/(1-S)`$, bound the sum of $`W^-`$ using the integral of $`[X-\eta,1-Y]`$ and that of $`W^+`$ using the integral of $`[1-Y+\eta,X]`$.

Denote the block endpoints by $`P=L_i,\ p'=H_i,\ Q=L_j,\ q'=H_j`$ and set $`[v]_+=\max(0,v)`$. Evaluating $`G`$ at the integration endpoints and using the range of each factor gives

$$
\begin{split}
W^-&\le D^{-\beta}
\left[\frac{((1-P)(1-Q))^e-([P-h]_+[Q-h]_+)^E}{e}+C\right]_+,\\
W^+&\ge \min(1,q'-P+h)^{-\sigma/2}
\left[\frac{(PQ)^E-(\min(1,1-P+h)\min(1,1-Q+h))^e}{E}-C\right]_+ .
\end{split}
$$

In the first formula the numerator bound is nonnegative when the sum for $`W^-`$ is nonempty. Use the second formula only when the quantity in parentheses is positive, in which case $`X>1-Y+\eta`$ follows. For a block pair containing $`X=Y`$, as for $`i=j`$, the lower bound on $`F,Z`$ vanishes, so the pair contributes no positive lower bound.

To bound the integral of $`D^{-\beta}`$ in the negative term from above, denote the block widths by $`w_i=H_i-L_i,\ w_j=H_j-L_j,\ w=\max(w_i,w_j)`$ and use the following factors, each multiplied by $`w_iw_j`$.

- If $`i<j`$, use $`A=(w/2)^{-S/2}/e`$. Integrate $`(|x-y|/2)^{-S/2}`$ over the longer interval and bound it by placing the other point at the interval endpoint. For $`\delta=[Q-p']_+>0`$, the quantity $`\max(\delta-h,\delta/2)^{-S/2}`$ is another upper bound, so take the smaller one.
- If $`i=j`$, use $`A/(1+e)`$. This is the integral of the same function over the triangle divided by $`w^2`$.

For the jump term $`Y=1`$ gives $`W^-=0`$. If $`X<1`$,

$$
W(X,1)\ge(1-P)^{-\sigma/2}
\left[\frac{P^E-h^e}{E}-C\right]_+ .
$$

With final block index $`m`$ the lower bound on $`f_n-f(x)`$ is $`\max(0,f^-_m-f^+_i)`$. This bound vanishes in a block containing $`X=1`$, so the product estimate still holds.

### 3.2. Exit weights

Set $`X_+=\min(1,p'+h),\ Y_+=\min(1,q'+h)`$ to obtain

$$
J(X,Y)\ge[\delta-h]_+^E(X_+Y_+)^{-\sigma/2},
\qquad
J(X,1)\ge(1-X_+)^E X_+^{-\sigma/2}.
$$

Substitute these bounds in the normalized formula. In the code, neg bounds the magnitude of the negative contribution to the double integral from above. The lower bounds pos and ex cover the positive interior and exit terms, and ij and ej cover the interior and exit jump terms. The final test is $`2(\mathrm{pos}+\mathrm{ex}+\mathrm{ij}+\mathrm{ej}-\mathrm{neg})>1/32`$.

## 4. Computational assumptions and reproduction

With Python 3 and NumPy, run the following from the repository root.

~~~sh
python generalN/beta_positivity/blocks/check_blocks.py
~~~

- Verification assumes standard IEEE 754 binary64 arithmetic with rounding to nearest, comparisons, and nonnegative sums that add each term once. No accuracy assumption is needed for the matrix products used to generate candidates or the transcendental functions used to propose a partition. Round the actual partition to multiples of $`2^{-52}`$ and check strict ordering and reflection symmetry. Adding and subtracting partition endpoints, widths, distances and $`h,\ell`$ is exact on this grid.
- The functions lo and hi widen an arithmetic result $`x`$ to $`x\mp2^{-50}|x|`$. With unit roundoff $`2^{-53}`$ this encloses the result even after rounding the widening operation. Handle zero exactly and treat floating-point exceptions as errors. Use monotonicity for nonnegative products and quotients, reversing the endpoints of the subtrahend for differences.
- The power routine reads the bits of a dyadic exponent from the least significant end and forms one-sided bounds by multiplication and square roots. Square each proposed square root with opposite rounding to verify the comparison. For negative powers reverse the direction for the positive exponent and take the reciprocal.
- Each nonnegative sum in total has at most $`2^{20}`$ terms. Accumulating relative addition errors even along the longest path gives $`(1-2^{-53})^{-2^{20}}-1<2^{-30}`$, so multiplication by $`1\pm 2^{-30}`$ followed by outward rounding suffices.
- Split the interval $`[0,224]`$ of $`512s`$ into nine common parts for all $`10\le\log_2 n\le34`$. Split $`[224,236]`$ into three parts for $`10\le\log_2 n\le18`$ and five for $`18\le\log_2 n\le34`$. Both neighboring checks include each boundary.

All 17 regions passed. The smallest displayed value was 0.03678059 at $`18\le\log_2 n\le34,\ 235\le512s\le236`$. The decision compares the lower bound before display rounding with the exact value $`1/32`$.
