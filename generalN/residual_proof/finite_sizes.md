# Certificates for continuous gradient intervals at fixed size

**English** · [日本語](../../ja/generalN/residual_proof/finite_sizes.md) · [Project overview](../../README.md)

This appendix describes the two checks in [sizes.py](sizes.py). Let $`n=N-1,\ a=d/J,\ \beta=1`$. See the [main report](report.md) for the outputs and how the intervals fit together.

| Call | Internal sites | Certificate |
|---|---:|---|
| `case(n,32)` | $`13\le n\le540`$ | For $`0<an\le32`$, a rigorous lower bound on $`\Delta F/a`$. We check for each $n$ that the bound exceeds $0.01$. |
| `case(n,0,True)` | $`13\le n\le211`$ | The leading term $m$ and upper bounds on the residual coefficients, for use on $`[0.1,4]`$ and $`[4,\infty)`$. |

The second call ignores its second argument, 0. Both checks use the same proof of the rounding bounds. The error estimates below cover $`13\le n\le1024`$. We claim computational results only for the sizes in the table.

## 1  The criterion and two directions

Let $`X=\operatorname{diag}(1,\ldots,n),\ x=X-(n+1)I/2`$ and let $C$ be the real symmetric matrix with zero diagonal and off-diagonal entries $`C_{ij}=1/|i-j|`$. Set $`K=C+ax,\ t_i=1/i,\ R=t^\mathsf T t,\ \alpha=1/(2R),\ T=tt^\mathsf T/R,\ E=e_1 e_1^\mathsf T`$. With the reversal matrix $`J_0`$ write $`Z'=J_0 Z J_0`$ and $`\bar Z=Z-(\operatorname{tr}Z/n)I`$. The map $`\operatorname{off}`$ sets the diagonal to zero. Matrix norms and inner products are Frobenius unless otherwise specified.

$$
 s_e=E+E',\qquad s_f=T+T',\qquad
 s_b=E'-E,\qquad s_d=T'-T,\qquad s_v=s_d+s_b/2 .
$$

The sources $e,f$ are even under reflection and $b,d,v$ are odd. We identify subscripts with the corresponding sources. For instance, when $s=e$ we use $`\bar s`$ to mean $`\bar s_e`$. Choose a skew-symmetric matrix $`A_s`$ satisfying

$$
 M_s=\bar s+[K,A_s],\qquad \operatorname{diag} M_s=0
$$

The diagonal condition is independent of $a$. Denote the orthogonal projection onto the space of off-diagonal parts of real symmetric matrices commuting with $K$ by $`\Pi`$. For any traceless real symmetric matrix commuting with $K$, say $Y$, we have $`\langle Y,s\rangle=\langle\operatorname{off}Y,M_s\rangle`$. Thus $`\Pi M_s`$ is independent of the choice of $`A_s`$.

The following matrices are multiples of the off-diagonal parts of $K$ or $`K^2`$.

$$
 Q_b=Q_d=\alpha a C,\qquad Q_v=3\alpha a C/2,\qquad
 Q_e=Q_f=\frac{\alpha}{n-1}\operatorname{off}(K^2).
$$

Write $`R_s=M_s-Q_s=R_{s,0}+aR_{s,1}`$. Choose $`A_s`$ independently of $a$. Since $`x^2`$ is diagonal, the off-diagonal part is at most linear in $a$. Set $`A_v=A_d+A_b/2`$.

Equations (1) and (2) in [§§1–2 of the earlier finite-gradient proof](../toeplitz_proof/finite.md) give

$$
\begin{aligned}
 \frac{\Delta F}{a}
 &=m+\frac{\langle\Pi R_f,\Pi R_v\rangle
            -\frac12\langle\Pi R_e,\Pi R_d\rangle}{a},\\
 m&=\frac{5n-4}{R^2(n-1)}\sum_{i=1}^n\frac{H_{i-1}}{i^2},
 \qquad H_j=\sum_{\ell=1}^j\frac1\ell,\quad H_0=0 .
\end{aligned}\tag{1}
$$

This identity holds for every $`n\ge2`$. The earlier lower bound on $n$ was used for uniform numerical bounds on the leading term and residuals. Here we compute $m$ directly as a rational number for each $n$. The earlier decomposition along $K$ alone had coefficient $`m_1`$. Including the direction from $`K^2`$ gives a different coefficient $m$.

Choosing each $`A_s`$ with the same reflection parity as its source makes $`R_{s,0}`$ share that parity and $`R_{s,1}`$ have the opposite parity. We do not assume that $`\Pi`$ commutes with reflection.

## 2  Eigenvalue gaps for solving the odd sources exactly

For the small-gradient check and sources $b,d$, we impose

$$
[C,A_s]=-\bar s\tag{2}
$$

exactly on a skew-symmetric matrix. To bound the distance from an approximate solution to the exact one, we bound the gap between eigenvalues of opposite reflection parity from below.

Let $S$ be the unit lower shift and $`P=S-S^\mathsf T`$. Define $Y$ by the subdiagonal $`Y_{i+1,i}=i`$, superdiagonal $-i$ and zeros elsewhere. Write $`t'=J_0t`$. Direct multiplication gives

$$
\begin{aligned}
 [C,P]&=e_1t^\mathsf T+te_1^\mathsf T
            -e_nt'^\mathsf T-t'e_n^\mathsf T,\\
 [C,Y]&=2I+S+S^\mathsf T-n(e_nt'^\mathsf T+t'e_n^\mathsf T).
\end{aligned}
$$

In the second identity the interior terms for $`i<j,\ j-i\ge2`$ cancel by $(j-i+1)/(j-i+1)-(j-1-i)/(j-i-1)=0$. The missing boundary terms give the final rank-two matrix.

Since $C$ and $`J_0`$ commute, take a real orthonormal joint eigenbasis $`v_i`$. Denote the eigenvalues by $`\lambda_i,\sigma_i`$ and put $`p_i=e_1^\mathsf Tv_i,\ L_i=t^\mathsf Tv_i,\ c_i=v_i^\mathsf T S v_i`$. Evaluating the second identity on $`v_i`$ gives $`n p_iL_i=1+c_i`$. The sine basis gives the eigenvalues of $`(S+S^\mathsf T)/2`$ as $`\cos(j\pi/(n+1))`$ for $`j=1,\ldots,n`$. Thus

$$
 n p_iL_i\ge1-\cos\frac{\pi}{n+1}
 =2\sin^2\frac{\pi}{2(n+1)}
 \ge \frac{2}{(n+1)^2}.
$$

Hence $`p_i\ne0,\ q_i=L_i/p_i>0`$. When $`\sigma_i=-\sigma_j`$ the first identity gives

$$
 (\lambda_i-\lambda_j)v_i^\mathsf TPv_j=2p_i p_j(q_i+q_j).
$$

Using $`\|P\|_{\mathrm{op}}\le2`$ and the arithmetic–geometric mean inequality gives

$$
 |\lambda_i-\lambda_j|
 \ge 2\sqrt{(p_iL_i)(p_j L_j)}
 \ge\frac{4}{n(n+1)^2}>\frac4{(n+1)^3}.\tag{3}
$$

Thus for a real symmetric matrix $Z$ odd under reflection, $`[C,U]=-Z`$ has a real skew-symmetric solution odd under reflection with

$$
 \|U\|\le\frac{(n+1)^3}{4}\|Z\|. \tag{4}
$$

Indeed, set entries of equal parity to zero and entries of opposite parity to $`-Z_{ij}/(\lambda_i-\lambda_j)`$. Bound (4) is independent of numerical eigenvalue accuracy.

## 3  Conversion to integers and verification of products

### Interpretation of integer matrices

From now on set $`B=2^{18},\ D=B^3=2^{54}`$. The integer matrix $W$ in the code represents the real matrix $W/D$. For $C$ the corresponding integer matrix is $`c=\lfloor DC\rfloor`$. All floors are entrywise and apply equally to negative values.

NumPy eigendecomposition, candidate construction and diagonal correction serve only to propose integer matrices. We extract the skew-symmetric part and the required reflection parity, convert only the upper triangle to integers, and subtract its transpose to form a skew-symmetric matrix $W$. Before conversion we check finiteness and absolute entry values $`<1.99`$. After conversion we check reflection parity and the three conditions below.

$$
 |W_{ij}|\le2D,\qquad
 \max_j\sum_i|W_{ij}|\le6D,\qquad |(i-j)W_{ij}|\le8D .\tag{5}
$$

For the column sums divide each absolute value by 1024 and round up before summing and comparing with $6D/1024$. For the final condition first divide the bound $8D$ by $`\max(1,|i-j|)`$ and then compare. Thus the checks themselves fit in signed 64-bit integers.

### Computing products

`split` decomposes an entry $v$ as $`uB^2+wB+l`$. The two low digits have absolute values at most $B/2$ and the high digit at most $2B$. Represent both factors this way and denote the coefficient of $`B^{4-k}`$ in the digit matrix products by $`D_k`$ for $`0\le k\le4`$. The sum of absolute products in one dot product of a pair of digit matrices is at most $`1024(2B)^2=2^{48}`$. Since all values are integers, the products, partial sums and final sum are exact in binary64 floating point. Convert each dot product back to an integer before combining terms of the same degree. At most 3 pairs contribute to each degree.

`product` combines the terms in the order

$$
 D_0 B+D_1+
\left\lfloor\frac{D_2+\left\lfloor(D_3+\lfloor D_4/B\rfloor)/B\right\rfloor}{B}\right\rfloor
$$

Discarding the lowest remainder at each digit gives exactly $`\lfloor cW/D\rfloor`$. For the leading product, the highest digit of $c$ is at most $B$. By (5) the absolute column sum of the highest digit of $W$ is at most $6B+1024$. Thus $`|D_0 B|`$ is bounded by $`B^2(6B+1024)<7D`$, and the subsequent additions fit in 64 bits. The same argument applies with a column bound of $8D$ by replacing $7D$ with $9D$.

### Commutators and sources

To convert $T$ to integers, divide $`\lfloor D/R\rfloor`$ by $ij$ and take the floor. Represent $E$ exactly. For even sources subtract $`\lfloor2D/n\rfloor`$ from the diagonal. The entrywise error between the code’s integer matrix $`s_{\rm int}`$ after scaling and the true $`\bar s`$ is at most $3/D$.

Skew-symmetry of $W$ gives $`[C,W/D]=CW/D+(CW/D)^\mathsf T`$. Rounding $c/D$ and using (5) gives an entrywise error of at most $6/D$ for the one-sided product. The final floor adds at most $1/D$. Thus for

$$
 Z=\bar s+[C,W/D],\qquad
 z=s_{\rm int}+\lfloor cW/D\rfloor+\lfloor cW/D\rfloor^\mathsf T
$$

we have

$$
 \max_{ij}|Z_{ij}-z_{ij}/D|\le20/D,\qquad \|Z-z/D\|\le20n/D .\tag{6}
$$

Here $z$ denotes the value before the code sets the diagonal to zero.

### Rounding $`Q_s`$

For the odd sources $b,d$, the integer matrix $Q$ equals $`\lfloor D\alpha C\rfloor`$ with entrywise error at most $1/D$. The two matrices for even sources $`Q^{[0]},Q^{[1]}`$ represent $`\alpha\operatorname{off}(C^2)/(n-1)`$ and $`\alpha\{x,C\}/(n-1)`$, respectively. The latter uses the floor of $`Q_{ij}(i+j-n-1)/(n-1)`$, giving entrywise error at most $2/D$. Since $`R>3/2`$, the numerator before flooring has absolute value at most $1024D/3$.

For the former, when $`i<j,\ r=j-i`$ we use the identity

$$
 (C^2)_{ij}
 =\frac{4H_{r-1}+2/r+H_{i-1}-H_{j-1}+H_{n-j}-H_{n-i}}{r}
$$

This follows by splitting the matrix-product sum into terms to the left of $i$, between $i,j$ and to the right of $j$ and taking partial fractions. The scaled error in $`h_k=\sum_{\ell\le k}\lfloor D/\ell\rfloor`$ is at most $k/D$. Substitute these values into the identity and perform integer division to form $`C_2`$. Then $`C_2/D`$ has entrywise error at most $(6n+1)/D$. Set the diagonal to zero. Since $`H_n<8`$, the sums and differences of harmonic numbers fit in 64 bits.

With $`L=2^{30}`$ and $`u=\lfloor C_2/2^{24}\rfloor/L,\ v=\lfloor \lfloor D/R\rfloor/2^{24}\rfloor/L`$ the code returns

$$
 Q^{[0]}/D=\frac1L\left\lfloor\frac{Luv}{2(n-1)}\right\rfloor .
$$

The check $`|C_2|<4D`$ bounds the product numerator by $`4L^2=2^{62}`$. Entrywise $`|u|`$ is at most 4 and $`|1/R-v|\le1/L`$. Hence the entrywise error is bounded by

$$
 \frac1L+\frac{5/L+(6n+1)/D}{2(n-1)}<\frac2L .\tag{7}
$$

### Rounding norms upward

`norm(z)` rounds each $`|z_{ij}|/D`$ up to a multiple of $`2^{-18}`$, sums the squares of the resulting integers, adds 1 to the integer square root and divides by $`2^{18}`$. This bounds $`\|z/D\|`$ from above. The initial check $`|z_{ij}|\le300D`$ keeps each rounded integer square within $`(300\cdot2^{18})^2<2^{63}`$. We then confirm that the largest square is at most $`2^{62}/n`$ and sum the squares in each row. Row sums are combined using arbitrary-precision Python integers. `tiny(z)` first checks $`n^2\max_{ij}|z_{ij}|^2<2^{63}`$ in Python integers, sums all the integer squares without rounding, then adds 1 to the integer square root and divides by $D$.

## 4  Correcting rounded flows to exact flows

### Correcting only the diagonal

We always use this method for even sources and also for odd sources when the third argument is true. We check that the diagonal entries of the integer matrix $z$ have absolute value at most $`2^{16}`$. Thus (6) gives

$$
 |Z_{ii}|\le\eta,\qquad \eta=(2^{16}+20)/D .
$$

Set $`\delta_i=\frac12\sum_{j\le i}Z_{jj}`$. The trace gives $`\delta_0=\delta_n=0`$. With superdiagonal $`\delta_i`$ and no other entries above the diagonal, the skew-symmetric matrix $Y$ satisfies $`[C,Y]_{ii}=-2(\delta_i-\delta_{i-1})`$. Hence $`A_s=W/D+Y`$ satisfies the diagonal condition exactly. If $Z$ has reflection sign $`\sigma`$, then $`\delta_{n-i}=-\sigma\delta_i`$ and $Y$ has the same reflection sign.

$$
 \|Y\|\le n^{3/2}\eta,\qquad
 \|[x,Y]\|=\|Y\|,\qquad
 \|[C,Y]\|\le32 n^{3/2}\eta .
$$

The last estimate follows from $`\|C\|_{\mathrm{op}}\le2H_{n-1}<16`$. After the code sets the diagonal of $z$ to zero, for even sources it takes $`z-Q^{[0]}`$ and $`((i-j)W_{ij})-Q^{[1]}`$ divided by $D$ as approximations of $`R_{s,0}`$ and $`R_{s,1}`$. For odd sources it uses $z$ and $`((i-j)W_{ij})-Q`$ respectively with the same scaling. The norm errors in the constant and linear coefficients are bounded respectively by

$$
 20n/D+32n^{3/2}\eta+2n/L,\qquad n^{3/2}\eta+2n/D
$$

At $n=1024$ both bounds are less than $`5.8\times10^{-6}`$. For the odd source $v$ we form $d+b/2$. Even allowing for a factor of $1.5$ and the integer halving error $n/D$, the common error bound in the code,

$$
 \varepsilon_0=10^{-5}
$$

is sufficient.

### Canceling odd sources exactly

For small gradients, when $s=b,d$ the exact $Z$ in (6) is odd under reflection. By (4) choose a skew-symmetric solution of $`[C,U_s]=-Z`$ satisfying

$$
 \|U_s\|\le\left(\operatorname{tiny}(z)+20n/D\right)(n+1)^3/4=:\xi_s .
$$

Then $`A_s=W/D+U_s`$ satisfies (2) exactly. Consequently $`R_{s,0}=0`$ and we can write $`R_s=aV_s`$. Approximate $`V_s`$ by $`((i-j)W_{ij}-Q_{ij})/D`$. The norm error is at most $`(n-1)\xi_s+\varepsilon_0=:\varepsilon_s`$ because $`\|[x,U_s]\|\le(n-1)\|U_s\|`$. The approximation for $v$ is that for $d$ plus half of that for $b$. We take the error bound $`\varepsilon_v=\varepsilon_d+\varepsilon_b/2+\varepsilon_0`$. The last term covers integer division by two. Thus however small $a$ becomes, there is no need to divide the approximation error of the constant term by $a$.

## 5  Checking an entire gradient interval

### $`0<an\le32`$

For an even source $s$ and odd source $t$, take $`k>0,\ \tau=\pm1`$. Then

$$
 \tau\langle\Pi R_s,\Pi V_t\rangle
 \ge-\frac{\|nR_s-\tau kV_t\|^2}{4nk} .
$$

We dropped one nonnegative square in the polarization identity and used contraction of the orthogonal projection on the remaining square. Since $`R_{s,0}`$ and $`V_t`$ are even and $`R_{s,1}`$ is odd,

$$
 \|nR_s-\tau kV_t\|^2
 =\|nR_{s,0}-\tau kV_t\|^2+(an)^2\|R_{s,1}\|^2.
$$

The maximum on the right occurs at $an=32$. Orthogonality here applies to the exact matrices. The rounded integer matrices need not be orthogonal.

For $`R_{s,0},R_{s,1},V_t`$ denote the corresponding integer matrices by $u,y,w$ and put

$$
 P(s,t,k,\tau)=
 \frac{\left(\operatorname{norm}(nu-\tau k w+32y)
              +(n+32)\varepsilon_0+k\varepsilon_t\right)^2}{4nk}
$$

We first check that each summand in the integer matrix has absolute entries below $100D$. The sum then has absolute entries below $`300D<2^{63}`$. By the triangle inequality with the errors in §4 and by (1),

$$
 \boxed{\displaystyle
 \frac{\Delta F}{a}
 \ge m-P(f,v,8,+1)-\frac12P(e,d,90,-1)} .
$$

In particular, for the pair $(e,d)$ in the second term the square contains $+90w$. The argument $-d$ in the program corresponds to this sign. For each size we check in rational arithmetic that the return value exceeds $1/100$.

### Coefficients for $`[0.1,4]`$ and beyond

When the third argument is true, the function returns $m$ and, in the order $s=f,v,e,d$, pairs of rational numbers $`(X_s,Y_s)`$. With the diagonal-only correction in §4 they guarantee

$$
 \|R_{s,0}\|\le X_s,\qquad \|R_{s,1}\|\le Y_s
$$

They are the norm bounds of §3 plus $`\varepsilon_0`$ each. For an even source $s$ and odd source $t$, define

$$
 P_{st}(a)=\frac12\left(
 \frac{\sqrt{(X_s^2+a^2Y_s^2)(X_t^2+a^2Y_t^2)}}{a}
 +X_sY_t+Y_sX_t\right)
$$

Optimizing the weight in the polarization identity gives

$$
 \frac{|\langle\Pi R_s,\Pi R_t\rangle|}{a}\le P_{st}(a).
$$

Indeed, $`\|R_s\|^2\le X_s^2+a^2Y_s^2`$ and, after removing $`\Pi`$, parity bounds the cross term by $`|\langle R_s,R_t\rangle|\le a(X_sY_t+Y_sX_t)`$. The square root above divided by $a$ equals

$$
 \sqrt{(X_sX_t/a)^2+(X_sY_t)^2+(Y_sX_t)^2+(aY_sY_t)^2}
$$

This is the Euclidean norm of a vector of nonnegative convex functions, hence convex for $`a>0`$. Thus $`P_{fv}+P_{ed}/2`$ is bounded by the larger of its two endpoint values on a closed interval. Round the square roots upward at the endpoints. See the [main report](report.md) for the large-gradient projection correction and explicit lower bounds on each interval.

## 6  Reproducing the small-gradient check

Run the following command in this directory with Python and NumPy.

~~~text
python -X utf8 -B sizes.py 13 540 32
~~~

The output gives the number of internal sites, the upper endpoint for $an$ and the lower bound multiplied by $`10^5`$ and rounded down to an integer. The third column is for display only. The decision uses the unrounded rational number. The [small-gradient record](sizes32.txt) contains all 528 cases. The minimum in the third column occurs at $n=540$ and equals 19943. The record thus guarantees, throughout $`0<an\le32`$, the bound $`\Delta F/a\ge0.19943`$.

[verify.py](verify.py) calls the function with the third argument true to obtain the coefficients. The [record](verify.txt) shows that for $`13\le n\le211`$, at $a=0.1,4$ the lower bounds on $`m-P_{fv}-P_{ed}/2`$ are respectively $0.32021,1.52230$. By convexity the entire interval $`[0.1,4]`$ admits the lower bound $0.32021$.
