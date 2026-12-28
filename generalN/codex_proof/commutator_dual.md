# A downhill upper bound using commutator constraints

**English** · [日本語](../../ja/generalN/codex_proof/commutator_dual.md) · [Project overview](../../README.md)

For $`\beta=1,\ n=N-1\ge24,\ 0.3\le a=d/J\le0.9`$ we obtain the following strict upper bounds.

| $n$ | Upper bound on $`a^2(B(a)/n^2-1)`$ |
|---|---:|
| 24–63 | 5.8 |
| 64–127 | 4.55 |
| 128 or more | 3.86 |

The inequalities below use the notation, identity (6) and estimate (7) in §5.1 of the original report `beta1_threshold_proof.html`. We need only an upper bound on $B(a)$, so the argument applies whether or not the uphill system has dark states.

## 1. Completing the square with linear constraints

Set $l=n-1$ and use both the original index $`i=1,\ldots,n`$ and the reversed index $r=n-i$. In this note $r$ denotes a row number. The exit noise ratio does not enter the calculation. The matrix $K=K(a)$ has diagonal $a i$ and off-diagonal entries $`1/|i-j|`$. The real symmetric matrix $Y$ satisfies $`KY=YK,\ Yt=e_n,\ B(a)=\|Y\|_F^2`$. With $`U_i=\sum_{j\le i}Y_j/j`$ for $`i<n`$ and $`U_0=U_n=0`$ we have

$$
 Y_i=i(U_i-U_{i-1})+n\delta_{in}e_n^\mathsf T.
$$

Let $T,A$ be real skew-symmetric matrices and set $`F=[K,T]+A`$. Commutation and symmetry give $`\langle F,Y\rangle_F=0`$. Thus, denoting the entries of $F$ with both rows and columns reversed by $`F_{rs}`$, we have

$$
 0=\langle F,Y\rangle_F/n=F_{00}+\sum_{r=1}^{n-1}\sum_{s=0}^{n-1} V_{rs}U_{n-r,n-s},\qquad
 V_{rs}=(1-r/n)F_{rs}-(1-(r-1)/n)F_{r-1,s}.
 \tag{1}
$$

Set $q=22$ and define the matrix $M$ of order $q$ by $`x^\mathsf T M x=\sum_{i=1}^q (x_i+x_{i-1})^2/i,\ x_0=0`$. Write $`c_i=2/(n-i)+1/i+1/(i+1)-(2/n)\delta_{il}`$ and $`b_r=c_{n-r}-(a/2)\delta_{r1}`$.

Retain some squares dropped in deriving (7) in the original report. Let $`G_i`$ be the row $`U_i`$ without its last entry, $`u_i`$ the last entry, and $`G_0=G_n=0`$. Row $i$ of the upper-left block of $Y/n$ is $`(i/n)(G_i-G_{i-1})`$. The sum of squares in the two off-diagonal blocks is $`2\|G_l\|^2`$. The parallelogram identity therefore gives

$$
 B(a)/n^2 \le (1-u_l)^2+4\sum_{i=1}^l\|G_i\|^2
 -\sum_{i=1}^l\|G_i+G_{i-1}\|^2 .
$$

Use (6) to eliminate $`a\|U\|^2`$, retaining the first $q$ terms of the last column. Multiply both sides by $`a^2`$ and add $4a$ times the right-hand side of (1). Setting $`Z_{rs}=2aU_{n-r,n-s}`$, $`z_i=Z_{n-i,0}`$ for $`1\le i\le q`$, and $`Z_{0s}=Z_{ns}=0`$ gives

$$
\begin{aligned}
 a^2(B(a)/n^2-1)
 &\le 4a F_{00}+2\sum_{rs}(b_r\delta_{s0}+V_{rs})Z_{rs}\\
 &\quad -\sum_r Z_{r0}^2+Z_{10}^2/4-z^\mathsf T M z/a
 -\tfrac14\sum_{s=1}^{n-1}\sum_{r=2}^n(Z_{rs}+Z_{r-1,s})^2 .
\end{aligned}\tag{2}
$$

Here $`-\sum_r Z_{r0}^2`$ acts only on the last column. For the other columns we need sums of adjacent entries. For $`s>0`$ take any sequence of coefficients satisfying $`V_{rs}=\Pi_{rs}+\Pi_{r+1,s}`$. Then

$$
 2\sum_{r=1}^{n-1}V_{rs}Z_{rs}
 =2\sum_{r=1}^n\Pi_{rs}(Z_{rs}+Z_{r-1,s}).
$$

The negative quadratic term in (2) starts at $r=2$. Completing the square bounds the contribution in this range by $`4\sum_{s>0}\sum_{r=2}^n\Pi_{rs}^2`$. At the boundary $r=1$, symmetry of $Y$ gives the exact identity $`Z_{1s}=-(1-s/n)(Z_{s0}-Z_{s+1,0})`$. Thus, with $`p_s=(1-s/n)\Pi_{1s}`$ for $`s>0`$ and $`p_0=0`$, set

$$
 \widehat V_r=V_{r0}+p_{r-1}-p_r
$$

This absorbs the linear boundary term into the last column.

Let $h$ be the upper endpoint of each gradient interval and set $`c^0_i=1/i+1/(i+1)`$ and $`y=(M+hI)^{-1}c^0,\ d=My`$. For $`i>q`$ set $`d_i=0`$. We checked $`0\le d_i\le c^0_i`$ directly on each interval. Positive semidefiniteness of $M$ implies $`-z^\mathsf TM z/a\le -2d^\mathsf T z+h y^\mathsf T M y`$. Allowing $`Z_{r0}`$ to vary freely and maximizing the right-hand side of (2), we obtain the following upper bound since $`q<l`$.

$$
 4aF_{00}+h y^\mathsf T M y+
 \sum_{r=1}^{n-1}(\widehat V_r+b_r-d_{n-r})^2
 +(\widehat V_1+b_1)^2/3+4\sum_{s>0}\sum_{r=2}^n\Pi_{rs}^2
 \tag{3}
$$

We fix $T,A,y$ on each gradient interval. The entry $`F_{00}`$ is independent of $a$, and $V,b$ are affine in $a$. The alternating sums defining $`\Pi`$ below are affine as well, so (3) is convex in $a$. Upper bounds at both endpoints therefore cover the whole interval.

## 2. Constructing the skew-symmetric matrices and bounding finite $n$

The nonzero entries of $T$ lie in the square block with reversed indices $`0,\ldots,m-1`$, where $m=16$. Let $A$ be an arbitrary skew-symmetric matrix on this block and zero when both indices are at least $m$. For the remaining entries set $`A_{rs}=-[K,T]_{rs}`$ when $`r<m\le s`$ and impose $`A_{sr}=-A_{rs}`$. Since $`[K,T]`$ is symmetric, $F$ vanishes for $`s\ge m`$ and satisfies the following formula for $`r\ge m,\ s<m`$.

$$
 F_{rs}=2\sum_{j=0}^{m-1}\frac{T_{js}}{r-j}.
 \tag{4}
$$

To obtain candidates for the free blocks, numerically minimize a quadratic expression approximating (3), then round to rationals. Verification requires neither optimality nor a prescribed rounding precision. We check skew symmetry and the resulting upper bound using rational arithmetic.

For $`24\le n\le225`$ we evaluate (3) directly. The implementation writes the part independent of $V$, apart from $`4aF_{00}`$, as

$$
 \|c\|^2-c_l^2+4b_1^2/3-(c^0)^\mathsf T d
       -2\sum_{i\le q}(c_i-c_i^0)d_i
 \qquad\text{(5)}
$$

This uses $`\|d\|^2+h y^\mathsf T M y=(c^0)^\mathsf T d`$. Each row of $V$ is affine in $t=1/n$. Set $R=224$ and formally extend (4) beyond the actual row count. For $`s>0`$ set $`\Pi_{R+1,s}^{0}=0`$ and compute $`\Pi_{rs}^{0}=V_{rs}-\Pi_{r+1,s}^{0}`$ in the order $`r=R,\ldots,1`$. When $`n\le R+1`$ the first $n$ rows satisfy the required relation. Since $`Z_{ns}=0`$, the entry $`\Pi_{ns}^{0}`$ need not vanish. **Include the square of $`\Pi_{ns}^{0}`$ even in the finite-size check.**

## 3. A simultaneous bound for $`n\ge226`$

Set $`R=224,\ L=R+2`$. The identity for $`\|c\|^2`$ in §5.1 of the original report gives the upper bound $`C_2=6(\sum_{i\le200}i^{-2}+1/200)+1+1/L^2+8H_{L-1}/L+8H_L/(L+1)<13`$, where $`H_j=\sum_{i=1}^j 1/i`$. We can bound (5) above by

$$
 C_2-4+\tfrac13\left(4-a+\tfrac{2}{L(L-1)}\right)^2-(c^0)^\mathsf T d.
$$

For the terms involving $V$, retain the sum of squares over $`1\le r\le R`$ and use the following enclosures for the cross terms.

$$
 b_1\in[2-a/2,2-a/2+1/(L(L-1))],\qquad
 b_r-d_{n-r}\in[2/r,2/r+2/(L-r)]\quad(2\le r\le R).
$$

The upper endpoint of the product of the interval $`[\alpha,\beta]`$ and a real number $v$ is $`\alpha v+(\beta-\alpha)\max(0,v)`$. With $`\Pi^0`$, the quantity $`\widehat V`$ is quadratic in $t$. Treat $`z=t^2`$ as an independent variable and bound the expression on $`(t,z)\in[0,1/L]\times[0,1/L^2]`$. The quantities being squared and the coefficients used in the cross terms are affine functions of these two variables. Both squaring and taking the upper endpoint of the interval product are convex, so the four corners suffice.

For the remaining estimates, take the entries of $V$ with $`r>R`$ as the tail. By (1) and (4),

$$
 V_{rs}=-2\sum_{j<m}\frac{(1-j/n)T_{js}}{(r-j)(r-1-j)},\qquad
 \sum_{r>R,s} V_{rs}^2\le
 P=\frac{4\sum_{s<m}(\sum_{j<m}|T_{js}|)^2}{3(R-m)^3}.
$$

Indeed, use $`\sum_{r>R}(r-m)^{-4}\le1/[3(R-m)^3]`$.

For $`s>0`$ form the alternating sums backward from $`\Pi_{ns}=0`$. Extend $`\Pi^0`$ by zero from $R+1$ onward. The difference $`\Pi-\Pi^0`$ arises only from $V$ at $`r>R`$. For each $j$ the reciprocal denominator decreases monotonically, so the absolute value of the first term bounds the alternating sum. The bounds are $`2\sum_j |T_{js}|/(R-m)^2`$ for $`r\le R`$ and $`2\sum_j |T_{js}|/(r-m)^2`$ for $`r>R`$. Hence

$$
 4\|\Pi-\Pi^0\|_F^2\le P'=4P(1+3R/(R-m)),\qquad
 \sum_{s>0}(\Pi_{1s}-\Pi^0_{1s})^2\le3P/(R-m).
$$

The correction error in $`\widehat V`$ occurs only in rows $`1,\ldots,m`$, disjoint from the direct tail $`r>R`$ for $s=0$. The adjacent-difference operator has norm at most 2, and the first row has weight $4/3$ in (3), so the weighted sum of squared errors is at most $16P/(R-m)$. Viewing all the squares in (3) as one squared norm, we therefore bound the total squared error by $P+P'+16P/(R-m)$. Apply $`\|u+v\|^2\le1.01\|u\|^2+101\|v\|^2`$ by multiplying the truncated estimate, including (5), by 1.01 and adding $101(P+P'+16P/(R-m))$. Apply the factor to the nonnegative term $`h y^\mathsf T M y`$ as well, and add $`4aF_{00}`$ unchanged.

## 4. Verification

Run `upper_dual.py` with Python optimization disabled. The script checks 30 intervals of width $0.02$ from $0.30$ to $0.90$. NumPy generates candidate multipliers only. All comparisons against the bounds use rational arithmetic.
