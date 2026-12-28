# Extending the uphill lower bound to $`0.3\le a\le0.9`$

**English** · [日本語](../../ja/generalN/codex_proof/mode_lower.md) · [Project overview](../../README.md)

Assume $`\beta=1`$, $a=d/J$ and $`n=N-1\ge24`$. In the absence of uphill dark states, rational arithmetic proves the following lower bounds for $B$ of §3.2 of the original supplement.

| Internal sites $n$ | Strict lower bound for $`a^2(B(-a)/n^2-1)`$ | Approximate minimum bound found |
|---|---:|---:|
| 24–63 | $`>5.8`$ | 5.98809 |
| 64–127 | $`>4.55`$ | 4.60012 |
| 128 or more | $`>3.86`$ | 3.88906 |

The calculation covers the continuous gradient intervals and all indicated integers $n$. If an uphill dark state exists, §3.1 of the original supplement applies.

## 1. Four eigenvectors suffice

The internal Hamiltonian $K(a)$ has diagonal $`a,2a,\ldots,na`$ and off-diagonal entries $`1/|i-j|`$. For eigenvalue $`a-\delta`$ and eigenvector $`(1,-z_1,\ldots,-z_{n-1})^\mathsf T`$, the eigenvalue equation reads

$$
\delta-\sum_{j=1}^{n-1}z_j/j=0,\qquad
(ai+\delta)z_i+\sum_{j\ne i}\frac{z_j}{|i-j|}-\frac1i=0
\quad(1\le i<n).
\tag{1}
$$

To obtain $K(-a)$ reverse the rows and columns of $K(a)$ and subtract $a(n+1)I$. Thus constructing solutions for four distinct values of $`\delta`$ gives

$$
W=\sum_{i=1}^{n-1}\frac{n z_i}{n-i},\qquad
\frac{B(-a)}{n^2}\ \ge \sum_{\text{four solutions}}\frac1{(1-W)^2}.
\tag{2}
$$

The eigenvector normalization cancels in the ratio. The case $W=1$ corresponds to a dark state with zero coupling to the exit.

## 2. Intervals and enclosure of the leading block

Set $`m=\min(n-1,63)`$ and split the variables into a leading block $`x=(\delta,z_1,\ldots,z_m)`$ and a tail $`p_i=i^2 z_i`$ for $`i>m`$. The same estimate applies when $`n\le64`$ and the tail is empty. Set $`a=a_0+\epsilon,\ |\epsilon|\le w`$ and write $F(x,p,a)$ for the $m+1$ left-hand sides in (1) corresponding to the leading block.

Use NumPy to generate a candidate center $`x^0`$, first-order variation $y$ and preconditioner $`B_0`$, then round them all to rational multiples of $`10^{-12}`$. Here $`B_0`$ denotes the matrix, distinct from the residence-time coefficient $B(-a)$. With $`J=F_x(x^0,0,a_0)`$ and $`d=(0,1z^0_1,\ldots,mz^0_m)^\mathsf T`$, the script checks the following by integer arithmetic.

$$
\|I-B_0J\|_\infty\le10^{-7},\qquad
\|F(x^0,0,a_0)\|_\infty\le10^{-9},\qquad
\|Jy+d\|_\infty\le10^{-9}.
\tag{3}
$$

The matrix norm is the maximum absolute row sum, bounded above by the dimension times the largest absolute entry. Equation (3) implies that $`B_0`$ is invertible.

For each $`\epsilon`$ construct the box

$$
|x-x^0-\epsilon y|\le r,\qquad l\le p_i\le u
\qquad\text{(4)}
$$

Here $r$ gives the componentwise radii in this lemma. The exit noise ratio plays no role. Let $`s_j=w|y_j|+r_j`$. For the leading block use the continuous map $`x'=x-B_0 F(x,p,a)`$. After canceling the linear term involving $J$, the remaining nonlinear term is $`(i\epsilon+\delta-\delta^0)(z_i-z_i^0)`$. The absolute tail contribution is at most $`\max(|l|,|u|)G_j`$. For $m=63$, when including the tail, use

$$
G_0\ge\sum_{k>m} k^{-3},\qquad
G_j\ge\sum_{k>m}\frac1{k^2(k-j)}
=\frac{H_m-H_{m-j}}{j^2}-\frac{\zeta(2)-H_m^{(2)}}j
\quad(1\le j\le m).
$$

Here $`H_m^{(s)}=\sum_{j=1}^m j^{-s},\ H_m=H_m^{(1)}`$. For $`n<64`$ set $G=0$. Thus defining

$$
b_j=10^{-9}(1+w)+\max(|l|,|u|)G_j+
\begin{cases}0&j=0,\\(wj+s_0)s_j&j>0,\end{cases}
$$

reduces inclusion for the leading block to the following componentwise check.

$$
|x'-x^0-\epsilon y|\le 10^{-7}\|r\|_\infty\mathbf1+|B_0|b\le r.
\tag{5}
$$

The code also rounds $`b_j`$ upward.

## 3. Bounding the tail for every chain length

For $`i>63`$ use the update

$$
p'_i=\frac{1-\sum_{j\le63}z_j/(1-j/i)-\sum_{j>63,\ j\ne i} i p_j/(j^2|i-j|)}
 {a+\delta/i}.
\tag{6}
$$

The row sum of the coefficients in the second sum is less than $0.098$. For $`64\le i<300`$ we start with the full row sum

$$
\frac{3H_{i-1}}i +2H_{i-1}^{(2)}+\frac2{i^2}-\zeta(2)
$$

and subtract the contribution from $`j\le63`$. The full sum follows by partial fraction decomposition separately for $`j<i`$ and $`j>i`$. For all $`i\ge300`$ use the monotone decrease of $`H_{i-1}/i`$ and $`i/(i-j)>1`$ for $`j\le63`$ to obtain the common bound $`3H_{299}/300+\zeta(2)+2/300^2-H_{63}^{(2)}<0.098`$. Hence the second sum lies in $`[0.098\min(0,l),0.098\max(0,u)]`$.

For the first sum we preserve cancellation between components of opposite signs by using the following identity for any real vector $v$ and $`i\ge L>m`$.

$$
\sum_{j=1}^m\frac{v_j}{1-j/i}=
\sum_{h=0}^5 \frac{\sum_{j=1}^m j^h v_j}{i^h}
+\sum_{j=1}^m v_j\frac{j^6}{i^5(i-j)}
\tag{7}
$$

The term with $h=0$ is constant. Each other term lies between zero and its value at $i=L$. Form this enclosure with $`v_j=z_j^0,\ L=64`$ and add $`\pm\sum_{j=1}^m 64s_j/(64-j)`$ to bound the first sum. The denominator lies in

$$
[d_0,d_1]=\left[a_0-w+\frac{\min(0,\delta^0-s_0)}{64},
 a_0+w+\frac{\max(0,\delta^0+s_0)}{64}\right].
$$

Writing the bounds on the numerator as $`L_0,U_0`$, we check $`d_0>0,\ L_0\ge\max(d_0 l,d_1 l),\ U_0\le\min(d_0u,d_1u)`$. This gives $`p'_i\in[l,u]`$.

By (5) and (6), in every finite dimension the continuous map takes the closed box into itself. Brouwer's fixed-point theorem gives a solution of (1). We also check that the intervals $`[\delta^0-s_0,\delta^0+s_0]`$ for the four boxes are pairwise disjoint.

## 4. Bounding $W$ and covering the intervals

For $`n\le127`$ compute the sums of $`z_j^0,\ y_j`$ separately with weights $n/(n-j)$. Multiply the absolute value of the linear sum by $w$ and include the sum of radii $`\sum n r_j/(n-j)`$ on either side. To cover all $`n\ge128`$ apply (7) with $L=128$ separately to the constant and linear sums and bound the sum of radii from above at $n=128$.

For the tail multiply $`[l,u]`$ by the following nonnegative quantity.

$$
\theta_n=\sum_{j=64}^{n-1}\frac{n}{j^2(n-j)}
=H_{n-1}^{(2)}-H_{63}^{(2)}+\frac{H_{n-1}-H_{63}+H_{n-64}}n.
$$

Compute it directly for $`64\le n\le127`$. For $`n\ge128`$ use

$$
\zeta(2)-1/127-H_{63}^{(2)}\le\theta_n
\le\zeta(2)-H_{63}^{(2)}+2H_{127}/128
$$

Bound $`\zeta(2),\zeta(3)`$ by rational sums through 1024 terms and integral remainders. For each mode, an enclosure $`W\in[W_-,W_+]`$ gives a lower bound $`1/\max(1-W_-,W_+-1)^2`$ on the corresponding term on the right of (2). Sum the four lower bounds and subtract 1. If the result is positive, multiply by the squared lower gradient endpoint $`(a_0-w)^2`$ to obtain a lower bound for the claimed quantity.

| Chain range | Gradient intervals and subdivision widths |
|---|---|
| $`24\le n\le63`$ | $`[0.3,0.4]`$ at 0.02, $`[0.4,0.6]`$ at 0.04, $`[0.6,0.9]`$ at 0.05 |
| $`n\ge64`$ | $`[0.3,0.34]`$ at 0.008, $`[0.34,0.4]`$ at 0.015, $`[0.4,0.5]`$ at 0.025, $`[0.5,0.9]`$ at 0.05 |

Run `mode_lower.py` with NumPy and python-flint and Python optimization disabled. Numerical calculations only generate candidates. The checks of the enclosures in (3), (5) and (6), separation of the eigenvalues, comparison of the lower bound with the threshold and coverage of every interval all use integer and rational arithmetic.
