# Extending the gradient range across all chain lengths with two to four eigenmodes

**English** · [日本語](../../ja/generalN/codex_proof/modes_proof.md) · [Project overview](../../README.md)

## Result

Assume $`\beta=1,\ n=N-1\ge24,\ 9/10\le a=d/J\le2`$. In the absence of uphill dark states as defined in §3 of `beta1_threshold_proof.html`, we prove

$$
\frac{a^2}{n^2}\{B(-a)-B(a)\}>\frac1{50}.
$$

Thus combining the path $g=(s-k)/r$ in §3.3 with the strong-dephasing result in §2, we obtain a reversal for any $`J,d,\kappa>0`$ under the stated gradient condition, at every sufficiently large finite exit noise ratio $r$. The argument of §3.1 applies directly wherever the uphill system has a dark state. The conclusion leaves open whether a reversal occurs for every $r$.

## 1. Downhill upper bound

Use (6) and (7) of the earlier §5.1. Their derivations require no restriction to $`a\ge2`$. Let $`l=n-1,\ c_i=2/(n-i)+1/i+1/(i+1)-(2/n)\delta_{il}`$. From the nonnegative sum in (6), retain the first $q=22$ rows of the last column. With $`u_0=0`$, define the matrix $M$ of order $q$ by

$$
u_{1:q}^{\mathsf T} M u_{1:q}=\sum_{i=1}^q (u_i+u_{i-1})^2/i
$$

Pad $M$ with zeros to order $l$ and call the result $`\widetilde M`$. In (7), set $`\lambda=4`$, substitute (6) and complete the square to obtain

$$
 a^2(B(a)/n^2-1)
 \le \sup_{v\in\mathbb R^l}
 \{2(c-a e_l/2)^{\mathsf T}v-v^{\mathsf T}(I+\widetilde M/a-e_le_l^\mathsf T/4)v\}.
$$


Here $v=2au$. Since $`l>q`$, we can separate out the final coordinate. For $`A\le a\le B`$ set $`R=M(BI+M)^{-1}`$ and $`c^0_i=1/i+1/(i+1)`$ for $`1\le i\le q`$. We have $`M(aI+M)^{-1}\succeq R\succeq0`$ and check in rational arithmetic that all entries of $`Rc^0`$ are nonnegative on each interval. Since $`c_{1:q}\ge c^0`$ holds componentwise, $`c_{1:q}^\mathsf T R c_{1:q}\ge(c^0)^\mathsf T R c^0`$. Thus on each block $`L\le n\le U`$,

$$
 a^2(B(a)/n^2-1)\le
 \|c\|^2-4+\tfrac13\left(4-A+\tfrac2{L(L-1)}\right)^2-(c^0)^\mathsf T R c^0.
 \tag{A}
$$

Here we used $`c_l=2+1/[n(n-1)]`$. The identity in §5.1 bounds $`\|c\|^2`$ by $`6\zeta(2)+1+1/L^2+8H_{L-1}/L+8H_L/(L+1)-14/U`$. Define $`H_j=\sum_{k=1}^j 1/k`$ and, when $`U=\infty`$, take $1/U=0$. The ratio $`H_{n-1}/n`$ decreases monotonically for $`n\ge3`$.

## 2. Uphill lower bound

Construct several eigenvectors $`(1,-z_1,\ldots,-z_{n-1})`$ of $K(a)$ with eigenvalues $`a-\delta`$. The eigenvalue equation is

$$
 (ai+\delta)z_i+\sum_{j\ne i}\frac{z_j}{|i-j|}=\frac1i,
 \qquad \delta=\sum_j z_j/j.
 \tag{B}
$$

Reversing the rows and columns of $K(a)$ and subtracting $a(n+1)$ times the identity gives $K(-a)$. Hence, as long as the eigenvalues are distinct,

$$
 B(-a)/n^2\ \ge\ \sum_{\text{constructed modes}}\frac1{(1-W)^2},
 \qquad W=\sum_{i=1}^{n-1}\frac{n z_i}{n-i}.
 \tag{C}
$$

If $W=1$ the uphill system has a dark state. The normalization to unit length cancels in the ratio. We need neither identify the smallest eigenvalue nor list the full spectrum.

### 2.1. Simultaneous enclosure of the leading block and tail

Set $m=23$ and split the variables into the leading block $`x=(z_1,\ldots,z_m,\delta)`$ and tail $`p_i=i^2 z_i`$ for $`i>m`$. Write $`a=a_0+\epsilon,\ |\epsilon|\le w`$. Bring the first $m$ equations and the last equation in (B) to the left and denote the resulting vector by $F(x,p,a)$. Use a rational center $`x^*=(z^*,d)`$ obtained from a numerical eigenvector of size $24$. Let $J$ be the Jacobian of $F$ with respect to $x$ at $`(x^*,0,a_0)`$, and set $`P=J^{-1}`$. For each $n$ use the continuous map

$$
 x'=x-P F(x,p,a),\qquad
 p'_i=\frac{1-\sum_{j\le m} i z_j/(i-j)-\sum_{j>m,\ j\ne i} i p_j/(j^2|i-j|)}{a+\delta/i}.
 \tag{D}
$$

We check with the following bounds that this map takes the box $`|x-x^*|\le r,\ b\le p_i\le c`$ into itself and that all denominators are positive. Brouwer's fixed-point theorem then gives a solution to (B) for every finite $n$. At $n=24$ the tail is empty, and the same estimates apply.

Taking all absolute values componentwise, the updated radii of the leading block are bounded above by

$$
 |PF(x^*,0,a_0)|+w|P((i z_i^*)_{i=1}^m,0)^\mathsf T|
 +|P|\,(( (wi+r_{m+1})r_i )_{i=1}^m,0)^\mathsf T
 +|P|\,G\max(|b|,|c|)
$$

This follows by canceling the linear term with $PJ=I$ and bounding the remaining product $`\epsilon i(z_i-z_i^*)+(\delta-d)(z_i-z_i^*)`$. With $`H_k^{(s)}=\sum_{j=1}^k j^{-s}`$, we have

$$
 G_i=\sum_{j>m}\frac1{j^2(j-i)}
 =\frac{H_m-H_{m-i}}{i^2}-\frac{\zeta(2)-H_m^{(2)}}i,\quad
 G_{m+1}=\zeta(3)-H_m^{(3)} .
$$

For the tail update use $`1\le i/(i-j)\le(m+1)/(m+1-j)`$ when $`i>m,\ j\le m`$. We also have

$$
 \sum_{j>m,\ j\ne i}\frac i{j^2|i-j|}<0.203.
$$

Indeed, subtract the terms with $`j\le m`$ from the full row sum $`3H_{i-1}/i+2H_{i-1}^{(2)}+2/i^2-\zeta(2)`$ in §5.2 of the earlier report and check the upper bound by rational arithmetic for $`24\le i<200`$. For $`i\ge200`$ use $`3H_{199}/200+\zeta(2)+2/200^2-H_m^{(2)}<0.203`$. Thus the tail sum lies in $`[0.203\min(0,b),0.203\max(0,c)]`$. Use this bound to check inclusion of the image under (D). Also check that the $`\delta`$ intervals of the modes are pairwise disjoint.

### 2.2. Bounding $W$ and comparing the results

In the leading block use $`U/(U-i)\le n/(n-i)\le L/(L-i)`$ and bound each term by ordinary interval arithmetic. The tail contribution lies in the interval obtained by multiplying $`[b,c]`$ by the following nonnegative quantity.

$$
 \theta_n=\sum_{i=m+1}^{n-1}\frac{n}{i^2(n-i)}
 =H_{n-1}^{(2)}-H_m^{(2)}
   +\frac{H_{n-1}-H_m+H_{n-m-1}}n.
$$

The first term $`H_{n-1}^{(2)}`$ belongs to $`[\zeta(2)-1/(L-1),\zeta(2)]`$. The numerator of the fraction increases monotonically, so use the endpoints for its upper and lower bounds. For $`U=\infty`$ the fraction lies in $`[0,2H_{L-1}/L]`$. Write $`[W_-,W_+]`$ for each resulting enclosure of $W$. Then $`V=\sum 1/\max(1-W_-,W_+-1)^2`$ is a lower bound in (C). We checked $`V>1`$ and $`A^2(V-1)-\text{upper bound on the right of (A)}>1/50`$ on every interval.

## 3. Reproduction and scope

The script `certify_modes.py` uses NumPy to find candidate centers, then checks every inequality using rational arithmetic in python-flint. For truncated harmonic numbers and zeta sums it uses directed rounding and integral remainders. Run with Python optimization disabled.

```text
python certify_modes.py
```

The gradient subdivision uses four modes on $`[0.9,1.2]`$ and two on $`[1.2,2]`$, giving 26 intervals in total. There are 123 blocks of $n$, one per integer from 24 to 99, contiguous integer ranges from 100 to 8191 and one final block $`n\ge8192`$. Among all 3198 combinations the smallest lower bound on the difference was about $0.025938$ at $`a\in[0.90,0.91],\ n\ge8192`$. This check excludes $`0<a<0.9`$.
