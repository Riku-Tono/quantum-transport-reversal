# Checking arbitrarily long chains with finite matrices at both ends

**English** · [日本語](../../ja/generalN/residual_proof/edge.md) · [Project overview](../../README.md)

## 1  One-sided matrices

We use §§1–4 of the [previous finite-gradient proof](../toeplitz_proof/finite.md), writing $m$ for the correction width and $M$ for the leading coefficient. Assume $`n\ge2m,\ n\ge320`$. All matrix norms are Frobenius norms, and a prime denotes reflection. In the previous report’s order $b,d,v$ we have

$$
 (c_s,b_s,\omega_s)=(5.5,1,1),\quad(2.75,.5,0),\quad(2.167,.5,.5)
$$

with $`|D^s_{ij}|\le c_s/(ij),\ |w^s_i|\le b_s/i`$. The matrix $`D^s`$ has zero diagonal. The skew-symmetric matrix $Y(w)$ has superdiagonal entries $`w_i`$.

For each $s$ choose a skew-symmetric matrix supported on the first $m$ sites, denoted by $`H_s`$, with $`\operatorname{diag}[C,H_s]=0`$. To the previous flow add $`\alpha(H_s-H_s')`$ for an odd source and $`-\alpha(H_s+H_s')`$ for its even counterpart, where $`\alpha=1/(2R)`$. We can choose the flow for $v$ independently because these changes preserve all inner products with commuting matrices.

Construct the following matrices on the half-line and restrict them to the first $n$ sites when needed.

$$
 A_s=D^s+[C,H_s],\qquad B_s=[X,H_s+Y(w^s)] .
$$

Keep the original two directions $`C,\operatorname{off}(K^2)`$. Equations (4) and (5) of the previous report give the following constant and linear terms of the residual. The notation $`A_s,B_s`$ is local to this appendix.

$$
\begin{array}{c|cc}
& R_0 & R_1\\ \hline
\text{odd }s &\alpha(A_s-A_s')&\alpha(B_s+B_s')\\
\text{even }s &-\alpha(A_s+A_s')+\alpha Q^{(0)}/(n-1)&-\alpha(B_s-B_s')
\end{array}\tag{1}
$$

The table omits small terms. Taking $`k=.305>\alpha`$, we have the following bounds on the norms of the terms to add in each entry.

$$
\begin{array}{c|cc}
 &R_0&R_1\\ \hline
 \text{odd}&l_s=2k\omega_s\cdot 1.14/n & j_s=k(b_s+\omega_s)\sqrt{2/n}\\
 \text{even}&l_s+g&j_s=.81\sqrt{2n}/(n-1)
\end{array}
\qquad
g=\frac{2\sqrt2 k H_n+5.46}{n-1}.
$$

These correspond to the estimates for $`\lambda,\mathcal D c,U,U'`$ and the constant sequence in §§4.2–4.3 of the previous report. In particular, the norm of $`Q^{(0)}`$ is at most $`5.4\sqrt{2n}`$.

## 2  Overlap and inner products at the two ends

Use a subscript on the truncation to the first $m$ sites, namely $0$. For each $s$ compute the following upper bounds.

$$
 \|A_{s,0}\|\le u_s,\qquad
 \|A_s-A_{s,0}\|\le t_s,\qquad
 \|B_{s,0}\|\le y_s-2b_s/\sqrt{m-1}.
$$

For brevity we allow upward rounding of the square roots below and of their reciprocals. The top-left and bottom-right squares are disjoint. After reflection and restriction to the top-left square, the only surviving part of $`A_s'`$ is the reflection of $`D^s`$, whose norm is at most $`c_s/m`$. Hence

$$
 \|A_s\pm A_s'\|\le x_s=
 \sqrt{2(u_s^2+2t_s^2+2u_sc_s/m)},\qquad
 \|B_s\pm B_s'\|\le\sqrt2\, y_s .
$$

The second bound uses the tail norm of the adjacent entries, $`\sqrt2 b_s/\sqrt{m-1}`$.

Let $`Q=Q^{(0)}`$, and let $`Q_0`$ denote its restriction to the first $m$ sites. For inner products on the same square, suppress the subscript $0$ and check the following four conditions.

$$
\begin{aligned}
 &\langle A_b,Q\rangle\ge-6,\qquad \langle A_d,Q\rangle\ge5.5,\\
 &-2\langle A_d,B_v\rangle-2\langle A_v,B_d\rangle+
       \langle A_b,B_d\rangle+\langle A_d,B_b\rangle\ge0,\\
 &2\langle Q,B_v\rangle-\langle Q,B_d\rangle\ge0 .
\end{aligned}\tag{2}
$$

Put $`w=5.4 k\sqrt{2n}/(n-1)`$. We can take the following bounds $`\|R_0\|\le X_s,\ \|R_1\|\le Y_s`$. When $s$ refers to the even sources $e,f$, use $b,d$ respectively on the right.

$$
\begin{aligned}
 X_s^{\rm odd}&=k x_s+l_s,\\
 X_s^{\rm even}&=
 \sqrt{k^2 x_s^2+w^2+4k^2 h_s/(n-1)+4kt_s w}+l_s+g,\quad
 h_b=6,\ h_d=-5.5,\\
 Y_s&=\sqrt2 k y_s+j_s .
\end{aligned} \tag{3}
$$

Indeed, in the squared norm of the main part of the even $`R_0`$, the cross term with $Q$ is
$`-4\alpha^2\langle A_s,Q\rangle/(n-1)`$. Apply (2) inside the square and Cauchy–Schwarz outside. The combination $`w^2-22k^2/(n-1)`$ with its negative term equals $`k^2(36.32/(n-1)+58.32/(n-1)^2)`$, which is positive and decreasing. Replace $`\alpha`$ by $k$ in this combination as a whole. For fixed $m$, the other upper bounds also do not increase with $n$.

Next we bound the following quantity from below.

$$
 C_*=\langle R_{f,0},R_{v,1}\rangle+\langle R_{f,1},R_{v,0}\rangle
 -\tfrac12(\langle R_{e,0},R_{d,1}\rangle+\langle R_{e,1},R_{d,0}\rangle)
$$

Truncate $`A_s,B_s`$ in (1) to the top-left square before reflecting, and omit the additional terms. The resulting value equals the left side of the second line of (2) times $`\alpha^2`$ plus the left side of the third line times $`\alpha^2/(n-1)`$, and is nonnegative. On the union of the two end squares the error bound for $`R_0`$ is

$$
 E_s=l_s+k\sqrt2 c_s/m+\mathbf1_{\rm even}\,g .
$$

For $`R_1`$ the global error bound is $`J_s=2\sqrt2 k b_s/\sqrt{m-1}+j_s`$. Thus $`-C_*\le L_{fv}+L_{ed}/2`$, where

$$
 L_{st}=E_sY_t+X_sJ_t+E_tY_s+X_tJ_s.
$$

For example, in the first term of the difference we bound the error from $`R_{t,1}`$ by $`X_sJ_t`$. The remaining part is supported on the two squares and has norm $`\sqrt2 k\|B_{t,0}\|\le Y_t`$, so the constant-term error contributes at most $`E_sY_t`$.

Polarization and parity give

$$
 \frac{\Delta F}{a}\ge M-P_{fv}(a)-P_{ed}(a)/2,\qquad
 P_{st}(a)=\frac12\left(\frac{\sqrt{(X_s^2+a^2Y_s^2)(X_t^2+a^2Y_t^2)}}a+L_{st}\right).\tag{4}
$$

Each square root divided by $a$ is convex, being the norm of a vector with nonnegative convex components $`X_sX_t/a,X_sY_t,Y_sX_t,aY_sY_t`$. Checking the two endpoints therefore covers the entire closed interval. For $`n\ge500`$ we verified $`M>2.19`$ by truncating the sum in (2) of the previous report at 500 terms. For $`320\le n<500`$ we used the earlier bound $`M>2.16`$.

## 3  Checking half-line sums

[edge.py](edge.py) sets $`K_0=8m`$ and checks $`1\le i\le m,\ i<j\le K_0`$ directly. For $`m<i<j`$ the sum of squares over both triangles is at most $`c_s^2/m^2`$. For the remaining range $`i\le m,\ j>K_0`$ use the following partial sums.

Set $`h_i=\sum_{r\ge i}r^{-2}`$ and $`w_i=w_i^s`$, and take $`(\gamma,d)=(2,0),(2,2),(3,2)`$ respectively.

$$
 a_{ki}=(H_s)_{ki}
  -\mathbf1_{k=0}\frac d i+\mathbf1_{k=i}\frac{\gamma h_i}2
  -\mathbf1_{k=i+1}w_i+\mathbf1_{k=i-1}w_{i-1},
 \qquad P_{ki}=\sum_{l=0}^k a_{li}\quad(0\le k\le m+1).
$$

We extend $`H_s`$ by zero outside its support. The relevant entry of $`A_s`$ is the sum of
$`\sum_k a_{ki}/(j-k)`$ and
$`-\gamma h_j/(2(j-i))+w_{j-1}/(j-i-1)-w_j/(j-i+1)`$. The latter has absolute value at most $`(\gamma+2b_s)/(j-m-1)^2`$. Apply summation by parts to the former. With $`L=K_0-m-1`$ the norm bound for the rectangular portion is

$$
 \frac{\|P_{m+1,\cdot}\|_2}{\sqrt L}
 +\frac{\sqrt{m+1}\,\|P_{0:m,\cdot}\|_F+
          \sqrt m(\gamma+2b_s)}{\sqrt{3L^3}} .
$$

Indeed, consecutive reciprocal denominators differ by at most $`1/(j-m-1)^2`$, so an integral comparison bounds the sum of squares. We double the rectangular sum of squares to count both triangles of the symmetric matrix before reflection.

## 4  Integers, rounding and correction of candidates

We use the same fixed-point arithmetic and digit splitting with $`D=2^{54}`$ as in [§3 of the finite-size appendix](finite_sizes.md). The validity of the check is independent of the numerical eigendecomposition used to generate candidates. We convert candidates to integers and check skew-symmetry, absolute column sums $`\le8D`$, an entry bound of $2D$ and a distance-weighted entry bound of $8D$. Each square has side at most 1024. We construct $`h_i`$ and the reciprocal-cube tails from the intervals in the earlier `finite.py`.

The following error bounds explain the margins in the checks.

- The error in $`h_i`$ is at most $`2^{14}/D`$. The error in $`i\sum_{r>i}r^{-3}`$ is at most $`(2^{20}+1)/D`$, and for every $`w^s_i`$ it is at most $`2^{21}/D`$. Thus each directly computed entry of $`A_s`$ before correction has error at most $`2^{24}/D`$. The total norm error is $`2^{24}\sqrt{2mK_0}/D<4\cdot10^{-6}`$. Each column of the partial sums $P$ contains at most 4 exceptional terms. The norm error of the partial-sum matrix before correction is at most $`10^{-5}`$.
- For the integer candidate $`\widetilde H_s`$ we check $`|(C\widetilde H_s)_{ii}|\le(2^{20}+9)/D`$. Here the candidate denotes its value after division by $D$. Set $`z_i=(C\widetilde H_s)_{ii}`$ and add a skew-symmetric matrix with superdiagonal $`\sum_{j\le i}z_j`$. Since $`\sum z_i=0`$, the correction stays within the first $m$ sites and gives an exactly zero diagonal. The norm of its commutator with $X$ is bounded by $`\sqrt2\,m^{3/2}\max |z_i|<3\cdot10^{-6}`$. For the commutator with $C$, equation (13) of the [even-component lemma](Z_bounds.md) and the diagonal formula give a norm below $`10^{-8}`$. The latter bound also holds on the half-line and is added once after calculating the tail.
- These estimates justify the allowance added to each upper bound on $`u_s,t_s,y_s`$, namely $`10^{-4}`$. The code rounds absolute values up to multiples of $`2^{-24}`$ before summing squares for matrix norms. It checks that entries are bounded by $20D$ and that the largest square times the column count is at most $`2^{62}`$ before summing each row. Row sums are added with Python integers. The column-sum bound and $`h_i<2,\ |w_i|\le1`$ keep the partial sums within 64 bits.
- To check (2) we further round matrix entries down to multiples of $`2^{-28}`$. We first check that the products in each inner product fit in 64 bits, then sum with Python integers. A norm error $`e=m/2^{28}`$ gives an inner-product error of at most $`e(\|U\|+\|V\|+e)`$. The code subtracts this error and compares the lower bounds with $-5.9,5.6,.5,m$ in order. The original fixed-point and correction errors on the square for the matrices $`A_s,B_s,Q`$ are each at most $`10^{-5}`$. For $Q$ we use the rounding error of $`4(h_{r+1}-H_{r-1}/r)`$. The recorded norms on the square are at most 1 for $`A_s`$, 56 for $`B_s`$ and, for $Q$, at most $`5.4\sqrt{2m}<245`$. Hence the error in a single inner product is below $.006$, and the margins above establish (2).

[verify.py](verify.py) runs the checks together. Each line of the [record](verify.txt) gives the width $m$, the minimum chain length and the lower bounds in (4) at the two gradient endpoints. Lower bounds are multiplied by $`10^5`$ and rounded down. Norm upper bounds are rounded up.
