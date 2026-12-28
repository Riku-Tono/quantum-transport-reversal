# Correcting the diagonal via the first off-diagonal

**English** · [日本語](../../ja/generalN/theta_proof/correction.md) · [Project overview](../../README.md)

Use the [candidate](../residual_proof/reduction.md) of width $m$ from §3. Throughout this section $h$ is **the combined sequence after multiplication by $`\alpha=1/(2R_m)`$**. Set $L=m-1$, $`f_i=(m-i)/L`$, $`F=\operatorname{diag} f`$, $`Z=\zeta(2)`$ and $`\lambda=\alpha(Z-R_m)`$. Let $`U_b=A,\ U_d=B/R_m`$, $`J_{ij}=\alpha\operatorname{sgn}(i-j)/(i-j)^2`$ with zero diagonal, and $`W_b=U_b-J,\ W_d=U_d-J`$. For $v$ combine all matrices and sequences as $d+b/2$. Use $`T=FW_s F`$ and $`w=w^s`$ from [§3 on edge sequences](../toeplitz_proof/finite.md). We suppress $s$ where clear.

$$
h_k=\alpha w_k+\tfrac12\sum_{i\le \min(k,m)} [C_m,T]_{ii},\qquad
h_0=0,\quad q_i=h_i-h_{i-1}.
$$

For $`k\ge m`$, $`h_k=\alpha w_k`$. Let $Y(h)$ be the skew-symmetric matrix with first superdiagonal $h$, let $`D=[C,Y(h)]`$ be semi-infinite, and let $`\operatorname{off}`$ remove the site diagonal. Subscript $0$ denotes restriction to the first $m$ sites. Set $`D^{\rm int}=[C_m,Y(h)_0]`$. The matrix $`D_0`$ includes a term from $`h_m`$ and therefore differs from $`D^{\rm int}`$. Write $`\|\cdot\|`$ for the Euclidean or Frobenius norm and set $`|M|_*=\|M\|/\sqrt m`$.

**Lemma.** The following strict upper bounds hold for all integers $`m\ge6652`$.

| Quantity | $b$ | $d$ | $v$ |
|---|---:|---:|---:|
| $`\sqrt m\,\|q\|`$ | .071 | .0397 | .0521 |
| $`\sqrt m\,\|\operatorname{off} D\|`$ | .158 | .0882 | .116 |
| $`\sqrt m\,\|D_{i\le m<j}\|`$ | .0055 | .0031 | .0040 |
| $`\lvert [X,Y(h)]_0\rvert_*`$ | .0083 | .0041 | .005 |
| Same quantity using the full norm in the [linear-term estimate](weighted_v.md) | .0078 | .002 | .0036 |
| $`\sqrt m\,\|D^{\rm int}\|`$ | .224 | .125 | .162 |
| $`\sqrt m\,\|\operatorname{off}(D_0-D^{\rm int})\|`$ | .0043 | .0022 | .0022 |
| $`\sqrt m\,\|D_0-D^{\rm int}\|`$ | .0087 | .0044 | .0044 |

## 1. Bounding the variation of the site diagonal via the position commutator

In the table below, the coefficients $`\tau,\omega,\epsilon`$ combine linearly, including those for $v$. We use $`b_s,c_s`$ in the bounds $`|w_i|\le b_s/i,\ |\Delta w_i|\le c_s/i^2`$, with $`\Delta w_i=w_i-w_{i-1}`$. In [§4.1 of the edge-sequence estimates](../toeplitz_proof/finite.md), $`c_s`$ is denoted by $`L_s`$.

| $s$ | $`\tau`$ | $`\omega`$ | $`\epsilon`$ | $`b_s`$ | $`c_s`$ | $`A_s`$ | $`B_s`$ | $`o_s`$ | $`v_s`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $b$ | 1 | 1 | $-1$ | 1 | 1 | .83 | 1.916 | .057 | 1.442 |
| $d$ | 1 | 0 | 1 | .5 | .5 | .208 | .70 | .035 | .710 |
| $v$ | 1.5 | .5 | .5 | .5 | $1/3$ | .35 | .78 | .045 | .875 |

Here $`A_s,B_s`$ are numerical upper bounds. Set $`V=[X,W_s]=[X,U_s]-\tau\alpha C_m`$ and let $`\mathcal O`$ remove the diagonal in the eigenbasis of $`C_m`$. The [linear-term estimate](weighted_v.md) gives $`|\mathcal O V|_*<o_s`$. One can also verify $`|V|_*<v_s`$ using only [equation (3) for small gradients](../residual_proof/small.md). Indeed, for $b$, $`\langle C_m,[X,U_b]\rangle/m=1-1/m`$ gives $`|V|_*^2<2.373-2\alpha(1-1/m)+3.29\alpha^2`$. For $d,v$, use the fact that $`\alpha`$ differs from $.30$ by at most $.005$.

Use $`K=K_s`$ from the [tapering formula](../residual_proof/taper.md) and write $`k_i=K_{ii},\ \bar k=m^{-1}\sum k_i,\ d_i=k_i-\bar k`$. The sequence $k$ is reflection-symmetric. Taking the trace of the matrix corresponding to $`2k_i`$ in [equation (2) for the even component](../residual_proof/Z_bounds.md) gives $`\bar k=\tau+\epsilon/m`$. Also, by [§2 of the small-gradient diagonal correction](../delta_proof/small675.md),

$$
[V,C_m]_{i,i+1}=d_i-d_{i+1}.
$$

Set $`y_k=\sum_{i\le k}d_i`$, so $`y_0=y_m=0`$. Summation by parts over the nearest-neighbor entries gives

$$
-2\|d\|^2=\operatorname{tr}([V,C_m]Y(y))=
\langle\mathcal O V,[C_m,Y(y)]\rangle .
$$

The last equality uses the vanishing diagonal of the commutator in the eigenbasis of $`C_m`$. The orthogonal sum of [equation (13) for the even component](../residual_proof/Z_bounds.md) and the site diagonal $`-2d_i`$ gives $`\|[C_m,Y(y)]\|\le\sqrt{4+\pi^2/2}\|d\|`$. Therefore

$$
\|d\|\le\sqrt{1+\pi^2/8}\|\mathcal O V\|<1.495\sqrt m\,o_s,\qquad
\|Fd\|\le\|d\|/\sqrt2 . \tag{1}
$$

The last inequality follows because reflection takes $`f_i`$ to $`1-f_i`$.

## 2. Differences of the combined sequence

Write $`i'=m+1-i,\ u=i-1,\ r=m-i`$, $`H_i^{(2)}=\sum_{j\ge i}j^{-2},\ p_i=\sum_{j\ge i}j^{-3}`$ and $`\ell_i=\alpha(2(\tau-\omega)/i-\tau H_i^{(2)})`$. For $E$ in the tapering construction we have

$$
E_{ii}/2=\alpha\Delta w_i+\omega\lambda\,\mathbf1_{i=1},\qquad
[C_m,W_s]=-E+E'.
$$

Also, setting $`G=[X,C_m]`$ gives $`(GW_s)_{ii}=2\tau\alpha Z-k_i+\ell_i+\ell_{i'}`$. Using $`[C_m,T]_{ii}=f_i^2[C_m,W_s]_{ii}+2f_i(GW_s)_{ii}/L`$ and writing $`1-f_i^2=2u f_i/L+u^2/L^2`$, we obtain for $`1\le i\le m`$

$$
\begin{aligned}
q_i&=f_i(a_i-d_i)/L+\beta_i/L^2,\\
a_i&=2\alpha u\,\Delta w_i+\ell_i-\omega L\lambda\,\mathbf1_{i=1},\\
\beta_i&=r(2\tau\lambda-\epsilon/m)
  +\alpha u^2\Delta w_i+\alpha r^2\Delta w_{i'}+r\ell_{i'} .
\end{aligned}\tag{2}
$$

We next prove $`\|a\|<A_s,\ |\beta_i|\le B_s`$. For $`i\ge2`$,

$$
 -2/i^2\le 2(i-1)p_i-H_i^{(2)}\le0.
$$

This follows from $`1/(2i^2)\le p_i\le1/(2(i-1/2)^2)`$ and $`1/i\le H_i^{(2)}\le1/i+1/i^2`$. The quantity $`a_i/\alpha`$ equals this difference for $b$ and the difference plus $`2/i^2`$ for $d$. Thus $`|a_i|\le2\alpha/i^2`$, including the case $v$. At $i=1$ the respective upper bounds on $`|a_1|/\alpha`$ are $`Z+1,\ 2-Z,\ 1.5Z-1.5`$. Here we used $`L\lambda/\alpha\le1`$. Now $`\sum_{i\ge2}i^{-4}<.083`$ gives $`A_s`$.

Since $`\alpha/(m+1)\le\lambda\le\alpha/m,\ .303<\alpha<.305`$, the values of $`m(2\tau\lambda-\epsilon/m)`$ lie in $`[0,1.61],[-.395,0],[0,.415]`$, respectively. For $`i\ge2`$, the quantity $`(i-1)^2\Delta w_i`$ lies in $`[0,1/2]`$ for $b$ and in $`[-1/2,0]`$ for $d$, and has absolute value at most $1/3$ for $v$. Also, $`(i-1)\ell_i/\alpha`$ lies in $`[-1,0]`$ for $b$, in $`[0,1]`$ for $d$ and in $`[-1/2,1/2]`$ for $v$. The last interval follows by substituting $`1/i\le H_i^{(2)}\le1/(i-1)`$ into $`2/i-1.5H_i^{(2)}`$. This yields $`B_s`$.

For $`i>m`$, we have $`|q_i|\le\alpha c_s/i^2`$. Hence

$$
J_s=1.495\sqrt m\,o_s,\qquad
P_s=\frac{mB_s}{L^2}+\frac{\alpha c_s}{\sqrt3\,m},\qquad
\sqrt m\|q\|\le\frac{\sqrt m}{L}\left(J_s/\sqrt2+A_s\right)+P_s. \tag{3}
$$

On the half-line, $`\|\operatorname{off}D\|\le(\pi/\sqrt2)\|q\|`$. To see this, extend $h$ by zero to the left in the proof of [equation (13) for the even component](../residual_proof/Z_bounds.md). Since $`h\in\ell^2`$, the finite-sequence proof applies by passing to the limit of truncations.

Construct $`D^{\rm int}`$ by setting $`h_m`$ and all subsequent entries to zero. Thus $`\sqrt m`$ times its norm is at most $`\sqrt{4+\pi^2/2}(\sqrt m\|q\|+\alpha b_s/\sqrt m)`$. Also, with $`c_i=1/(m+1-i)`$, we have $`D_0-D^{\rm int}=-h_m(ce_m^{\mathsf T}+e_m c^{\mathsf T})`$. Its norm times $`\sqrt m`$ is at most $`\sqrt{2(Z+1)}\alpha b_s/\sqrt m`$ including the diagonal, and at most $`\sqrt{2(Z-1)}\alpha b_s/\sqrt m`$ for the off-diagonal part alone.

## 3. The exterior rectangle

From the differences $`q_i`$ separate the sequence $`q_i^*=f_i(a_i-d_i)/L`$ on $`1\le i\le m`$, extended by zero elsewhere. Bound the remainder using $`P_s`$ in (3). For $`p=j-i\ge2`$ we have

$$
D_{ij}=\frac{2}{p^2-1}\sum_{k=i+1}^{j-1}q_k-\frac{q_i+q_j}{p+1}.
$$

For $p=1$ only the second term remains. Restricting to $`i\le m<j`$ gives $`q_j^*=0`$, and $`i\le k\le m`$ implies $`f_k\le\min(1,(p-1)/L)`$. Thus, along the diagonal at distance $p$, the norm of the contribution from $`q^*`$ is bounded by

$$
\frac{3}{p+1}\min(1,(p-1)/L)\frac{A_s+J_s}{L}
$$

Split the sum into $`p\le L`$ and $`p>L`$ to obtain $`\sum_{p\ge1}\min(1,(p-1)/L)^2/(p+1)^2\le 2/L`$. For the remaining differences, use the bound on the full off-diagonal part and divide the coefficient by $`\sqrt2`$ because the rectangle is disjoint from its transpose. This yields

$$
\sqrt m\|D_{i\le m<j}\|\le\sqrt{18m/L^3}\,(A_s+J_s)+\frac{\pi}{2}P_s. \tag{4}
$$

## 4. The combined sequence and the linear term

For $`1\le k<m`$ set $`g_k=1-(k-1/2)/L`$. Summing the site diagonal of $`[C_m,W_s]=-E+E'`$ through $k$ gives

$$
\sum_{i\le k<j\le m}\frac{(W_s)_{ji}}{j-i}
=-\alpha w_k+\alpha(w_m-w_{m-k})-\omega\lambda .
$$

To obtain $`h_k`$, multiply each summand on the left by $`f_if_j`$ and add $`\alpha w_k`$. With $`p=j-i,\ t=k+1/2-i`$ the expansion is

$$
f_i f_j=g_k^2+\frac{g_k(2t-p)}L-\frac{t(p-t)}{L^2}
$$

The sum of the constant term and $`\alpha w_k`$ has absolute value at most $`\alpha(4b_s+\omega)/L`$. Indeed, use $`1-g_k^2\le2k/L`$ and $`g_k^2\le (m-k)/L`$.

For the remaining two terms use $`(W_s)_{ji}/p=V_{ji}/p^2`$. For each $p$, extend the sequence $`V_{i+p,i}`$ by zero and convolve it with the coefficients indexed by $`t=1/2,3/2,\ldots,p-1/2`$. The factor in the 2-norm bound is the sum of absolute values of the coefficients. For the linear coefficients, $`\sum_t|2t-p|\le p^2/2`$. Because $V$ is reflection-invariant and the coefficients are antisymmetric, the output before multiplication by $`g_k`$ is antisymmetric under $`k\mapsto m-k`$. Thus multiplication by $`g_k`$ gives an output norm at most $`1/\sqrt2`$ times the original norm. For the quadratic coefficients we have $`\sum_t t(p-t)=p(2p^2+1)/12`$. Cauchy–Schwarz in $p$ and the identity $`\sum_{p,i}|V_{i+p,i}|^2=\|V\|^2/2`$ give

$$
\begin{aligned}
\lvert [X,Y(h)]_0\rvert_*&=\sqrt{2/m}\,\|(h_k)_{1\le k<m}\|\\
&\le \frac{\sqrt2\alpha(4b_s+\omega)}L+
 \frac{|V|_*}{\sqrt L}
 \left(\frac1{\sqrt8}+
 \sqrt{\frac1{L^3}\sum_{p=1}^L
       \left(\frac p6+\frac1{12p}\right)^2}\right).
\end{aligned}
$$

The sum in parentheses divided by $`L^3`$ is at most $`(1+1/L)(2+1/L)/216+1/(36L^2)+Z/(144L^3)`$, so the parenthetical factor is less than $.45$. The final check also uses $`1/\sqrt L\le\sqrt m/L`$. Substituting $`v_s`$ from §1 for $`|V|_*`$ gives row 4 of the opening table. Using the bound $(1.338,.323,.620)$ from the [linear-term estimate](weighted_v.md) gives row 5.

After replacing $`\alpha`$ by $.305$, each upper bound is nonincreasing in $m$. The script [correction.py](correction.py) checks these bounds at $m=6652$ using integer and rational arithmetic, rounding positive square roots upward in increments of $`10^{-18}`$. [Results](correction.txt)
