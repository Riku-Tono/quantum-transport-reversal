# The third term of the residual outside the edge region

**English** · [日本語](../../ja/generalN/delta_proof/leak.md) · [Project overview](../../README.md)

In [tapering formula (2)](../residual_proof/taper.md) set $`\alpha=1/(2R_m)`$, $L=m-1$, $r=m-i$, $`f_i=r/L`$ and $q=j-m$. Count only one side of the rectangle $`1\le i\le m<j<\infty`$. Let $`U_b=A,\ U_d=B/R_m,\ W_s=U_s-J`$ and $`V_s=[X,W_s]=[X,U_s]-\alpha C`$. Write the third term as

$$
 (T_s)_{i,m+q}=-\frac{f_iq}{L(q+r)}\sum_{k=1}^m\frac{(V_s)_{ik}}{q+m-k}
$$

Here $`T_s`$ differs from the tapering matrix. Also set $`V_v=V_d+V_b/2,\ T_v=T_d+T_b/2`$.

**Lemma.** For every $`m\ge5000`$,

$$
 \boxed{\sqrt m\,\|T_b\|_F<.078,\qquad \sqrt m\,\|T_d\|_F<.075,\qquad \sqrt m\,\|T_v\|_F<.075.}
$$

This estimate excludes the second term from the column sums $`\delta`$ and the diagonal correction. We assume the [bounds on Z](../residual_proof/Z_bounds.md), [diagonal estimates](../residual_proof/diagonal.md) and [commutator formula (7)](../residual_proof/symbols.md). The [verification script](leak.py) and [computation log](leak.txt) cover the finite sums and constants at the end.

## 1. Bounding the exterior columns together

Set $`t=\log m`$, $`c(q)_k=(q+k-1)^{-1}`$ and $`w_q=q/(q+L)`$. Use the norm $`\|a\|_w^2=\sum_{q\ge1}w_q^2\|a(q)\|_2^2`$ for a family of columns. Replacing $`V_s`$ in the third term by a reflection-invariant matrix $M$ gives

$$
 \|T(M)\|_F\le\|Mc\|_w/L. \tag{1}
$$

Indeed, $`f_i q/(q+r)\le w_q`$ and the input is the reflection of $c(q)$. We use the numerical bounds

$$
 \|c\|_w^2<.501,\quad \|c\|_w<.708,\quad
 \|c_-\|_w^2<.024,\quad
 \|(2tI-C)c\|_w<1.8,\quad L\|T(I)\|_F<.409. \tag{2}
$$

Here $`c_-`$ is the part odd under reflection. We check each bound in turn.

- The estimate $`\|c(q)\|^2\le q^{-2}+L/[q(q+L)]`$ gives $`\|c\|_w^2\le1/2+(1+4/27)/L`$. We bounded $`\sum_{q\ge1}Lq/(q+L)^3`$ by the integral plus the maximum.
- With a prime denoting reflection, $`\langle c(q),c(q)'\rangle\ge m/(q+L/2)^2`$. The function $`y^2/((y+1)^2(y+1/2)^2)`$ is unimodal with maximum at most $1$ and integral $`6-8\log2`$ on the positive half-line. Thus the weighted sum of inner products is at least $`(m/L)(6-8\log2-1/L)`$. Half the difference between the squared norm and this sum is the squared norm of the odd part.
- Let $`d_i^0=2t-H_{i-1}-H_{m-i}\ge0`$. Nonnegativity follows from the upper bound on the central row sum. The mean and variance in §5 of the bounds on Z give $`\sum_i(d_i^0)^2\le m(.85^2+.72)`$. Partial fractions yield $`((2tI-C)c(q))_i=c(q)_i(d_i^0-\sum_{k<i}c(q)_k+\sum_{k>i}c(q)_k)`$. Using $`\sum_q w_q^2 c(q)_i^2\le1/L`$ and $`\sum_k c(q)_k\le\sqrt m\,\|c(q)\|`$ gives the upper bound

  $$
   \sqrt{m(.85^2+.72)/L}+\sqrt m\,(\sqrt{1.645}/L+1/\sqrt{3L}).
  $$

  For the second term we used $`w_q\|c(q)\|^2\le1/(qL)+L/(q+L)^2`$.
- For the identity matrix return to the expression before (1). For $`r\ge1`$ we have $`\sum_{q\ge1}q^2/(q+r)^4\le1/(3r)+1/(16r^2)`$. Hence $`L^2\|T(I)\|_F^2\le(m/6+1/16)/L`$.

In the eigenbasis of $C$ split $`V_s`$ into the diagonal, the part with $`0<|\Delta|\le5`$ and the part with $`|\Delta|>5`$, where $`\Delta=\lambda_i-\lambda_j`$. Each part is reflection-invariant.

## 2. Diagonal

For each row use the notation $`a_i,d_i,c_i,r_i,b_i,\varepsilon_i`$ from the diagonal estimates. Here $`c_i`$ is the expectation of the shift. Set $`z=e^{-\lambda}`$ and $`\Phi=\log z/(z-1)`$. Suppressing indices, we have

$$
 |\varepsilon|<.016,\quad 0\le b\le\min(.75,2.54r),\quad
 \Phi/1.147\le1/r\le\Phi+.277.
$$

This follows from (3) and (8) of the diagonal estimates and (5) of the bounds on Z. Write the diagonal entries as $`D_b=a-\alpha\lambda`$ and $`D_d=d-\alpha\lambda`$. Here $`D_s`$ denotes a diagonal term, distinct from the divided-difference matrix. Set $`h=2\alpha t`$. The table below gives values satisfying $`|D_s-\nu_s|\le\eta_s+\gamma_s(2t-\lambda)`$.

| $s$ | $`\nu_s`$ | $`\eta_s`$ | $`\gamma_s`$ |
|---|---:|---:|---:|
| $b$ | $-h$ | $.18$ | $.545$ |
| $d$ | $.87h-1.6$ | $.13h+1.6$ | $.305$ |
| $v$ | $.37h-1.6$ | $.13h+1.69$ | $.5775$ |

Indeed, use equation (1) of the diagonal estimates. For $`\lambda<0`$ we have $`r<2.49,\ -1\le c\le.5`$, so both bounds follow from $`|a|<4.14`$ and $`|D_d|<2.1`$. For $`\lambda\ge0`$ we have $`c\ge.499`$, and $`\lambda\le\Phi\le\lambda+1`$ gives

$$
 0\le a\le 2.93/\max(1,\lambda)\le .18+.24(2t-\lambda).
$$

The last inequality follows from convexity and the two endpoints of $`[1,2t]`$. This gives the row for $b$. The lower bound for $d$ is

$$
 Rd\ge .87\lambda-5.08-.87\lambda(e^{-\lambda}/2+2/(m+1))
 \ge .87\lambda-3.2R
$$

For the upper bound, when $`\lambda\ge5`$ use $`1/r\le\lambda+.32`$ and $`b\ge(1-1/m)(1-1/(\lambda+\log4))/(\lambda+\log4)\ge.45/\lambda`$. Then $`Rd\le\lambda`$. For $`0\le\lambda<5`$ it suffices to use $`Rd\le\lambda+1.277`$.

Thus (1), (2) and the spectral decomposition give the following upper bound on the diagonal contribution scaled by $`\sqrt m`$.

$$
 \frac{\sqrt m}L\left(.409|\nu_s|+.708\eta_s+1.8\gamma_s\right) \tag{3}
$$

For $v$ we set $`D_v=D_d+D_b/2`$ and combine $`\nu_d+\nu_b/2`$ before taking the absolute value. To compute the upper bound use $`h\le.61t`$. The inequality $`.37h-1.6>0`$ follows from $`h\ge t/1.645`$.

## 3. Nearby eigenvalue pairs

Choose eigenvector signs so that $`p_i=v_i^{\mathsf T}e_1>0`$. In the eigenbasis of $C$, both $`W_*=(m+1)I/2-X`$ and $`\mathbf1`$ are entrywise nonnegative. Since $`\|W_*\|_{\rm op}=L/2`$, the Neumann series shows that

$$
 c(q)=((q+L/2)I-W_*)^{-1}\mathbf1
$$

is nonnegative in the same basis.

Take $`h_i`$ to be $`p_i`$ for $b$ and $`v_i^{\mathsf T}(1,1/2,\ldots,1/m)^{\mathsf T}/\sqrt R`$ for $d$. Set $`R=R_m`$. Within a parity class, the absolute logarithmic slope of $`H_i=h_i/x_i`$ is at most $1$. The commutator formula (7) therefore gives, for $`0<|\Delta|\le5`$,

$$
 |(V_s)_{ij}|\le 4h_i h_j(\cosh5-1)/25 .
$$

For each reflection parity, the norm of $h$ is at most $.71$. Its square is $1/2$ for $b$ and $`1/2\pm H_m/((m+1)R)`$ for $d$. The inner products of $h,c(q)$ in the two parity classes are both nonnegative. Their sum is at most $`g_s/q`$, where $`g_b=1,\ g_d=(t+1)/\sqrt{1.642}`$, as seen by taking the inner product in the original basis. Thus by (1) and $`\sum_{q\ge1}(q+L)^{-2}\le1/L`$ the contribution of nearby pairs, multiplied by $`\sqrt m`$, is bounded by

$$
 \frac{\sqrt m}L\, .71\frac{4(\cosh5-1)}{25}\frac{g_s}{\sqrt L} \tag{4}
$$

For $v$ use the triangle inequality and set $`g_v=g_d+g_b/2`$.

## 4. Distant eigenvalue pairs

For $`|\Delta|>5`$, bound the squared norms of the even and odd blocks divided by $m$ by $`E_+,E_-`$, respectively. Then (1), (2) and the operator norm bound for each block give the following upper bound on the contribution multiplied by $`\sqrt m`$.

$$
 \frac mL\sqrt{.501E_+ + .024E_-} \tag{5}
$$

We construct $`E_\pm`$ as in §§4–6 of the bounds on Z. Here we retain the factor $`|\Delta|^{-4}`$.

First, in (6) and (7) of that appendix we may take $`d_+,d_-`$ to be $3.5,.2$ for $`z\ge.01`$ and $`7,1/\sqrt z`$ otherwise. To check the former, for $b=m+1,m+2$ the minimum row sum of $`zW_b`$ satisfies

$$
 M_b\ge\sqrt z+H_m-H_{20}-1/(420z)\ge t-3.2 .
$$

We summed the lower bounds on $`zW_j`$ starting at $j=21$. Taking $k=20$ in the increment bound of that appendix and using $`2\log(20b)+1.16\le2t+7.16`$ gives

$$
 D_b/t\le19/(20t/(2t+7.16)-t/(t-3.2))<3.5 .
$$

Also $`1/D_b\le1/M_b<.2`$.

For $`\Delta>5`$, we have $`|(V_s)_{ij}|\le2x_i h_j H_j/\Delta^2`$ by the commutator formula (7) and $`H_i\le H_j`$. In the even block, $`\lambda_i`$ has mean $`\mu\ge2t-.85`$ and variance $`\le.72`$ under the weights $`x_i^2/m`$. Set $`D=2t-.85+\log z_j`$ to obtain

$$
 \frac1m\sum_{i:\Delta>5}\frac{x_i^2}{\Delta^4}\le
 M(D)=D^{-4}+.72\sum_{k=0}^3\frac{k+1}{5^{4-k}D^{k+2}}
 \qquad(D\ge4).
$$

Indeed, writing $`d=\mu-\lambda_j\ge D`$, we have $`\Delta^{-4}`$ equal to $`d^{-4}-4(\Delta-d)d^{-5}+(\Delta-d)^2\sum_{k=0}^3(k+1)/(\Delta^{4-k}d^{k+2})`$. Replacing $`\Delta`$ in the sum by $5$ gives a quadratic that is nonnegative on the entire real line. Its quadratic coefficient is at least $`4/d^6`$, as can be checked for $`d\ge4`$. We can therefore extend the sum to all even modes and average. The trivial bound $`5^{-4}`$ is always available. In the odd block $`\sum x_i^2/m<3.3`$ suffices.

Counting both orderings and substituting (4), (5) and (7) from the bounds on Z, we can take $`E_\pm`$ to be upper bounds on the following sums.

$$
 \frac2m\sum_{\sigma_j=\pm1}
 z_j(2-z_j/2)B_s(z_j)^2 K_\pm(z_j),
 \quad B_b=1.147/\Phi+.0024,\qquad B_d=(\Phi+.277)/1.642,
$$

$$
 K_+=d_+tM(D),\qquad K_-=3.3d_-/5^4 .
$$

For $`D<4`$ replace $M(D)$ by $`5^{-4}`$.

**Uniform bounds from finite sums.** In the covering of §6 of the bounds on Z, $x$ and $`\theta_j/\pi`$ differ by at most $2/m$. The right endpoint of the even covering is at most $1+1/m$ and that of the odd covering is at most $1$. For $`x\in[j/1000,(j+1)/1000]`$ and $`j=2,\ldots,1000`$ enclose $`\theta/\pi`$ in $`[(j-1)/1000,\min(1,(j+2)/1000)]`$. Bound each factor at the two endpoints for $`z=4\sin^2(\theta/2)`$. Use the monotone decrease of $`\Phi`$. Since $`D>4`$, the quantity $tM(D)$ decreases with $t$. We therefore use $`t=\log5000`$.

For $`x<.002`$, we have $`\theta/\pi\le.003`$, $`\lambda>9`$ and $`B_b\le1,\ B_d\le(\lambda+.32)/1.642`$. On this range replace $tM(D)$ by $`1.1\lambda/5^4`$. When $`t\le1.1\lambda`$ the trivial bound suffices. Above that threshold use monotonicity starting at $`t=1.1\lambda`$ and the bound $`M(1.2\lambda-.85)<5^{-4}`$. Substituting these bounds into $`2e^{-\lambda}B_s^2K_\pm`$ makes each term decreasing for $`\lambda\ge9`$, so we evaluate at $9$.

**Case $v$.** As in the proof of the commutator formula (7), distinct modes with the same parity satisfy $`(V_b)_{ij}\le0,\ (V_d)_{ij}\ge0`$. Thus $`|(V_v)_{ij}|^2\le |(V_d)_{ij}|^2+|(V_b)_{ij}|^2/4`$. For $`E_\pm`$ in (5) use the value for $d$ plus $1/4$ of the value for $b$.

## 5. Total

After these substitutions the right-hand sides of (3), (4) and (5) are nonincreasing for $`m\ge5000`$. The script [leak.py](leak.py) checks the upper bounds at the endpoint $m=5000$ using 112-bit Arb interval arithmetic in python-flint. Run `python -X utf8 -B leak.py` in this directory.

| $s$ | Diagonal | Nearby pairs | Distant pairs | Upper bound on total |
|---|---:|---:|---:|---:|
| $b$ | .045737 | .001664 | .030452 | .078 |
| $d$ | .047447 | .012358 | .015141 | .075 |
| $v$ | .040258 | .013190 | .021473 | .075 |

This lemma alone leaves the weighted interior norm and the sign of the full edge correction undetermined.
