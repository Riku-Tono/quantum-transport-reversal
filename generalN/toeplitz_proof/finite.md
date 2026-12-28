# Uniform bounds from Toeplitz commutators at β = 1

**English** · [日本語](../../ja/generalN/toeplitz_proof/finite.md) · [Project overview](../../README.md)

## Conclusion

Let $`n=N-1,\ a=d/J`$. For the weak-dephasing criterion defined below, we have

$$
\boxed{\quad
\begin{array}{ll}
n\ge186,&11/100\le a\le19\\
\text{or}\quad n\ge212,&1/10\le a\le19
\end{array}
  \quad\Longrightarrow\quad \frac{F(-a)-F(a)}{a}>0.03 \quad}
$$

There is no upper limit on chain length. In particular, for $`N\ge213`$ this closes the previously open range $`0.10\le a<0.3`$. Section 6 further lowers the left endpoints for $`N\ge321,769,3073`$ to $0.09,0.08,0.07$ respectively.

The key is to set upper diagonal $r$ to $`-\alpha/r^2`$, making the position commutator exactly $`\alpha C`$. For even sources we multiply this flow by the mean position and use $`K^2`$ to cancel terms growing with size. The remaining edge kernels are controlled by $1/(ij)$. The accompanying `finite.py` checks finite sums and numerical constants using only the standard library, with all decisions made in integer or rational arithmetic.

## 1. Criterion and projection

Set $`X=\operatorname{diag}(1,\ldots,n)`$ and $x=X-(n+1)I/2$ and define

$$
C_{ij}=\begin{cases}1/|i-j|&i\ne j,\\0&i=j,\end{cases}
\qquad K=C+ax,\qquad t_i=1/i,\qquad R=t^{\mathsf T}t.
$$

Centering $K$ leaves the space of commuting matrices unchanged. Write $`\mathcal J`$ for the reversal matrix and set $`V'=\mathcal J V\mathcal J`$, $`T=tt^{\mathsf T}/R`$ and $`E_i=e_ie_i^{\mathsf T}`$. We use Frobenius inner products and norms. The operation $`\operatorname{off}`$ removes the diagonal. For real symmetric $S$ put $`\bar S=S-(\operatorname{tr} S)I/n`$.

For $K$ and a commuting real symmetric matrix $W$, denote the Riesz representative of $`\operatorname{off} W\mapsto\langle W,\bar S\rangle`$ by $`P_S`$ and define $`G(S,V)=\langle P_S,P_V\rangle`$. This is well-defined since the only diagonal matrices that commute are scalar matrices. Equivalently, this polarizes $`G(S,S)=\sup_{[K,W]=0}(2\langle W,\bar S\rangle-\|\operatorname{off} W\|^2)`$.

We have $`F(a)=G(T,T-E_n)`$ and $`F(-a)=G(T',T'-E_1)`$, the latter by reflection symmetry. Use the following sources.

$$
s_b=E_n-E_1,\quad s_d=T'-T,\quad s_v=s_d+s_b/2,\qquad
s_e=E_1+E_n,\quad s_f=T'+T .
$$

Expansion gives $`\Delta F=F(-a)-F(a)=G(s_f,s_v)-G(s_e,s_d)/2`$.

Let $`\Pi`$ be the orthogonal projection onto $`\{\operatorname{off}W:[K,W]=0,\ W^{\mathsf T}=W\}`$. If we choose a skew-symmetric $`A_S`$ so that $`M_S=\bar S+[K,A_S]`$ has zero diagonal, then $`P_S=\Pi M_S`$. Indeed, $`\langle W,[K,A_S]\rangle=0`$. For any $`Q_S\in\operatorname{im}\Pi`$ put $`R_S=M_S-Q_S`$. Then

$$
G(S,V)=\langle Q_S,M_V\rangle+\langle M_S,Q_V\rangle
 -\langle Q_S,Q_V\rangle+\langle\Pi R_S,\Pi R_V\rangle. \tag{1}
$$

There is no need to optimize $`Q_S`$.

## 2. Flows and leading term

Set $`\alpha=1/(2R)`$ and define the skew-symmetric matrices $A,B$ by

$$
A_{i,i+r}=-\alpha/r^2\quad(r\ge1),\qquad
B=\{x,A\}/(n-1),\qquad \{U,V\}=UV+VU
$$

For $`s_b,s_d`$ take $`L_S=A`$ and for $`s_e,s_f`$ take $`L_S=B`$. For the diagonal correction put

$$
y_i=\tfrac12\sum_{\ell=1}^i(\bar S+[C,L_S])_{\ell\ell},
\qquad Y_{i,i+1}=y_i=-Y_{i+1,i}
$$

and set the remaining entries to zero. Since $`y_0=y_n=0`$ and $`[C,Y]_{ii}=-2(y_i-y_{i-1})`$, the choice $`A_S=L_S+Y`$ satisfies the conditions of (1). For index $v$ sum the contributions from $d$ and $b/2$.

Since $`[x,A]=\alpha C`$ and $`[x,B]=\alpha\{x,C\}/(n-1)`$ we choose

$$
Q_b=Q_d=\alpha a C,\qquad Q_v=3\alpha a C/2,\qquad
Q_e=Q_f=\alpha\,\operatorname{off}(K^2)/(n-1)
$$

Then $`R_S=R_{S,0}+aR_{S,1}`$ and $`R_{S,1}=[x,Y]`$. This cancels the large term linear in $a$ exactly.

Write $`u=t^{\mathsf T}Ct/R,\ h_*=\mathbf1^{\mathsf T}Ct/R`$. The first three terms of (1) contribute the following to $`\Delta F`$.

$$
a\,m=\alpha a\left(3u+
\frac{(n+1)u-2h_*-\alpha\,\operatorname{tr}(C^3)}{n-1}\right).
$$

Indeed, $`\langle C,M_f\rangle=2u,\ \langle C,M_e\rangle=0`$, $`\langle\operatorname{off}K^2,M_v-M_d/2\rangle=a((n+1)u-2h_*)`$ and $`\langle C,\{x,C\}\rangle=0`$.

With $`H_i=\sum_{j=1}^i1/j`$ we have

$$
Ru=4\sum_{r=1}^n\frac{H_{r-1}}{r^2},\qquad
Rh_*=\tfrac32(H_n^2-R),\qquad
\operatorname{tr}(C^3)=12\sum_{r=1}^n\frac{(n-r)H_{r-1}}{r^2}
=3nRu-6(H_n^2-R).
$$

The first and third identities follow from $`\sum_{j=1}^{r-1}1/(j(r-j))=2H_{r-1}/r`$. For the third, group triples by their largest separation $r$. For the second use $`\sum_i H_{n-i}/i=H_n^2-R`$, obtained by grouping the same sum by $i+j$. Hence

$$
m=\frac{u(5n-4)}{4R(n-1)}
>\frac{5}{\zeta(2)^2}\sum_{r=1}^{186}\frac{H_{r-1}}{r^2}>2.15 . \tag{2}
$$

For $`n\ge212`$ truncate the sum at $212$ to obtain $`m>2.16`$.

## 3. Exact decomposition into edge kernels

Set $`Z=\zeta(2)`$, $`k=2\alpha Z`$ and $`\lambda=(k-1)/2`$ and define

$$
h_i=\sum_{r\ge i}r^{-2},\quad p_i=\sum_{r\ge i}r^{-3},
\quad g_i=(i-1)h_i,\quad b_i=2\alpha p_i
$$

For a real symmetric matrix $L$ we have $`[C,A]=L-L'`$ with

$$
L_{ii}=b_i,\qquad L_{ij}=\alpha\frac{h_i-h_j}{j-i}\quad(i<j).
$$

Indeed, on the integers the two absolutely convergent convolution products agree. On a finite interval the missing left terms give $`\alpha\sum_{m\ge0}((i+m)^{-2}(j+m)^{-1}+(i+m)^{-1}(j+m)^{-2})`$, and the right terms give its negative reflection. The left sum telescopes by taking differences of reciprocal squares.

For a sequence indexed by $`0,\ldots,n`$, denoted by $w$, define a symmetric zero-diagonal matrix $`\mathcal D w`$ for $`i<j,\ r=j-i`$ by

$$
(\mathcal D w)_{ij}=\frac{w_{j-1}-w_i}{r-1}+\frac{w_{i-1}-w_j}{r+1} \tag{3}
$$

At $r=1$ take the first term to be zero. For $w=y$ we have $`\mathcal D y=\operatorname{off}[C,Y]`$. A constant sequence maps to zero, and the reflected sequence $`w_{n-i}`$ maps to $`-(\mathcal D w)'`$.

The edge sequences $`w^b_i,w^d_i,w^v_i`$ all vanish at $i=0$, and for $`i\ge1`$ we set

$$
w^d_i=i p_{i+1},\qquad w^b_i=i p_{i+1}-h_{i+1},\qquad
w^v_i=w^d_i+w^b_i/2 .
$$

Put $`W^s_i=\alpha w^s_i+\lambda\,\omega_s\mathbf1_{i\ge1}`$ and $`(\omega_b,\omega_d,\omega_v)=(1,0,1/2)`$. Then $`W^s_i-W^s_{i-1}=(b_i-U^s_{ii})/2`$ for $s=b,d$, where $`U^b=E_1,\ U^d=T`$. For $v$ always use $d+b/2$.

Define symmetric zero-diagonal edge kernels for $`i<j`$ by

$$
D^b_{ij}=\frac{h_i-h_j}{j-i}+(\mathcal D w^b)_{ij},\qquad
D^d_{ij}=\frac{h_i-h_j}{j-i}-\frac{2}{ij}+(\mathcal D w^d)_{ij},
\qquad D^v=D^d+D^b/2
$$

Also put $`D_*^s=\alpha D^s+\lambda\omega_s\mathcal D(\mathbf1_{i\ge1})`$. For the odd sources $s=b,d,v$ we obtain the following exact identities.

$$
y_i=W^s_i+W^s_{n-i}-W^s_n,\qquad
R_{s,0}=D_*^s-(D_*^s)' . \tag{4}
$$

For even sources pair $e$ with $s=b$ and $f$ with $s=d$.

$$
\delta_i=2\alpha(2(i-1)p_i-h_i),\quad
\Delta_i=\sum_{\ell=1}^i\delta_\ell,\quad
c_i=\frac{\Delta_i-\Delta_{n-i}}{2(n-1)}
 +\left(\frac{i}{n}-\frac12\right)\left(\frac{kn}{n-1}-1\right).
$$

Let $`Q^{(0)}`$ and $U$ be symmetric with zero diagonal. For $`i<j,\ r=j-i`$ put

$$
Q^{(0)}_{ij}=q_r=4(h_{r+1}-H_{r-1}/r),\qquad
U_{ij}=\frac{H_{j-1}-H_{i-1}-2(g_j-g_i)}{r}.
$$

For the even sources $`\ell=e,f`$ we have

$$
\begin{aligned}
y_i&=-W^s_i+W^s_{n-i}+c_i,\\
R_{\ell,0}&=-D_*^s-(D_*^s)'
 +\frac{\alpha}{n-1}(Q^{(0)}+U+U')+\mathcal D c . \tag{5}
\end{aligned}
$$

To verify these expressions put $`\Sigma=[C,x]`$. Then $`\Sigma_{ij}=\operatorname{sgn}(j-i)`$ and

$$
(n-1)[C,B]=\{x,L-L'\}+\{\Sigma,A\}.
$$

The diagonal entries are $`[C,B]_{ii}=-b_i-b_{n+1-i}+(\delta_i+\delta_{n+1-i}+2k)/(n-1)`$. Cumulative summation gives the first identity of (5). Both sides change sign under $`i\mapsto n-i`$ and the constants of summation agree. For off-diagonal entries,

$$
\begin{aligned}
\{\Sigma,A\}_{ij}/\alpha&=4h_r-2/r^2-h_i-h_j-h_{n+1-i}-h_{n+1-j},\\
(C^2)_{ij}&=(4H_{r-1}+2/r+H_{i-1}-H_{j-1}
             +H_{n-j}-H_{n-i})/r .
\end{aligned}
$$

Both identities follow by splitting the sum to the left, between and to the right of $i,j$. Substituting and using $`(i+j-2)(h_i-h_j)/r-h_i-h_j=-2(g_j-g_i)/r`$ gives the second identity of (5).

## 4. Proof of the uniform bounds

Treat terminating decimals as rational numbers throughout. For $`n\ge186`$,

$$
Z<1.645,\quad \alpha<0.305,\quad 0<\lambda\le\alpha/n,\quad H_{186}<5.81.
$$

Since $`H_n/n,\ H_n/(n+1)`$ are decreasing, their upper bounds occur at $n=186$. The same applies to $`H_n/(n-1)`$. For $`n\ge212`$ evaluate at $n=212$ and use $`H_{212}<5.94`$.

### 4.1 Infinite edge matrices and sequences

Set $`K_0=1024`$. For $s=b,d,v$ the first two numerical columns bound the norm of the top-left block of $`D^s`$ of size $`K_0\times K_0`$ and the Euclidean norm of the sequence $`w^s`$ restricted to its first $`K_0`$ entries. The last two columns give constants in $`|D^s_{ij}|\le C_s/(ij)`$ and $`|w^s_i|\le B_s/i`$ valid for all indices.

| $s$ | $`d_s`$ | $`y_s`$ | $`C_s`$ | $`B_s`$ |
|---|---:|---:|---:|---:|
| $b$ | 2.727 | 0.593 | 5.5 | 1 |
| $d$ | 0.557 | 0.365 | 2.75 | 0.5 |
| $v$ | 0.959 | 0.115 | 2.167 | 0.5 |

For the last two columns, $`0\le i p_{i+1}\le1/(2i)`$ and $`-1/i\le w^b_i\le0`$ follow by integral comparison. For $v$ use the signs. With $`z_i=w^s_i-w^s_{i-1}`$,

$$
|z_i|\le L_s/i^2,\qquad
(L_b,L_d,L_v)=(1,1/2,1/3).
$$

Indeed, for $`i\ge2`$ we have $`1/2\le i^2p_i\le i^2/(2(i-1/2)^2)\le8/9`$, with $`z_i`$ equal to $`p_i,\ p_i-1/i^2,\ 3p_i/2-1/i^2`$ respectively. At $i=1$ check directly from $`1.644<Z<1.645,\ 1.202<\zeta(3)<1.203`$. The first term of (3) for $`r\ge2`$ is bounded by $`L_s/(i(j-1))\le1.5L_s/(ij)`$ and the second by $`2L_s/(ij)`$. Use $`m^{-2}\le1/((m-1)m)`$ or $`m^{-2}\le2/(m(m+1))`$ in the sum. Moreover $`1/(ij)\le(h_i-h_j)/r\le2/(ij)`$, giving the constants $`C_s`$ in the table.

The function `head` in `finite.py` checks the first two columns with interval arithmetic. Specifically, with $`p=2,3,\ m=10K_0`$ use the enclosure

$$
\frac{m^{1-p}}{p-1}+\frac1{2m^p}
\le\sum_{r\ge m}r^{-p}
\le\frac{(m-1/2)^{1-p}}{p-1}
$$

The lower bound uses the trapezoidal rule for a convex function and the upper bound the midpoint rule. Sum the remaining terms backward, enclosing (3) and each entry by outward rounding to multiples of $`10^{-18}`$. Sum integer upper bounds for the squares. The cutoff $`K_0`$ serves only to estimate the infinite edge sums and imposes no restriction on chain length.

The squared norm of the kernel truncation error is at most $`2Z C_s^2/K_0`$. The absolute inner product with the reflected kernel is bounded by $`C_s^2(\sum_i1/(i(n+1-i)))^2=C_s^2(2H_n/(n+1))^2`$, and $`\|\mathcal D(\mathbf1_{i\ge1})\|\le\sqrt{2(Z-1)}<1.14`$. Hence

$$
\begin{aligned}
\|D_*^s\pm(D_*^s)'\|
&\le P_s\\
&:=\alpha\sqrt{2(d_s^2+2Z C_s^2/K_0)+2 C_s^2(2H_n/(n+1))^2}
   +2\alpha\omega_s(1.14)/n.
\end{aligned} \tag{6}
$$

For the sequences use $`\sum_{i=1}^{n-1}1/(i(n-i))=2H_{n-1}/n`$ to obtain

$$
\alpha\|(w^s_i\pm w^s_{n-i})_{i=1}^{n-1}\|_2\le
V_s:=\alpha\sqrt{2(y_s^2+B_s^2/K_0)+4B_s^2 H_n/n}.
$$

### 4.2 Additional terms for even sources

By $`p_i\le1/(2(i-1/2)^2),\ h_i\ge1/i`$ we have $`\delta_i\le0`$. Setting $`m_r=\min(i,r)`$ gives

$$
-\Delta_i=2\alpha\sum_{r\ge1}\frac{m_r(r+1-m_r)}{r^3}
\le2\alpha(Z+1).
$$

On the right, for $`r\le i`$ use $Z$ and for $`r>i`$ use $`i\sum_{r>i}r^{-2}\le1`$. Since $`\delta_1=-2\alpha Z`$, we have $`\|\delta\|_2^2\le(2\alpha Z)^2+(2\alpha)^2<1.2^2`$. Hence

$$
|c_i|\le\frac{\max\{\alpha(Z+1),(1+2\alpha)/2\}}{n-1}<\frac{0.81}{n-1}.
$$

Indeed, $`\Delta_i`$ is nonincreasing. For $`i\le n/2`$ the first term in $`c_i`$ is nonnegative and the second nonpositive. For $`i\ge n/2`$ both signs reverse. Thus the larger absolute value bounds the sum in magnitude. For the second term we used $`n(k-1)\le2\alpha`$.

Here $`c_0,c_n`$ need not vanish. Since $`z_i=c_i-c_{i-1}`$ equals $`(\delta_i+\delta_{n+1-i})/(2(n-1))`$ plus a constant, simply subtracting the mean generally fails. In fact,

$$
z_i=\frac{(\delta_i+\delta_{n+1-i})/2 + k-1+1/n}{n-1}.
$$

By $`\delta_i\le0`$ the cross term in the square is nonpositive. Furthermore, $`-\sum_i\delta_i\ge2\alpha Z=k`$ and $`n(k-1+1/n)\le1+2\alpha<2k`$ imply that this cross term offsets the sum of squares of the constant. Hence $`\|z\|_2\le1.2/(n-1)`$.

For the right-hand side of (3), if $`r\ge2`$ we have

$$
\left(\frac1{r-1}-\frac1{r+1}\right)(c_{j-1}-c_i)-\frac{z_i+z_j}{r+1}.
$$

The Euclidean norm along diagonal $r$ is at most $`4\|z\|_2/(r+1)`$ by the triangle inequality. At $r=1$ the same bound works. Hence $`\|\mathcal D c\|\le\sqrt{32(Z-1)}\|z\|_2<4.55(1.2)/(n-1)`$.

By $`0\le g_{i+1}-g_i=h_{i+1}-(i-1)/i^2\le1/i^2`$, the value $`|U_{ij}|`$ is bounded by the mean of $1/m$ over $`m=i,\ldots,j-1`$. Its square is at most the mean of $`1/m^2`$, and

$$
\sum_{i<j} U_{ij}^2\le
\sum_{m=1}^{n-1}\frac{1}{m^2}\sum_{i\le m<j}\frac1{j-i}
\le\sum_{m=1}^{n-1}\frac{mH_n}{m^2}\le H_n^2.
$$

Thus $`\|U\|\le\sqrt2 H_n`$.

To prove $`\|q\|_2<5.4`$ check the first $`K_0`$ terms by integer intervals as above, then use an integral bound with $`|q_r|\le4(1+\log r)/r`$ for the rest. The tail of the sum of squares is at most $`16((\log K_0)^2+4\log K_0+5)/K_0`$. The estimate $`\log K_0<7`$ follows from a positive Taylor partial sum of $`\exp(7)`$. Hence $`\|Q^{(0)}\|\le5.4\sqrt{2n}`$. Combining these gives the following norm bound for the additional terms of (5).

$$
B_*=\frac{\alpha(5.4\sqrt{2n}+2\sqrt2 H_n)+4.55(1.2)}{n-1}
$$

This bound applies to both even sources.

### 4.3 Final residual bounds

Use $`\|[x,Y]\|=\sqrt2\|(y_i)_{i=1}^{n-1}\|_2`$. In (4) one constant contribution from $`\lambda`$ remains in the interior. In (5) it cancels in the difference. Thus for the odd sources $s=d,v$,

$$
\|R_{s,0}\|\le P_s,\qquad
\|R_{s,1}\|\le\sqrt2\left(V_s+\alpha(B_s+\omega_s)/\sqrt n\right).
$$

For even sources $`\ell=e,f`$ use $s=b,d$ respectively to obtain

$$
\|R_{\ell,0}\|\le P_s+B_*,\qquad
\|R_{\ell,1}\|\le\sqrt2\left(V_s+\frac{0.81\sqrt n}{n-1}\right).
$$

All functions of $n$ in these bounds are nonincreasing in this range. Evaluate them at the lower endpoints $n=186,212$ respectively. The function `uniform` in `finite.py` rounds square roots outward via integer square roots and verifies these upper bounds.

| Source $s$ | $`X_s`$ ($`n\ge186`$) | $`Y_s`$ ($`n\ge186`$) | $`X_s`$ ($`n\ge212`$) | $`Y_s`$ ($`n\ge212`$) |
|---|---:|---:|---:|---:|
| $f$ | 0.50 | 0.41 | 0.469 | 0.314 |
| $v$ | 0.43 | 0.14 | 0.422 | 0.131 |
| $e$ | 1.44 | 0.57 | 1.406 | 0.470 |
| $d$ | 0.265 | 0.26 | 0.259 | 0.250 |

For each pair of columns $`\|R_{s,0}\|\le X_s,\ \|R_{s,1}\|\le Y_s`$.

## 5. Proof over continuous intervals

Under reflection by $`\mathcal J`$ the term $`R_{s,0}`$ has the parity of the source and $`R_{s,1}`$ has the opposite parity, directly by (4), (5) and $`[x,Y]`$. Thus for an even source $s$ and odd source $t$,

$$
|\langle R_s,R_t\rangle|\le a(X_sY_t+Y_sX_t),\qquad
\|R_s\|^2\le X_s^2+a^2Y_s^2 .
$$

We do not assume reflection symmetry of $`\Pi`$. In the polarization identity drop one square and apply $`\|\Pi U\|\le\|U\|`$ to the remaining square. For every $`w>0`$ this gives

$$
\frac{|\langle\Pi R_s,\Pi R_t\rangle|}{a}\le
P_{st}(w,a)=
\frac{w(X_s^2+a^2Y_s^2)+(X_t^2+a^2Y_t^2)/w+2a(X_sY_t+Y_sX_t)}{4a}.
$$

Hence (1) and (2) give

$$
\Delta F/a>m_*-P_{fv}(7/8,a)-P_{ed}(19/100,a)/2.
$$

Here $`m_*`$ takes the values $2.15,2.16$ respectively. The sum subtracted on the right has the form $A/a+B+Da$ with $`A,D>0`$ and is therefore convex. Its exact endpoint values are shown below.

| Condition | $a$ | Sum | Upper bound |
|---|---:|---:|---:|
| $`n\ge186`$ | $11/100$ | $1234800215829/585200000000$ | $2.12$ |
| $`n\ge186`$ | $19$ | $833655927/404320000$ | $2.12$ |
| $`n\ge212`$ | $1/10$ | $22592567593/10640000000$ | $2.13$ |
| $`n\ge212`$ | $19$ | $3253089296647/2021600000000$ | $2.13$ |

Each value lies strictly below the bound in the last column. Thus on each entire continuous interval $`\Delta F/a>0.03`$. $`\square`$

## 6. Corollary for smaller gradients

We can use the same estimates with lower endpoints $`n_0=320,768,3072`$. For $`n\ge n_0`$ sum through $`n_0`$ in §2 and bound the norms in §4 at $`n_0`$. In the table below $`H_*`$ bounds $`H_{n_0}`$ above. The number $`m_*`$ bounds the leading coefficient $m$ below, and $`w_1,w_2`$ are the two positive weights of §5.

| $`n_0`$ | $`H_*`$ | $`m_*`$ | $`w_1`$ | $`w_2`$ | $`a_0`$ |
|---:|---:|---:|---:|---:|---:|
| 320 | 6.35 | 2.17 | $1$ | $1/5$ | 0.09 |
| 768 | 7.23 | 2.20 | $6/5$ | $1/5$ | 0.08 |
| 3072 | 8.61 | 2.21 | $3/2$ | $1/5$ | 0.07 |

The columns for each source give upper bounds on $`(X_s,Y_s)`$. All entries are rational numbers written as terminating decimals.

| $`n_0`$ | $f$ | $v$ | $e$ | $d$ |
|---:|---:|---:|---:|---:|
| 320 | (0.419, 0.296) | (0.420, 0.118) | (1.355, 0.447) | (0.254, 0.244) |
| 768 | (0.350, 0.269) | (0.418, 0.098) | (1.286, 0.414) | (0.251, 0.235) |
| 3072 | (0.296, 0.245) | (0.418, 0.083) | (1.231, 0.386) | (0.250, 0.228) |

The endpoint values of $`P_{fv}(w_1,a)+P_{ed}(w_2,a)/2`$ are as follows.

| $`n_0`$ | $`a=a_0`$ | $a=19$ | $`m_*-0.03`$ |
|---:|---:|---:|---:|
| 320 | $25676493443/12000000000$ | $14913039/10000000$ | 2.14 |
| 768 | $12619768511/6000000000$ | $1562579761/1140000000$ | 2.17 |
| 3072 | $180313483957/84000000000$ | $742521409/570000000$ | 2.18 |

In each row both endpoint values are below the value in the last column. By convexity in §5, throughout $`n\ge n_0,\ a_0\le a\le19`$ we have $`\Delta F/a>0.03`$. This conclusion does not imply optimality of the left endpoint $`a_0`$ in each row.

Verify all five intervals by running the following command in this directory.

~~~text
python -X utf8 -B finite.py
~~~
