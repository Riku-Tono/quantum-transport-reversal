# Identities for tapering an edge correction to arbitrary width

**English** · [日本語](../../ja/generalN/residual_proof/taper.md) · [Project overview](../../README.md)

We construct a flow whose coefficients decrease with distance from the edge and derive estimates independent of chain length. This appendix establishes the asymptotic orders. The [limiting analysis](symbols.md) identifies the leading coefficients.

## 1  Setup

Distinguish the full size $n$ from the subchain size $`m\ge2`$ and put $L=m-1$. All matrices and vectors $A,B,C,G,X,t$ here refer to the subchain. Write $`R_m=t^{\mathsf T}t`$ and take $U=A$ or $`U=B/R_m`$. Let $H$ be $`E_1`$ or $`tt^{\mathsf T}/R_m`$ respectively. The reflection $H'$ acts on $m$ sites and $`[C,U]=H-H'`$. For $`i,j>m`$ extend $H$ naturally with the same formula and denominator, multiplying by $`R_m/R_n`$ afterward if needed.

Choose any $`\alpha>0`$ and define $`J_{ij}=\alpha\operatorname{sgn}(i-j)/(i-j)^2`$ with zero diagonal and $`h_i=\sum_{r\ge i}r^{-2}`$. For real arguments use $`h(x)=\sum_{a\ge0}(x+a)^{-2}`$. We use the following sequences and matrices.

$$
\begin{gathered}
\ell_i=\begin{cases}
-\alpha h_i & U=A,\\
1/(iR_m)-\alpha h_i& U=B/R_m,
\end{cases}
\quad
E_{ij}=\frac{\ell_j-\ell_i}{j-i}\quad(i\ne j),\qquad
E_{ii}=\ell'(i)-{\bf1}_{U=A}{\bf1}_{i=1},\\
 W=U-J,\qquad f_i=\frac{m-i}{L},\qquad F=\operatorname{diag}(f_i),\qquad T=FWF.
\end{gathered}
$$

Here $`\ell'(i)`$ denotes the derivative at a real argument. We write the reflected sequence explicitly as $`\ell_{m+1-i}`$.
The convolution in §3 of `toeplitz_proof/finite.md` gives $`[C,W]=-E+E'`$. In the larger chain extend $T$ by zero outside the first $m$ sites and let $`C_n`$ denote the full matrix. Take $`\mathcal R=E+[C_n,T]`$ as the left residual. The right residual is added separately.

## 2  Interior formula

Let $S$ be symmetric Toeplitz with coefficients on diagonal $r$ given by $`s_0=2\alpha\zeta(2)`$ and $`s_r=\alpha(2h_r-r^{-2})`$ for $`r\ge1`$. For $U=A$ set $K=-GA$ and for $`U=B/R_m`$ set $`K=(\mathbf1(t+t')^{\mathsf T}-GB)/R_m`$. In the notation of `Z_bounds.md`, $`K+K^{\mathsf T}=Z_A`$ or $`Z_B/R_m`$. Extending the entry sums gives

$$
 GJ=-S+\alpha\mathbf1(h+h')^{\mathsf T},
 \qquad GW=S-K+\mathbf1(\ell+\ell_{\rm rev})^{\mathsf T}.
$$

Let $`D_s`$ be the divided-difference matrix of $`(x-1)^s\ell(x)`$ with derivatives on the diagonal. On the first $m$ sites,

$$
 \boxed{\quad
 L\mathcal R=(S-K)F+F(S-K)^{\mathsf T}+2D_1-\frac{D_2-D_2'}L .
 \quad} \tag{1}
$$

Indeed, $`[C,F]=G/L`$ gives
$`\mathcal R=E-FEF+FE'F+(GWF+FWG)/L`$.
Writing $`s_i=i-1`$ gives
$`(s_i+s_j)E_{ij}+\ell_i+\ell_j=2(D_1)_{ij}`$ and
$`s_i s_j E_{ij}+s_i\ell_i+s_j\ell_j=(D_2)_{ij}`$.
The exceptional entry $`E_{11}`$ drops out because its coefficient is zero. Using the reflected identity as well yields (1).

The divided differences are small. Integral comparison gives $`\ell_i=c/i+O(i^{-2})`$ and $`\ell'(i)=-c/i^2+O(i^{-3})`$, so the entries of $`D_1`$ are $`O((ij)^{-1})`$. The entries of $`D_2`$ are $O(1)$. Hence the last two terms in (1) together have Frobenius norm $O(1)$. Reflection invariance of $S-K$ also gives $`\|(S-K)F\|_F\le\|S-K\|_F/\sqrt2`$. In the eigenbasis $K$ is obtained from $`K+K^{\mathsf T}`$ by multiplying each entry by $`P_j/(P_i+P_j)`$ or $`L_j/(L_i+L_j)`$ (with $`P_i,L_i`$ as in §2 of `Z_bounds.md`). Hence $`\|K\|_F=O(\sqrt m)`$. The interior residual therefore has norm $`O(m^{-1/2})`$.

## 3  Exterior formula

Put $`\delta=W^{\mathsf T}\mathbf1-\ell+\ell_{\rm rev}`$. Since $`J^{\mathsf T}\mathbf1=\alpha(h-h')`$,

$$
 \delta=\begin{cases}A^{\mathsf T}\mathbf1& U=A,\\
 (B^{\mathsf T}\mathbf1-t+t')/R_m& U=B/R_m .
 \end{cases}
$$

In the eigenbasis of $C$ the even modes vanish. In the notation of §2 of `Z_bounds.md`, the odd components are respectively

$$
 2p_i^2/x_i,\qquad -2l_i^2/(R_m x_i) .
$$

This follows by expanding $`G e_1=\mathbf1-e_1`$ and $`Gt=(C-H_m I)\mathbf1-\eta+t`$ in the eigenbasis. The odd-mode estimates (7) of `Z_bounds.md` give a uniform bound on $`\|\delta\|_2`$. Indeed, $`P_i^2,L_i^2`$ are bounded for $`z_i\ge1/4`$ and for $`z_i<1/4`$ are $`O(\sqrt{z_i}(1+|\log z_i|))`$, while $`\sum p_i^2=1,\ \sum l_i^2=R_m`$.

For $`i\le m<j`$ write $`r=m-i,\ q=j-m`$. Then

$$
\begin{aligned}
 \mathcal R_{ij}
 &=\frac{\ell_j-(1-f_i^2)\ell_i-f_i^2\ell_{m+1-i}}{q+r}
 +\frac{f_i^2\delta_i}{q+r}\\
 &\quad -\frac{f_i q}{L(q+r)}
       \sum_{k=1}^{m}\frac{(k-i) W_{ki}}{j-k}.
\end{aligned} \tag{2}
$$

To derive this, in $`[C_n,T]_{ij}=f_i\sum_k f_k W_{ki}/(j-k)`$ use
$`f_k/(j-k)-f_i/(j-i)=-q(k-i)/(L(j-i)(j-k))`$.

The first term of (2) has norm $`O(\sqrt{\log m}/m)`$. In the numerator $`|\ell_j|\lesssim1/m`$, $`(1-f_i^2)|\ell_i|\lesssim1/m`$ and $`f_i^2|\ell_{m+1-i}|\lesssim1/m`$, while $`\sum_{r=0}^{L}\sum_{q\ge1}(q+r)^{-2}=O(\log m)`$. The second term has norm at most $`\|\delta\|_2/\sqrt{2L}`$. Indeed, for $`r>0`$ we have $`\sum_{q\ge1}(q+r)^{-2}\le1/r`$, for $r=0$ the numerator vanishes, and averaging under reflection allows us to use $`f_i^3+(1-f_i)^3\le1`$.

The last term of (2) has Frobenius norm bounded by

$$
 \boxed{\ \frac{\sqrt{1/4+5/(8L)}}{L}\,\|[X,W]\|_F\ } \tag{3}
$$

Indeed, by Cauchy–Schwarz over $k$, the coefficient for the squared norm of the corresponding column of $`[X,W]`$, indexed by $i$, is $`L^{-2}`$ times

$$
 f_i^2 \sum_{q\ge1} \frac{q^2}{(q+r)^2}\sum_{u=0}^L\frac1{(q+u)^2}
 \le f_i^2\sum_{q\ge1}\left[\frac1{(q+r)^2}+
   \frac{q}{(q+r)^2}\frac{L}{q+L}\right].
$$

For $r=0$ the original coefficient vanishes. When $`r>0`$ the first term in parentheses gives $`f_i/L`$ by the preceding sum. The second term is unimodal in $q$, so its sum is bounded by the integral plus its maximum. The maximum is at most $1/(4r)$. Substituting $q=ry$ into the integral and multiplying by $`f_i^2`$ gives

$$
 f_i^2\int_0^\infty \frac{y}{(1+y)^2(1+f_i y)}\,dy
 \le f_i\int_0^\infty \frac{y}{(1+y)^3}\,dy=f_i/2.
$$

Together these give $`f_i(1/2+5/(4L))`$. Reflection symmetry permits replacing $`f_i`$ by its average $1/2$, proving (3).

Finally, for $`i,j>m`$ we have $`\mathcal R_{ij}=E_{ij}=O((ij)^{-1})`$ and the norm is $`O(m^{-1})`$. Thus the one-sided residual satisfies $`\|\mathcal R\|_F=O(m^{-1/2})`$ independently of the full chain length. Here $`\alpha`$ ranges over a bounded set.

## 4  Diagonal correction preserving the order in size

For $U=A$ take $`\alpha=1/(2R_n)`$. For $`U=B/R_m`$ take $`\alpha=1/(2R_m)`$ and multiply the entire latter flow by $`R_m/R_n`$. The final coefficient of $J$ in either case is $`1/(2R_n)`$. The one-sided diagonal sum is

$$
 \sum_{i=1}^\infty E_{ii} = 2\alpha\zeta(2)-\sum_{i\ge1} H_{ii}=O(1/n)
$$

Since $`\operatorname{tr}[C_n,T]=0`$, for $`k\ge m`$ we use $`|E_{ii}|\lesssim i^{-2}`$ to get
$`|\sum_{i\le k}\mathcal R_{ii}|\lesssim1/k`$.
For $`k<m`$ Cauchy–Schwarz gives $`|\sum_{i\le k}\mathcal R_{ii}|\lesssim1`$.
Combining both ends by a reflection difference gives an odd residual of trace zero whose cumulative diagonal sums have 2-norm $`O(\sqrt m)`$. Adding the diagonal correction in Part I, §5 gives norm of $`[C_n,Y]`$ of order $`O(1/\sqrt m)`$ and norm of $`[X,Y]`$ of order $`O(\sqrt m)`$.

For the even flow use the position weight for $J$ from §2 of the earlier `finite.md`, with $-T$ at the left end and its reflection at the right. Equation (5) in §3 of that report already includes the diagonal correction for the left $E$, so add only the change due to $-T$. Its cumulative sum vanishes for $`k\ge m`$ and for $`k<m`$ it is $O(1)$. The combined correction sequence on the left gives the cumulative sums for $`\mathcal R`$ above. The remaining terms from the earlier report have norm $`O(n^{-1/2})`$.

Thus after removing the directions $`C,\operatorname{off}(K^2)`$ of §2 of the earlier `finite.md`, every source has residual norm $`O(m^{-1/2}+a\sqrt m)`$. For $`1/n\le a\le1/2`$ take $`m=\lfloor 1/a\rfloor`$ to get $`O(\sqrt a)`$, giving mixed residual $O(a)$. The [limiting analysis](symbols.md) determines the limiting coefficients. Bounding the errors for finite $m$ by uniform numerical constants remains open at this stage.
