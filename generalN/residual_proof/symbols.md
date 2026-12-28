# Limits of commutators and edge corrections on long chains

**English** · [日本語](../../ja/generalN/residual_proof/symbols.md) · [Project overview](../../README.md)

This lemma approximates the matrices in the gradient criterion by Toeplitz matrices in normalized Frobenius norm. We use the notation of `diagonal.md`, `Z_bounds.md` and `taper.md`. We claim no convergence rate from finite sizes.

## 1  Limiting functions

Here $m$ denotes matrix size, replacing the earlier $n$. The interval extended by one site at either end becomes $`0,\ldots,m+1`$. Use $`\langle\,\cdot\,\rangle`$ for the circular mean and set $`\|g\|_2=\langle |g|^2\rangle^{1/2}`$.

$$
c=\cos\theta,\quad z=2-2c,\quad \lambda=-\log z,\qquad
R_\infty=\zeta(2),\qquad \alpha=\frac1{2R_\infty}.
$$

For an independent variable $s$ put $`x=2-2\cos s`$ and distinguish averages by subscripts.

$$
\begin{aligned}
 \phi(y)&=y/(1-e^{-y}),\qquad h(y)=(\log\phi)'(y),\\
 q(\lambda)&=\exp\langle\log\phi(\lambda+\log x)\rangle_s,\qquad
 \beta(\lambda)=\langle h(\lambda+\log x)\rangle_s=q'(\lambda)/q(\lambda).
\end{aligned}
$$

Since $`0\le h\le1`$, differentiation commutes with averaging. In angle-dependent expressions on the right evaluate $`q,\beta`$ at $`\lambda=-\log z`$.

$$
\begin{array}{c|cc}
 & U=A & U=B/R_m \\\hline
 k_U & (1+c)/q & (1+c)q/R_\infty\\
 v_U & (c+(1+c)\beta)/q & (c-(1+c)\beta)q/R_\infty
\end{array}                                                    \tag{1}
$$

We have $`R_m=\sum_{i\le m} i^{-2}`$. Also put $`h_j^{(2)}=\sum_{\ell\ge j}\ell^{-2}`$ and define

$$
 S(\theta)=1+2\alpha\sum_{j\ge1}(2h_j^{(2)}-j^{-2})\cos(j\theta),
 \qquad D_U=S-k_U,\qquad V_U=v_U-\alpha\lambda .             \tag{2}
$$

Interpret the series in $`L^2`$. Write $`T_m(g)`$ for the Toeplitz matrix with symbol $g$. We use $`M_m\sim g`$ to mean

$$
 \|M_m-T_m(g)\|_F/\sqrt m\longrightarrow0
$$

The matrix $`K_U`$ is the one in §2 of `taper.md`, namely $`K_A=-GA`$ or
$`K_{B/R_m}=(\mathbf1(t+t')^{\mathsf T}-GB)/R_m`$. This notation is distinct from the Hamiltonian.

**Lemma 1.** For both choices of $U$,

$$
 K_U\sim k_U,\qquad [X,U]\sim v_U.                           \tag{3}
$$

In particular $`\langle k_U\rangle=1,\ \langle v_U\rangle=0`$.

**Lemma 2.** Assume $`n\ge 2m`$. Using the coefficients of §4 of `taper.md`, take the left correction $T=FWF$ and one-sided residual $`\mathcal R=E+[C_n,T]`$. For $`U=B/R_m`$ the conclusion is unchanged by a final factor of $`R_m/R_n`$. Set $`F_{ii}=(m-i)/(m-1)`$.
Embed the top-left block of size $m$ by writing $`[\,\cdot\,]_m`$ and setting the remaining entries to zero. As $`m\to\infty`$,

$$
\begin{aligned}
 \sqrt m\left\|\mathcal R-
    \frac{[2F T_m(D_U)]_m}{m}\right\|_F&\longrightarrow0,\\
 \frac1{\sqrt m}\left\|[X_n,T]-[F^2 T_m(V_U)]_m\right\|_F&\longrightarrow0 .
\end{aligned}                                                \tag{4}
$$

Both approximations still apply after taking the reflection difference or sum of the two ends. Diagonal corrections leave the limit unchanged. For even flows we account separately for the additional term from the earlier position weight.

## 2  Toeplitz approximation of spectral functions

For the real symmetric matrix $`C_m=T_m(\lambda)`$ and a continuous function $g$ of at most polynomial growth on $`[-\log4,\infty)`$,

$$
 g(C_m)\sim g(\lambda).                                      \tag{5}
$$

First truncate $`\lambda`$ from above to obtain a bounded continuous symbol. Approximate the continuous function $g$ uniformly by polynomials and the symbol uniformly by trigonometric polynomials. Products of banded Toeplitz matrices differ from the Toeplitz matrix of the product only in finitely many rows near each end. The operator norm is bounded by the uniform norm of the symbol, giving the bounded case.

For Lipschitz $g$ we can remove the truncation. For real symmetric $A,B$, the estimate $`\|g(A)-g(B)\|_F\le\operatorname{Lip}(g)\|A-B\|_F`$ follows by using the eigenbases of $A,B$ on the left and right respectively. We also use $`\|T_m(f)\|_F/\sqrt m\le\|f\|_2`$.
Finally Jensen’s inequality for the convex function $`(1+y_+)^p`$ gives $`m^{-1}\sum_i (1+(\lambda_i)_+)^p\le\langle(1+\lambda_+)^p\rangle<\infty`$ for each fixed $p$. Uniformly approximate $g$ on a large interval by a Lipschitz function and extend it by constants outside to obtain (5). Here $`\lambda_i`$ denote the eigenvalues of $`C_m`$. In particular their empirical distribution converges weakly to the distribution of $`\lambda(\theta)`$, which has no atoms.

For normalized norms below we use

$$
 \lim_{m\to\infty}m^{-1}\|T_m(g)\|_F^2=\|g\|_2^2
$$

This follows because the square of Fourier coefficient $j$ carries weight $`(1-|j|/m)_+`$.

## 3  Limits of endpoint functions and divided differences

Denote the endpoint entry of the inverse on the extended interval of `diagonal.md` by $`r_m`$ and the two parity functions by $`q_{m,\sigma}(\lambda)`$. Here $`\lambda`$ is a real variable.
For $`w=(\log x+\lambda)/(x-e^{-\lambda})`$ we have

$$
 \frac1{r_m}\ \longrightarrow\ \exp\langle\log w\rangle_s=q(\lambda).
$$

The lower bound follows from the mean logarithm inequality in Part I, §2.2. For the upper bound, $`w_H=\min(w,H)`$ is continuous and positive. Uniformly approximate $`\log w_H`$ by a real even trigonometric polynomial $`b=b_0+2\sum_{j=1}^d b_j\cos(js)`$.
With $`\xi=e^{is}`$ the function $`U(\xi)=\exp(-\sum_{j=1}^d b_j\xi^j)`$ has constant term $1$ and admits uniform approximation on the unit circle by polynomials with constant term $1$. Since $`|U|^2=\exp(b_0-b)`$, the variational expression for $`1/r_m`$ and integrability of $w$ yield

$$
 \limsup_m 1/r_m\le \exp\langle\log w_H\rangle_s\,
                    \langle w/w_H\rangle_s .
$$

Now let $`H\to\infty`$. We used $`\langle\log x\rangle_s=0`$. By (3) of `diagonal.md`, for each fixed $`\lambda`$ both parities satisfy $`q_{m,\sigma}\to q`$. This convergence and that of the first derivatives are uniform on every compact interval. Indeed, $`q_{m,\sigma}`$ is uniformly bounded using the trial polynomial $`1-\xi`$ and its reflection from the other end, and $`0\le q'_{m,\sigma}\le q_{m,\sigma}`$. The second derivative satisfies $`|q''_{m,\sigma}|\le3q_{m,\sigma}`$ as well. To see this, fix the endpoint coefficients at $`(1,\sigma)/\sqrt2`$ and denote the minimizer of $`\langle U,WU\rangle`$ by $U$. The Schur complement at the endpoints gives the minimum $`q_{m,\sigma}`$. Since $U'$ has zero endpoint coefficients, differentiating the orthogonality condition for minimality gives

$$
 \|U'\|_W^2=-\langle U',W'U\rangle,\qquad
 q''_{m,\sigma}=\langle U,W''U\rangle-2\|U'\|_W^2 .
$$

The integral representation yields $`0\le W'\le W,\ -W\le W''\le W`$. The derivatives are therefore equicontinuous, and uniform subsequential convergence and the fundamental theorem of calculus identify the limit as $q'$.

Following §2 of `diagonal.md` in the eigenbasis, let $`w_{ik}`$ denote the entries of $(m+1)I/2-X$. With $`p_i>0`$ define

$$
 \omega_{ik}=\frac{2w_{ik}p_k}{(m-1)p_i}
$$

These entries are nonnegative and each row sums to 1. Moreover,

$$
 \sum_i p_i^2\sum_k\omega_{ik}(\lambda_i-\lambda_k)^2
 =\frac{4H_{m-1}}{m-1}.                                      \tag{6}
$$

Indeed, evaluate the right side of (13) of Part I on $p$ and use $`\mathbf1^{\mathsf T}e_1=1,\ \eta^{\mathsf T}e_1=H_{m-1}`$.

For $`b_i`$ of (1) in `diagonal.md` we have

$$
 b_i=\frac{1-1/m}{\bar q_i}
     \sum_k \omega_{ik}
       \frac{q_{m,-\sigma_i}(\lambda_i)-q_{m,-\sigma_i}(\lambda_k)}
            {\lambda_i-\lambda_k}.
$$

Omit terms of zero weight. For every compact interval $`I\subset(-\log4,\infty)`$ the quantity $`m p_i^2=(1+c_i)/q_i`$ has a uniform positive lower bound for $`\lambda_i\in I`$ by (2) of `diagonal.md` and the compact convergence above. Hence by (6), the weights of terms with distance exceeding any fixed $`\delta>0`$ tend to zero upon averaging these rows by $`m^{-1}\sum_i`$. The divided differences are uniformly bounded by (4) of `diagonal.md`. For the nearby terms use compact convergence of derivatives, then take $`\delta\downarrow0`$. Thus

$$
 m^{-1}\sum_{\lambda_i\in I}|b_i-\beta(\lambda_i)|^2\longrightarrow0 .
$$

The estimates $`|\varepsilon_i|\to0`$ and $`c_i=1-e^{-\lambda_i}/2+O(1/m)`$ are uniform on the same interval. By (1) of `diagonal.md` and (2) of `Z_bounds.md`, the diagonal entries of $`[X,U]`$ and $`K_U`$ in the eigenbasis approach $`v_U(\lambda_i)`$ and $`k_U(\lambda_i)`$ respectively in mean square. Here $`\cos\theta=1-e^{-\lambda_i}/2`$.
To include the complement of the interval, note that $`q_i,\bar q_i\ge1/4`$ everywhere, and the trial bound $`q_i,\bar q_i\le(\lambda_i)_++3`$ together with the endpoint estimate (3) gives $`|\varepsilon_i|=O(\log m/m)`$. By (8) of `diagonal.md`, $`b_i`$ is bounded and each diagonal entry is $`O(1+(\lambda_i)_+)`$. Use the higher moments in §2 for the upper tail and weak empirical convergence and absence of atoms in the limit near the lower endpoint.

## 4  Off-diagonal entries in the eigenbasis

In the notation of `Z_bounds.md`, for $U=A$ put $`H_i=p_i/x_i`$ and for $`U=B/R_m`$ put $`H_i=l_i/(\sqrt{R_m}x_i)`$. Here $`x_i`$ denotes the eigenbasis component of the all-ones vector for even modes and the harmonic-number difference vector for odd modes. Put $`h_i=x_i H_i`$ and $`Z_U=K_U+K_U^{\mathsf T}`$. For opposite parities $`Z_U,K_U,[X,U]`$ all vanish. For equal parities and $`i\ne j,\ \Delta=\lambda_i-\lambda_j`$,

$$
 (K_U)_{ij}=\frac{H_j}{H_i+H_j}(Z_U)_{ij},\qquad
 |(Z_U)_{ij}|=\frac{2x_ix_j|H_i^2-H_j^2|}{|\Delta|},\qquad
 |[X,U]_{ij}|=\frac{2x_ix_j(H_i-H_j)^2}{\Delta^2}.             \tag{7}
$$

The first two formulas follow from the partial fractions in §2 of `Z_bounds.md`. To verify the last, in the eigenbasis $`U_{ik}=2h_i h_k/(\lambda_i-\lambda_k)`$ for opposite reflection parities, and

$$
 \sum_k\frac{w_{ik}h_k}{\lambda_j-\lambda_k}
 =-\frac{(wh)_i}{\Delta}
  +\frac{x_i(Gh)_j/x_j-(Gh)_i}{\Delta^2}.
$$

This uses $`1/[y^2(y-\Delta)]=-1/(\Delta y^2)+(1/(y-\Delta)-1/y)/\Delta^2`$. Apply this identity to the two sums in $`[X,U]_{ij}`$. For $h=p$ use $`wp=(m-1)p/2,\ Gp=u-p`$ to obtain (7) with a minus sign. For $`h=l/\sqrt{R_m}`$ use $`wl=(m+1)l/2-u,\ Gl=(C-H_m I)u-\eta+l`$. The terms arising from $u$ of order $`\Delta^{-1}`$ cancel and we obtain (7) with a plus sign. Here $`u,\eta`$ are the eigenbasis coordinates of the all-ones and harmonic-number difference vectors respectively.

Section 2.1 of `Z_bounds.md` bounds the logarithmic slope of $`H_i`$ within each parity by 1. Hence $`|[X,U]_{ij}|\le |(Z_U)_{ij}|/2`$.
Set $`B_*=(\log m)/4`$. For $`|\Delta|\le B_*`$ use $`|(Z_U)_{ij}|\le4h_i h_j \sinh(|\Delta|)/|\Delta|`$. Since $`\sum h_i^2=1`$ the sum of squares is $`O(e^{2B_*})=o(m)`$.
For $`|\Delta|>B_*`$ use the second formula in (7) with $`H_j`$ the larger of the two values to obtain $`|(Z_U)_{ij}|\le 2x_i h_j H_j/B_*`$. Equation (7) of `Z_bounds.md` gives $`\max H_j^2=O(\log m)`$. Indeed $`z(1+|\log z|)`$ and $`\sqrt z(1+|\log z|)`$ are bounded on $`0<z\le4`$. Combining this with $`\sum x_i^2=O(m)`$ gives a sum of squares over both orders of $`O(m/\log m)=o(m)`$.

The diagonal result of §3 and (5) now give (3). The trace of $`K_U`$ is $m-1$ or $m+1$, and the trace of $`[X,U]`$ vanishes, proving the claims about means.

## 5  Tapering at the edge

The matrices $F$ and $`T_m(g)`$ asymptotically commute in normalized Frobenius norm. For finite bandwidth the entrywise differences are $O(1/m)$. For general $`g\in L^2`$ use density of trigonometric polynomials. Moreover for continuous $u$,

$$
 \lim_m\frac1m\|u(F)T_m(g)\|_F^2=
 \int_0^1|u(s)|^2\,ds\,\|g\|_2^2 .                           \tag{8}
$$

Take Riemann sums along each diagonal.

Writing the coefficient of `taper.md` as $`\alpha_m`$, we have $`\alpha_m\to\alpha`$. Thus the Toeplitz matrix there approaches $S$ in (2), and $`[X,W]`$ approaches $`V_U`$. Equation (1) of `taper.md`, the matrix approximations (3) and asymptotic commutativity give (4) on the interior block. For the gradient term we used $`[X,T]=F[X,W]F`$.

We show that the exterior leakage is $`o(1/\sqrt m)`$. The first term of (2) in `taper.md` and the region where both indices exceed $m$ already satisfy this bound. For the second term we use the fact that $`\delta`$ there has norm $o(1)$. Indeed, in §4 of `Z_bounds.md` we have $`1/D_b\le1/M_b`$, where $`M_b`$ is the minimum row sum of $`zW_b`$, and for any $`z\ge\epsilon>0`$ we have $`M_b\to\infty`$ uniformly. Sum the inequality $`zW_j\ge1/j-2/[zj(j^2-1)]`$ for $`j\ge3`$. Thus for odd modes, in the bound for $`4H_i^2`$ replace $`d_-`$ by $`1/M_b`$ to get, for $`z\ge\epsilon`$, uniform convergence $`H_i\to0`$. For $`z<\epsilon`$ use the earlier $`d_-=1/\sqrt z`$ and $`\sqrt z(1+|\log z|)\to0`$. Hence on odd modes $`\max H_i=o(1)`$. The absolute eigenbasis components of $`\delta`$ are $`2h_i H_i`$ for odd modes and zero for even modes, proving the claim.

Finally treat the third term in (2) of `taper.md` as a linear map acting on $`[X,W]`$. By (3) there its operator norm on reflection-invariant matrices is $O(1/m)$. Thus using $`[X,W]\sim V_U`$ and approximating $`V_U`$ by real even trigonometric polynomials, it suffices to check fixed-bandwidth matrices. For fixed bandwidth, summing only over bounded $`|k-i|`$ and using $`q/(j-k)\le1`$ gives entries of order $O(1/(L(q+r)))$ in the third term. Their sum of squares is $`O(\log m/m^2)=o(1/m)`$. This proves (4).

## 6  Diagonal corrections and combining the ends

Since $`D_U`$ has mean zero, (4) gives $`\|\operatorname{diag}\mathcal R\|_2=o(m^{-1/2})`$.
For $`k<m`$ the cumulative diagonal sums in §4 of `taper.md` are uniformly $o(1)$ by Cauchy–Schwarz and for $`k\ge m`$ they are already $O(1/k)$. Hence the 2-norm of the cumulative sums is $`o(\sqrt m)`$. The diagonal correction $Y$ gives $`[C_n,Y]`$ of order $`o(1/\sqrt m)`$ and $`[X_n,Y]`$ of order $`o(\sqrt m)`$, leaving the limits in (4) unchanged. The cumulative sums from the right include a constant sequence due to a total sum of $O(1/n)$, contributing only $`O(1/\sqrt n)`$ to the 2-norm.

For the one-sided $`a^0`$ and $`a^1`$ terms, multiply the first norm by $`\sqrt m`$ and divide the second by $`\sqrt m`$. By (8) their respective limits are $`2\|D_U\|_2/\sqrt3,\ \|V_U\|_2/\sqrt5`$.
Combining both ends with $`2m\le n`$ makes the two main blocks disjoint. Thus the limits after combination are

$$
 \boxed{\quad \sqrt{8/3}\,\|D_U\|_2,\qquad
                  \sqrt{2/5}\,\|V_U\|_2. \quad}              \tag{9}
$$

For linear combinations of $U$ apply the same combinations to $`D_U,V_U`$ inside the norm.

For even flows, in addition to the first term of (9), there is the extra term in (5) of the earlier `finite.md`. The off-diagonal coefficients of $`Q^{(0)}`$ there give

$$
 Q^{(0)}\sim \big(2S-2-\alpha(\lambda^2-2R_\infty)\big)/\alpha .
$$

Indeed, for $`\lambda^2`$ the coefficient of index $`j>0`$ is $`4H_{j-1}/j+2/j^2`$, in agreement with (2). The earlier terms involving $U,U'$ and $`\mathcal Dc`$ are $`O((1+\log n)/n)`$, and the contribution of $c$ to the gradient term is $`O(1/\sqrt n)`$. These tend to zero under the normalization of this section. Thus when $`m/n\to r`$ the additional norm for the even $`a^0`$ term is at most
$`\sqrt r\,\|2S-2-\alpha(\lambda^2-2R_\infty)\|_2`$. At the ends of the even flow, the $`a^0`$ term is the sum of $`-\mathcal R`$ and its reflection, so its inner product with the additional term, including the sign, follows from (4) and (8).
