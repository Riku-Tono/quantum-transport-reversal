# A sufficient condition combining weak internal noise and strong exit noise

**English** · [日本語](../../ja/generalN/codex_proof/F_criterion.md) · [Project overview](../../README.md)

## 1. Result

Assume $`\beta=1`$ and $`N\ge 3`$, and set $n=N-1$. Number the exit $0$ and the internal sites $`1,\dots,n`$, with the entrance at $n$. Let $`a=d/J>0`$, $`g=\Gamma/J`$ and $`k=\kappa/J>0`$. Use dimensionless fluxes $`\phi_\pm=\Phi_\pm/J`$ and exit noise ratio $r$. In the following matrices, the argument $h$ is $a$ for downhill transport and $-a$ for uphill transport.

$$
C_{ij}=\begin{cases}1/|i-j|&i\ne j,\\0&i=j,\end{cases}
\quad K(h)=C+h\operatorname{diag}(1,\ldots,n),\quad
t_i=1/i,\quad R=t^\mathsf Tt,\quad
H(h)=\begin{pmatrix}0&t^\mathsf T\\t&K(h)\end{pmatrix}.
$$

Let $V$ be a real matrix whose columns are orthonormal eigenvectors of $K(h)$. Define

$$
P_{ij}=V_{ij}^2,\quad f_j=\frac{(V^\mathsf T t)_j^2}{R},\quad
b_j=V_{nj}^2,\quad L=I-P^\mathsf T P,\quad
F(h)=f^\mathsf T L^+(f-b).
$$

Here $`L^+`$ denotes the inverse on the orthogonal complement of the constant vector, extended by zero on its span. The function $F(h)$ used here is distinct from the strong-dephasing coefficient $`F_N(r,\beta)`$ of the original report.

**Theorem.** Along any path with $`g\downarrow0`$ and $`r g^2\to\infty`$,

$$
\boxed{\lim \frac{g}{n}\left(\frac1{\phi_+}-\frac1{\phi_-}\right)=F(-a)-F(a).} \tag{1}
$$

In particular, if $`F(-a)>F(a)`$, choosing $`g=r^{-1/4}`$ gives downhill dominance for every sufficiently large finite $r$. For $`N\ge14`$, the earlier strong-dephasing result shows that, at the same $r$, increasing $g$ sufficiently makes uphill transport dominant. Continuity of the flux guarantees at least one reversal, so there is no finite cutoff. For each such $r$ the value of $g$ needed for strong dephasing may depend on $r$.

This condition avoids division by the individual components of $`V^\mathsf Tt`$. Equation (1) applies even when the uphill system has an eigenstate with zero exit component. The inequality $`F(-a)>F(a)`$ is sufficient. This note leaves its unconditional proof for all $n,a$ open.

## 2. Simple eigenvalues and invertibility of $L$ on the relevant subspace

For $`h\ge0`$, $K(h)$ has no eigenvector $v$ satisfying $`t^\mathsf T v=0`$. We repeat the argument of §3.1 of the original supplement. Write $`v_i/i=u_i-u_{i-1}`$, $`u_0=u_n=0`$, $`c_j=1/|j|`$ with $`c_0=0`$, and $`z_i=\sum_{j=1}^{n-1} c_{i-j}u_j`$. Then

$$
\frac{(K(h)v)_i}{i}=z_i-z_{i-1}+h i(u_i-u_{i-1})-\frac{u_i+u_{i-1}}i .
$$

Multiply both sides by $`u_i+u_{i-1}`$ and sum over $`i=1,\ldots,n`$. The eigenvalue term telescopes to zero. The terms involving $z$ also cancel by antisymmetry of the coefficients, leaving $`0=-h\sum_{i<n}u_i^2-\sum_i (u_i+u_{i-1})^2/i`$. This would force $v=0$, a contradiction. A repeated eigenvalue would give a nonzero vector orthogonal to $t$ in its eigenspace, so the eigenvalues are simple. The same holds for $K(-a)$ because reversing the order of $K(a)$ and subtracting a scalar multiple of the identity gives this matrix.

For a real vector $x$ set $`U=V\operatorname{diag}(x)V^\mathsf T`$. Then

$$
x^\mathsf T Lx=\|U\|_F^2-\|\operatorname{diag}U\|^2=\|\operatorname{off} U\|_F^2.
$$

Here $`\operatorname{off}`$ sets the diagonal to zero. If $Lx=0$, the matrix $U$ is diagonal. It commutes with $K(h)$, whose off-diagonal entries are all nonzero, so it must be scalar. Thus $`\ker L=\operatorname{span}\{\mathbf1\}`$. Both $f,b$ have component sum 1, and $`L^+(f-b)`$ is uniquely determined.

## 3. Eliminating the exit

Write $K=K(h)$. Let $`\rho`$ be the original steady state and make the change of variables $`X=\rho/\phi-I/k`$. Then $`X_{00}=0`$ and $`1/\phi=N/k+\operatorname{tr}X`$. The coherences between the exit and the internal sites decay at rate $`1/\alpha`$. The internal off-diagonal entries decay at rate $g$. We use the notation

$$
\alpha=\frac2{k+(1+r)g},\quad M=(I+i\alpha K)^{-1},\quad
T=tt^\mathsf T,\quad E=e_ne_n^\mathsf T.
$$

Write $`X=\left(\begin{smallmatrix}0&z^\dagger\\z&Y\end{smallmatrix}\right)`$. Add the decay of each component and the entrance and exit source term $`E-|0\rangle\langle0|`$ to the commutator $`-i[H,X]`$ in the steady-state equation. The column connecting the internal sites to the exit gives $`z=i\alpha MYt`$. Substituting into the internal block yields

$$
i[K,Y]+g\operatorname{off}Y+\alpha(MYT+TYM^\dagger)=E. \tag{2}
$$

Taking the trace of (2) gives $`2\alpha\operatorname{Re}(t^\mathsf T MYt)=1`$. To remove the common divergent term, set

$$
W=g\left(Y-\frac{I}{2\alpha R}\right)
$$

We then have the exact identities

$$
\frac{i}{g}[K,W]+\operatorname{off}W+\frac{\alpha}{g}(MWT+TWM^\dagger)
=E-\frac{MT+TM^\dagger}{2R}, \tag{3}
$$

$$
\operatorname{Re}(t^\mathsf T MWt)=\frac{g\alpha}{2R}\|MKt\|^2. \tag{4}
$$

Equation (4) uses $`\operatorname{Re}M=(I+\alpha^2K^2)^{-1}`$. If $`r g^2\to\infty`$ then both $`\alpha/g\to0`$ and $`M\to I`$ hold.

## 4. Justifying the limit and its sign

Suppose $W$ is unbounded. Choose a sequence with $`\|W\|_F\to\infty`$, normalize to unit norm and pass to a convergent subsequence with limit $`W_*`$. Multiplying (3) by $`g/\|W\|_F`$ and taking the limit gives $`[K,W_*]=0`$. Simplicity of the eigenvalues implies $`W_*=V\operatorname{diag}(x)V^\mathsf T`$.

Next divide (3) only by $`\|W\|_F`$ and take the diagonal in the eigenbasis of $K$. The commutator contributes identically zero, so the limit gives $Lx=0$. Equation (4) gives $`f^\mathsf T x=0`$. Thus $x=0$, contradicting the unit norm. This proves boundedness of $W$.

Applying the same argument without normalization, we obtain at every accumulation point

$$
W_*=V\operatorname{diag}(x)V^\mathsf T,\qquad Lx=b-f,\qquad f^\mathsf T x=0.
$$

The unique solution is $`x=L^+(b-f)+F(h)\mathbf1`$. Hence $W$ converges to the matrix determined by this vector and $`\operatorname{tr}W/n\to F(h)`$. Consequently

$$
\frac1\phi=\frac Nk+\frac{n}{2\alpha R}+\frac{n}{g}\bigl(F(h)+o(1)\bigr).
$$

The first two terms are common to both directions. Subtracting gives (1). A positive inverse flux difference means the uphill flux is smaller and downhill transport dominates. $`\square`$

### Corollary. A different scaling of the exit noise ratio connects to the earlier $B$ criterion

Fix any $`0<\lambda<\infty`$ and take $`g\downarrow0`$ with $`rg^2\to\lambda`$. Set $`c=4R/\lambda`$ and define

$$
D_f=\operatorname{diag}(f)-ff^\mathsf T,\qquad
F_c(h)=f^\mathsf T(L+cD_f)^+(f-b)
$$

Then the limit in (1) becomes $`F_c(-a)-F_c(a)`$. If this difference is positive for even one $`c>0`$, we may choose $`g=\sqrt{4R/(cr)}`$.

Indeed, since $`\alpha/g\to2/\lambda`$, the third term of (3) contributes $`c\operatorname{diag}(f)x`$ on the diagonal in the eigenbasis. The limiting form of (4) remains $`f^\mathsf T x=0`$, so $`\operatorname{diag}(f)x=D_f x`$. The matrix $`D_f`$ is the positive semidefinite covariance matrix for probability weights $f$ and satisfies $`D_f\mathbf1=0`$. Thus the kernel of $`L+cD_f`$ still consists only of constant vectors. The earlier argument rules out divergent sequences and gives uniqueness of the accumulation point.

At $c=0$ we have $`F_0=F`$. If all entries of $f$ are positive, then $`D_f`$ is also positive definite on the orthogonal complement of the constant vector, so

$$
\lim_{c\to\infty} cF_c(h)=f^\mathsf T D_f^+(f-b)
=\frac1n\sum_j\frac{b_j}{f_j}-1=\frac Rn B(h)-1.
$$

For the middle equality set $`y_j=1-b_j/f_j`$. Then $`D_f y=f-b`$ and $`f^\mathsf T y=0`$. Subtract the arithmetic mean of $y$ from each component to verify the equality. The final quantity $B(h)$ is defined in §3.2 of the earlier supplement. Here we first take the flux limit at fixed $c$ and then the limit of the coefficient. We keep the order of limits fixed.

## 5. Isolating a positive contribution

The formulas in this section leave the sign of the remainder undetermined. We specify which contributions we can bound together.

Let $`D=\operatorname{diag}(i-(n+1)/2)`$ and $`H_c=C+aD`$, and let $w$ be the vector of eigenvalues of $`H_c`$. Construct $L$ from $K(a)$ using the same eigenvector ordering. Write $f,b$ in $F(a)$ as $`f_L,e_R`$ and denote their counterparts obtained by reflecting $`t,e_n`$ in the definitions by $`f_R,e_L`$. Reflection symmetry gives

$$
F(-a)-F(a)=
\langle f_R-f_L,f_R+f_L\rangle_*
-\tfrac12\langle f_R-f_L,e_R+e_L\rangle_*
+\tfrac12\langle e_R-e_L,f_R+f_L\rangle_*,
$$

where $`\langle x,y\rangle_*=x^\mathsf T L^+y`$. From each inner product we can extract the contribution $`(x^\mathsf T w)(y^\mathsf T w)/(w^\mathsf T Lw)`$ in the direction $w$. We have $`w^\mathsf T Lw=\|C\|_F^2`$. Set

$$
u=t^\mathsf T C t/R>0,\qquad z=-t^\mathsf T D t/R>0
$$

Here $`z>0`$ because $`t_i^2`$ decreases strictly. Then $`f_L^\mathsf T w=u-az,\ f_R^\mathsf T w=u+az,\ e_R^\mathsf T w=-e_L^\mathsf T w=a(n-1)/2`$. Thus the contribution in this direction is

$$
\boxed{\frac{a u(4z+n-1)}{\|C\|_F^2}>0.}
$$

The remainder in each inner product is a mixed term. A single positive direction does not determine the sign of the total.

## 6. Recalculation

In this directory `verify_F.py` uses NumPy for a numerical cross-check. It solves (3) and (4) at finite $g,r$ and compares with the limit. It also checks the sum after separating the $w$ direction, the direction obtained by removing the $w$ component from $`w^2`$, and the remaining components.

```powershell
python verify_F.py --N 25 --a 0.4 --k 1
python verify_F.py --N 1000 --a 0.03 --skip-finite
```

At $`N=25,\ a=0.4,\ k=1`$ the calculated value of $F(-a)-F(a)$ is $0.823633257117$. The left-hand side of (1) for finite $`r=g^{-4}`$ takes the following values.

| $g$ | $`g(\phi_+^{-1}-\phi_-^{-1})/n`$ |
|---:|---:|
| 0.1 | 0.820748842111 |
| 0.01 | 0.823611992381 |
| 0.001 | 0.823633045171 |
| 0.0003 | 0.823633238042 |

These calculations check the signs and limit numerically. They leave open a proof of the sign over all $`a>0`$.
