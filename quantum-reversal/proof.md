# Sufficient conditions for reversal of the uphill and downhill steady-state fluxes in a tilted quantum chain

**English** · [日本語](../ja/quantum-reversal/proof.md) · [Project overview](../README.md) · [HTML](proof.html)

This note records a derivation and its computational checks. It has not undergone peer review or formal verification. The model comes from [§II.1](https://arxiv.org/html/2604.23005v1#S2.SS1) and [Fig. 3](https://arxiv.org/html/2604.23005v1#S3.F3) of Lawrence, Wang, and Segal. Reversing the gradient, proving the theorems below, and certifying the numerical results are additional questions studied here.

## Results

- **Theorem 1.** For any finite $`N\ge3`$, $`J>0`$, and $`\kappa>0`$, if $`d\ge32J`$, increasing the uniform dephasing rate $`\Gamma`$ produces at least one crossing from a larger downhill flux to a larger uphill flux. The constant 32 is a conservative sufficient bound. We make no claim of optimality.
- **Theorem 2.** However small $`d>0`$ may be, for each finite $`N\ge3`$ the uphill flux is larger at all sufficiently large finite $`\Gamma`$. It therefore suffices to prove downhill dominance at one point to guarantee a crossing. The threshold may depend on the parameters and on $N$.
- **Computer-assisted proof for the earlier parameter set.** For $`J=\kappa=1/10,\ d=1/N`$ and every integer $`3\le N\le128`$, at least one crossing lies in $`1/(10N)<\Gamma_*<1/N`$. Section 5 and the accompanying integer-arithmetic check establish this result. Here $d/J=10/N$, so the proof does not use Theorem 1.
- We leave open whether the earlier parameter set gives a reversal for arbitrarily large $N$ and whether the positive crossing is always unique.

## 1. Model and reciprocal flux

Number the sites $`0,\ldots,m`$, with $m=N-1$. Define $`P_i=|i\rangle\langle i|`$, $`E_{ii}=di`$, $`T_{ii}=0`$, and $`T_{ij}=t_{ij}=J/|i-j|`$ for $`i\ne j`$. Set $`\hbar=1`$. The Hamiltonian is $`H_s=T+sE`$, with $s=+1$ for uphill and $s=-1$ for downhill transport. The jump operators are $`\sqrt\Gamma P_i`$ and $`\sqrt\kappa |0\rangle\langle m|`$. Keep the entrance and exit fixed and reverse only the slope. The steady-state flux in either case is $`\Phi_s=\kappa(\rho_s)_{mm}`$. We compare their magnitudes.

Let $`\operatorname{off}`$ set the diagonal to zero. Inject a unit flux and solve the linear equation

$$
\mathcal A_s R=i[H_s,R]+\Gamma\operatorname{off}R+\frac{\kappa}{2}\{P_m,R\}=P_0
\tag{1}
$$

Taking the trace gives $`R_{mm}=1/\kappa`$. Thus $`\rho_s=R/\operatorname{tr}R`$ is the steady state of the original reinjection model, and

$$
\tau_s=\operatorname{tr}R=\Phi_s^{-1}.
$$

**The longer residence time corresponds to the smaller flux.** For $`\Gamma>0`$ the solution is unique. Indeed, for a Hermitian solution $X$ of the homogeneous equation, the real part of its inner product with $`\mathcal A_s X`$ is $`\Gamma\|\operatorname{off}X\|_F^2+\kappa\|X_{m,:}\|_2^2`$. Thus the solution is diagonal and its exit entry vanishes. The relation $`[H_s,X]=0`$ and connectivity of the couplings imply $X=0$. Moreover, $R$ is positive semidefinite. To see this, the evolution $`e^{-t\mathcal A_s}`$ including absorption preserves positivity. For a general complex matrix the exit term in the real-part estimate becomes $`\kappa(\|X_{m,:}\|_2^2+\|X_{:,m}\|_2^2)/2`$. Thus all eigenvalues of $`\mathcal A_s`$ have nonnegative real parts. Any eigenmode on the imaginary axis would be diagonal and vanish at the exit by this estimate, and the off-diagonal equations would then force the whole mode to vanish. Hence $`R=\int_0^\infty e^{-t\mathcal A_s}P_0\,dt`$. Positivity also follows by taking the product limit of successive short steps of Hamiltonian evolution, off-diagonal damping, and two-sided absorption at the exit.

The inverse is finite dimensional, so for $`\Gamma>0`$ the flux $`\Phi_s`$ is continuous. Section 3 establishes invertibility at $`\Gamma=0`$ under the conditions needed there.

## 2. Why uphill transport wins at strong dephasing (Theorem 2)

### 2.1 Eliminating the off-diagonal entries

Write $`R=\operatorname{diag}p+X+iY`$, where $X$ is real symmetric with zero diagonal and $Y$ is real antisymmetric. List the upper-triangular entries by edge $`i<j`$. We use the notation

$$
(Bp)_{ij}=t_{ij}(p_i-p_j),\qquad
D_{ij,ij}=\Gamma+\frac{\kappa}{2}\mathbf1_{\{j=m\}},\qquad
(Q_HY)_{ij}=[H,Y]_{ij}.
$$

In the last expression, reconstruct the antisymmetric matrix from the edge vector before taking the commutator. The transpose $`Q_H^\top`$ maps a symmetric matrix $X$ to $`[H,X]_{ij}`$, as one sees by expanding the trace inner product. The real and imaginary parts of (1) give

$$
X=D^{-1}Q_HY,\qquad
Y=(D+Q_H^\top D^{-1}Q_H)^{-1}Bp,\qquad
K_sp=b=e_0-e_m,\quad K_s=2B^\top(D+Q_H^\top D^{-1}Q_H)^{-1}B.
$$

Let $`\mathbf1`$ denote the vector of ones. The superscript $+$ denotes the inverse on the orthogonal complement of the constants, extended by zero on constants. Since $`p_m=1/\kappa`$, we obtain

$$
\tau_s=N/\kappa+(\mathbf1-Ne_m)^\top K_s^+b.
$$

Here $`L=2B^\top B`$ is the graph Laplacian with edge weights $`w_r=2J^2/r^2`$. Set $`f=\mathbf1-N(e_0+e_m)/2,\ u=L^+ f,\ v=L^+b`$.

### 2.2 The first term that distinguishes the two slopes

Write $`D_0=D-\Gamma I`$ and expand as $`\Gamma\to\infty`$. We may keep $N$ fixed.

$$
K_s=\frac L\Gamma-\frac{2 B^\top D_0B}{\Gamma^2}
+\frac{2B^\top(D_0^2-Q_H^\top Q_H)B}{\Gamma^3}
+O(\Gamma^{-4}).
$$

We have $`Q_H=Q_T+sQ_E`$. Expanding the inverse on the orthogonal complement of the constants, the first difference that depends on the sign is

$$
\tau_+-\tau_-=\frac4\Gamma
u^\top B^\top(Q_T^\top Q_E+Q_E^\top Q_T)Bv+O(\Gamma^{-2}).
\tag{2}
$$

In $`\mathbf1-Ne_m=f+Nb/2`$, the contribution from $b$ vanishes. Reflecting the sites leaves $T$ invariant and reverses $E$ up to an additive constant. The cross term is therefore odd. Since $v$ is antisymmetric, the quadratic form with $v$ on both sides vanishes.

With $`\epsilon_i=di`$, we have $`(Q_E Bp)_{ij}=(\epsilon_i-\epsilon_j)t_{ij}(p_i-p_j)`$ and $`(Q_T Bp)_{ij}=\sum_{k\ne i,j} t_{ik}t_{jk}(2p_k-p_i-p_j)`$. Substitute these into (2) and group the three edges of each triangle to obtain

$$
\tau_+-\tau_-=\frac8\Gamma\sum_{i<j}
t_{ij}(u_i-u_j)(v_i-v_j)
\underbrace{\sum_{k\ne i,j}t_{ik}t_{jk}(2\epsilon_k-\epsilon_i-\epsilon_j)}_{C_{ij}}
+O(\Gamma^{-2}).
\tag{3}
$$

Specifically, sum $`(2u_k-u_i-u_j)(\epsilon_i-\epsilon_j)(v_i-v_j)`$ and the term with $u,v$ exchanged over the three edges. This gives the sum of $`2(2\epsilon_k-\epsilon_i-\epsilon_j)(u_i-u_j)(v_i-v_j)`$ over those edges. The common factor on each edge is $`t_{ij}t_{ik}t_{jk}`$.

### 2.3 Sign of the coefficient

In the sum for $`C_{ij}`$, pair $k$ with $i+j-k$. The coupling products agree and the expressions in parentheses have opposite signs. When $`i+j<m`$, positive terms remain on the right, so $`C_{ij}>0`$. The coefficient vanishes for $i+j=m$ and is negative for $`i+j>m`$.

The vector $v$ is nonincreasing from left to right. The vector $u$ is reflection symmetric and nondecreasing from either end toward the center. To prove these statements, for zero-sum $g$ use $`L^+g=\int_0^\infty e^{-tL}g\,dt`$. The function $`x(t)=e^{-tL}g`$ satisfies

$$
x'_i=\sum_{k\ne i}w_{|i-k|}(x_k-x_i)
$$

1. For $g=b$ the initial vector is nonincreasing. Whenever adjacent entries satisfy $`x_i=x_{i+1}`$, the difference $`x'_i-x'_{i+1}`$ is a sum over $k$ of terms $`(w_{|i-k|}-w_{|i+1-k|})(x_k-x_i)\ge0`$. The ordering is preserved.
2. For $g=f$ the initial vector is reflection symmetric and nondecreasing from the left end toward the center. Symmetry is preserved. When $`x_i=x_{i+1}`$ on the left half, the contribution from $`i+1<k\le m-i`$ to $`x'_{i+1}-x'_i`$ is nonnegative. Pairing $`k<i`$ with its reflection $m-k$ gives the contribution $`[(w_r-w_{r+1})-(w_q-w_{q+1})](x_i-x_k)`$. Here $`r=i-k,\ q=m-i-1-k\ge r`$, so discrete convexity of $`w_r`$ makes this nonnegative.

The adjacent-difference argument is rigorous for this linear system. Differences obey a closed linear system. If the derivative of a zero difference is nonnegative whenever all other differences are nonnegative, the coefficient matrix has nonnegative off-diagonal entries. Adding a sufficiently large multiple of the identity and using the power series for the matrix exponential proves preservation of nonnegativity. Integration gives the same ordering for $u,v$. On edge $(0,1)$ both initial differences are strict and remain strict after integration.

Thus every edge contributes a nonpositive term to (3), and edge $(0,1)$ contributes a strictly negative term for $`N\ge3`$. For sufficiently large finite $`\Gamma`$ we have $`\tau_+<\tau_-`$, so **the uphill flux is larger**. This proves Theorem 2. Equality of the limiting values alone would leave the sign undetermined.

## 3. An exact criterion at zero dephasing

Carry out this calculation separately for each orientation. Write $`a=e_0,\ b_m=e_m`$, distinguishing this notation from $b$ in §2. Separate the exit as the final block.

$$
H=\begin{pmatrix}K&t\\ t^\top&E_m\end{pmatrix}.
$$

For $H$ choose real orthonormal eigenvectors $`w_j`$, and for $K$ choose $`v_j`$. Assume every $`w_j`$ has a nonzero exit component. This requires a simple spectrum, since a degenerate eigenspace contains a vector with zero exit component. Equivalently, $K$ has no eigenvector orthogonal to $t$. Such a vector could be extended by zero at the exit to give an eigenvector of $H$, and conversely. The imaginary part of each eigenvalue of $`H-i\kappa P_m/2`$ equals its eigenvector’s normalized weight at the exit times $`-\kappa/2`$ and is strictly negative. Thus (1) is invertible even at $`\Gamma=0`$.

Let $a'$ be $a$ with the exit entry removed. Then

$$
\tau_s(0)=\frac{A_s}{\kappa}+\frac{\kappa}{4} B_s,\qquad
A_s=\sum_{j=0}^m\left|\frac{w_j(0)}{w_j(m)}\right|^2,\qquad
B_s=\sum_{j=0}^{m-1}\left|\frac{v_j^\top a'}{v_j^\top t}\right|^2.
\tag{4}
$$

**Derivation.** Choose a real basis diagonalizing $K$ so that $`K=\operatorname{diag}(\mu_i)`$. Transform $t,a'$ to this basis as well and write

$$
R=\begin{pmatrix}U+iV&z\\ z^\dagger&1/\kappa\end{pmatrix},\qquad z=x+iy
$$

Here $U$ is real symmetric and $V$ is real antisymmetric. The diagonal and off-diagonal entries in the upper-left block of (1) give

$$
y_i=\frac{(a'_i)^2}{2t_i},\qquad
(\mu_i-\mu_j)V_{ij}=t_i y_j+y_i t_j-a'_i a'_j,\qquad
(\mu_i-\mu_j)U_{ij}=x_i t_j-t_i x_j\quad(i\ne j).
$$

The upper-right block gives

$$
x=\frac{2}{\kappa}[(K-E_m I)y-Vt],\qquad
Ut=(K-E_m I)x+t/\kappa+\kappa y/2.
$$

Thus $V,y$ are independent of $`\kappa`$, and both $x$ and the off-diagonal entries of $U$ are proportional to $`1/\kappa`$. The last equation gives $`U_{ii}=c_i/\kappa+\kappa(a'_i/t_i)^2/4`$, where $`c_i`$ is independent of $`\kappa`$. This yields the formula for $`B_s`$. Moreover, $`\lim_{\kappa\downarrow0}\kappa R`$ exists and commutes with $H$ by (1). Taking the diagonal of (1) in the eigenbasis of $H$, we find that diagonal entry $j$ of this limit times $`|w_j(m)|^2`$ equals $`|w_j(0)|^2`$. This proves the formula for $`A_s`$ as well.

Combining this result with Theorem 2 gives

$$
4(A_+-A_-)+\kappa^2(B_+-B_-)>0
\tag{5}
$$

This is another sufficient condition for any $`N\ge3`$. It can apply even to small gradients and requires no sweep over $`\Gamma`$. We do not use it when a mode has zero exit component.

## 4. A sufficient condition independent of chain length (Theorem 1)

Let $`\eta=J/d\le1/32`$. The matrix $`H_s/d`$ has diagonal entries $s i$ and off-diagonal entries $`\eta/|i-j|`$. The matrix $K/d$ has the same structure with the last site removed.

### 4.1 Uniform eigenvector estimates

At $`\eta=0`$ consider the eigenvalue starting at $s j$. Denote its continuation by $`\lambda`$ and suppose for now that $`|\lambda-s j|\le1/4`$. Normalize component $j$ of the eigenvector to one. Denote the others by $`z_i`$ and set $`\|z\|_*=\max_{i\ne j}|i-j|^2|z_i|`$. Let $C$ be the matrix with zero diagonal and off-diagonal entries $`1/|i-k|`$ after deletion of row and column $j$. Set $`D_{ii}=1/[s(j-i)]`$ and $`h_i=D_{ii}/|i-j|`$. The eigenvalue equation becomes

$$
z=\eta h+\eta DCz-(\lambda-sj)Dz.
$$

We have $`\|DC\|_*\le7`$. Indeed, in each row,

$$
\sum_{k\ne i,j}\frac{|i-j|}{|i-k|\,|k-j|^2}
\le\sum_{k\ne i,j}\left(\frac1{|k-j|^2}+\frac1{|i-k|\,|k-j|}\right)
\le\frac{2\pi^2}{3}<7
$$

The last step follows from Cauchy–Schwarz and $`\sum_{r=1}^\infty r^{-2}=\pi^2/6`$. Since $`7\eta+1/4<1/2`$, if component $j$ vanished, the inhomogeneous term in the same equation would disappear and the entire eigenvector would vanish. The normalization is therefore valid and $`\|z\|_*\le2\eta`$. Row $j$ gives

$$
|\lambda-sj|\le 2\eta\|z\|_*\sum_{r=1}^\infty r^{-3}\le6\eta^2<1/4.
$$

By continuity, no eigenvalue can leave its interval as we increase the parameter from $`\eta=0`$. Each interval contains one eigenvalue, so the estimates apply throughout. Furthermore,

$$
\|z-\eta h\|_*\le14\eta^2+12\eta^3\le15\eta^2<\eta/2,
\qquad
\frac{\eta}{2|i-j|^2}\le |z_i|\le\frac{3\eta}{2|i-j|^2}.
\tag{6}
$$

In particular, $`z_i`$ has the sign of $s(j-i)$. This also ensures the nonvanishing condition in (4).

### 4.2 Proof of $`A_+>A_-`$

Consider the eigenvector centered at the entrance, $j=0$. We have $`z_i<0`$ uphill and $`z_i>0`$ downhill for $`i>0`$, and $`\lambda=\eta\sum_{i>0} z_i/i`$ has the same sign as the entries in each case. The exit row gives

$$
m^2|z_m|=\frac{\eta}{1+|\lambda|/m}
\left(1+\sum_{k=1}^{m-1}\frac{m z_k}{m-k}\right).
$$

The sign in (6) and the eigenvalue equation make the expression in parentheses positive. The term with $k=1$ alone has magnitude at least $`\eta/2`$. Thus we have $`m^2|z_m|\le\eta(1-\eta/2)`$ uphill and $`m^2|z_m|\ge\eta(1+\eta/2)/(1+6\eta^2/m)\ge\eta`$ downhill. The contribution of $j=0$ to $`A_+-A_-`$ is bounded below by

$$
\frac{m^4}{\eta^2}\left[(1-\eta/2)^{-2}-1\right]\ge m^4/\eta
$$

The remaining uphill terms are nonnegative. For downhill transport and $`1\le j<m`$, each ratio has magnitude at most $`3(m-j)^2/j^2`$ by (6). For $j=m$ the magnitude is at most one. Hence using $`\sum_{r\ge1}r^{-4}<2`$ gives

$$
A_+-A_-\ge m^4/\eta-19m^4>0 .
$$

### 4.3 Proof of $`B_+>B_-`$

Again write each eigenvector of $K/d$ with component $j$ equal to one. The sum of couplings to the exit is

$$
v_j^\top t=\frac{J}{m-j}
\left(1+\sum_{\substack{i<m\\i\ne j}}\frac{(m-j)z_i}{m-i}\right).
$$

Here alone we scale $`v_j`$ to have component $j$ equal to one instead of unit norm. This leaves the ratio unchanged. The row-sum estimate of §4.1 applied to the exit row bounds the magnitude of the correction inside the parentheses by $`7\|z\|_*\le14\eta<1/2`$.

For $j=0$ the uphill expression in parentheses is at most one. Downhill, the term with $i=1$ gives a lower bound of $`1+\eta/2`$. For $`j\ge1`$ the downhill ratio has magnitude at most $`3\eta m/(Jj^2)`$ by (6). Using $`\sum_{j\ge1}j^{-4}\le1+\int_1^\infty x^{-4}dx=4/3`$ yields

$$
B_+-B_-\ \ge\ \frac{m^2}{J^2}
\left[1-(1+\eta/2)^{-2}-12\eta^2\right]>0 .
$$

The last inequality follows because for $`0<\eta\le1/32`$ we have $`1-(1+\eta/2)^{-2}\ge\eta/2>12\eta^2`$.

This establishes (5) for every $`\kappa>0`$. Downhill transport wins near zero, while Theorem 2 gives uphill dominance at sufficiently large finite dephasing rates. The difference is a continuous rational function that does not vanish identically, so at least one positive crossing changes its sign. This proves Theorem 1.

For $N=2$ there is no intermediate site and the conclusion fails. More generally, with nearest-neighbor couplings alone, complex conjugation of the stationary equation changes $H$ to $-H$. Alternating the site phases between $+1,-1$ restores just the coupling signs. The dissipative terms and diagonal populations are invariant, so the two fluxes agree.

## 5. Finite-range proof for the earlier parameters

The [verification program](verify_crossings.py) and [all 126 intervals](crossings.csv) accompany this note. Run the following command in the directory containing the program with Python 3.10 or later and NumPy installed.

```text
python verify_crossings.py
```

We check the ratio of uphill to downhill flux. In the CSV file, low denotes $`\Gamma=1/(10N)`$ and high denotes $`\Gamma=1/N`$. The min and max columns give lower and upper bounds rounded outward.

| Extremum over all 126 cases | Uphill / downhill |
|---|---:|
| Largest upper bound at the lower rate (3 sites) | 0.81434704 |
| Smallest lower bound at the higher rate (128 sites) | 1.05172501 |

For every $`N=3,\ldots,128`$, the first bound is below one and the second exceeds one. We claim only that each interval contains at least one reversal. An approximate solution from floating-point eigendecomposition supplies the starting point. The error estimates below use integer and rational arithmetic.

### 5.1 Bounding the trace error from the residual

Set $`J=\kappa=1/10,\ d=1/N,\ \Gamma=k/(10N),\ k\in\{1,10\}`$. Write the approximate Hermitian matrix as $`\widehat R`$, with error $`X=R-\widehat R`$ and $`x=\|X\|_F`$. Suppose we have $`\|\mathcal A_s\widehat R-P_0\|_F\le\delta`$. The inner product from §1 and Cauchy–Schwarz give

$$
\Gamma\|\operatorname{off}X\|_F^2+\kappa\|X_{m,:}\|_2^2\le x\delta .
$$

Set $`y_i=X_{ii}`$. From $`\mathcal A_s X`$ retain **only the off-diagonal entries**. The anticommutator of the diagonal part with the exit projector vanishes under this projection. All couplings are at least $J/m$. Combining this with a lower bound from the edges connected to the exit alone gives

$$
\frac{\sqrt 2 J}{m}\|y-y_m\mathbf1\|_2
\le \|[H_s,\operatorname{diag}y]\|_F
\le\delta+4\|\operatorname{off}X\|_F.
$$

Here we centered the diagonal of $`H_s`$ and used the maximum absolute row sum to obtain $`2\|H_s\|_2+\kappa+\Gamma\le4`$. The program checks this bound for each $N$ using rational arithmetic. The triangle inequality gives

$$
x\le c\delta+D\sqrt{x\delta},\qquad
c=10m,\qquad
D=\lceil\sqrt{10N}\rceil+(1+4c)\lceil\sqrt{10N/k}\rceil .
$$

By $`2D\sqrt{x\delta}\le x+D^2\delta`$,

$$
|\operatorname{tr}X|\le\lceil\sqrt N\rceil(2c+D^2)\delta .
$$

### 5.2 Verification in integer arithmetic

Multiply the real and imaginary parts of $`\widehat R`$ by $`2^{60}`$, round to integers, and use the corresponding exact rational values. For $`H_s,\Gamma,\kappa/2`$ use the common denominator $`20\operatorname{lcm}(1,\ldots,N)`$. Compute each entry of the residual of (1) in integers, round the square root of the sum of squares up to an integer, and divide by the common denominator. This gives $`\delta`$. Verify that both residence-time intervals are positive and enclose $`\Phi_+/\Phi_-=\tau_-/\tau_+`$ in an interval. The program stops if it cannot certify which side of one the ratio lies on. The CSV records ratio bounds rounded outward to eight decimal places. Small variations in interval widths due to the approximate solver or machine leave each successfully certified inequality valid.
