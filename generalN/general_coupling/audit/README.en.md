# Checking the transport coefficient and deriving it for general couplings

**English** · [日本語](README.md) · [Later results for general couplings](../../ratio_current/README.en.md)

Consider $`N\ge3`$, $n=N-1$, entrance site $1$, exit site $N$ and real couplings $`J f(|i-j|)`$ that depend only on distance. We start from the matrix equation in the [initial report, §§1–4](../../../ja/generalN/report.md). In particular we derive the finite sum for an infinite exit ratio directly from that equation. This step was left unverified in the [independent review, §8, item 6](../../../ja/generalN/claude_beta_positivity_review/report.md).

## 1. Which limit determines the sign?

Assume $`\Gamma,d,J,\kappa>0`$, an exit ratio $`r\ge0`$ and $`\sigma\in\{+1,-1\}`$.
The uphill direction corresponds to $`\sigma=+1`$. Write $`\Delta\Phi=\Phi_+-\Phi_-`$. We define the coefficient by

$$
 c_N[f]=\lim_{r\to\infty}\lim_{\Gamma\to\infty}
 \frac{J\Gamma}{d}\left(\frac1{\Phi_+}-\frac1{\Phi_-}\right).
 \tag{1}
$$

First hold $`N,r,f,J,d,\kappa`$ fixed. In this order of limits, the inner limit $`c_N(r;f)`$ and the limiting flux difference satisfy

$$
 \lim_{\Gamma\to\infty}\frac{\Gamma^3\Delta\Phi}{dJ^3}
 =-\frac{c_N(r;f)}{t_0(r;f)^2},\qquad t_0(r;f)>0 .
$$

As shown below, $`t_0(r;f)`$ diverges as $`r\to\infty`$, so the right-hand side itself tends to zero.
If $`c_N[f]>0`$, then for each sufficiently large but finite $r$ held fixed, all sufficiently large $`\Gamma`$ give $`\Delta\Phi<0`$.
This conclusion leaves the sign at arbitrary finite parameters open. It also gives no uniform estimate along arbitrary paths on which the two parameters tend to infinity together.

Throughout, set $`T_{ij}=f(|i-j|)`$ and $`T_{ii}=0`$, and assume $f(j)>0$ unless stated otherwise.
The derivation requires only that the graph of nonzero edges on the internal sites $`1,\dots,n`$ be connected and that at least one nonzero edge lead to the exit.
For example, $`f(1)\ne0`$ ensures both conditions regardless of the remaining values. The derivation also applies to signed real couplings.

## 2. Eliminating the off-diagonal entries

Set $`P_i=|i\rangle\langle i|`$, $`D=\operatorname{diag}(0,1,\dots,N-1)`$,
and $`H_\sigma=JT+\sigma d D`$.
With $`\mathcal D[A]\rho=A\rho A^*-(A^*A\rho+\rho A^*A)/2`$, the steady-state equation is

$$
 0=-\mathrm i[H_\sigma,\rho]+\sum_i\Gamma_i\mathcal D[P_i]\rho
      +\kappa\mathcal D[|1\rangle\langle N|]\rho,\quad
 \Gamma_i=\Gamma\ (i<N),\quad \Gamma_N=r\Gamma,\quad
 \operatorname{Tr}\rho=1,\quad\Phi_\sigma=\kappa\rho_{NN}.
$$

In finite dimensions the time evolution preserves density matrices. A convergent subsequence of time averages therefore yields a stationary density matrix.
We can check preservation directly. Multiply each $A$ by the square root of its coefficient in the dissipative term and
set $`V=-\mathrm iH_\sigma-\sum A^*A/2`$. For a small time step $h>0$ the map
$`\rho\mapsto(I+hV)\rho(I+hV)^*+h\sum A\rho A^*`$ preserves positive semidefiniteness.
It agrees with the identity plus $h$ times the generator up to $O(h^2)$. At fixed time, the product limit as the step tends to zero preserves positive semidefiniteness. The derivative of the trace vanishes.

Let $`x=r+\kappa/\Gamma`$ and $q=(1+x)/2$.
On off-diagonal entries, $G$ multiplies internal pairs by $1$ and pairs involving the exit by $q$. It vanishes on the diagonal.
Expanding the reinjection term gives $`0=-\mathrm i[H_\sigma,\rho]-\Gamma G\rho+\Phi_\sigma(P_1-P_N)`$.
If $`\Phi_\sigma=0`$, the real part of the inner product with $`\rho`$ forces every off-diagonal entry to vanish. Connectivity then implies $`\rho=I/N`$, a contradiction.
Thus $`X=\rho/\Phi_\sigma-I/\kappa`$ satisfies

$$
 -\mathrm i[H_\sigma,X]-\Gamma GX+P_1-P_N=0,\qquad X_{NN}=0,\qquad
 \frac1{\Phi_\sigma}=\frac{N}{\kappa}+\operatorname{Tr}X .
$$

The same inner-product argument makes every solution of the homogeneous equation a scalar matrix. The condition $`X_{NN}=0`$ forces that scalar to vanish. Hence $X$ and the stationary state are unique.

Equip matrix space with the inner product $`\langle X,Y\rangle=\operatorname{Tr}(X^*Y)`$. Let $Q$ project onto the off-diagonal subspace and let $`Pp=\operatorname{diag}(p_1,\ldots,p_n,0)`$ be the diagonal embedding.
Write $`\operatorname{ad}_TZ=[T,Z]`$ and define

$$
 A=Q\operatorname{ad}_T P,\quad
 C=Q\operatorname{ad}_T Q,\quad B=Q\operatorname{ad}_D Q,\quad
 S_\sigma=JC+\sigma d B,\quad U=G^{-1}\big|_{\operatorname{ran} Q}.
$$

In the last expression we first restrict the operator to the off-diagonal subspace and then invert it.
Both $C,B$ are self-adjoint. Decomposing $`X=Pp+\xi,\ \xi=QX`$ gives

$$
 (\Gamma G+\mathrm i S_\sigma)\xi=-\mathrm i J A p,\qquad
 -\mathrm i J A^*\xi+e_1=0 .
$$

The last diagonal equation follows because the trace vanishes. Eliminating the off-diagonal part gives

$$
 J^2 A^*(\Gamma G+\mathrm i S_\sigma)^{-1} A p=e_1 .
$$

For fixed $q>0$ and sufficiently large $`\Gamma`$, the Neumann series for the inverse converges.
Under transposition, $A p$ is antisymmetric. The operators $B,C$ interchange the symmetric and antisymmetric subspaces, $U$ preserves both, and $`A^*`$ annihilates symmetric matrices. Consequently every term containing an odd number of factors of $`S_\sigma`$ vanishes. We obtain

$$
 \frac{J^2}{\Gamma}
 \left[\widehat L-\Gamma^{-2} A^* U S_\sigma U S_\sigma U A
       +O(\Gamma^{-4})\right]p=e_1,\qquad \widehat L=A^*UA .
$$

The operator $`\widehat L`$ is a Laplacian grounded at the exit. The internal edge weights are $`2T_{ij}^2`$ and the exit edge weights are $`2T_{iN}^2/q`$. Connectivity implies positive definiteness.
Let $`\widehat u=\widehat L^{-1}e_1,\ \widehat v=\widehat L^{-1}\mathbf1`$.
The minimum principle gives $`t_0=\mathbf1^{\mathsf T}\widehat u>0`$. Expand the inverse and subtract the results for $+$ and $-$. This yields
$`\operatorname{Tr}X_\sigma=\Gamma t_0/J^2+O(\Gamma^{-1})`$ and

$$
 \frac{J\Gamma}{d}\big(\operatorname{Tr} X_+-\operatorname{Tr} X_-\big)
 =2\langle UA\widehat v,(CUB+BUC)UA\widehat u\rangle
 +O(\Gamma^{-2}) . \tag{2}
$$

This estimate holds uniformly in a compact neighborhood of each fixed $q>0$ because all relevant inverse norms are bounded there.
Consequently, even along the path for fixed $r$ given by $`q=(1+r+\kappa/\Gamma)/2`$, the limit equals the leading term on the right of (2) evaluated at $q=(1+r)/2$. This is $`c_N(r;f)`$.
The identity $`\Delta\Phi=-\Phi_+\Phi_-(1/\Phi_+-1/\Phi_-)`$ gives the sign in §1.

## 3. Taking the exit-ratio limit and deriving the finite sum

From now on the indices $`i,j,\ell`$ range over $`1,\ldots,n`$. Set $`b_i=T_{iN}`$,
$`R=\sum b_i^2`$, $`w_i=b_i^2/R`$ and $`D_b=\operatorname{diag}(b_i^2)`$. Then

$$
 (Lz)_i=\sum_{j\ne i}T_{ij}^2(z_i-z_j),\qquad
 \widehat L=2(L+q^{-1}D_b).
$$

For any $y$ let $`\alpha=\mathbf1^{\mathsf T}y`$ and
separate the constant component by writing $`2\widehat L^{-1}y=(q\alpha/R)\mathbf1+z_y(q)`$.
Then $`(L+q^{-1}D_b)z_y(q)=y-\alpha w`$, and summing the rows gives $`w^{\mathsf T}z_y(q)=0`$.
The operator $L$ is an isomorphism from $`w^\perp`$ to $`\mathbf1^\perp`$, and $`D_b`$ also maps the former space into the latter.
Thus $`z_y(q)=z_y+O(q^{-1})`$, $`Lz_y=y-\alpha w`$ and $`w^{\mathsf T}z_y=0`$.
In particular,

$$
 u=z_{e_1},\qquad v=z_{\mathbf1},\qquad
 Lu=e_1-w,\quad Lv=\mathbf1-nw,\qquad t_0=\frac{nq}{2R}+O(1).
$$

Denote the limit of $`2UA\widehat L^{-1}y`$ by $`Z_y`$. For internal entries
we obtain $`(Z_y)_{ij}=T_{ij}((z_y)_j-(z_y)_i)`$, and at the exit
we obtain $`(Z_y)_{iN}=-\alpha b_i/R`$ and $`(Z_y)_{Ni}=\alpha b_i/R`$.
Meanwhile, $`2UBUA\widehat L^{-1}y`$ has a limit $`Y_y`$ whose internal entries are $`(i-j)(Z_y)_{ij}`$ and whose exit entries vanish.
The limit of (2) is

$$
 \tfrac12\{\langle C Z_{\mathbf1},Y_{e_1}\rangle+
              \langle Y_{\mathbf1},C Z_{e_1}\rangle\}.
$$

For the internal entries the commutator is

$$
 (CZ_y)_{ij}=\sum_{\ell\ne i,j}T_{i\ell}T_{\ell j}
 ((z_y)_i+(z_y)_j-2(z_y)_\ell)+2\alpha b_i b_j/R
 \quad(i\ne j).
$$

Abbreviate $`\Delta_{ij}g=g_i-g_j`$. The expression
$`\Delta_{ij}u(v_i+v_j-2v_\ell)+\Delta_{ij}v(u_i+u_j-2u_\ell)`$
equals $`2(\Delta_{i\ell}u\Delta_{i\ell}v-\Delta_{j\ell}u\Delta_{j\ell}v)`$.
Grouping terms by triangle shows that the distance factor multiplying edge $ij$ is $`(\ell-i)+(\ell-j)`$.
Thus for general $f$ the exact formula is

$$
\begin{aligned}
 W_{ij}&=T_{ij}\sum_{\ell\ne i,j}(2\ell-i-j)T_{i\ell}T_{\ell j},\\
 C_{\rm int}&=2\sum_{i<j} W_{ij}\Delta_{ij}u\,\Delta_{ij}v,\\
 C_{\rm exit}&=\frac2R\sum_{i<j}(j-i)T_{ij}b_i b_j(\Delta_{ij}v+n\Delta_{ij}u),\\
 c_N[f]&=C_{\rm int}+C_{\rm exit}.
\end{aligned} \tag{3}
$$

Here $N$ stays fixed. This derivation does not interchange limits involving a simultaneous change of $N$.
Equation (3) holds for real symmetric internal and exit amplitudes. The convolution formula in the next section uses dependence on distance.

## 4. Graph representation and normalization

Let $d'=j-i>0$ and set $`G_{d'}(M)=\sum_{m=1}^M(2m+d')f(m)f(m+d')`$.
The terms with $`i<\ell<j`$ cancel under $`\ell\mapsto i+j-\ell`$, so

$$
 W_{ij}=f(d')\{G_{d'}(n-j)-G_{d'}(i-1)\}.
$$

For positive $f$, the sum $`G_{d'}`$ is strictly increasing. Hence $`\operatorname{sgn}W_{ij}=\operatorname{sgn}(n+1-i-j)`$.
The sign rule requires neither monotonicity nor a power law.

Let $`L_W`$ be the signed Laplacian with edge weights $`W_{ij}`$, and set
$`h_i=\sum_{j\ne i}(j-i)T_{ij}b_i b_j`$. Let $`L^\dagger`$ be the inverse on the mean-zero subspace extended by zero on constants.
Setting $`a=e_1-w,\ z=\mathbf1-nw`$ gives

$$
 c_N[f]=2a^{\mathsf T}L^\dagger L_W L^\dagger z
 +\frac2R h^{\mathsf T}L^\dagger(z+na).
$$

The vector $`L^\dagger a`$ uniquely minimizes
$`\frac12\sum_{i<j}T_{ij}^2(\Delta_{ij}g)^2-a^{\mathsf T}g`$ over all mean-zero vectors $g$. The analogous statement holds for $`L^\dagger z`$.
This variational principle directly controls the two solutions. Positivity of $`c_N`$ requires a separate estimate because its bilinear term has signed weights.

For $`\lambda>0`$, the rescaling $`f\mapsto\lambda f`$ multiplies $R,L$ by $`\lambda^2`$ and leaves $w$ unchanged.
The differences of $u,v$ scale by $`\lambda^{-2}`$, and $W,h$ scale by $`\lambda^3`$. Therefore

$$
 c_N[\lambda f]=\lambda^{-1}c_N[f].
$$

When $f(1)>0$, replacing $J$ by $Jf(1)$ and $f$ by $f/f(1)$ leaves $`H_\sigma`$ unchanged.
The numerical value of the coefficient depends on normalization, but its sign is invariant. Similarly, for fixed $N$ we can take $f(n)$ as the unit of amplitude.

## 5. Results and cross-checks

**Uniform all-to-all coupling.** For $f=1$ we have $`w=\mathbf1/n,\ v=0`$ and, up to an additive constant, $`u=e_1/n`$.
The internal term vanishes and the exit term is $`2\sum_{j=2}^n(j-1)/n=n-1`$. Thus for all $`N\ge3`$ we obtain $`c_N[1]=N-2`$.

**Inverse-distance coupling.** The [exact rational calculations](results.csv) give, for $f(j)=1/j$, the values $`c_{13}=1.210647479654\ldots`$ and
$`c_{14}=-4.896004871467\ldots`$. For $N=14$ the exact fraction is

~~~text
-219673476029993885669491262632073866530535977493646549692996962481323527006503
/44867903892453900622755698566429098704839048565653790870162788486543714174681
~~~

This coefficient uses the order of limits in (1). The [original data](../../results/exact_strong_noise_beta1.json) recorded only the sign for $N=14$, so we also computed the numerator and denominator.

**Reproduction.** Run these commands from the repository root. Both require only the Python standard library.

~~~sh
python -B generalN/general_coupling/audit/check.py
python -B generalN/general_coupling/audit/check_necessity.py
~~~

[check.py](check.py) evaluates (2) and (3) by independent routes. The rational results agreed exactly in all 45 cases.
With $`M=qL+D_b,\ D(q)=\det M`$, the determinant has degree $n-1$. Indeed, $L$ has rank $n-1$, and
the coefficient of $q^{n-1}$ is positive. It is the product of the component of $`D_b`$ in the constant direction, $R/n$, and all nonzero eigenvalues of $L$.
We have $`\widehat L^{-1}y=q\operatorname{adj}(M)y/(2D(q))`$. The leading coefficient of the adjugate is a scalar multiple of the projection onto the constant direction.
Internal differences cancel the leading term, and at the exit $U$ multiplies by $q^{-1}$.
Thus $`D(q) UA\widehat L^{-1}y`$ is a polynomial of degree at most $n-1$.
By (2), $`qD(q)^2c_N(2q-1;f)`$ has degree at most $2n-1$.
Using the values at $`q=1,\ldots,2n+1`$, take forward differences to extract the numerator coefficient of degree $2n-1$ and the coefficient of $D$ of degree $n-1$. Divide the former by the square of the latter.
This evaluates the limit without approximating it at a very large finite $q$.
For $`N=3,\ f(2)=1/2`$ the finite-ratio result also agrees with $`F_3`$ in the initial report.
The sample covered uniform all-to-all and inverse-distance couplings for $`N=3,\ldots,14`$, and a non-power-law rational sequence, a step sequence and nearest-neighbor coupling alone for $`N=3,\ldots,9`$. We also checked scaling by $7/3$.
With nearest-neighbor coupling alone, every triangle product vanishes. The general result follows from §§2–4. The finite checks test these examples.
See also the [additional necessity checks and proof](necessity.md).

## 6. Dependence on earlier work

Conversation records helped trace the questions and their history. Logs 8–13 covered the initial flux difference and the three-site problem. Logs 14–17 concerned the formula for finite $r$ and the 13- and 14-site cases. Logs 18–27 examined boundaries at finite dephasing and other gradient conditions. Logs 28–30 developed the triangle decomposition and a conjecture for the critical exponent. Logs 31–32 discussed the all-size proof and attempts to falsify it. Logs 33–35 proposed applications and further questions. The sign theorem relies on the equations, code and calculation records listed below. The audit did not independently reprove unrelated gradient theorems or physical applications.

|Source|What was checked|Extension to general $f$|
|---|---|---|
|[Initial report](../../../ja/generalN/report.md) and [original implementation](../../qtransport.py)|Steady state, reinjection, $x$ and the sign under strong dephasing. We rederived (2) on the off-diagonal subspace.|The argument extends under real symmetry and connectivity. The coefficient is a rational function of finitely many amplitudes and the ratio. In general it need not be rational in $`\beta`$ itself.|
|[Original rational implementation](../../exact_strong_noise.py) and [infinite exit ratio](../../claude_beta_star/cinf.py)|Grounded matrix, squared weights, internal constant mode and factor of two at the exit. Section 3 proves the limit underlying the large finite-ratio approximation.|These steps extend to general couplings.|
|[Earlier continuum limit](../../../ja/generalN/claude_beta_star/report.md)|Cancellation of the intermediate index in each triangle, sums on both sides, numerical zero and coarse graining.|The cancellation carries over. The antiderivative $`[m(m+d')]^{1-\beta}/(1-\beta)`$, endpoint powers, zeta terms and self-similar continuum kernel use a power law. The initial asymptotic expansion was formal.|
|[All-size proof](../../../ja/generalN/beta_positivity/proof.md), §§2–6|Mean-zero inverse, one-cell shift at the entrance, cancellation of reflected cross terms, squared singular difference and restoration of normalization.|Reflection and the minimum principle survive on a finite lattice. The identity $`f(j)/f(n)=(j/n)^{-\beta}`$, identification of the continuum kernel, error exponents and lower bound for the singular difference require new arguments.|
|[Small chains](../../beta_positivity/small/README.md) and [intermediate chains](../../beta_positivity/blocks/README.md)|Nonpositive off-diagonal entries in the adjacent-difference system, positive row sums, monotone upper and lower solutions and weights on triangular regions. Small chains used integers and intermediate chains used outward IEEE 754 bounds.|The adjacent-difference comparison carries over to nonincreasing profiles. Certificates based on bounding all distances with one common exponent may fail for a variable exponent.|
|[Continuum analysis](../../beta_positivity/root/README.md) and [verification log](../../beta_positivity/verification.txt)|Energy bounds from residuals, endpoint values, hypergeometric expansion of the kernel, complex disks and interpolation remainders, root interval and positive leading correction.|The proven interval of root uniqueness here is $[0,0.23]$. A trial basis with resonances at special rational exponents cannot evaluate every point individually. Enclosures over whole interpolation intervals include the resonant points.|
|[All-size proof, §§7–9](../../../ja/generalN/beta_positivity/proof.md) and [review of counterexamples](../../../ja/generalN/claude_beta_positivity_review/report.md)|Separation of the positive correction from its remainder, matching three regions, use of the preceding size in the divergence law and a counterexample to the rounded value.|The power-law argument combines finite-chain and continuum estimates. Its validity does not depend on the absence of numerical counterexamples.|

In particular, with $h=1/n$, equation (13) of the all-size proof bounds the remainder by $`6500h^{1-2\beta}+100h^{1-3\beta}`$.
For $`0.21\le\beta\le0.23`$, divide by the leading correction scale $`h^{1-4\beta}`$. For $`n\ge2^{34}`$ the resulting remainder is less than $1.18$ and the first-cell gain exceeds $1.35$.
For $`0\le\beta\le0.21`$ the same unscaled remainder is less than $0.04$, below the continuum lower bound of $0.27$.
The size thresholds $1024,2^{34}$ divide the proof into cases.
Independent numerical checks support this estimate. The proof of the inequalities relies on the original analysis and checking code.
The audit did not reproduce every earlier coarse-graining experiment or sensitivity test, or formally verify the numerical libraries themselves.
