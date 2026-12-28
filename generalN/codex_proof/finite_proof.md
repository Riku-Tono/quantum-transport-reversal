# Polynomial proofs for fixed chain lengths

**English** · [日本語](../../ja/generalN/codex_proof/finite_proof.md) · [Project overview](../../README.md)

To certify positivity, we prove a degree bound and reconstruct the polynomial itself using integer arithmetic. No inference from comparisons at finitely many gradients is needed.

## 1. Weak dephasing for 25–30 sites

In §3.2 of the original supplement, $A(h)$ is the sum over eigenvectors of $H(h)$ of the squared ratio of entrance to exit components. For the internal matrix $K(h)$, $B(h)$ is the sum of squared ratios of the entrance component to the inner product with $t$. The downhill case uses $h=a$ and the uphill case $h=-a$. In the absence of dark states, for any fixed finite $`r\ge0`$, as $`g\downarrow0`$ we have

$$
 \frac1{\phi_+}-\frac1{\phi_-}
 \longrightarrow
 \frac{A(-a)-A(a)}{k}+\frac{k}{4}\{B(-a)-B(a)\}.
$$

The script `weak_bernstein.py` checks the signs of the two terms separately. Take $`(M,v,b)=(H,e_0,e_n)`$ or $`(K,t,e_n)`$. Multiply $M$, and also $t$ in the $K$ case, by $`D_0=\operatorname{lcm}(1,\ldots,n)`$. This scales $B$ by a positive constant only. For size $m$ set $`O=[v,Mv,\ldots,M^{m-1}v]`$ and $`D=\det O`$. When $`D\ne0`$, define $`q=\operatorname{adj}(O)b`$ and $`Q(x)=\sum_{j=0}^{m-1}q_jx^j`$. Then $Q(M)v=D b$. Diagonalizing in the eigenbasis gives the desired sum of squares as

$$
\frac{P}{D^2},\qquad P=\operatorname{tr}Q(M)^2 .
$$

Compute the trace from the characteristic polynomial and Newton's identities. With $p=n(n-1)/2$, the degree of $D$ is at most $p$. The degree of $P$ is at most $2p+2$ for $H$ and $2p$ for $K$. Indeed, each entry of $`Q(M)=O_M(b)\operatorname{adj} O`$ is the determinant obtained by replacing a row of $O$ with a row of $`O_M(b)`$. For $K$, column $j$ has degree at most $j$. For $H$ the starting vector is the exit $`e_0`$. Every column $j$ other than column 0 therefore requires at least one off-diagonal transition at the outset, giving degree at most $j-1$. Replacing a row can increase the degree by at most 1.

Thus we can interpolate $D,P$ exactly from integer samples $`h\ge0`$. Since the downhill system has no dark states, $D$ never vanishes at these points. Extract the odd-degree coefficients to form the following polynomial in $`z=a^2`$.

$$
 Q_{\mathrm{sign}}(a^2)=\frac{P(-a)D(a)^2-P(a)D(-a)^2}{2a}.
$$

Simply take the coefficients of the odd powers in $`P(-a)D(a)^2`$ in order. If $D(-a)=0$ uphill, use the dark-state argument in §3.1 of the original supplement. The same test works for both matrices because an eigenvector of $H$ with zero exit component corresponds to an eigenvector of $K$ orthogonal to $t$.

| $N$ | Degree for $A$ | Intervals for $A$ | Degree for $B$ | Intervals for $B$ |
|---:|---:|---:|---:|---:|
|25|552|44|551|30|
|26|600|44|599|31|
|27|650|45|649|33|
|28|702|46|701|35|
|29|756|51|755|35|
|30|812|53|811|36|

The degrees in the table refer to $`Q_{\mathrm{sign}}`$. In every row both polynomials were positive for $`z\ge0`$.

## 2. Weak dephasing for 31–33 sites

We use $F(-a)-F(a)$ derived in the sufficient condition combining weak internal and strong exit noise. The following is an independent integer calculation of that criterion.

Set $`K=D_0 K(a)`$ and $`t_L=D_0t`$. Let $`t_R`$ be its reflection and set $`R=t_L^\mathsf Tt_L`$. Take unit vectors $`b_L=e_n,\ b_R=e_1`$. For $`1\le i,j\le n-1`$ define

$$
\begin{aligned}
 G_{ij}&=\operatorname{tr}(K^{i+j})-\sum_s(K^i)_{ss}(K^j)_{ss},\\
 x_{\nu,i}&=n\,t_\nu^\mathsf T K^i t_\nu-R\operatorname{tr}K^i,\\
 y_{\nu,i}&=R(n\,b_\nu^\mathsf T K^i b_\nu-\operatorname{tr}K^i),\qquad \nu=L,R .
\end{aligned}
$$

The matrix $G$ is the Gram matrix of the off-diagonal parts of $`K,\ldots,K^{n-1}`$. It is positive definite because the eigenvalues are simple and only scalar diagonal matrices commute with $K$. Indeed, a polynomial of degree at most $n-1$ that takes the same value at $n$ distinct points is constant. Modulo constants, these powers give a basis in the eigenbasis after removing the constant vector. In this basis $G$ represents the quadratic form of $L$ from the preceding chapter, and $`x_\nu,y_\nu`$ give the coordinates of the corresponding linear functionals multiplied by $nR$. Hence

$$
 D_\nu=\det\begin{pmatrix}G&x_\nu-y_\nu\\ x_\nu^\mathsf T&0\end{pmatrix},
 \qquad D_L-D_R=(nR)^2\det(G)[F(-a)-F(a)] .
$$

Reversing the order and adding a scalar multiple of the identity lets us treat $K(-a)$ in the same eigenbasis as $K(a)$. Modulo constants, the change of basis under $`a\mapsto -a`$ is triangular with unit diagonal, so $`\det G`$ is even.

Each $`G_{ij}`$ has degree at most $i+j-2$, since it requires at least one off-diagonal transition. The entries $`x_{\nu,i},y_{\nu,i}`$ have degree at most $i$. Hence, setting $m=(n-1)(n-2)/2$, the degree of $`D_\nu`$ is at most $2m+2$. Since the difference is odd, $`(D_L-D_R)/(2a)`$ is a polynomial in $`a^2`$ of degree at most $m$. The script `exact_F.py` reconstructs it at $`a=1,\ldots,m+1`$ and cross-checks at $a=m+2$.

| $N$ | Polynomial degree | Intervals certified positive | Maximum subdivision depth |
|---:|---:|---:|---:|
|25 (cross-check)|253|7|6|
|31|406|8|7|
|32|435|8|7|
|33|465|8|7|

## 3. Integer certification over entire intervals

For $`Q(z)=\sum_{i=0}^m q_i z^i`$ set $w=z/(1+z)$. The Bernstein coefficients of $`m!(1-w)^mQ(w/(1-w))`$ are $`q_i i!(m-i)!`$. Positivity of every coefficient proves positivity on $`0\le w\le1`$. For mixed signs bisect at the midpoint and check the coefficients on both child intervals using de Casteljau's algorithm. When dividing by a common positive constant or taking each average, always round downward, including for signed integers. Each average increases monotonically in its arguments, so the coefficients after recursion remain lower bounds on the true coefficients. All the lower bounds became positive over the intervals listed in the tables. Rounding cannot produce a false positive.

## 4. Strong dephasing for 25–33 sites

The script `strong_r.py` uses the triple sum (1) in §1 of the original supplement directly. Let $q=(1+r)/2$, take $`\widehat L`$ to be the grounded Laplacian of that report and set $`M=qD_0^2\widehat L/2`$. This matrix has integer entries for integers $`q\ge1`$ and is positive definite for $`q>0`$. Multiply the two right-hand sides $`e_1,\mathbf1`$ by $`\operatorname{adj}(M)`$ and substitute into the triple sum. The implementation returns $`q\det(M)^2 c_N(r)/D_0`$. This is a polynomial in $q$ of degree at most $2n+1$, with extra samples used to cross-check the degree bound. Substituting $q=(1+r)/2$ and clearing the positive common denominator gives a polynomial of degree $2N-3$ for each $`N=25,\ldots,33`$. Every coefficient, including the constant term, is negative. Thus uphill transport dominates at strong dephasing for every finite $`r\ge0`$.

For 25–30 sites we have also checked weak dephasing at every finite $`r\ge0`$. For 31–33 sites this chapter guarantees reversal at every sufficiently large finite $r$.
