# Limit and further sign changes for a fixed regularly varying sequence

**English** · [日本語](regular.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

## Theorem

Fix one positive infinite sequence $`f`$. Assume it is eventually nonincreasing and for some $`0\le\alpha<1/4`$ satisfies

$$
 \lim_{n\to\infty}\frac{f(\lfloor xn\rfloor)}{f(n)}=x^{-\alpha}
 \qquad (x>0)
$$

This is regular variation with index $`-\alpha`$.
Let $`n=N-1`$ and denote the pure power-law [continuum coefficient](../beta_positivity/proof.md) by $`K(\alpha)`$. Then

$$
 \boxed{\displaystyle\lim_{n\to\infty}
             \frac{f(n)c_{n+1}[f]}{n}=K(\alpha).}
$$

Thus for $`0\le\alpha<\beta_*`$ the sign is positive for every sufficiently large $`N`$,
and for $`\beta_*<\alpha<1/4`$ negative for every sufficiently large $`N`$.
These signs use the [certified power-law root enclosure](../beta_positivity/root/README.en.md) and the [sign of the function after removing the pole](../research_zeta_asymptotics/04_critical_sign.en.md).
For $`\alpha=\beta_*`$ the limit vanishes and alone cannot determine the sign for general sequences.
The theorem allows arbitrary positive initial values at finitely many indices, so it cannot prescribe signs at all sizes.

## 1. A uniform bound including the singularity

Choose $`\alpha<b<1/4`$. Set $`h=1/n`$ and
put $`u_{n,j}=f(j)/f(n)`$. There exists a constant $`c,C>0`$ such that

$$
 c\le u_{n,j}\le C(jh)^{-b}\qquad (1\le j\le n).
 \tag{1}
$$

Indeed, choose $`j_0`$ sufficiently large that for $`j\ge j_0`$ the function $`f`$ is nonincreasing and
$`f(j)/f(2j)\le 2^b`$. For $`j_0\le j\le n`$ choose the smallest nonnegative integer $`l`$ satisfying $`2^l j\ge n`$. Then
$`1\le u_{n,j}\le 2^{lb}\le 2^b(n/j)^b`$.
For $`j<j_0\le n`$ multiply by the fixed ratio $`f(j)/f(j_0)`$. Enlarge the constant for the finitely many cases $`n<j_0`$.

Moreover $`j_n/n\to x>0`$ implies $`u_{n,j_n}\to x^{-\alpha}`$.
Indeed, fix $`0<\tau<x`$ and bracket $`j_n`$ by $`\lfloor(x-\tau)n\rfloor,\lfloor(x+\tau)n\rfloor`$. Use eventual monotonicity and regular variation before letting $`\tau\downarrow0`$.
If the original adjacent-ratio condition holds with cap $`b_1<1/4`$, multiplication of ratios under regular variation gives $`0\le\alpha\le b_1`$ directly.

## 2. Convergence of the equations and endpoint values

All integrals below are on the unit interval. Set $`x,y\in(0,1]`$,
and $`p=\lceil nx\rceil,\ q=\lceil ny\rceil,\ X=ph,\ Y=qh`$, and write

$$
 F_h(x)=u_{n,p},\quad F(x)=x^{-\alpha},\quad g_h=F_h^2,\quad g=F^2,\quad
 A_h=\int g_h,\quad A=\int g,
$$

$$
 k_h(x,y)=u_{n,\max(1,|p-q|)}^2,\qquad
 a_h(x,y)=
 \begin{cases}u_{n,|p-q|}&p\ne q,\\0&p=q.\end{cases}
$$

On distinct cells $`k_h`$ and $`a_h`$ satisfy $`k_h=a_h^2`$.
We have pointwise $`F_h\to F`$. Since $`F_h\le Cx^{-b}`$, convergence also holds in $`L^4`$.
In particular $`g_h\to g`$ converges in $`L^2`$ with $`A_h\to A`$.
For $`d=|x-y|>0`$,
$`\max(1,|p-q|)h\ge\max(h,d-h)\ge d/2`$.
Therefore

$$
 k_h(x,y)\to k(x,y)=d^{-2\alpha},\qquad
 a_h(x,y)\to a(x,y)=d^{-\alpha},
$$

$$
 k_h(x,y)\le C^2(2/d)^{2b},\qquad a_h(x,y)\le C(2/d)^b.
$$

The squares of these bounds are integrable both on the unit square and along every fixed row $`x`$ by $`4b<1`$.
The row square integrals are uniformly bounded, giving $`L^2`$ convergence along every row including $`x=1`$.

Set $`L_h v(x)=\int k_h(x,y)(v(x)-v(y))\,dy`$ and define $`L`$ similarly.
The integral operator part converges in operator norm by $`L^2`$ convergence of the kernel.
The multiplier $`m_h(x)=\int k_h(x,y)\,dy`$ is uniformly bounded and converges pointwise. For fixed $`v\in L^2`$ dominated convergence gives $`m_h v\to m v`$ in $`L^2`$.
Thus $`L_h v\to Lv`$. On the mean-zero subspace $`L_h\ge c^2 I`$ and $`L\ge I`$.
Solve $`L_h z_h=g_h-A_h,\ Lz=g-A`$ with mean zero to obtain

$$
 \|z_h-z\|_2\le c^{-2}\big(
     \|(g_h-A_h)-(g-A)\|_2+\|(L-L_h)z\|_2\big)\to0.
$$

By the equation $`z_h`$ is constant on each cell. At the endpoint $`g_h(1)=1`$ and

$$
 z_h(1)=\frac{1-A_h+\int k_h(1,y)z_h(y)\,dy}{m_h(1)}
       \longrightarrow\frac{1-A+\int k(1,y)z(y)\,dy}{m(1)}=z(1).
$$

This uses strong convergence of the endpoint row and $`m_h(1)\ge c^2`$. Point evaluation alone need not follow from $`L^2`$ convergence.

Let $`\mathcal R`$ reflect the interval.
For the [entrance shift](finite_negative.en.md) take $`b_h(p)=u_{n,n-p}^2`$ ($`p<n`$) and $`b_h(n)=1`$, and solve $`L_h d_h=b_h-\mathcal Rg_h`$ with mean zero.
The function $`b_h`$ rearranges $`g_h`$ and
for $`0<x<1`$ we have $`b_h(x)\to(1-x)^{-2\alpha}`$.
When $`p<n`$ we have $`(n-p)h\ge(1-x)/2`$, so $`b_h`$ is bounded by a constant times $`(1-x)^{-2b}`$.
Thus $`b_h-\mathcal Rg_h\to0`$ holds in $`L^2`$ and $`\|d_h\|_2\to0`$.

## 3. Triangle weights and functionals

Following §1 of the [finite-sum comparison](finite_negative.en.md),
set $`V=h\lceil nv\rceil`$ and write

$$
 M_h(x,y)=\int(2V-X-Y)a_h(x,v)a_h(y,v)\,dv,\qquad
 W_h=a_h M_h .
$$

By rowwise $`L^2`$ convergence and $`|V-v|\le h`$, the quantity $`M_h`$ is uniformly bounded and
converges pointwise to $`M(x,y)=\int(2v-x-y)a(x,v)a(y,v)\,dv`$.
Hence $`W_h\to W=aM`$ holds pointwise off the diagonal, dominated by a constant times $`d^{-b}`$.
As in §2 the Laplacians with weights $`W_h`$ are uniformly bounded and converge strongly.
Consequently

$$
 Q_h(z_h,z_h)\to Q(z,z),\qquad Q_h(z_h,d_h)\to0,
$$

Here $`Q_h(v,w)=\int_{x<y}W_h(x,y)(v(x)-v(y))(w(x)-w(y))\,dx\,dy`$.
On the endpoint row as well, $`T_h=-W_h(\cdot,1)\to T=-W(\cdot,1)`$ holds in $`L^2`$.

At each point $`x\ne y`$ the quantity $`E_h(x,y)=|X-Y|a_h(x,y)F_h(x)F_h(y)`$
converges to $`E=dF(d)F(x)F(y)`$.
Since $`|X-Y|a_h(x,y)\le C`$, the majorant $`C^3(xy)^{-b}`$ gives $`E_h\to E`$ in $`L^2`$ on both the square and the endpoint row $`y=1`$.
Thus $`B_h=\int E_h(x,1)dx\to B=\int E(x,1)dx`$ and
$`\mathcal E_h(v)=\int_{x<y}E_h(x,y)(v(x)-v(y))dx\,dy`$ also converges in functional norm.

For grid amplitudes $`u_{n,p}`$ the finite-sum identity, using homogeneity of $`c_N`$ of degree $`-1`$ in the couplings, is

$$
\begin{aligned}
 \frac{A_h^2 f(n)c_{n+1}[f]}{2n}
 &= B_h+\int T_h(z_h-z_h(1))+\mathcal E_h(2z_h-\mathcal Rz_h)\\
 &\quad-Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h).
\end{aligned}
$$

The right side therefore tends to $`B+\int T(z-z(1))+\mathcal E(2z-\mathcal Rz)-Q(z,z)`$.
Since $`F(x)=x^{-\alpha}`$ this equals $`A^2 K(\alpha)/2`$ for the pure power law. This proves the theorem.

## 4. Application to the finite counterexample

Fix $`m=2^{1024}`$ from the [explicit counterexample](finite_negative.en.md) and its sequence $`f`$.
We have $`f(n)=f(m)>0`$ for $`n\ge m`$ and $`\alpha=0,\ K(0)=1`$.
Hence

$$
 c_3[f]>0,\qquad c_{m+1}[f]<0,\qquad
 c_{n+1}[f]\sim n/f(m)>0\quad(n\to\infty).
$$

The initial sign follows from the three-site formula $`c_3=2f(2)(3-f(2)^2)/(1+f(2)^2)^2`$ for $`f(1)=1`$.
The same sequence has sizes giving positive, negative and then positive signs. We make no claim about intervening zeros or other reversals.

Now set $`\tilde f(r)=\max(r^{-1/5},f(m))`$.
This sequence satisfies $`f(1)=\tilde f(1)=1`$ and eventually coincides exactly with $`f`$.
Since $`\log\tilde f`$ is the maximum of two convex functions the sequence is log-convex. The adjacent-ratio exponent cap can be taken as $`1/5`$, so
[positivity at every size](ratio/README.en.md) follows.
Thus even two positive nonincreasing log-convex sequences with identical constant tails and the same adjacent-ratio condition $`b=0.2297`$ can differ in all-sizes positivity.
