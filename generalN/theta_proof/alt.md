# A rank-one approximation to the column-sum matrix $P$

**English** · [日本語](../../ja/generalN/theta_proof/alt.md) · [Project overview](../../README.md)

Take a width $`m\ge6652`$ and set $L=m-1$. We use the notation of the [column-sum estimate](../delta_proof/report.md) and the [even-component lemma](../residual_proof/Z_bounds.md). Throughout this section $`F=\operatorname{diag}((m-j)/L)`$, $`|T|_*=\|T\|_F/\sqrt m`$ and $`d(T)=\sqrt3\,|TF+FT^{\mathsf T}|_*/2`$. Recall the matrices from the [separation of column sums](../claude_residual_proof/report.md),

$$
 P_{ij}=\operatorname{sgn}(j-i)\delta_j,\qquad \Theta=S-K+P
$$

We approximate $P$, whose signs change across rows, by repeating a single vector specified in the eigenbasis. This preserves the cancellation between $K$ and $P$ when estimating $`\Theta`$.

## 1. The approximating vector and the result

Let $`v_i`$ be the eigenvectors of $C$, with $`p_i=v_i^{\mathsf T}e_1>0`$ and reflection parity $`\sigma_i`$. Even modes have $`\sigma_i=+1`$ and odd modes $`\sigma_i=-1`$. For every $`\lambda_i`$ of either parity, use the odd-parity functions $`P_-,L_-,q_-`$ from [equation (3) of the even-component lemma](../residual_proof/Z_bounds.md). Set $`R=R_m=\sum_{j=1}^m j^{-2}`$ and define

$$
 g_b=2P_-,\qquad g_d=-2q_-L_-/R=-2q_-^2P_-/R,\qquad
 g_v=g_d+g_b/2 .
$$

Suppress the index $s=b,d,v$ and write $`g_i=g_s(\lambda_i)`$. The same lemma gives $`D_{m+1}=z r_{m+1}/\alpha_{m+1}^2`$, so $`P_+=D_{m+1}P_-`$. The formula for the column sums $`\delta`$ and our definition of the approximating vector $`\widetilde\eta`$ are

$$
 v_i^{\mathsf T}\delta=\mathbf1_{\sigma_i=-1}p_i g_i,\qquad
 v_i^{\mathsf T}\widetilde\eta=-\mathbf1_{\sigma_i=+1}p_i g_i .
$$

Set $H=2F-I$ and $`\eta=-H\delta`$. In the site basis, $`\eta_j=(2j-m-1)\delta_j/L`$. Every entry in the following table is a strict upper bound.

| $s$ | $`\|\delta\|_2`$ | $`\|\eta-\widetilde\eta\|_2`$ | $`\|\widetilde\eta\|_2`$ | $`\lvert P-\mathbf1\widetilde\eta^{\mathsf T}\rvert_*`$ | $`d(P-\mathbf1\widetilde\eta^{\mathsf T})`$ |
|---|---:|---:|---:|---:|---:|
| $b$ | .265 | .0067 | .272 | .0075 | .0092 |
| $d$ | .083 | .0056 | .089 | .0057 | .0070 |
| $v$ | .090 | .0089 | .099 | .0090 | .0111 |

The last two columns also hold if we replace $`\widetilde\eta`$ by $`\eta`$.

## 2. Expressing the position variance through divided differences

Here $`H_{ij}`$ denotes an entry in the eigenbasis. The entries $`H_{ij}`$ are nonnegative and vanish between modes of the same parity. We have $Hp=p$. For opposite parities, using $`x_i`$ from [§2 of the even-component lemma](../residual_proof/Z_bounds.md) gives $`H_{ij}=2x_i x_j/(L(\lambda_i-\lambda_j)^2)`$. In the following nonnegative quantity, count only pairs directed from odd to even.

$$
 \mathcal E=\sum_{i\ \mathrm{odd},\,j\ \mathrm{even}}H_{ij}p_i p_j(g_i-g_j)^2 .
$$

Expanding the square and using $Hp=p$ gives

$$
 \begin{aligned}
 \mathcal E&=\|\delta\|_2^2+\|\widetilde\eta\|_2^2
       -2\langle\eta,\widetilde\eta\rangle\\
 &=4\sum_{j=1}^m f_j(1-f_j)\delta_j^2+\|\eta-\widetilde\eta\|_2^2 ,
 \qquad f_j=(m-j)/L.
 \end{aligned}
$$

In the second line we return to the site basis. This bounds both the concentration of the column sums near the ends and the approximation error. Column $j$ of $P$ has sum $`L\eta_j`$ and squared norm $`L\delta_j^2`$, so

$$
 \boxed{\quad |P-\mathbf1\widetilde\eta^{\mathsf T}|_*^2
 =\frac Lm\mathcal E+\frac1m\|\widetilde\eta\|_2^2 .\quad}
$$

Replacing $`\widetilde\eta`$ by $`\eta`$ subtracts $`\|\eta-\widetilde\eta\|_2^2`$ from $`\mathcal E`$. Both error matrices $T$ are reflection-invariant, so $`d(T)\le\sqrt3\,|TF|_*\le\sqrt{3/2}\,|T|_*`$ applies.

## 3. A uniform bound on the divided differences

For each of $b,d$ the sign of $g$ is constant. Write $`a_i=|g_i|`$. By [§2.1 of the even-component lemma](../residual_proof/Z_bounds.md) the logarithmic slopes of $`P_-,L_-`$ with respect to $`\log z`$ lie in $`[0,1]`$, and that of $`q_-`$ lies in $`[-1,0]`$. This follows from $`z=e^{-\lambda}`$, the bound $`0\le W'\le W`$ in [§2 of the diagonal estimate](../residual_proof/diagonal.md) and minimization. Thus for both $b,d$ we have $`|\log a_i-\log a_j|\le|\lambda_i-\lambda_j|`$. Apply $`u^{-2}-(\sinh u)^{-2}\le1/3`$ with $`u=|\log a_i-\log a_j|/2`$ to obtain

$$
 \frac{(g_i-g_j)^2}{(\lambda_i-\lambda_j)^2}
 \le a_i a_j+\frac{(a_i-a_j)^2}{12}.
$$

The hyperbolic inequality is immediate for $`u^2\ge3`$. For $`u^2<3`$, comparing series coefficients gives $`\sinh^2 u\le u^2/(1-u^2/3)`$. At $u=0$ the difference vanishes.

Writing $`\mu_i=x_i p_i`$ gives $`\sum_{\rm even}\mu_i=1`$ and $`\sum_{\rm odd}\mu_i=H_L`$, where the latter is a harmonic number. Take the inner products of the all-ones vector and the vector of harmonic-number differences with $`e_1`$ to get these formulas. The sum $`\sum_{\rm odd}\mu_i a_i`$ equals $`2\sum_{\rm odd}p_i^2=1`$ for $b$ and $`2\sum_{\rm odd}(v_i^{\mathsf T}t)^2/R=1-2H_m/((m+1)R)\le1`$ for $d$. Thus when $`M\ge\max a_i,\ A\ge\sum_{\rm even}\mu_i a_i`$, summing the divided-difference bounds yields

$$
 \mathcal E \le \frac2L\left(\frac56 A+\frac M{12}(1+H_L A)\right).
$$

Below we show that for $(M,A)$ we may take $(.71,.062)$ for $b$ and $(.197,.086)$ for $d$. The bound $`H_L\le\log m+.58`$ follows by monotonicity from $`H_{500}-\log500<.58`$. The upper estimate on the right is largest at $m=6652$. For $v$, use $`\sqrt{\mathcal E_v}\le\sqrt{\mathcal E_d}+\sqrt{\mathcal E_b}/2`$.

## 4. Checking $M,A$

Set $`\Phi(\lambda)=\lambda/(1-e^{-\lambda})`$ with $`\Phi(0)=1`$. By [equations (1) and (3) of the column-sum estimate](../delta_proof/report.md) and [equation (5) of the even-component lemma](../residual_proof/Z_bounds.md),

$$
 r_{m+1}\le 1/q_-\le 1.147/\Phi+.0024,\qquad q_-\le\Phi.
$$

The first inequality follows from the Schur complement and the last from comparison under odd reflection and concavity of $`\log\Phi`$. These hold for either mode parity when evaluated at the corresponding eigenvalue. Since $`2H_m-\lambda_i\ge1.15`$ for all $`\lambda_i\le 2\log m`$, we have

$$
 \frac1{D_{m+1}}\le h(\lambda_i),\quad
 u(x)=\max(1.15,\,2\log6652+1.15-x),\quad
 h(x)=\min(.9,\,1/u(x)+3.29/u(x)^3).
$$

Here $.9$ bounds the integral in (1) of the column-sum estimate by way of $`\int_0^1(1+1.645s^2)e^{-1.15s}\,ds`$. Thus for $`g_b^2=z r_{m+1}/D_{m+1}`$ and $`g_d^2=g_b^2 q_-^4/R^2`$ we can use

$$
 g_b^2\le e^{-\lambda}h(\lambda)(1.147/\Phi+.0024),\qquad
 g_d^2\le e^{-\lambda}h(\lambda)\Phi^3/1.642^2
$$

as upper bounds. Cover $`[-\log4,20]`$ with cells of width $1/256$ and bound each factor from above by monotonicity. Use $`e^{-\lambda}(1+\lambda)^3`$ for the remainder. This gives both values of $M$.

Next, for even modes, the values of $`\mu_i a_i`$ for $b,d$, respectively, are

$$
 \frac{2p_i^2}{D_{m+1}},\qquad
 \frac{2p_i^2 q_-^2}{R D_{m+1}}.
$$

The part of $`h(\lambda_i)`$ up to $h(1)$ contributes at most $h(1)$ for $b$ and $1.002h(1)$ for $d$. The latter follows from $`q_-\le q_+`$ and $`2\sum_{\rm even}(v_i^{\mathsf T}t)^2/R=1+2H_m/((m+1)R)<1.002`$. By $`mp_i^2q_+\le2`$, the remaining contribution is at most $`4\sum_{\rm even}J_s(\lambda_i)/m`$, where $`J_s(x)=0`$ for $`x\le1`$ and for $`x>1`$ we set

$$
 J_b(x)=(h(x)-h(1))(1.147/\Phi(1)+.0024),\qquad
 J_d(x)=(h(x)-h(1))\Phi(x)/1.642 .
$$

Both functions are nondecreasing. Order the eigenvalues from largest to smallest and assign each even mode (odd index) an interval $`[(i-1)/m,(i+1)/m]`$ of length $2/m$. Since $`\lambda_i\le2\log(m/i)`$ and $`z_i\ge4((i-1)/m)^2`$, the intervals for $`\lambda_i>x`$ have total length at most

$$
 T(x)=\min(2e^{-x/2},\,e^{-x/2}/2+2/6652)
$$

Thus, with $`x_j=j/100`$, the remaining contribution is bounded above by

$$
 2\sum_{j=100}^{1999}T(x_j)(J_s(x_{j+1})-J_s(x_j))
 +\mathbf1_{s=d}\frac{8\cdot.9}{1.642}\,e^{-10} .
$$

For the last term, integrate $`2T(x)J'_d(x)`$ over $`x\ge20`$ using $h(x)=.9$ and $`0\le\Phi'(x)\le1`$. The script [alt.py](alt.py) encloses the endpoints in Arb, computes each difference by interval arithmetic and uses its upper endpoint.

## 5. Reproduction

Run the command below in this directory. See the [computation log](alt.txt). For the bounds in §1 we used the coefficients $.828,.253,.281$ from the column-sum estimate and the bound $`\|\widetilde\eta\|_2\le\|\delta\|_2+\sqrt{\mathcal E}`$.

~~~text
python -X utf8 -B alt.py
~~~
