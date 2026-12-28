# The weighted norm of the linear term and the error in the symbol approximation

**English** · [日本語](../../ja/generalN/theta_proof/weighted_v.md) · [Project overview](../../README.md)

Set $`m\ge6652,\ L=m-1,\ R_m=\sum_{j\le m}1/j^2,\ R=\pi^2/6,\ \alpha_m=1/(2R_m),\ \alpha=1/(2R)`$, $`F_{ii}=(m-i)/L`$ and $`|M|_*=\|M\|_F/\sqrt m`$. For $`U_b=A,\ U_d=B/R_m`$ from the [tapering construction](../residual_proof/taper.md), write $`V_s=[X,U_s]-\alpha_m C`$. For $v=d+b/2$ and $b+d$ use the corresponding linear combinations. Let $`Y_s`$ be the symbol from [§1 of the joint limit](../residual_proof/joint.md) and $`T_m(Y_s)`$ its Toeplitz matrix.

**Lemma.** The following table gives strict upper bounds for every $`m\ge6652`$. Here $`\mathcal O`$ denotes the off-diagonal part in the eigenbasis of $C$. We treat the nearest-neighbor correction that cancels the site diagonal separately.

| $s$ | $`\lvert\mathcal O V_s\rvert_*`$ | $`\lvert F(V_s-T_m(Y_s))F\rvert_*`$ | $`\lvert F V_s F\rvert_*`$ | $`\lvert V_s\rvert_*`$ |
|---|---:|---:|---:|---:|
| $b$ | .057 | .118 | .642 | 1.338 |
| $d$ | .035 | .074 | .172 | .323 |
| $v$ | .045 | .099 | .314 | .620 |
| $b+d$ | .067 | .145 | .766 | 1.593 |

The [verification script](weighted_v.py) uses Arb in python-flint at 112-bit precision. Run **python -X utf8 -B weighted_v.py** in this directory. [Computation log](weighted_v.txt)

## 1. Off-diagonal part

Use the notation of the [commutator formula (7)](../residual_proof/symbols.md) and the [even-component lemma](../residual_proof/Z_bounds.md). Write $`t=\log m,\ z=e^{-\lambda},\ \Phi(\lambda)=\lambda/(1-e^{-\lambda})`$, taking the continuous value at $0$. For pairs of the same parity, let $`\Delta=\lambda_i-\lambda_j>0`$.

For $`\Delta>5`$, the sum of squares over both orderings divided by $m$ is bounded by $`E_++E_-`$ from [§4 of the leakage lemma](../delta_proof/leak.md). In that finite sum, **far** changes the lower cutoff to $6652$ and the lower bound on $`R_m`$ to $1.6447$. Also, where the angular integration variable is at least $.002$, use [equation (1) of the column-sum lemma](../delta_proof/report.md) to replace $`d_-`$ by $`u^{-1}+3.29u^{-3},\ u=2t+1.15+\log z`$. This follows from $`H_m\ge t+.575`$. Here $`u>6`$ and the new upper bound also decreases with $t$.

For $`\Delta\le5`$ use $`H_i=h_i/x_i`$ for pairs of the same parity. Take $`h_i=p_i`$ for $b$ and $`h_i=q_i p_i/\sqrt{R_m}`$ for $d$. With $`y_i=\lambda_i+\log4`$ we have

$$
 0\le\log(H_j/H_i)\le
 \begin{cases}
 \Delta &(b),\\
 \Delta-\log\Phi(y_i)+\log\Phi(y_j)&(d).
 \end{cases}
$$

Indeed, for $b$ the absolute logarithmic slope is at most $1$. For $d$ the extra factor $`q_i`$ has the same parity, so we can use monotonicity of $`q_\sigma(\lambda)/\Phi(\lambda+\log4)`$ from [§4 of the diagonal lemma](../residual_proof/diagonal.md). Monotonicity of $H$ itself follows from §2.1 of the even-component lemma.

The **near** check partitions $y$ into left-closed, right-open intervals of width $.05$ on $`[0,7)`$ and width $.5$ on $`[7,15)`$, then adds $`[15,\infty)`$. For interval pairs allowing $`\Delta\le5`$, let $`g\le5`$ bound $`\Delta`$ and let $a$ be the upper endpoint for $`y_j`$. Take $`\nu=1`$ for $b$ and $`\nu=1-(\log\Phi(a+g)-\log\Phi(a))/g`$ for $d$. If $`a=\infty`$ take $`\nu=1`$. Concavity of $`\log\Phi`$ gives $`\log(H_j/H_i)\le\nu\Delta`$. Hence

$$
 |(V_s)_{ij}|\le 4h_i h_j(\cosh(\nu g)-1)/g^2
$$

The last replacement of $`\Delta`$ by $g$ uses the nonnegative power-series coefficients of $`\cosh`$.

Let $w$ be the width of the corresponding interval in $`\theta/\pi`$. For each parity, bound $`\sum h_i^2`$ within the interval by multiplying $(w/2+3/(2m))$ by the upper bounds on $(2-z/2)$ and on either $`1.147/\Phi(\lambda)+.0024`$ or $`(\Phi(\lambda)+.277)/1.6447`$. This follows from $`(i-1)/m\le\theta_i/\pi\le i/(m+1)`$ and equations (4) and (5) of the even-component lemma. The last interval satisfies $`x=i/m\le h=2e^{-15/2}`$ and $`\lambda_i\le2\log(1/x)`$, so for each parity we can use $2h$ and $`2h(15-\log4+2+.32)/1.6447`$. The latter integrates the decreasing function $`2(2\log(1/x)+.32)/1.6447`$ over $(0,h)$.

Multiply the squared coefficient for each pair by the two mass bounds, then multiply by $2$ for a single interval or $4$ for distinct intervals to count both parities and both orderings. Divide by $m$ and add the distant-pair contribution to obtain the first column of the table. For $v$ and $b+d$ we use the sum of squares because the two matrices have opposite signs off the diagonal.

## 2. Symbols and their derivatives

Set $`x=2-2\cos\theta,\ \lambda=-\log x`$ and let $`\lambda'`$ be an independent copy of the log-transformed variable. Write $`Q=q(\lambda)=\exp\mathbb E\log\Phi(\lambda-\lambda')`$, $`\beta=q'/q`$ and $`c=1-e^{-\lambda}/2`$. By [equation (1) for the symbols](../residual_proof/symbols.md),

$$
 Y_b=(c+(1+c)\beta)/Q-\alpha\lambda,\qquad
 Y_d=(Qc-(1+c)q')/R-\alpha\lambda.
$$

We also write $`Y_s`$ as a function of $`\lambda`$ when convenient. For all $`\lambda\ge-\log4`$ we have

$$
 0\le q'<1.1,\qquad |q''|<.18,\qquad |Y_s'|\le A_s+B_s e^{-\lambda},
$$


$$
 (A_s)=(.55,.50,.38,.50),\qquad (B_s)=(2.5,.25,1.35,2.70)
$$

Here and below the quadruples are ordered as $b,d,v,b+d$.

The **q_bounds** check divides $`[-45/32,24]`$ into cells of width $1/32$. At each left endpoint it encloses $`q,\beta,\beta'`$ using the [integration lemma](../residual_proof/limit.md) with inner subdivision parameter $32$. Let $`H=(\log\Phi)'`$ and use $`\beta'=\mathbb E H'(\lambda-\lambda')`$ and $`H'(y)=e^y/(e^y-1)^2-1/y^2`$. The bound $`-1/12\le H'\le0`$ follows from §3 of the even-component lemma. With exponential weights on $`[0,1]`$, $H''$ is the third central moment and $H'''$ is the negative fourth central moment plus $3$ times the squared variance. Their absolute values are bounded by $`1/12,\ 1/12+3/144`$, respectively, so the same second-order integration error estimate applies. On the omitted leftmost interval of length $`2^{-40}`$, bound the integration error for $`\log\Phi`$ by $90$ times the length and the other errors by the length itself. Widen the enclosures inside each cell using $`0\le\beta\le1,\ -1/12\le\beta'\le0,\ |\beta''|\le1/12`$ and differentiate the formulas above to check the bounds.

For $`\lambda\ge24`$ use $`\Phi(\lambda)/1.147\le Q\le\Phi(\lambda)\le1.00001\lambda`$ and $`\Pr(\lambda'>u)\le.34e^{-u/2}`$ for $`u\ge1`$. We use $`H(y)\le1/y`$ for $`y>0`$ together with the identity

$$
 \frac1{\lambda-\lambda'}=\frac1\lambda+\frac{\lambda'}{\lambda^2}
       +\frac{(\lambda')^2}{\lambda^2(\lambda-\lambda')}
$$

on $`\lambda'\le.45\lambda`$ to obtain $`q'\le1.00001(1+3.29/(.55\lambda^2)+.34\lambda e^{-.225\lambda})<1.05`$. The lower estimate is $`Q H(\lambda+\log4)>.82`$. Similarly, using $`|H'(y)|\le1/y^2`$ on $`\lambda'\le.35\lambda`$ and $1/12$ elsewhere gives $`Q|\beta'|<.111`$ and $`Q\beta^2<.06`$. Hence $`-.111<q''<.06`$. The absolute value of $`Y_b'+\alpha`$ is at most $`6(1.147/\lambda)^2<.014`$, and $`Y_d'=(Q(1-\beta)e^{-\lambda}/2+cq'-(1+c)q'')/R-\alpha`$ lies between $-.16$ and $.48$. This proves the bounds on the quadruples over the full range.

## 3. Bounds on finite divided differences

For the enlarged interval $`0,\ldots,m+1`$ in [§2 of the diagonal lemma](../residual_proof/diagonal.md), write the endpoint entries of the inverse as $`r=U_{00},\ -s=U_{0,m+1}\le0`$. Then $`q_\sigma=1/(r-\sigma s)`$. The lower bound from the mean logarithm and the [odd-reflection argument](../delta_proof/report.md) give

$$
 q_-\le Q\le1/r\le q_+,\qquad 0\le 1/Q-r\le s,\qquad
 |q_\sigma-Q|\le\frac{2sQ^2}{1-2sQ}\quad(2sQ<1).
 \tag{1}
$$

In particular, the error has a fixed sign for each parity. The same argument applies to $`z>4`$. Indeed, $`W_j=\int_0^\infty e^{-jy}/(z+2\cosh y-2)\,dy`$ holds for $`z>0`$, and the Fourier coefficients of $`1/w=\int_0^1 x^a z^{1-a}\,da`$ keep their signs. With $`\gamma=\sqrt z\, W_0`$, equation (3) of that lemma gives

$$
 s\le\frac1{m\gamma(\gamma-1/(m\sqrt z))}
$$

whenever the denominator is positive. Over the range of eigenvalues $`s\le1.34/m`$.

### Error in the central difference

Both $`q_\sigma`$ and $Q$ satisfy $`|f^{(5)}|\le f'`$ and $`f'(\lambda+h)\le e^{|h|}f'(\lambda)`$. To see this, approximate $`w=\int_0^\infty ((x+b)(z+b))^{-1}\,db`$ by a positive finite sum. Consider the minimum $`q_\sigma`$ with endpoint coefficients fixed at $`(1,\sigma)/\sqrt2`$ and the minimum $1/r$ with only the first coefficient fixed. After approximation, both have the form $`\sum a_j/(z+b_j)`$ with $`a_j\ge0,\ b_j>0`$.

Indeed, the approximating matrix has the form $`L_0^{\mathsf T}(D+zI)^{-1}L_0`$, with $D$ positive diagonal. Put the fixed components alone in a vector $v$. Let $P$ project onto the orthogonal complement of the image under $`L_0`$ of the subspace of free components. We then minimize $`u^{\mathsf T}(D+zI)^{-1}u`$ over $u$ satisfying $`P u=P L_0v`$. By the Schur complement formula the minimum is the quadratic form at $`P L_0 v`$ of the inverse of $P(D+zI)P$ on its range. The spectral decomposition of $PDP$ gives the desired form.

Each summand has nonnegative derivative with respect to $`\lambda`$. The logarithmic derivative of this derivative has absolute value at most $1$. With $`u=z/(z+b_j)`$, the fifth derivative equals the first derivative times $`1-30u(1-u)+120u^2(1-u)^2\in[-1,1]`$. Both estimates persist when passing from the finite sum to the integral and then sending the order of $1/r$ to infinity. The real-axis limit in the second step follows from [§3 of the symbol lemma](../residual_proof/symbols.md). For convergence of the derivatives, on every compact subset of $`|\operatorname{Im}\lambda|<\pi/2`$ the absolute value of the positive-coefficient sum above is bounded by a constant times its value at the real part of the argument. On the real axis monotonicity and pointwise convergence give local boundedness. The normal family theorem and uniqueness of analytic continuation then give local uniform convergence and convergence of all derivatives.

### Pointwise bounds on the divided differences

Fix $`\lambda=\lambda_i`$ and let $`\mathbb E_i`$ denote the average with nonnegative weights $`\omega_{ik}`$ from [§3 of the symbol lemma](../residual_proof/symbols.md). Set $`\Delta=\lambda_i-\lambda_k,\ \sigma=-\sigma_i`$ and write

$$
 B_i=\mathbb E_i\frac{q_\sigma(\lambda_i)-q_\sigma(\lambda_k)}{\Delta},\qquad
 M_2=\mathbb E_i\Delta^2
$$

By §2, the average divided difference of $Q$ differs from $`Q'(\lambda_i)`$ by at most $`.09\sqrt{M_2}`$.

For $`|\Delta|\le1/2`$, bound the derivative of $`q_\sigma-Q`$ at any point between the two arguments. Suppose $`\lambda_i\in[l,h]`$. To ensure $`s\le C_0/m`$ on the interval extending $1/2$ to either side of the differentiation point, choose

$$
 C_0=\begin{cases}
 2&l<0,\\
 1.1&0\le l<6,\\
 .65&l\ge6,\ h<15,\\
 2.35&l\ge6,\ h\ge15 .
 \end{cases}
$$

In the first row $`z\le4e`$ and $`\gamma\ge\operatorname{arcosh}(\sqrt e)/\sqrt{e-1}`$. This follows from the integral for $`W_0`$. For $`z\ge4`$, setting $`v=\operatorname{arcosh}(\sqrt z/2)`$ gives $`\gamma=v/\sinh v`$. For $`z\le4`$ we have $`\gamma\ge1`$. In the second row $`z\le e,\ m\sqrt z\ge6652e^{-3.5}`$. In the third and fourth rows $`\gamma\ge1.5`$, and $`m\sqrt z`$ is at least $`6652e^{-8},1.097e^{-1/4}`$, respectively. The last estimate follows from $`m\sqrt z\ge1.097`$ between the two eigenvalues.

Approximate the first derivative with step $a=1/4$ using the central difference

$$
 \frac{8(f(u+a)-f(u-a))-(f(u+2a)-f(u-2a))}{12a}
$$

The error is at most $`a^4\sup|f^{(5)}|/30`$, as seen by differentiating the five-node interpolation remainder at the center. At the center $u$, the first derivatives have respective upper bounds $2.5,1.1$ by $`0\le q_\sigma'\le2.5`$ (equation (4) of the diagonal lemma), $`Q'\le1.1`$ and the fifth-derivative bound above. Over the span of the nodes the derivative comparison increases the bounds by at most a factor $`e^{1/2}`$. Thus for $`f=q_\sigma-Q`$ the error is at most $`3.6e^{1/2}/(30\cdot4^4)<.0011`$. The signs in (1) allow us to use only a one-sided error bound for each of the two differences. Hence with $`y=\Phi(h+1)`$ the absolute difference between the two divided differences is bounded by

$$
 e_1=.0011+3\,\frac{2C_0y^2}{m-2C_0 y}
$$

For $`|\Delta|>1/2`$ apply (1) directly at the two endpoints. Since $`\Phi'\le1`$, both endpoints satisfy $`Q\le\Phi(h)+|\Delta|`$ and $`Q\le2t+1`$, and we have $`|\Delta|\le2t+2`$. The absolute difference of the divided differences is at most

$$
 e_2=\frac{2.68(2\Phi(h)^2+2\Phi(h)+2t+2)}{m-2.68(2t+1)}
$$

Combining the estimates gives

$$
 |B_i-Q'(\lambda_i)|\le\eta
 =\min\left(2.5,\ .09\sqrt{M_2}+e_1+(e_2-e_1)_+\min(1,4M_2)\right).
 \tag{2}
$$

### Second moment

Taking $`P_i=p_i/x_i`$ from [moment lemma B](../claude_residual_proof/report.md) gives $`M_2=2H_{m-1}/(LP_i)`$ for even parity or $`2/(LP_i)`$ for odd parity. Equation (3) of the even-component lemma gives $`4P_i^2=z r_{m+1}D_{m+1}`$ for even parity or $`z r_{m+1}/D_{m+1}`$ for odd parity. Setting $`q_0=\Phi(h)+.277,\ z_0=e^{-h},\ U=\max(1.15,2t+1.15-h)`$ yields

$$
 M_2\le\frac4{m-1}\sqrt{\frac{q_0}{z_0}}
   \max\left((t+1)\sqrt{1/U+3.29/U^3},\ \sqrt{d_+t}\right).
$$

Here $`d_+=3.5`$ when $`z_0\ge.01`$ and $7$ otherwise. We used the bounds from §1 on $`D_{m+1}`$ and its reciprocal. The expression in (2) is nondecreasing in $`e_1,e_2,M_2`$, so we can substitute $`t=\max(\log6652,l/2),\ m=e^t`$ into each bound.

## 4. Diagonal error in the eigenbasis

Use $`c_i`$ and $`\varepsilon=-\sigma_i U_{0,m+1}/r`$ from the diagonal lemma. Substituting $`b_i=(1-1/m)B_i/\bar q_i,\ 1/\bar q_i=r(1+\varepsilon)`$ into equation (1) there gives the diagonal before subtraction of $`\alpha_m C`$ as

$$
 \begin{aligned}
 a_i&=r(1-\varepsilon^2)c_i+
 r^2(1-\varepsilon)(1-\varepsilon^2)(1+c_i)(1-1/m)B_i,\\
 d_i&=\big(c_i/r-(1+c_i)(1+\varepsilon)(1-1/m)B_i\big)/R_m .
 \end{aligned}
$$

Write $`D_s`$ for the diagonal of $`V_s-Y_s(C)`$ in the eigenbasis. Set $`J=2-e^{-h}/2,\ r_0=1.147/\Phi(l),\ e=1.34 q_0/m,\ R_0=1.6447,\ E=\max(|l|,|h|)/(2R_0^2 m)`$. By (1) and equations (4) and (5) of the even-component lemma, $`|r-1/Q|\le1.34/m,\ |1/r-Q|\le q_0 e,\ |\varepsilon|\le e<.01,\ r\le1/Q\le r_0,\ |c_i-c|\le J/m`$. Hence

$$
\begin{aligned}
 |D_{b,i}|&\le 1.34/m+r_0(e^2+J/m)
  +Jr_0^2\big((1+e)\eta+1.1(1.02e+2/m)\big)
  +2J\cdot1.1r_0\cdot1.34/m+E,\\
 |D_{d,i}|&\le\big(q_0(e+J/m)+J((1+e)\eta+1.1(e+2/m))\big)/R_0
  +(q_0+1.1J)/(R_0^2 m)+E .
\end{aligned}
$$

Indeed, $`|(1-\varepsilon)(1-\varepsilon^2)-1|\le1.02e`$, and the absolute difference between $`(1+c_i)(1-1/m)`$ and $1+c$ is at most $2J/m$.

The **diagonal** check evaluates these bounds on each $`\lambda`$ interval of width $1/32$. Assign term $i$ to $`x\in[(i-1)/m,i/m]`$. Then $`\theta_i/\pi`$ lies within $1/6652$ of $x$ and $`\lambda_i\le-2\log x`$. Partition $x$ with subdivision parameter $256$ from the integration lemma. On each interval take the largest upper bound over all possible $`\lambda`$ cells. After estimating the cell indices, verify containment with Arb. For $v,b+d$ combine the bounds within each cell.

For $`x<2^{-17}`$ we have $`\lambda_i>15`$, so $`|D_{b,i}|<1,\ |D_{d,i}|<4`$ suffices. Indeed, substitute $`r,1/Q<.077`$, $`|1/r-Q|\le1.34(2t+1.277)^2/m<.08`$, $`(2t+1.277)/m<.003`$ and $`0\le B_i\le2.5,\ 0\le Q'\le1.1`$ into the diagonal formulas. For $d$ the two terms involving $`B_i,Q'`$ have the same sign, so bound their difference by the larger absolute value. On the remaining range $`\lambda_i\le34\log2<24`$. The result is

$$
 \|D_s\|_2/\sqrt m < (.019,\ .059,\ .062,\ .066)_s .
$$

## 5. Passing to the Toeplitz matrices

The derivative bounds in §2 give

$$
 |Y_s(\lambda)-Y_s(\lambda_i)|
 \le A_s|\lambda-\lambda_i|+B_s|x-z_i| .
$$

Use the Parseval argument from [§7 of the column-sum proof](../delta_proof/report.md). If $`\widehat v_i`$ denotes the Fourier polynomial of an eigenvector, then $`\sum_i\|(\lambda-\lambda_i)\widehat v_i\|_2^2\le2H_m+2`$. The other polynomial $`(z_i-x)\widehat v_i`$ is the difference polynomial in §2.1 of the even-component lemma. Its endpoint coefficients have absolute value $`p_i`$ and the interior coefficients are $`q_i p_i(U_{j0}+\sigma_i U_{j,m+1})`$. Since $U$ has nonpositive off-diagonal entries and nonnegative row sums, the sum of the absolute values of the interior coefficients is $`2q_i p_i(r-s)\le2p_i`$. Thus its squared norm is at most $`6p_i^2`$, and the sum is at most $6$. Hence

$$
 |Y_s(C)-T_m(Y_s)|_*\le A_s\sqrt{(2t+4)/m}+B_s\sqrt{6/m}.
$$

Let $`G_s`$ be the sum of this bound and the root sum of squares of the bounds in §§1 and 4. Since $`V_s-T_m(Y_s)`$ is reflection-invariant, multiplying the error on both sides by $F$ gives a bound of $`G_s/\sqrt2`$. For the Toeplitz part, §7 of the same column-sum proof gives

$$
 |FT_m(Y_s)F|_*\le
 \sqrt{\frac{(2L+1)(3L^2+3L-1)}{30L^3}}\,\|Y_s\|_2 .
$$

Combining this with the [earlier integral bounds](../residual_proof/joint.md) of $(1.171,.218,.481,1.389)$ gives the table at the beginning.
