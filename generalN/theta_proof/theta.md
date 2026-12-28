# Uniform bounds for the interior constant term and $`\Theta`$

**English** · [日本語](../../ja/generalN/theta_proof/theta.md) · [Project overview](../../README.md)

Write $S,K$ in the [tapering identity (1)](../residual_proof/taper.md) as $`S_m,K_s`$. The coefficient of $`S_m`$ is $`\alpha_m=1/(2R_m)`$. Set $`S_{m,v}=3S_m/2`$, $`S_{m,b}=S_{m,d}=S_m`$ and $`M_s=S_{m,s}-K_s,\ \Theta_s=M_s+P_s`$, where $`P_s`$ is the matrix from the [column-sum approximation](alt.md). Let $`L=m-1,\ F_{ii}=(m-i)/L,\ |T|_*=\|T\|_F/\sqrt m`$ and define

$$
 d(T)=\tfrac{\sqrt3}{2}|TF+FT^{\mathsf T}|_*,\qquad
 D_s=S_s-k_s,\qquad T_s=T_m(D_s)
$$

Here $`S_s,k_s`$ are the [limiting symbols](../residual_proof/symbols.md) with $`R_\infty=\zeta(2)`$. The entries below are upper bounds for every $`m\ge6652`$. In the last column $`\mathcal L(T)=TF+FT^{\mathsf T}`$.

| Source | $`d(\Theta_s)`$ | $`d(M_s)`$ | $`\lvert\mathcal L(M_s-T_s)\rvert_*`$ |
|---|---:|---:|---:|
| $b$ | 1.522 | 1.611 | .738 |
| $d$ | .697 | .714 | .327 |
| $v$ | .631 | .635 | .384 |

We estimate cancellation in $`\Theta`$ separately from the residual that actually contains $M$. Using $`d(\Theta)+d(P)`$ for the latter would introduce an extra cost for the column sums. The script [theta.py](theta.py) checks the bounds common to all widths. [Computation log](theta.txt)

## 1. Reducing the off-diagonal part to a sum in one direction

Unless stated otherwise, use the eigenbasis of $`C_m`$ in this section. Set $`t=\log m`$, order the eigenvalues $`\lambda_i`$ from largest to smallest and let $`z_i=e^{-\lambda_i},\ p_i=v_i^{\mathsf T}e_1>0,\ \sigma_i=(-1)^{i-1}`$. Use $`x_i,P_i,L_i,q_i`$ as in [§2 of the even-component lemma](../residual_proof/Z_bounds.md). Let $`O_s`$ be the off-diagonal part of $`K_s`$ in the eigenbasis. For $b,d$, respectively, set $`h_i=p_i,q_i p_i/\sqrt{R_m}`$, $`H_i=h_i/x_i`$ and $`\epsilon_s=-1,+1`$. For equal parities with $`\Delta=\lambda_i-\lambda_j>0`$, [equation (7) for the symbols](../residual_proof/symbols.md) gives

$$
 O_{s,ij}=\epsilon_s\,2 x_i h_j (H_j-H_i)/\Delta,\qquad
 O_{s,ji}=\epsilon_s\,2 x_j h_i (H_j-H_i)/\Delta .
$$

Entries between opposite parities vanish. Note that $`1\le H_j/H_i\le e^\Delta`$. Take $G=2.75$. Of the two orderings, retain $`J_{s,ij}=\epsilon_s 2 x_i h_j H_j/\Delta`$ only in the forward direction with $`\Delta>G`$ and set the other entries to zero.

* For $`0<\Delta\le G`$ the absolute values of the forward and reverse entries are bounded by $`2h_i h_j(e^G-1)/G,\ 2h_i h_j`$, respectively. For either parity the sum $`\sum h_i^2`$ is $1/2$ or $`1/2\pm H_m/((m+1)R_m)`$. Here $`H_m`$ with subscript $m$ denotes a harmonic number. Thus $`\sum h_i^2 h_j^2<.501`$ over all ordered pairs of the same parity. For nearby pairs the squared norm $`|\cdot|_*^2`$ is at most $`N_s^2=2((e^G-1)^2/G^2+1)\cdot.501/m`$. For $v=d+b/2$ multiply this by $1.25$ because the entries have opposite signs.
* For $`\Delta>G`$ both the forward and reverse differences from $J$ are at most $`2h_i h_j/G`$ in absolute value. The $`|\cdot|_*`$ norm of the difference is at most $`B_s=(2\tau_s/G)\sqrt{.501/m}`$, where $`\tau_b=\tau_d=1,\ \tau_v=1.5`$.
* In the odd block $`J_{s,ij}=-x_i(v_j^{\mathsf T}\delta_s)/\Delta`$, and $`\sum_{\rm odd}x_i^2<3.3m`$ gives $`|J_{s,-}|_*\le\sqrt{3.3}\|\delta_s\|/G=:I_s`$. For $`\delta_s`$ use the table in the [column-sum approximation](alt.md).

## 2. The even block and the rank-one term

For an even mode $j$ set $`z=z_j,\ D=D_{m+1}(z)`$. Here $D$ denotes the reciprocal increment, a convention local to this section. In $`g_s`$ from the [column-sum approximation](alt.md), replace only $`q_-`$ by $`q_+`$ and denote the result by $`g_s^+`$. Since $`P_+=D P_-`$, we have

$$
 J_{s,ij}=-x_i p_j g_s^+ D\,\mathbf1_{\Delta>G}/\Delta,\qquad
 (g_b^+,g_d^+,g_v^+)=2P_-(1,-q_+^2/R_m,1/2-q_+^2/R_m).
$$

Take the quotient to be zero when the indicator vanishes. We bound both $`J_{s,+}`$ and the result of subtracting $`U^+_{s,ij}=-x_i p_j g_s^+`$ from it. Set $`U^+`$ to zero outside the even block. Using $`r=U_{00},s_0=-U_{0,m+1}`$ from [§3 on the linear term](weighted_v.md) gives $`r_{m+1}=r-s_0^2/r=(1+s_0/r)/q_+`$. From $`0\le s_0/r\le1.34(2t+1.277)/m<.005`$ we get $`1+s_0/r<1.005`$. Also, $`q_+/q_-=1+2s_0 q_+\le 1+2.68(2t+1.277)/m`$ implies $`(q_+/q_-)^2-1<.017`$. Writing $`U_s=\mathbf1\widetilde\eta_s^{\mathsf T}`$ thus gives $`|U_s-U_s^+|_*\le .017\cdot.089`$, and for $b$ the difference vanishes. Here $`U_s`$ differs from the original skew-symmetric solution.

By $`4P_-^2=z r_{m+1}/D`$ and $`m p_j^2 q_+\le2-z/2`$,

$$
 m p_j^2(g_s^+)^2 D\le1.005\, z(2-z/2)\,A_s(z)^2,\quad
 A_s=\left|1/q_+,\ q_+/R_m,\ 1/(2q_+)-q_+/R_m\right|_s .
 \tag{1}
$$

The vertical bars on the right denote the absolute value of the corresponding component. Let $`\mathbb E`$ be the probability average over even modes $i$ with weights $`x_i^2/m`$. The mean of $`\lambda_i`$ is $`\mu=2H_m-2`$ and the variance is less than $.72$. The two factors by which we multiply (1) before summing over $j$ with weight $1/m$ are

$$
 I=D\,\mathbb E[\mathbf1_{\Delta>G}/\Delta^2],\qquad
 I'=D^{-1}\mathbb E[(D\mathbf1_{\Delta>G}/\Delta-1)^2].
$$

### Upper and lower bounds for the increment

By [§4 of the leakage lemma](../delta_proof/leak.md) and [equation (1) of the column-sum estimate](../delta_proof/report.md),

$$
 D\le a_*t,\qquad
 a_*=\begin{cases}3.08&z\ge.25,\\3.5&.01\le z<.25,\\7&z<.01,\end{cases}
 \qquad D^{-1}\le u^{-1}+3.29u^{-3},\quad u=2H_m+\log z.
$$

Only the improvement in the first line needs explanation. Set $`b=m+1,\ l=\lceil b/8\rceil`$. For $c(b)$ in [§4 of the even-component lemma](../residual_proof/Z_bounds.md), use the minimum row sum for the first $l$ terms and the upper bound on the nonincreasing increments for the rest. Set $`v=2t+1.15-8\log2`$. For $`l\ge832`$, the same integral comparison as in the previous report gives $`H_{l-1}\ge\log l+.575`$.

$$
 \frac{t c(b)}{bz}\le
 \left(\frac18+\frac1m\right)\frac{t}{t-\log8-1.2}
 +\frac{7t}8(1/v+3.29/v^3)=c_0,\quad
 \frac Dt\le\frac{7}{8t/(2\log(8b)+1.16)-c_0}.
$$

This follows from the variational lower bound on $c(8b)$ and monotonicity of the increments. The right-hand side is nonincreasing in $m$ and falls below $3.073$ at $6652$.

### Cancellation by averaging

Set $`d=\mu+\log z,\ d_0=2t-.85+\log z`$. When $`d\ge d_0>2G`$, using $u=d+2$ gives $`D\ge d`$. With $`R_*=D/d\ge1`$ we have

$$
\begin{aligned}
 I&\le \frac{a_*t}{d_0^2}
       \left[1+.72\left(\frac1{G^2}+\frac2{Gd_0}\right)\right],\\
 I'&\le\frac1D\left[(R_*-1)^2+
   .72\left(\frac{R_*^2}{G^2}+\frac{2(R_*-1)R_*}{dG}\right)\right].
\end{aligned} \tag{2}
$$

The first estimate uses the quadratic from [§5 of the even-component lemma](../residual_proof/Z_bounds.md). For the second, when $`\Delta>G`$, write $`D/\Delta-1=(R_*-1)-R_*(\Delta-d)/\Delta`$ and expand $`(\Delta-d)/\Delta`$ in the cross term as $`(\Delta-d)/d-(\Delta-d)^2/(d\Delta)`$. Reduce $`\Delta`$ in the denominator of the quadratic coefficient to $G$. This quadratic is at least $1$ even for $`\Delta\le G`$, since the linear term is nonnegative there and the quadratic term alone satisfies $`R_*^2(d-G)^2/G^2\ge1`$. This accounts for the discarded pairs and the diagonal. Averaging eliminates the linear term.

For fixed $d$ the second expression increases with $`D\ge d`$. First set $`D=a_*t`$, then raise $`R_*`$ in the numerator to $`\max(a_*/2,a_*t_0/(2t_0-.85+\log z))`$, where $`t_0=\log6652`$. Lower the remaining $d$ to $`2t_0-.85+\log z`$ and $t$ in the denominator to $`t_0`$. The first expression also attains its maximum at $`t=t_0`$.

### A finite sum covering every width

Set $K=2000$ and assign to each even mode $j$ the interval $`[(j-1)/m,(j+1)/m]`$. The distance to the angle $`\theta_j/\pi`$ is at most $2/m$. On each cell $`[k/K,(k+1)/K]`$ the angle lies in $`[(k-1)/K,\min(1,(k+2)/K)]`$. Computing $`k=5,\ldots,K`$ also covers the overhang on the right. Enclose (1) and (2) at both endpoints of the range of $`z=4\sin^2(\theta/2)`$ and multiply by the width $1/(2K)$. In this range $`d_0>2G`$ and $`\lambda_j<10.2`$. With $`\Phi(\lambda)=\lambda/(1-e^{-\lambda})`$, the estimate $`\Phi/1.147\le q_+\le1.005\Phi`$ follows from $`q_-\le q\le \Phi`$ and $`1/q_+\ge1/q-2.68/m`$. For $v$ use the larger absolute endpoint value of $`A_s`$.

Over the initial $5/K$ we have $`\lambda_j>9`$. The bound $`D^{-1}\le.9`$ follows from [§4 of the column-sum approximation](alt.md). The bound $`I\le7\cdot1.1\lambda_j/G^2`$ is immediate for $`t\le1.1\lambda_j`$. Above that range use the first estimate in (2) at $`t=1.1\lambda_j`$. We also have $`I'\le2(I+.9)`$. For $`A_s`$ use $`1,(\lambda_j+.32)/1.6447,1/2+(\lambda_j+.32)/1.6447`$. The products containing $`z=e^{-\lambda_j}`$ decrease on this range, so we bound them all at $`\lambda_j=9`$.

## 3. Combining the off-diagonal estimates

Let $`J_+,J'_+`$ be the square roots of the sums of squares obtained above using $I,I'$. Then $`|O_s|_*\le o_s=\sqrt{J_+^2+I_s^2+N_s^2}+B_s`$. For $b,d$ the entries of $`U_s^+`$ and the nearby part have the same signs. The cross term in the squared difference is therefore nonpositive. Thus we use the following bound for $`|O_s-U_s|_*\le o'_s`$.

$$
 o'_s=
 \begin{cases}
 \sqrt{(J'_+)^2+I_s^2+N_s^2}+B_s+\mathbf1_{s=d}\,.017\cdot.089 & (b,d),\\
 \sqrt{(J'_+)^2+I_s^2}+N_s+B_s+.017\cdot.089 &(v).
 \end{cases}
$$

| $s$ | $`J_+`$ | $`J'_+`$ | $`o_s`$ | $`o'_s`$ |
|---|---:|---:|---:|---:|
| $b$ | .377 | .174 | .427 | .262 |
| $d$ | .139 | .075 | .170 | .122 |
| $v$ | .143 | .074 | .182 | .181 |

## 4. The difference between the diagonal and Toeplitz parts

Set $`k_b=(2-z/2)/q,\ k_d=(2-z/2)q/R_\infty,\ k_v=k_d+k_b/2`$. For $b,d$ the diagonal entries of $`K_s`$ in the eigenbasis are $`(m-1)p_i^2,(m+1)q_i^2p_i^2/R_m`$, respectively. By [equation (4) for the even component](../residual_proof/Z_bounds.md) and [equation (1) for the linear term](weighted_v.md), $`|1/q_i-1/q|\le\epsilon=2.68/m`$ and $`|q_i-q|\le1.009\,\epsilon q^2`$. Since $`q\le1+\max(\lambda,0)`$ and $`\lambda_i\le2\log(m/i)`$, the means of the squares and fourth powers of $q$ are bounded by $`\int_0^1(1-2\log x)^j dx=13,633`$, respectively. The $`|\cdot|_*`$ norms of the differences between the diagonal and $`k_s(C_m)`$ are bounded by

$$
 \gamma_b=2\epsilon+4\cdot2.49/m,\qquad
 \gamma_d=\frac{2\cdot1.009}{1.6447}
 \left(\sqrt{633}\epsilon+\frac{2\sqrt{13}}m+\frac{\sqrt{13}}{1.6447m}\right)
$$

respectively, with $`\gamma_v=\gamma_d+\gamma_b/2`$.

Next subtract a constant from the derivative of $`k_s`$. In the order $b,d,v$, we have

$$
 |k_s'-c_s|\le a_s+b_s z,\qquad
 c=(-.70,.84,.86),\quad a=(.70,.84,.86),\quad b=(1.26,0,.63).
$$

Indeed, $`k_b'=(z/2-(2-z/2)q'/q)/q,\ k_d'=(zq/2+(2-z/2)q')/R_\infty`$. The estimate $`0\le q'\le\min(q,1.1)`$ comes from [§2 on the linear term](weighted_v.md). The **smooth** check uses $`\Phi/1.147\le q\le\Phi`$ on cells of width $1/256$ over $`[-356/256,20]`$. The derivative $`k_b'`$ lies between $(z-2)/q$ and $z/(2q)$. For a lower bound on $`k_v'`$, use $0$ when $`q^2\ge R_\infty/2`$ and $`zq/(2R_\infty)+(z-2)/(2q)`$ otherwise. For $`\lambda>20`$, the same upper bound follows from $`q\ge20/1.147`$ and $`zq\le21e^{-20}`$.

Compression introduces no error for $`c_s\lambda`$. By [§5 on the linear term](weighted_v.md),

$$
 |T_m(k_s)-k_s(C_m)|_*\le k^{\rm err}_s
 =a_s\sqrt{(2t+3.16)/m}+b_s\sqrt{6/m}.
$$

Expand the symbol of $S$ as $`1+\lambda/R_\infty+\sum_{j\ge1}a_j^* \cos(j\theta)`$, where $`a_j^*=(2h_j-j^{-2}-2/j)/R_\infty`$ and $`h_j=\sum_{k\ge j}k^{-2}`$. Then $`0\le a_j^*\le1/(3R_\infty j^3)`$. The trapezoidal rule gives the lower bound. The upper bound follows because consecutive differences of $`1/j+1/(2j^2)+1/(6j^3)`$ are at least $`1/j^2`$. Denote the truncation through $j=4$ by $`S_4`$. As a function of $`\cos\theta=1-z/2`$, $`\cos(j\theta)`$ has Lipschitz constant $`j^2`$. Thus

$$
 |T_m(S)-S_4(C_m)|_*\le
 h_*=\frac1{3R_\infty\sqrt{10\cdot4^5}}+
 \frac{1.23}{\sqrt m}\sum_{j=1}^4 j^2 a_j^* .
$$

The first term comes from summing the squares of the remaining Fourier coefficients. The second uses $`\sqrt6/2<1.23`$.

Collecting these results and setting $`G_s=\tau_s S_4(C_m)-k_s(C_m)`$ gives

$$
 |M_s-T_s+O_s|_*\le e_s=\gamma_s+k^{\rm err}_s+3\tau_s/(1.6447m),
 \qquad |T_s-G_s|_*\le r_s=k^{\rm err}_s+\tau_s h_* .
$$

The last term in the first bound follows from $`S_m=(R_\infty/R_m)T_m(S)`$ and $`\|S\|_2<3`$. The latter also follows from the absolute sum of the coefficients above and $`\|\lambda\|_2=\sqrt{2R_\infty}`$. Using $`\sum_{j\le4}a_j^*<.22`$ and $`\Phi/1.147\le q\le \Phi`$ gives

$$
 \|G_s\|_{\rm op}\le M_s^*=
 \begin{cases}1.22t+1.22&(b,d),\\ .62t+2&(v).\end{cases}
$$

Indeed, for $`\lambda\ge0`$ use $`0\le k_b\le2.294`$ and $`1.5\lambda/(1.147R_\infty)\le k_d\le2(1+\lambda)/R_\infty`$. For $`\lambda<0`$ the bounds $`1/q\le2.49,\ q\le1`$ suffice.

## 5. The weighted cross term

In the eigenbasis, $W=F-I/2$ has nonnegative entries supported only on pairs of opposite parity. We have $`\|W\|_{\rm op}=1/2`$, and on pairs of equal parity $`F^2`$ agrees with $`I/4+W^2`$. Summing squares in the site basis gives the norm of $`[C,W^2]`$ as $`\sqrt{m(m-2)(m+1)/(6L^3)}\le J=\sqrt{m(m+1)/(6L^2)}`$. Take $`B=O_s`$ or $`O_s-U_s`$ and write $`\chi=0,1`$ and $`o=o_s,o'_s`$, respectively. Then

$$
 \frac{|\langle G_s F,BF\rangle_F|}m
 \le M_s^*\left(
 \frac{2\tau_s(e^G-1)}{4Gm}+
 \frac{J o_s}{G\sqrt m}+\frac{\chi g_*}{2m}\right)=:C_s^* .
$$

For nearby pairs we used the entrywise bounds and $`h^{\mathsf T}W^2h\le1/4`$. For distant pairs apply Cauchy–Schwarz to $`W^2_{ij}=[C,W^2]_{ij}/\Delta`$. The rank-one term uses $`|g_i|\le g_*=(.71,.197,.552)_s`$ and $`x_+^{\mathsf T}(I/4+W^2)p_+=1/2`$, where $`x_+,p_+`$ are the restrictions to the even block. The identity follows from $Wp=p/2$ and $`x_+^{\mathsf T}p_+=1`$.

Set $`\mu_2=(2L+1)/(6L)`$. For reflection-invariant $E$ we have $`|EF|_*\le |E|_*/\sqrt2`$. Thus, expanding the right-hand side of $`d(T_s-B)^2\le3|(T_s-B)F|_*^2`$ and using $`|T_s F|_*\le\sqrt{\mu_2}\|D_s\|_2`$ gives

$$
 d(T_s-B)^2
 \le 3\mu_2\|D_s\|_2^2+\tfrac32 o^2+6C_s^*+3r_s o .
$$

Take the square root, add $`\sqrt{3/2}\,e_s`$ and, only for $`\chi=1`$, add the weighted error from the [column-sum approximation](alt.md). The last column is bounded by $`\sqrt2(e_s+o_s)`$. All coefficients admit upper bounds at $m=6652$. In particular, $`M_s^*/\sqrt m`$ is nonincreasing on this range. Combining these bounds with $`\|D_s\|_2<(1.321,.532,.366)_s`$ from the [earlier integral estimates](../residual_proof/joint.md) yields the opening table.
