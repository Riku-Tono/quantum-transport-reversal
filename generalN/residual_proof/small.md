# A uniform small-gradient bound

**English** · [日本語](../../ja/generalN/residual_proof/small.md) · [Project overview](../../README.md)

## 1  Statement

Use the notation of the main report and assume $`n\ge500`$. The following one-sided bound holds for every $`a>0`$.

$$
\boxed{\quad
-\rho/a\le
\frac{(2.634+1.3\cdot .86)^2+(.906an)^2}{11.2}
+\frac{(3.625+2.5\cdot .70)^2+(1.585an)^2}{44}.
\quad} \tag{1}
$$

In particular, if $`0<an\le 9/4`$ the right-hand side is less than $2.574$. On the other hand,

$$
m_1=\frac{u(3n+1-4H_n/R)}{\|C\|_F^2}>
\frac{2}{1.645^2}\left(3-\frac{4H_{500}}{500\cdot1.642}\right)
\sum_{i\le500}\frac{H_{i-1}}{i^2}>2.60 .
$$

Here $`u=t^{\mathsf T}Ct/R`$, $`R=\sum_{i=1}^n i^{-2}`$ and $`H_j=\sum_{i=1}^j1/i`$. We used $`Ru=4\sum_{i\le n} H_{i-1}/i^2`$ and $`\|C\|_F^2=2nR-2H_n`$. Thus $`\Delta F/a>0.026`$ throughout this range.

## 2  Separating the diagonal and off-diagonal entries

Write $`|M|_*=\|M\|_F/\sqrt n`$. Using the exact solutions $A,B$ from Part I of the previous report, set

$$
V_b=[X,A],\qquad V_d=[X,B/R],\qquad V_v=V_d+V_b/2 .
$$

The representatives of the odd sources are $`M_d=aV_d,\ M_v=aV_v`$. For the even sources apply §7 of the [even-component lemma](Z_bounds.md). The constant terms before the diagonal correction, multiplied by $n$, are

$$
L_e=\frac n{n-1}Z_A-2I,\qquad
L_f=\frac n{R(n+1)}Z_B-2I .
$$

In the eigenbasis of $C$ the diagonals coincide with $`e^*,f^*`$ in the [diagonal lemma](diagonal.md).

We now examine the off-diagonal entries. In this section only, we give entries in the eigenbasis of $C$. In the notation of §2 of the even-component lemma, put $`\delta=\lambda_i-\lambda_j,\ P_i=p_i/x_i,\ L_i=\ell_i/x_i`$. When $`i\ne j`$ and the reflection parities agree,

$$
 (V_b)_{ij}=-2x_i x_j\left(\frac{P_i-P_j}{\delta}\right)^2,\qquad
 (V_d)_{ij}=\frac{2x_i x_j}{R}\left(\frac{L_i-L_j}{\delta}\right)^2. \tag{2}
$$

Both entries vanish for opposite parities.

To derive these identities, for $`h=e_1,t`$ take $U=A,B$ respectively and write $`m=W_*h,\ g=Gh,\ W_*=(n+1)I/2-X`$. Substituting $`U_{ik}=2h_i h_k/(\lambda_i-\lambda_k)`$ and $`(W_*)_{ik}=x_i x_k/(\lambda_i-\lambda_k)^2`$ into $`UW_*-W_*U`$ gives

$$
 [X,U]_{ij}
 =\frac{2(h_i m_j-h_j m_i)}{\delta}
 +\frac{2(x_i h_j-x_j h_i)}{\delta^2}
                 \left(\frac{g_j}{x_j}-\frac{g_i}{x_i}\right).
$$

For instance, with $`s=\lambda_i-\lambda_k,\ t_0=\lambda_j-\lambda_k`$ we have
$`1/(s t_0^2)=1/(\delta t_0^2)+(1/s-1/t_0)/\delta^2`$.
Substituting $`W_*e_1=(n-1)e_1/2,\ Ge_1=\mathbf1-e_1`$ and
$`W_*t=(n+1)t/2-\mathbf1,\ Gt=(C-H_n I)\mathbf1-\eta+t`$
gives (2).

The signs of the entries in (2) agree with the corresponding entries of $`Z_A,Z_B/R`$, respectively. Their absolute values are at most those of the corresponding entries multiplied by

$$
 \frac{\tanh(|\delta|/2)}{|\delta|}\le\min\left(\frac12,\frac1{|\delta|}\right)
$$

Indeed, within each parity class the logarithmic slopes of $P,L$ lie between $0$ and $1$. Hence
$`|P_i-P_j|/(P_i+P_j)\le\tanh(|\delta|/2)`$, and likewise for $L$.

For the sum of squared off-diagonal entries divided by $n$, we round the table in the even-component lemma outward.

| Matrix | $`\lvert\delta\rvert\le3`$ | $`\lvert\delta\rvert>3`$ |
|---|---:|---:|
| $`Z_A`$ | .076 | .752 |
| $`Z_B/R`$ | .183 | .294 |

Thus the off-diagonal contributions for $`V_b,V_d`$ are below $.103,.079$, respectively.
The opposite signs of the off-diagonal entries of $`V_b,V_d`$ and §1 of the diagonal lemma give

$$
\begin{aligned}
 |V_d-.30C|_*^2 &< .405+.079<.70^2,\\
 |V_v-.45C|_*^2 &< .634+.079+.103/4<.86^2,\\
 |V_d|_*^2&<.695+.079,\qquad |V_b|_*^2<2.27+.103 .
\end{aligned} \tag{3}
$$

Furthermore,

$$
\begin{aligned}
 |L_e+3V_d-.90C|_*^2
 &\le4.32+(500/499)^2(.076+.752)+9\cdot.079<5.87,\\
 |L_f-1.5V_v-1.105C|_*^2
 &\le2.24+
 (\sqrt{.183}+.375\sqrt{.076})^2+
 (\sqrt{.294}+.25\sqrt{.752})^2 < 3.11 .
\end{aligned} \tag{4}
$$

In the first estimate $`Z_A`$ and $`V_d`$ have opposite signs. In the second, each off-diagonal entry of $`nZ_B/(R(n+1))-1.5V_d`$ lies between $0$ and the corresponding entry of $`Z_B/R`$. We then add the contribution of $`-.75V_b`$.

## 3  Correction in the site basis and polarization

From here on $`\operatorname{diag}`$ and $`\operatorname{off}`$ again refer to the site basis. Denote the correction matrix of §7 of the even-component lemma by $`Y_s`$ and put

$$
 B_s=L_s+n[C,Y_s],\qquad
 W_s=[X,\{x,U_s\}/(n+\varepsilon_s)+Y_s],
 \quad (U_e,U_f)=(A,B/R),\quad
 (\varepsilon_e,\varepsilon_f)=(-1,1).
$$

Then $`nM_s=B_s+an W_s`$. Denote the matrices on the left of (4) by $`D_s`$. Since $`C,V_b,V_d`$ have zero diagonal in the site basis, the diagonal of $`D_s`$ equals that of $`L_s`$. Equation (13) of §7 of the lemma gives

$$
 \|D_s+n[C,Y_s]\|_F\le\|\operatorname{off}D_s\|_F+
    \frac{\pi}{2\sqrt2}\|\operatorname{diag}D_s\|_2
 \le\sqrt{1+\pi^2/8}\,\|D_s\|_F.
$$

The square of this factor is less than $2.235$. Hence

$$
 |B_f-1.5V_v-1.105C|_*<2.634,\qquad
 |B_e+3V_d-.90C|_*<3.625.
$$

The first inequality uses the unrounded upper bound in (4), which is below $3.104$.

Also, $`|W_s|_*`$ is at most $`|[X,U_s]|_*`$ plus the following quantity.

$$
 \frac{\sqrt2}{n+\varepsilon_s}
 \left(\frac12+\frac{1+\varepsilon_s}{2R}
          +\sqrt{n/8}\,|[X,U_s]|_*\right).
$$

This follows from (12) in §7 of the even-component lemma and $`|x_i+x_j|\le n-1`$. By (3), $`|W_f|_*<.906,\ |W_e|_*<1.585`$.

Let $`\Pi_\perp`$ be the projection onto the space of off-diagonal parts of commuting matrices with the $C$ direction removed. Then $`\Pi_\perp C=0`$. Dropping a nonnegative square in the polarization identity gives

$$
-\frac{\rho}{a}\le
 \frac{|\Pi_\perp(nM_f-2.8V_v)|_*^2}{4\cdot2.8}
 +\frac{|\Pi_\perp(nM_e+5.5V_d)|_*^2}{8\cdot5.5}.
$$

In the first term we may add $`B_f-1.5V_v-1.105C`$ and $`-1.3(V_v-.45C)`$, and in the second we may add $`B_e+3V_d-.90C`$ and $`2.5(V_d-.30C)`$. These sums are even under reflection and $`W_e,W_f`$ are odd. Applying orthogonality before projection yields (1).
