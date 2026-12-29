# Derivative bounds for the continuum root branch

**English** · [日本語](branch.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use the [main text's notation](README.en.md). Set $`b_0=0.229634852896`$ and consider the rectangle

$$
 |b-b_0|\le4\cdot10^{-5},\qquad 0.666\le u\le2/3
$$

The variation in $`t`$ adds to $`\log F`$ the term $`t\mathbf 1_{\{x>u\}}`$. Subscripts $`t`$ indicate evaluation at $`t=0`$. All derivatives in $`b`$ hold $`u`$ fixed. We prove

$$
 |H_t|<500,\quad |H_{bt}|<65000,\quad |H_{bb}|<1400000,\quad
 |H_u|<180,\quad |H_{bu}|<24000 .
 \tag{1}
$$

## 1. Solution and endpoint

We have $`P=F^2,\ M_4=\int P^2`$. For $`A`$ and $`M_4`$, using $`\int F^j=C^j(1-u+u/(1-jb))`$ gives

$$
 C<1.1,\quad 1.8<A<2,\quad M_4<13,\quad \sqrt{M_4-A^2}<3.2 .
$$

For example, decreasing $`u`$ or increasing $`b`$ increases $`F`$, with $`C^2<1.21`$ and $`M_4<1.21^2(1/3+(2/3)/0.08)<13`$. Set $`\lambda(x)=-\log\min(x,u)`$. Then $`P_b=2\lambda P,\ P_{bb}=4\lambda^2P,\ P_t=2P\mathbf 1_{x>u},\ P_{bt}=2\lambda P_t`$ gives the following bounds.

| Index $`j`$ | $`\lVert P_j\rVert _1`$ | $`\lVert P_j\rVert _2`$ | $`\lvert P_j(1)\rvert`$ | $`\lVert L_j\rVert _{2\to 2}`$ |
|---|---:|---:|---:|---:|
| $`b`$ | 8 | 126 | 1 | 32 |
| $`bb`$ | 52 | 11000 | 1 | 208 |
| $`t`$ | 0.81 | 1.4 | 2.42 | 2.42 |
| $`bt`$ | 1 | 1.2 | 2 | 2 |

All entries are upper bounds. For $`x<u`$ extend integration to $`1`$ and use $`\int_0^1 x^{r-1}(-\log x)^j dx=j!/r^{j+1}`$ with $`r\ge0.54,\ 0.08`$. Add the contribution from $`x>u`$ using $`\lambda\le0.41`$. For instance $`\|P_b\|_2^2\le 8/0.08^3+0.334<126^2`$. For Laplacian norms use either twice the maximum row-sum bound $`4\|P_j\|_1`$ or the supremum of the nonnegative kernel $`\sup P_j`$. The latter follows from $`\int_{x<y}(v(x)-v(y))^2\le\|v\|_2^2`$.

Set $`\|v\|_L^2=\langle v,Lv\rangle`$. On the mean-zero space $`L\ge I`$, and $`0\le L_t\le2L`$. For each row below we have $`\|z_j\|_2\le\|z_j\|_L\le X_j,\ |z_j(1)|\le Y_j`$.

| $`j`$ | $`X_j`$ | $`Y_j`$ |
|---|---:|---:|
| None | 3.2 | 8 |
| $`t`$ | 8 | 26 |
| $`b`$ | 230 | 780 |
| $`bt`$ | 830 | 3100 |
| $`bb`$ | 27000 | 120000 |

Indeed differentiate $`Lz=P-A`$ and solve on the mean-zero space. On the right, $`P_j-A_j`$ has norm at most $`\|P_j\|_2`$. In row order the energy bounds are

$$
\begin{aligned}
 &\sqrt{M_4-A^2},\quad 1.4+2\cdot3.2,\quad126+32\cdot3.2,\\
 &1.2+2\cdot3.2+2.42\cdot230+32\cdot8,\\
 &11000+208\cdot3.2+64\cdot230 .
\end{aligned}
$$

The $`t`$ row uses $`|\langle z_t,L_tz\rangle|\le2\|z_t\|_L\|z\|_L`$. The endpoint equation is $`Az(1)=P(1)-A+\int P(1-x)z(x)dx`$. Without differentiation, $`|P(1)-A|<1`$ gives $`(1+4\cdot3.2)/1.8<8`$. For the other rows use the product rule to obtain

$$
 |z_j(1)|\le\frac{|P_j(1)|+\|P_j\|_1+4 X_j+
  \sum_{0<i\le j}\binom ji(\|P_i\|_2 X_{j-i}+\|P_i\|_1 Y_{j-i})}{1.8}.
$$

Subscripts are multi-indices in $`b,t`$. This gives the tabulated $`Y_j`$ in succession.

## 2. Functional

Set $`\ell=\ell_T+\ell_E`$. The following bounds apply even after taking absolute values inside integrals, both for the original weights $`B,\ell,Q`$ and after replacing each of the three factors $`F`$ by $`F_{b+0.15,u}`$. Use mean-zero arguments $`v`$ with $`X\ge\|v\|_L,\ Y\ge |v(1)|`$.

| Weights | $`B`$ | $`\lvert \ell(v)\rvert`$ | $`\lvert Q(v,w)\rvert`$ |
|---|---:|---:|---:|
| Original | 2 | $`D(X,Y)=2(Y/0.77+4X/0.73)`$ | $`2X_vX_w`$ |
| Exponent raised by 0.15 | 3 | $`D_+(X,Y)=3(Y/0.62+4X/0.48)`$ | $`3X_vX_w`$ |

This directly extends the [triple-product estimate](../../general_coupling/extremal/README.en.md), §3. For exponent $`\beta`$ set $`C_\beta=u^{-\beta}`$. The estimate $`|W|\le C_\beta^3 d^{-\beta}/(1-\beta)`$ still holds when integrating absolute values over the oriented interval, and $`\beta\le b+0.15<2b`$ gives $`d^{-\beta}\le P(d)`$. For $`T`$ use the same constant times $`(1-x)^{-\beta}`$, and for the internal linear row use that constant times $`x^{-\beta}`$. The latter uses $`|y-x|F(|y-x|)\le C_\beta`$. Splitting $`B`$ at $`1/2`$ gives the upper bound $`C_\beta^3 2^{2\beta-1}/(1-\beta)`$. We have $`C_\beta<1.2,\ 1-\beta>0.62,\ \sqrt{1-2\beta}>0.48`$.

Let the sum of the three values of $`\lambda`$ be $`\Lambda`$. For derivatives in $`b`$ of order $`j=1,2`$ use $`\Lambda^j\le j! e^{0.15\Lambda}/0.15^j`$ and multiply the second row by $`j!/0.15^j`$. A derivative in $`t`$ costs a factor of at most three.

Denote the tabulated bounds evaluated at the indicated arguments by $`D_j=D(X_j,Y_j)`$, writing $`D_0`$ for the undifferentiated case and analogously $`D_{+,j}`$. Write the quadratic bounds as $`\mathcal Q_{ij}=2X_iX_j,\ \mathcal Q_{+,ij}=3X_iX_j`$. The product rule gives

$$
\begin{aligned}
 |H_t| &\le 3(2+D_0+\mathcal Q_{00})+D_t+2\mathcal Q_{0,t}<500,\\
 |H_{bt}| &\le \tfrac3{0.15}(3+D_{+,0}+\mathcal Q_{+,00})
  +\tfrac1{0.15}(D_{+,t}+2\mathcal Q_{+,0t})
  +3(D_b+2\mathcal Q_{0,b})\\
 &\qquad+D_{bt}+2(\mathcal Q_{0,bt}+\mathcal Q_{b,t})<65000,\\
 |H_{bb}| &\le \tfrac2{0.15^2}(3+D_{+,0}+\mathcal Q_{+,00})
  +\tfrac2{0.15}(D_{+,b}+2\mathcal Q_{+,0b})
  +D_{bb}+2(\mathcal Q_{0,bb}+\mathcal Q_{b,b})<1400000.
\end{aligned}
$$

Finally $`H_u=-(b/u)H_t`$ gives the other two bounds in (1).

## 3. Existence and uniqueness of the zero

At $`u=2/3`$ the [two earlier calculations](../../ratio_next/verification.txt) give

$$
 H(0.229635,2/3)<-2.0589\cdot10^{-5},\qquad
 H(0.22963486,2/3)>-1.1200\cdot10^{-6}.
$$

The secant slope between these points is below $`-138`$. Thus some $`\xi`$ satisfies $`H_b(\xi,2/3)<-138`$ and $`|\xi-b_0|<1.5\cdot10^{-7}`$. Applying (1) for $`0.666179\le u\le 2/3`$ gives

$$
 H_b(b,u)<-138+24000\cdot0.000488+1400000(1.5\cdot10^{-7}+|b-b_0|)
 \le -126+1400000|b-b_0|<0 .
$$

Now restrict to $`u\in[0.666179,0.666216]`$. The [center certificate](../upper/README.en.md) gives $`|H(b_0,0.6661973)|<10^{-9}`$. Consequently

$$
 |H(b_0,u)|<10^{-9}+180\cdot0.000019<0.003421 .
$$

Moving up or down from $`b_0`$ by $`d=0.00004`$ decreases or increases $`H`$, respectively, by at least $`126d-700000d^2=0.00392`$. Thus there is exactly one zero in the stated interval.

At $`u=2/3`$ the [new positive sign](../upper/README.en.md) and [earlier negative sign](../../ratio_next/upper/extra.en.md) give $`b_0<b(2/3)<0.22963486`$. At this zero the [derivative enclosure](certificate.en.md) and (1) yield

$$
 H_u(b(2/3),2/3)>0.00044-24000(0.22963486-b_0)>0.000269.
$$

Thus the derivative of the critical exponent is positive.
