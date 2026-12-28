# Joint limit of increasing size and vanishing gradient

**English** · [日本語](../../ja/generalN/residual_proof/joint.md) · [Project overview](../../README.md)

## Conclusion and quantifiers

For any sequence satisfying $`n\to\infty,\ a\downarrow0`$, with no restriction on $an$,

$$
\boxed{\quad
 \liminf\frac{\Delta F}{a}>1.832,\qquad
 \limsup\frac{|\rho|}{a}<0.833 .
\quad} \tag{1}
$$

Here $`\rho=\Delta F-m_1(n)a`$ is the original residual after extracting only the $K$ direction. The theorem imposes no rate of decay on $a$ and includes $`an\to\infty`$.

We use the [edge flows](taper.md), [matrix limits](symbols.md) and [integral bounds](limit.md). First write the decomposition with two directions removed as

$$
 \frac{\Delta F}{a}= M(n)+\frac1a
 \left(\langle\Pi R_f,\Pi R_v\rangle-\tfrac12\langle\Pi R_e,\Pi R_d\rangle\right)
$$

Since $`\Pi`$ is an orthogonal projection, $`2\Pi-I`$ is an isometry. Hence

$$
 \left|\frac{\Delta F}{a}-M(n)-\frac{C_*}{2}\right|
 \le\frac{\|R_f\|_F\|R_v\|_F+\|R_e\|_F\|R_d\|_F/2}{2a},
 \qquad C_*=\frac{\langle R_f,R_v\rangle-\langle R_e,R_d\rangle/2}{a}. \tag{2}
$$

In the unprojected term $`C_*`$, inner products between constant terms and between linear terms vanish exactly by reflection parity. The same argument applies after removing only the $C$ direction. In (2) replace $M(n)$ by $`m_1(n)`$ and $`\Pi`$ by $`\Pi_\perp`$. For $`R_s`$ we may take $`M_s`$ minus any multiple of $C$. We choose the directions according to the size of $an$.

## 1  Additional integral checks

Write $`R=\zeta(2),\ \alpha=1/(2R)`$ in this appendix. The angular functions $`S,K_b,K_d,V_b,V_d`$ follow [§1 of the integral bounds](limit.md). Define

$$
\begin{gathered}
 D_b=S-K_b,\quad D_d=S-K_d,\quad D_v=D_d+D_b/2,\\
 Y_b=V_b-\alpha\lambda,\quad Y_d=V_d-\alpha\lambda,\quad Y_v=Y_d+Y_b/2,\\
 Q_0=2S-1-\alpha\lambda^2,\qquad E=Q_0-2D_b,\qquad F_0=Q_0-2D_d,\\
 E_1^*=2K_b-2,\qquad F_1^*=2K_d-2-1.778\lambda .
\end{gathered}
$$

Here $`F_0`$ is a function of angle and $`\langle U,V\rangle`$ denotes the circular mean of the product. The mean-zero function $`Q_0`$ is the limiting symbol of $`\alpha Q^{(0)}`$.

| Quantity | Upper bound or enclosure |
|---|---:|
| $`\|D_b\|_2,\|D_d\|_2,\|D_v\|_2`$ | $`1.321,\ .532,\ .366`$ |
| $`\|Y_b\|_2,\|Y_d\|_2,\|Y_v\|_2`$ | $`1.171,\ .218,\ .481`$ |
| $`\|E\|_2,\|F_0\|_2,\|Q_0\|_2`$ | $`3.77,\ 1.88,\ 2.26`$ |
| $`\langle D_d,Y_d\rangle`$ | $(-.076,-.071)$ |
| $`\langle Q_0,Y_v-Y_d/2\rangle`$ | $(.494,.502)$ |
| $`\langle F_0,Y_v\rangle-\langle E,Y_d\rangle/2`$ | $(.38,.43)$ |
| $`\langle Q_0,D_b\rangle,\ \langle Q_0,D_d\rangle`$ | Lower bounds $`-.444,\ .707`$ |
| $`\|E_1^*\|_2,\|F_1^*\|_2,\|V_b\|_2,\|V_d\|_2`$ | $`1.155,\ .555,\ 1.294,\ .594`$ |
| $`\langle F_1^*,Y_v\rangle-\langle E_1^*,Y_d\rangle/2`$ | $(-.039,-.035)$ |

See [limit.py](limit.py) and the [record](limit.txt). We enclose the additional integrals on the same partition with outward rounding throughout each interval, using both endpoints for signed products. On the omitted endpoint interval, with $u$ as in §3 of the integral bounds, we have $`|Q_0|,|E|,|F_0|\le24u^2`$. Indeed, $`E=2K_b-1-\alpha\lambda^2,\ F_0=2K_d-1-\alpha\lambda^2`$. The functions $`E_1^*,F_1^*,V_b,V_d`$ obey the same bound $`24u^2`$. We allow 4 times the error of that section for the additional squares and 8 times for the sums of products.

## 2  Subsequences with $`an\le6.4`$

For odd sources use the exact whole-chain solutions $`A,B/R_n`$ and for even sources use the flows in [§7 of the even-component lemma](Z_bounds.md). Before diagonal correction $`nM_{s,0}`$ has limiting symbol $`2K_s-2`$, associating $s=e,f$ with $b,d$ respectively. This follows from [matrix limit (3)](symbols.md) and $`Z=K_U+K_U^{\mathsf T}`$. The symbol has mean zero, so the site diagonal norm divided by $`\sqrt n`$ tends to zero. By §7 of the lemma, (13) makes the constant correction vanish under the same normalization, and (12) does the same for the linear correction.

Here we remove only the $C$ direction. Set $`R_e=M_e,\ R_f=M_f-1.778C/n`$ and $`R_d=M_d-\alpha_n a C,\ R_v=M_v-1.5\alpha_n a C`$, where $`\alpha_n=1/(2R_n)`$. The orthogonal projection $`\Pi_\perp`$ annihilates all the subtracted terms.

The symbols of $`nR_{e,0},nR_{f,0}`$ are $`E_1^*,F_1^*`$ respectively. The matrices $`R_{e,1},R_{f,1}`$ approach the products of the position-dependent weight at $s=i/n$, namely $2s-1$, with the Toeplitz matrices of $`V_b,V_d`$ respectively. Indeed, the position commutator with $`\{x,U\}/(n\pm1)`$ equals $`\{x,[X,U]\}/(n\pm1)`$. The matrices $`R_v/a,R_d/a`$ approach the Toeplitz matrices of $`Y_v,Y_d`$. These approximations all use the norm divided by $`\sqrt n`$. The constant terms in $`R_v,R_d`$ vanish exactly, allowing arbitrarily small $a$.

The integral of the squared weight is $1/3$. The constant and linear terms have opposite reflection parity, so their cross terms vanish. Also
$`C_*\to\langle F_1^*,Y_v\rangle-\langle E_1^*,Y_d\rangle/2`$. Hence the one-direction version of (2) gives

$$
 \limsup|\rho|/a\le
 \frac{.481\sqrt{.555^2+6.4^2\cdot.594^2/3}
       +.109\sqrt{1.155^2+6.4^2\cdot1.294^2/3}+.039}2
 <.833 . \tag{3}
$$

## 3  Subsequences with $`an>6.4`$

Return to (2) with both directions removed. Setting $`m=\lfloor 3.2/a\rfloor`$ gives $`2m\le n,\ am\to3.2,\ m\to\infty`$. Pass to a subsequence such that $`m/n\to r\in[0,1/2]`$. We give the same upper bound for every $r$.

Take the position weight from [§§5–6 of the matrix limits](symbols.md) to be $p=1-s$ at the left end. The table gives signs and coefficients of the leading terms in the left block. Reflect to obtain the right block, multiplying the constant term by the source parity and the linear term by the opposite parity.

| Source | Edge term in $`mR_{s,0}`$ | Edge term in $`R_{s,1}`$ |
|---|---:|---:|
| $f$ | $`-2pD_d`$ | $`-p^2Y_d`$ |
| $e$ | $`-2pD_b`$ | $`-p^2Y_b`$ |
| $v$ | $`2pD_v`$ | $`p^2Y_v`$ |
| $d$ | $`2pD_d`$ | $`p^2Y_d`$ |

The even constant terms also contain $`T_n(Q_0)/(n-1)`$ on the entire chain. The error from the convergence of the coefficient to $`\alpha`$ vanishes after normalization. For its product with the edge, the top-left block of $`T_n(Q_0)`$ of size $m$ equals $`T_m(Q_0)`$ exactly.

Using $`\int_0^1 p^j ds=1/(j+1)`$ to evaluate the squares, we obtain for odd sources the following limit of $`m\|R_s\|_F^2`$.

$$
 \frac83\|D_s\|_2^2+\frac25(3.2)^2\|Y_s\|_2^2 .
$$

For even sources use the same expression with $e,f$ mapped to $b,d$ respectively and add
$`r(\|Q_0\|_2^2-4\langle Q_0,D_s\rangle)`$. The constant and linear terms are orthogonal by reflection. For the inner product, substituting the table yields

$$
 C_*\longrightarrow
 -2\langle D_d,Y_d\rangle+\frac{2r}{3}\langle Q_0,Y_v-Y_d/2\rangle .
$$

The mixed products of $b,d$ cancel by $v=d+b/2$. Hence the limit of $`C_*/2`$ is at least $.071+.494r/3$ and at most $.076+.502r/3$.

Set $`L(d,y)=8d^2/3+2(3.2)^2y^2/5,\ h_f=2.26^2-4\cdot .707,\ h_e=2.26^2+4\cdot .444`$. Using the table’s upper bounds, take

$$
\begin{aligned}
 A_f(r)^2&=L(.532,.218)+h_fr,\qquad A_v^2=L(.366,.481),\\
 A_e(r)^2&=L(1.321,1.171)+h_er,\qquad A_d^2=L(.532,.218)
\end{aligned}
$$

Then the limits of $`m\|R_s\|_F^2`$ are at most the corresponding $`A_s^2`$. By (2),

$$
 \limsup\left(M(n)-\Delta F/a\right)
 \le B(r)=\frac{A_f(r) A_v+A_e(r) A_d/2}{6.4}-.071-.494r/3 .
$$

The function $B$ is concave and its derivative at the right endpoint is

$$
 B'(1/2)=\frac{h_f A_v/(2A_f(1/2))+h_e A_d/(4A_e(1/2))}{6.4}-.494/3>.046 .
$$

Thus it increases on the whole interval and

$$
 B(r)\le B(1/2)<.387. \tag{4}
$$

The [integral check](limit.py) also verifies the last estimate involving radicals.

## 4  Returning to the original leading coefficient

We have $`m_1(n)\to6\zeta(3)/\zeta(2)^2>2.665`$ and $`m_1(n)-M(n)\to\zeta(3)/\zeta(2)^2\in(.44,.445)`$. In the range of §3, (4) gives

$$
 \limsup(-\rho/a)<.445+.387=.832 .
$$

For the reverse inequality, use the upper bound on $`C_*`$ in (2). The sum of the radicals is largest at $r=1/2$, so

$$
 \limsup\rho/a< .387+.071+.494/6+.076+.502/6-.44=.26 .
$$

Together with (3), this gives $`\limsup|\rho|/a<.833`$ and hence $`\liminf\Delta F/a>2.665-.833=1.832`$ for either subsequence. For sequences alternating between the two ranges, apply the same argument to subsequences realizing the upper or lower limit.

**What remains open.** By (1) there exist $`n_0`$ and $`\epsilon>0`$ such that throughout $`n\ge n_0,\ 0<a<\epsilon`$ we have $`\Delta F/a>1.832`$. Otherwise we could choose a sequence of counterexamples satisfying $`n\ge j,\ 0<a<1/j`$. Fixing $a$ at a small positive value and sending only $n$ to infinity falls outside the hypotheses of (1). This argument also gives no numerical lower bound on $`\epsilon`$.
