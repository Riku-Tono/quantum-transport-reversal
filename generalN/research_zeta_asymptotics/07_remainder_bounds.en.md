# 07. Explicit remainder bound through the second correction

**English** · [日本語](07_remainder_bounds.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Using the constants in §§3–6 of the [earlier proof](../beta_positivity/proof.md), we obtain on the same range $`0<b\le0.23,\ n\ge2^{34}`$

$$
 \boxed{\displaystyle
 |C_n-K-A_1 h^{1-4b}-A_2 h^{1-3b}|\le25000 h^{1-2b}.}
$$

The bounds below do not attempt to minimize the constants. The uniform $`o(h^{1-2b})`$ after subtracting the third correction follows from [02](02_asymptotic_expansion.en.md). A faster power with an explicit numerical constant remains open.

## 1. Refining the linear form

Equations (4)–(7) of the earlier proof give $`\|z_h\|_2\le4,\ |z_h|\le28`$ (the pointwise estimate for $`x\ge1/2`$) and
$`\|u_h\|_\infty\le34,\ \|r_h\|_2\le40h^a`$.
We also use the endpoint estimate $`|z(1)-z_h(1)|\le340h^a`$ of §6 there.

The discretization error in $`T`$ for $`x\le1/2`$ is at most $`50h^t`$. Indeed, $`D=1-X\ge0.49`$, so the bracket difference $`12h^t`$ and distance factor difference $`2h`$ in §4 of the earlier proof suffice.
For $`x>1/2`$ use the absolute row integral difference $`25h^t`$. Hence
$`|\int(T-T_h)z_h|\le(50\cdot4+25\cdot28)h^t`$.
The weight multiplying the endpoint constant differs by at most $`25\cdot28h^t`$.
Since $`\int TP\le Ah^a/t`$ and $`\|T\|_2\le2`$,

$$
 |\mathcal T(z)-\mathcal T_h(z_h)|\le2500 h^a .
$$

Use the notation $`\ell,\ell_h`$ of 02 §3. The signed power of order $`t`$ has Hölder constant at most 2, and $`|\ell|\le2,\ |\ell-\ell_h|\le(2/t+1/t)h^t\le4h^t`$.
The bound $`|\ell(x)/m(x)-\ell(0)/A|\le6x^a`$ follows from $`|\ell(x)-\ell(0)|\le2x^t/t`$ and $`m/A\in[1,1+x^a]`$.
$`x^a\delta_{3b}\le(3/2)x^{a-b}\delta_{2b}\le(3/2)\delta_s`$.
Also $`\int x^{-b}\mathcal RP\le Ah^a/t`$ follows from $`P\le(x^{-s}-(x+h)^{-s})/A`$ and opposite monotonicity.

In the decomposition of 02 §3, the errors apart from $`D_{3b}/(tA)`$ are bounded as follows. Multiply each constant in the table by $`h^a`$.

|Source|Upper-bound constant|
|---|---:|
|$`\ell-\ell_h`$|$`4\cdot2\cdot12=96`$|
|$`r_h`$|$`3\cdot2\cdot2\cdot40=480`$|
|$`2\ell\delta_b u_h`$|$`4\cdot34/t`$|
|Replacing $`\ell/m`$ by its endpoint value|$`2\cdot6\cdot(3/2)\cdot2=36`$|
|Reflected $`P`$|$`4/t`$|
|$`\ell\delta_b\mathcal Rz_h`$|$`2(28/t+2\cdot4)`$|

The last row uses the bound on the reflected solution for $`x\le1/2`$ and $`\delta_b\le2h`$ elsewhere. The sum is less than $`1500`$.

## 2. Total

In (10) of the earlier proof, the quadratic form contributes the constant $`3000`$, the entrance shift contributes $`400+1600`$ and the difference in $`B`$ contributes 3. Thus

$$
 |H_h-H-w_0D_{2s}/A^2+D_{3b}/(tA)|\le 9100 h^a .
$$

The bound $`|H|\le400`$ follows from $`\|z\|_2\le4`$, the endpoint row estimate $`|z(1)|\le20`$ and (6) there.
From $`0\le D_{2s}\le12.5`$, $`0\le D_{3b}\le1/0.31`$ and $`w_0\le2`$,
$`|H+w_0 D_{2s}/A^2-D_{3b}/(tA)|\le500`$.
$`2/A_h^2\le2`$, $`|2/A_h^2-2/A^2|\le4|A-A_h|\le8h^a`$.
Finally, by [01](01_exact_representation.en.md) the error from replacing each $`D_j`$ by $`Z_j h^{1-j}`$ is at most $`h`$, so
we may use the bound $`2\cdot9100+8\cdot500+2(2+1/0.77)<25000`$.

## 3. Range of application

If the absolute value of the approximation with two corrections exceeds this bound, the sign is determined.
For positivity at criticality the single-cell lower bound in §7 of the earlier proof is more convenient.
There, $`c_N>0.085 n^{5b}`$ for $`n\ge2^{34}`$. For the remaining range $`2\le n\le2^{34}`$, the [integer check](../beta_positivity/small/README.en.md) and the [interval check](../beta_positivity/blocks/README.en.md) verify $`C_n>1/32`$ for every $`b\in[0,0.23]`$, leaving no gap. The large-chain conclusion applies only to $`0\le b\le\beta_*`$.
