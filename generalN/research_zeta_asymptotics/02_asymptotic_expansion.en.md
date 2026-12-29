# 02. Three zeta corrections to the coefficient

**English** · [日本語](02_asymptotic_expansion.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

## Theorem

Following the [notation](00_definition_audit.en.md), set $`b=\beta,\ n=N-1,\ h=1/n`$.
Uniformly on each compact subinterval of $`0<b<1/4`$,

$$
\boxed{
 C_n(b)=K(b)+A_1(b)h^{1-4b}+A_2(b)h^{1-3b}
             +A_3(b)h^{1-2b}+o(h^{1-2b}).
}
$$

$`Z_j=-\zeta(j)`$, $`w_0=B/t`$, $`M_0=\int W(0,y)z(y)\,dy`$,
Setting $`u_0=(\int x^{-s}z(x)\,dx-A)/A`$ gives

$$
\begin{aligned}
 A_1&=\frac{2w_0}{A^4}Z_{4b}>0,\qquad
 A_2=-\frac{2}{tA^3}Z_{3b}<0,\\
 A_3&=\frac{2Z_{2b}}{A^3}\left[B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)
                  +2(w_0u_0-M_0)\right].
\end{aligned}
$$

The first two coefficients agree with the [earlier three-term prediction](../claude_beta_star/report.en.md). Simply replacing the grid solution by the continuum solution misses the third. The interior quadratic form cancels below when we convert $`H_h`$ back to $`C_n`$.
The coefficient $`A_3`$ may vanish in the range. See also the [checks](08_numerical_verification.en.md).

## 1. Preliminaries

We first use the [operator estimates in chapter 03](03_operator_correction.en.md).
$`\delta_j=x^{-j}-X^{-j}`$, $`D_j=\int\delta_j`$, $`z-z_h=P+r_h`$, $`P=\delta_s/m`$.
We have $`z_h=f_h/m+u_h,\ u_h\to u`$ uniformly for the regular part, and $`r_h/h^a\to r_*=(Z_s/A)(z-1)`$ in $`L^2`$ and at the endpoint.
The absolute row integral of the weight difference is $`\sup_x\int|W-W_h|=O(h^t)`$.
Indeed, use chapter 03 §1 for the row comparison of the distance factor. Split the remaining factors into right-endpoint sums for the increasing term $`2v^{1-b}(v+D)^{-b}`$ and the decreasing term $`D[v(v+D)]^{-b}`$ and shift the integration endpoints by $`h`$. This is the estimate of [§4 of the earlier proof](../beta_positivity/proof.md).
Thus replacing $`Q_h(z_h,z_h)`$ by $`Q(z_h,z_h)`$ still gives $`o(h^a)`$.
Also

$$
 \int x^\gamma\delta_j(x)\,dx
 = O\!\left(h^{\min(1,1-j+\gamma)}(1+|\log h|)\right)
$$

holds on compact ranges of $`0<j<1,\ \gamma>0`$. Integrate the first cell and use $`\delta_j\le j h x^{-1-j}`$ on the rest.
For $`j=2s,3b`$ and $`\gamma=a`$ these bounds are all $`o(h^a)`$.

## 2. Quadratic form

Set $`w(x)=\int W(x,y)dy`$ and let $`\mathcal W`$ be the integral operator with kernel $`W`$.
Then $`w(0)=w_0`$ and $`w(x)-w_0=O(x^t)`$. Integrate the difference between $`|x-y|^{-b}`$ and $`y^{-b}`$ over $`y<x`$ and $`y>x`$.
The part of $`Q(z,z)-Q(z_h,z_h)`$ containing $`r_h`$ is
$`Q(r_h,z+z_h+P)=2h^a Q(r_*,z)+o(h^a)`$.
The remainder is

$$
 Q(P,2z_h+P)=\int \frac{w}{m^2}\delta_{2s}
      +2\int wP u_h-\int P\,\mathcal W(2z_h+P).
$$

The first term is $`w_0 D_{2s}/A^2+o(h^a)`$. For the last two use endpoint concentration of $`P/h^a`$.
The convergence $`\mathcal W(2z_h+P)\to2\mathcal W z`$ is uniform by the $`L^2`$ row bounds, and the limit is continuous.
Therefore

$$
 Q(z,z)-Q_h(z_h,z_h)=\frac{w_0}{A^2}D_{2s}
 +\frac{2Z_s}{A}h^a\left[Q(z,z)+w_0u_0-M_0\right]+o(h^a).
$$

## 3. Exit term

For $`e(x)=x^{-b}\ell(x)`$ and $`\ell(x)=\int\operatorname{sgn}(y-x)|y-x|^t y^{-b}dy`$ we have $`\mathcal E(z)=\int e z`$.
For $`e_h=X^{-b}\ell_h`$ use the same formula with grid endpoints.
Hölder continuity of order $`t`$ for the signed power and the right-endpoint estimate give
$`\|\ell-\ell_h\|_\infty=O(h^t)`$, $`\ell(x)-\ell(0)=O(x^t)`$.
$`\ell(0)=1/(2t)`$, $`e(1)=-B`$.
Since $`\|X^{-b}\|_2,\|z_h\|_2`$ is bounded, replacing $`\ell_h`$ by $`\ell`$ costs $`o(h^a)`$. Thus we use

$$
 x^{-b}z-X^{-b}z_h
 =\frac{\delta_{3b}}m+\delta_b u_h+x^{-b}r_h
$$

The integral of the middle term is $`O(h^t)`$.
For the first term use $`\ell/m-\ell(0)/A=O(x^a)`$.
On the reflected side $`\int \ell\,\delta_b\,\mathcal Rz_h=O(h^t)`$.
Indeed $`\mathcal Rz_h`$ is bounded for $`x\le1/2`$ and $`\delta_b=O(h)`$ elsewhere.
Also $`\int e\,\mathcal RP/h^a\to e(1) Z_s/A`$. Near the origin use $`\mathcal RP=O(h)`$.
Writing $`V=2z-\mathcal Rz,\ V_h=2z_h-\mathcal Rz_h`$ and using $`\int e=0`$ gives

$$
 \mathcal E(V)-\mathcal E_h(V_h)
 =\frac{D_{3b}}{tA}+\frac{Z_s}{A}h^a\left[\mathcal E(V)-e(1)\right]+o(h^a).
$$

## 4. Entrance and normalization

We have $`B-B_h=O(h^t)`$ and also $`\int(T-T_h)(z_h-z_h(1))=O(h^t)`$.
Indeed for $`x\le1/2`$ the distance factor is bounded and the uniform weight error is $`O(h^t)`$. For $`x>1/2`$ we can use the absolute row integral error of the weights since $`z_h`$ is bounded.
From $`T(0)=0`$, $`P(1)=0`$ and the formula for $`r_*`$,

$$
 \mathcal T(z)-\mathcal T_h(z_h)
   = (Z_s/A)h^a\mathcal T(z)+o(h^a).
$$

Here again we used $`P=O(h)`$ near $`x=1`$. By chapter 03 §3 the one-cell shift at the entrance contributes $`o(h^a)`$.
Thus

$$
\begin{aligned}
 H_h-H={}&\frac{w_0}{A^2}D_{2s}-\frac{D_{3b}}{tA}\\
 &+\frac{Z_s}A h^a[2Q(z,z)+2w_0u_0-2M_0-\mathcal T(z)-\mathcal E(V)+e(1)]
 +o(h^a).
\end{aligned}
$$

Since $`A_h=A-D_s`$, we obtain $`2/A_h^2=(2/A^2)(1+2D_s/A+O(h^{2a}))`$.
The first-order normalization term adds $`2H`$ to the square brackets above. Using $`e(1)=-B`$ cancels the quadratic form. Now $`D_j=Z_j h^{1-j}+O(h)`$ from [chapter 01](01_exact_representation.en.md) proves the theorem.

Up to this order neither parity-dependent terms nor a $`\log n`$ term occurs. Replacing $`n=N-1`$ by $`N`$ incurs relative error $`O(1/N)`$, smaller than all three orders here. We make no claim of uniformity across $`b=0`$ and $`1/4`$.
