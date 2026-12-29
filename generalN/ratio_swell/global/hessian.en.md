# Bounding the second variation using only the first responses in both directions

**English** · [日本語](hessian.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Statement and scope](README.en.md) · [Sensitivity density](density.en.md) · [Computation](verify.py)

## 1. Eliminating the endpoint and introducing the adjoint

Evaluate all quantities on a profile with $`F(1)=1`$. When differentiating under addition of a bounded $`h`$ to the log amplitude, retain its endpoint value $`h(1)`$ in the calculation. Use $`B,T,I,e,W`$ from the [functional and adjoint equation](../../ratio_wave/variation/README.en.md). Set $`P=F^2,\ A=\int P`$. Let $`\mathcal R`$ denote reflection, $`L`$ the Laplacian with distance kernel $`P(|x-y|)`$ and $`U`$ the Laplacian with kernel $`W`$. Set $`Q(v,w)=\langle v,Uw\rangle`$. We have $`\int z=0,\ Lz=P-A`$. To eliminate the endpoint introduce

$$
 g(F,v)=\frac{P(1)+\langle\mathcal RP,v\rangle}{A},\qquad
 Z=z-z(1),\qquad g(F,z)=1+z(1)
$$

In the following formula $`v,\lambda`$ have mean zero.

$$
 \begin{aligned}
 \mathcal L(F,v,\lambda)={}&B+\langle T,v+1-g(F,v)\rangle+
      \langle 2e-\mathcal R e,v\rangle-Q(v,v)\\
 &+\langle\lambda,P-A-Lv\rangle,\qquad
 C=I/A,\qquad f=T+2e-\mathcal R e-C\mathcal RP .
 \end{aligned}
$$

If $`L\lambda=f-2Uz`$, then at $`v=z`$ we have $`\mathcal L=H`$ and both first variations with respect to $`v,\lambda`$ vanish.

Denote the derivative under $`F\mapsto F\exp(th)`$ by a subscript $`h`$. In particular hold the state fixed in $`\mathcal L_h`$ and $`g_h`$. We have $`P\in L^2`$, the distance kernel has uniformly bounded row $`L^1`$ norms and $`L\ge1`$ on the mean-zero space. Exponential perturbations by bounded $`h`$ preserve bounds of the same type, so the inverse is differentiable on the fixed mean-zero space. The absolute integral estimates below also apply to derivatives of the triple-product weights. For superpositions of $`h_r=\mathbf1_{x<r}-1/2`$ the measure $`dr/r`$ on $`r\in[R,a]`$ is finite, and the coefficient integrals converge absolutely. Thus bounded convergence and Fubini's theorem allow integration through all formulas below.

The first state response $`z_h`$ and the quantity $`Y_h`$ appearing on the adjoint right side satisfy

$$
 Lz_h=P_h-A_h-L_hz,\qquad Y_h=f_h-2U_h z-L_h\lambda,\qquad
 L\lambda_h=Y_h-2U z_h .
$$

When differentiating $`DH[h]=\mathcal L_h`$ in another direction $`k`$ use self-adjointness for the term containing $`\lambda_k`$. Specifically, $`\langle\lambda_k,L z_h\rangle=\langle Y_k-2U z_k,z_h\rangle`$, giving

$$
 \boxed{\displaystyle
 D^2 H[h,k]=\mathcal L_{hk}
    +\langle Y_h,z_k\rangle+\langle Y_k,z_h\rangle-2Q(z_h,z_k).}\tag{1}
$$

This avoids adding the sizes of $`z_{hk}`$ and the two directional derivatives $`\lambda_h,\lambda_k`$ directly to the change in sensitivity.

## 2. Table of constants

Let $`F`$ be the profile with both ends fixed as in §2 of the [main text](README.en.md), and $`d`$ an upper bound on $`\delta`$. Use $`X,E`$ as upper bounds on $`\|z\|_2,\|z\|_L`$ respectively, and $`Y,J`$ on $`\|\lambda\|_2,\|\lambda\|_L`$. Here $`\|v\|_L^2=\langle v,Lv\rangle`$. The other numbers are also upper bounds except for the lower endpoint of $`A`$.

|$`d`$|$`A`$|$`I`$|$`C`$|$`p=\lVert P\rVert_2`$|$`V=\lVert P-A\rVert_2`$|$`X`$|$`E`$|$`Y`$|$`J`$|$`\lvert H\rvert`$|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0.01|1.53–1.60|0.86|0.56|3|2.56|1.77|2.14|2.29|3.70|0.3|
|0.001|1.55–1.58|0.85|0.55|2.95|2.5|1.73|2.10|2.05|3.31|0.1|

For the reference profile $`F_*=(u/\min(x,u))^b`$ we use

$$
 e^{-d}\le F/F_*\le e^d,\quad
 \int F_*^j=1+\frac{jbu}{1-jb},\qquad
 I_* \in [1.0989513,1.0989514]u^{3b}
$$

The last expression is the [existing enclosure](../../ratio_crest/sensitivity/constants.en.md) after normalization. Using factors $`e^{\pm2d}`$ on the second moment, $`e^{\pm4d}`$ on the fourth and $`e^{\pm3d}`$ on $`I`$ gives the first five quantities in the table. For $`E^2`$ use $`\|z\|_L^2=\langle P-A,z\rangle\le VX`$.

On the mean-zero space $`\|L\|_{2\to2}<2.6`$. Indeed the reference $`P_*`$ is nonincreasing and convex and can be expressed as the constant 1 plus a positive superposition of $`(t-x)_+`$. The triangular kernel in the distance variable is the autocorrelation of an interval indicator and is therefore positive semidefinite. To handle the singularity at the origin, first truncate the positive integral, then use row convergence in $`L^1`$. Hence $`L_*`$ is bounded by the maximum row sum of the kernel, attained at the center. Since a general $`L`$ is bounded above by $`e^{2d}L_*`$ in quadratic form order,

$$
 \|L\|\le e^{2d}\cdot 2\int_0^{1/2}P_*
 \le e^{2d}u^{2b}\frac{2^{0.46}}{0.54}<2.6.
$$

Thus we may use $`J=\sqrt{2.6}\,Y`$ rounded upward. Assume the bounds on $`X,Y,|H|`$ for now. We verify them by continuity in §4.

## 3. Estimates with absolute weights

Let $`d_0=|x-y|,\ q=1-b`$. For $`T`$ and for $`e`$ with absolute values taken inside its integral, denoted by $`e_{\rm abs}`$, we have

$$
 \|T\|_2<1.45,\qquad \|e_{\rm abs}\|_2<1.05.
$$

The first follows from $`\sqrt{1/0.54-1/1.54}/0.77`$. For the second, take the square root of the sum of squares of the [positive and negative parts of the linear term](../../ratio_peak/slope/README.en.md) and multiply by $`\sqrt2`$ to obtain $`\sqrt2\cdot0.738`$. See [the same constants in the preceding chapter](../../ratio_tide/global/README.en.md).

For $`W`$ first cancel the common range of the two primitives. The remaining absolute integral satisfies

$$
 |W(x,y)|\le
 \frac{F(d_0)}q |1-x-y|^q
 \le\frac{F(d_0)}q(1-d_0)^q\le0.86P(d_0)
$$

The last step uses $`1/F(d_0)\le e^d u^{-b}d_0^b`$ and $`d_0^b(1-d_0)^q\le b^b q^q`$. Thus for arbitrary $`v,w`$, even integrating absolute values, $`Q(v,w)`$ is bounded by $`0.86\|v\|_L\|w\|_L`$. When one argument is the nonincreasing solution $`z`$, §4 of the [mixed-term estimate](../../ratio_peak/slope/README.en.md) gives the stronger bound

$$
 \int_{x<y}|W|\,|\Delta z|\,|\Delta w|
 \le \frac{\|z\|_2}{q\sqrt{1+2q}}\|w\|_L
 \le0.82X\|w\|_L .
$$

Here $`\Delta v=v(x)-v(y)`$. We use the fact that monotonicity and zero mean imply nonnegativity of the integral $`\int z(x)z(y)|1-x-y|^{2q}`$ with weight $`|1-x-y|^{2q}`$.

The quantities $`B,\langle T,Z\rangle,\langle e,2z-\mathcal R z\rangle`$ are all nonnegative. For the last term use the weighted difference $`\Delta(2z-\mathcal R z)\ge0`$ on the triangle $`x<y`$. Hence we may bound the sum of the absolute integrals of the triple products with the state and its endpoint held fixed by

$$
 P_0=|H|+2\cdot0.82XE
$$

Of the two contributions corresponding to $`Q`$, one recovers the sum of the nonnegative terms from $`H`$ and the other bounds the absolute integral for $`Q`$.

## 4. Checking derivatives and verifying the table

Take $`\|h\|_\infty,\|k\|_\infty\le1/2`$ with the same bound at the endpoint. For $`P`$ and the distance kernel the first derivative multiplier is 1, and for the three-factor products it is 1.5. The corresponding second derivative multipliers are 1 and 2.25. We have $`|C_h|\le2.5C`$. Also, $`Z\ge0`$ and $`\int(\mathcal RP)Z=A-1`$, so with the state fixed the absolute value of $`g_h`$ is at most

$$
 \frac{1+\int(\mathcal RP)(Z+1)}A=2
$$

At second order add $`|A_h g_k+A_k g_h|/A`$ to the same bound of 2 to obtain $`|g_{hk}|\le6`$.

Write $`\|\cdot\|_{L,*}`$ for the dual norm on the mean-zero energy space. For the terms in (1),

$$
 \begin{aligned}
 |\mathcal L_h|&\le1.5P_0+2I+pY+EJ,\\
 M=2.25P_0+12I+pY+EJ&\ge|\mathcal L_{hk}|,\\
 W_0=1.5(1.45+3\cdot1.05)+3.5Cp+3\cdot0.82X+J
    &\ge\|Y_h\|_{L,*},\\
 X_h=p+E&\ge\|z_h\|_L,\qquad
 W_0+2\cdot0.86X_h\ge\|\lambda_h\|_L .
 \end{aligned}
$$

Here $`12I`$ bounds $`|I_hg_k|+|I_kg_h|+I|g_{hk}|`$. The expression $`pY+EJ`$ accounts for two terms with multiplier $`\lambda`$. The contribution $`3.5Cp`$ comes from differentiating $`C\mathcal RP`$, and $`3\cdot0.82X`$ comes from $`2U_h z`$. Hence

$$
 |D^2H[h,k]|
 \le M+W_0(X_h+X_k)+1.72 X_hX_k .\tag{2}
$$

Smaller bounds for $`X_h,X_k`$ can be used when the directions permit.

**Verification by continuity.** Reading the [integer coefficients and cell integrals](../../ratio_crest/sensitivity/mesh.en.md) again for 8,192 cells and adding the [trial errors](../../ratio_crest/sensitivity/constants.en.md) gives the starting bounds

$$
 \|z_*\|_2<1.709,\quad
 \|\lambda_*\|_2<1.956,\quad |z_*(1)|<0.554 .
$$

For the first bound subtract the square of the mean of the trial function from its mean square. Normalization multiplies the adjoint solution by $`u^b`$ and leaves the primal solution unchanged.

Interpolate the local exponent linearly from the reference profile, using total variation with respect to $`dr/r`$ as time. The actual log velocity equals the centered velocity plus a constant of absolute value at most $`1/2`$. The primal solution is homogeneous of degree zero, the adjoint of degree one and $`H`$ of degree three. Thus the three rates of change under the actual velocity are bounded by $`X_h,\ W_0+1.72X_h+Y/2,\ |\mathcal L_h|+1.5|H|`$, respectively. With the first-row constants their bounds are $`5.14,\ 30.82,\ 27`$ and with the second-row constants $`5.05,\ 29.86,\ 24`$. Adding the products of these bounds and $`d`$ to the starting values still leaves them below the tabulated $`X,Y,|H|`$. Hence there can be no first failure of any assumption along the path. This verifies the table and also yields $`|H|\le27\delta`$, or $`|H|\le24\delta`$ for the second row. The bounds in (2) are less than 300 and 285, respectively.

## 5. Bounds specific to long-distance directions

Assume $`\delta\le0.001`$. The direction $`h=h_t=\mathbf1_{x<t}-1/2`$ differs from $`-\mathbf1_{x>t}`$ by a constant, so their actions on the primal solution coincide. For $`t>1/2`$,

$$
 \|z_h\|_L\le P(t)\{1+2.9(1-t)X\}.
$$

Indeed, after subtracting the mean of $`P\mathbf1_{x>t}`$, its $`L^2`$ norm is at most half the length of its range. In the Laplacian with distance kernel $`P(d_0)\mathbf1_{d_0>t}`$, replacing the nonnegative kernel by its upper bound $`P(t)\mathbf1_{d_0>t}`$ increases the quadratic form. The operator norm is then at most $`1.45P(t)(1-t)`$ by §1.1 of the [weighted row sum for the triangular kernel at the two ends](../../ratio_crest/upper/README.en.md). In both estimates include a factor 2 from the derivative of $`P`$ with respect to log amplitude.

|Lower bound on $`t`$|0.52|0.54|0.81|0.99|
|---|---:|---:|---:|---:|
|Available upper bound on $`X_h`$|3.86|3.70|1.98|1.08|

We used $`P(t)\le e^{0.002}\max(1,(u/t)^{2b})`$. Substituting $`(5.05,3.86),(3.70,1.98),(3.70,1.08)`$ in (2) gives 251, 165 and 142, respectively, in the table in the main text.
