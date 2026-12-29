# 03. Propagation of the correction through the integral equation

**English** · [日本語](03_operator_correction.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Use the [notation](00_definition_audit.en.md). Throughout, $`b`$ ranges over a fixed compact interval in $`(0,1/4)`$. The estimates $`o,O`$ are uniform on this interval.
Let $`\mathcal K`$ be the integral operator with kernel $`k`$ and set $`X=h\lceil x/h\rceil`$.

## 1. Operators and endpoints

The symmetric operator $`L,L_h`$ has bounded row integrals. Comparison with the complete graph on the mean-zero subspace gives $`L,L_h\ge I`$.
For $`0<u<1`$ replacing $`|x-y|^{-u}`$ by the grid kernel gives absolute row integral error $`O(h^{1-u})`$.
Indeed on a grid cell at distance $`jh`$ the deviation from the grid is bounded in integral by the difference of the integrals of $`[(j-1)h,jh]`$ and $`[jh,(j+1)h]`$.
Summing on each side leaves only the integral on the first cell. The integral on the common cell has the same order.
By $`|v-w|^2\le |v^2-w^2|`$, when $`2u<1`$ the row error in $`L^2`$ is $`O(h^{1/2-u})`$. Hence

$$
 \|m-m_h\|_\infty+\|L-L_h\|_{2\to2}=O(h^a),\qquad
 \sup_x\|k(x,\cdot)-k_h(x,\cdot)\|_2=O(h^{1/2-s}).
$$

In fact the difference is **smaller on each fixed function**.

$$
 h^{-a}(L-L_h)g\longrightarrow0\quad\text{in }L^2 .
$$

For continuous $`g`$ bound two-point differences within distance $`\epsilon`$ of the diagonal by the modulus of continuity $`\omega_g(\epsilon)`$. Outside this strip the kernel error is $`O_\epsilon(h)`$. Take $`h\to0`$ first, then $`\epsilon\to0`$. Uniform boundedness of the operator norms and density extend this to $`L^2`$.
Norm continuity of the right-hand side and operator and uniform boundedness of the inverse make $`b\mapsto z`$ continuous in $`L^2`$. Its image is compact, so the conclusion is uniform for $`g=z(b)`$ as well.

We have $`z_h\to z`$ in $`L^2`$ by $`\|f-f_h\|_2^2\le D_{2s}`$ and the operator bound above.
The function $`\mathcal K z`$ is continuous by $`L^2`$ continuity of translates of rows of $`k`$. Its modulus of continuity is uniform in $`b`$.
Define the following quantities.

$$
 u(x)=z(x)-f(x)/m(x)=\frac{\mathcal Kz(x)-A}{m(x)},\qquad
 u_0=u(0)=\frac{\int fz-A}{A}.
$$

The function $`u`$ is continuous and $`z(x)=x^{-s}/A+u_0+o(1)`$. Here we use $`m(x)-A=O(x^a)`$ and $`a>s`$.
With $`u_h=z_h-f_h/m`$ we also have uniform convergence $`u_h\to u`$.
Indeed, $`m u_h=\mathcal K_h z_h-A_h+(m-m_h)z_h`$.
The last term is $`O(h^{a-s})`$. Adding the mean projection to $`L_h`$ gives a nonnegative inverse with unit row sums, hence $`\|z_h\|_\infty\le h^{-s}`$.
In particular $`z_h\to z`$ holds uniformly on any $`[\epsilon,1]`$.

## 2. A component concentrated at the exit alone

Write $`\delta_j=x^{-j}-X^{-j}`$. The [right-endpoint sum result](01_exact_representation.en.md) gives

$$
 h^{j-1}\delta_j\,dx\rightharpoonup Z_j\,\delta_0^{\rm Dirac}
 \qquad(0<j<1).
$$

Indeed the total mass is $`Z_j+O(h^j)`$ and the density away from the origin is $`O_\epsilon(h^j)`$.
Set $`P=\delta_s/m`$ and decompose as $`z-z_h=P+r_h`$. Then

$$
 Lr_h=\mathcal KP-(A-A_h)-(L-L_h)z_h,\qquad
 \int r_h=-\int P .
$$

$`h^{-a}\mathcal KP\to (Z_s/A)f`$ holds in $`L^2`$.
Apply the measure convergence above to $`y\mapsto k(\cdot,y)`$. This map is continuous with values in $`L^2`$, so local approximation by constants extends the argument.
Meanwhile $`h^{-a}(L-L_h)z_h\to0`$ follows from §1. Solving with zero mean and restoring the mean gives

$$
 \boxed{r_h/h^a\longrightarrow r_*=\frac{Z_s}{A}\,(z-1)\quad\text{in }L^2.}
$$

At the endpoint we also have $`r_h(1)/h^a\to r_*(1)`$. Indeed,

$$
 A(z(1)-z_h(1))=A_h-A+\int k(1,y)(P+r_h)(y)\,dy
 +\int(k(1,y)-k_h(1,y))(z_h(y)-z_h(1))\,dy.
$$

The last integral is $`o(h^a)`$. Away from the endpoint use $`O_\epsilon(h)`$, and near it use uniform convergence and the modulus of continuity.
Dividing the term in $`P`$ by $`h^a`$ gives the limit $`Z_s/A`$. Here we also use $`\delta_s=O(h)`$ near $`y=1`$ and kernel integrability.
Substitution of $`\mathcal K z(1)=Az(1)-1+A`$ and $`P(1)=0`$ proves the claim. In particular $`\int r_*=-Z_s/A`$.

## 3. A one-cell displacement at the entrance

The difference $`\eta=b_h-\mathcal Rf_h`$ is nonnegative for $`p<n`$ and equals $`1-h^{-s}`$ at $`p=n`$.
We have $`\int\eta=0,\ \|\eta\|_1\le2h^a`$ and on any $`[0,1-\epsilon]`$ the bound $`O_\epsilon(h)`$.
Thus $`h^{-a}\eta\,dx`$ has bounded total variation. Its positive and negative parts concentrate at the same endpoint, giving weak convergence to zero.
Put $`\xi_h=\eta/m_h`$. Then
$`h^{-a}\int\xi_h\to0`$ and $`h^{-a}\mathcal K_h\xi_h\to0`$ in $`L^2`$.
Here we use $`m_h\to m`$ and uniform $`L^2`$ convergence of the kernel columns.
Since $`L_h(d_h-\xi_h)=\mathcal K_h\xi_h`$,

$$
 d_h=\xi_h+o_{L^2}(h^a).
$$

It follows that $`\int v_h d_h=o(h^a)`$ for every $`v_h`$ uniformly bounded in $`L^2`$ and converging uniformly near the entrance to a continuous function of $`(x,b)`$. Away from the entrance use $`\xi_h=O_\epsilon(h)`$.
In particular take $`v_h`$ to be the coefficient function of $`\mathcal E_h`$ or
take $`\int W_h(x,y)(z_h(x)-z_h(y))\,dy`$.
In the latter case weight rows converge uniformly in $`L^2`$. On distinct cells the factor in $`W_h`$ excluding $`D^{-b}`$ has uniform error $`O(h^t)`$. Section 1 gives the row error of the distance factor including the diagonal cell. In the former case convergence at the entrance also follows from the estimate of $`\ell_h`$ in [chapter 02](02_asymptotic_expansion.en.md).
Therefore $`Q_h(z_h,d_h)-\mathcal E_h(d_h)=o(h^a)`$. Cancellation requires the signed difference including the final entrance cell.
