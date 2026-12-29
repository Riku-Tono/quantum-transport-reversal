# 04. Zeros, the pole and the sign at criticality throughout the convergence interval

**English** · [日本語](04_critical_sign.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

## 1. Results and supporting evidence

$`K`$ is real analytic for $`0\le b<1/4`$ and has **exactly one zero in this entire interval**. Denote this simple zero by $`\beta_*`$. Then

$$
 0.2298032773285294<\beta_*<0.2298032773285295,\qquad
 -84.4063100<K'(\beta_*)<-84.4063096 .
$$

The [existing certificate, rerun here](../beta_positivity/root/README.en.md) establishes $`K>0.54`$ on $`[0,0.22]`$ and $`K'<-28`$ on $`[0.22,0.23]`$, together with the endpoint signs and slope above. The function $`K`$ is not monotone on the full interval. Indeed, $`K(0)=1`$, $`K(0.1)>1.1`$ and $`K(0.23)<0`$.
Below we prove negativity on the remaining interval $`[0.23,1/4)`$. The simple pole at $`1/4`$ is distinct from the zero.

The [earlier theorem for all sizes](../beta_positivity/proof.md) and [02](02_asymptotic_expansion.en.md) give

$$
 c_N(\infty,\beta_*)>\frac{n^{5\beta_*}}{32},\qquad
 c_N(\infty,\beta_*)\sim A_1(\beta_*) n^{5\beta_*},
 \qquad 2.117515282630<A_1(\beta_*)<2.117515282631 .
$$

Thus no finite-size reversal occurs at the endpoint. For sufficiently large $`N`$ the contribution from $`-\zeta(4\beta_*)>0`$ determines the sign.
The inequality including the finite range relies on the independent all-size proof cited above.

## 2. Holomorphy after removing the pole

Set $`\Theta(b)=(1-4b)K(b)`$. We show that on the complex disk $`|b-0.24|\le0.025`$, $`\Theta`$ is holomorphic and $`|\Theta|<10^{11}`$.
In the complexification below, products are taken without conjugation. $`\sigma=\Re s\in[0.43,0.53]`$.
Work in $`L^p(0,1)`$ with $`p=9/5`$. Write $`\mathcal P`$ for the projection onto the mean.

For real exponent $`\sigma`$, $`L_\sigma+\mathcal P`$ is the sum of $`I`$ and the Laplacian with nonnegative weights $`k_\sigma-1`$. Its inverse preserves positivity and is an $`L^p`$ contraction.
Indeed, put the row integral $`m_\sigma`$ on the diagonal. The $`L^\infty`$ norm of $`m_\sigma^{-1}(\mathcal K_\sigma-\mathcal P)`$ is $`1-1/\sup m_\sigma<1`$, so the Neumann series applies. The inverse preserves constants and integrals and extends to $`L^p`$ by Jensen's inequality and density.
For the change to a complex exponent, absolute row and column integral bounds give

$$
 \|L_s-L_\sigma\|_{p\to p}
 \le 4|\Im s|/(1-\sigma)^2<0.91 .
$$

This follows from $`|e^{iv}-1|\le |v|`$ and $`\int_0^1 x^{-\sigma}|\log x|dx=(1-\sigma)^{-2}`$.
Thus the inverse has norm at most 12, and $`|m_s|\ge1-0.91/2>1/2`$.
The kernel and right-hand side are holomorphic since their derivatives with logarithmic factors are also integrable.
By $`\|f\|_p<6,\ |A|<3`$ we have $`\|z\|_p\le108`$.
On the real axis where $`b<1/4`$ this agrees with the original $`L^2`$ solution.

Use the decomposition $`z=f/m+u`$ of [03](03_operator_correction.en.md). The $`L^p`$ norm of the kernel $`|x|^{-s}`$ restricted to $`[-1,1]`$ is at most 10.
Young's convolution inequality gives $`\|\mathcal K z\|_9\le10\|z\|_p`$ and $`\|u\|_9<2200`$.
At the endpoint $`z(1)`$, the absolute integral of $`k(1,y)f(y)/m(y)`$ is $`2\int_0^1[y(1-y)]^{-0.53}dy<24`$. Hölder's inequality applies to the rest, giving $`|z(1)|<50000`$.

Rewrite only the diagonal part of the quadratic form as follows.

$$
 \int w z^2=
 \frac{w_0}{A^2(1-4b)}
 +\int(w/m^2-w_0/A^2)f^2
 +\int w(2fu/m+u^2).
$$

$`|W|\le3|x-y|^{-0.265}`$, $`\|w\|_\infty\le9`$.
We have $`|w(x)-w_0|\le40 x^{0.735}`$. Indeed, use $`|d^t-v^t|\le |t||d-v|^{\Re t}/\Re t`$. For the distance factor, integrate directly when $`y\le2x`$. When $`y>2x`$, integrate the absolute derivative $`|b|v^{-1-\Re b}`$ over $`[y-x,y]`$.
Since $`|m(x)-A|\le10x^{0.47}`$, the second integrand is bounded by $`10^4 x^{-0.59}`$. The $`L^p,L^9`$ estimates give absolute integrability of the third term as well.
For the off-diagonal term $`\iint W z(x)z(y)`$ use $`W\in L^{9/4}`$ and $`z(x)z(y)\in L^{9/5}`$.
$`\|W\|_{9/4}\le 3[2/(1-0.265\cdot9/4)]^{4/9}<7`$.
Since $`|e(x)|\le x^{-0.265}/0.735`$ and $`|T(x)|\le(1-x)^{-0.265}/0.735`$, both $`L^{9/4}`$ norms are less than 3.
These are integrals of holomorphic functions. The bounds above give the sufficient estimate that after removing the pole, the absolute value of $`H`$ is less than $`10^9`$.
The claim follows from $`K=2H/A^2`$. In particular, $`\Theta(1/4)=-2w_0/A^4<0`$.

## 3. Verifying the sign on the real interval

With $`u=100(b-0.24)`$ the disk above becomes $`|u|\le5/2`$.
The [verification code](src/pole.py) uses 32 distinct rational nodes in $`(-1,1)`$. It makes no accuracy assumption about the cosines used to propose the nodes.
Every node satisfies $`b<1/4`$, so the existing residual certificate gives an enclosure of $`\Theta`$.
Set $`\omega(u)=\prod_j(u-u_j)`$. For the interpolation remainder from the Cauchy integral formula we use the bound

$$
 10^{11}\frac53\,\frac{|\omega(u)|}{\prod_j(5/2-|u_j|)}
$$

To account for errors at the nodes, sum the products of each radius and the absolute value of its Lagrange basis polynomial.
We covered $`[-1,1]`$ by 2048 closed intervals and evaluated both the interpolant and the remainder on each interval using Arb. The [record](results/pole.txt) gives $`\Theta<-0.001`$, hence $`K<0`$ on $`0.23\le b<1/4`$.

~~~sh
python -B generalN/research_zeta_asymptotics/src/pole.py
~~~

## 4. Finite sums at $`1/4`$ and to its right

The finite-lattice identities still hold for fixed $`1/4\le b<1/2`$.
Write $`M_h=\|f_h\|_2`$. Then $`M_h^2=h^{1-4b}H_n^{(4b)}\to\infty`$ and

$$
 C_n\sim-\frac{2w_0}{A^4}M_h^2,\qquad
 M_h^2\sim
 \begin{cases}
 \log n & b=1/4,\\
 \zeta(4b)n^{4b-1} & 1/4<b<1/2 .
 \end{cases}
$$

The following estimates are for each fixed $`b`$. Contractivity of the lattice inverse after adding the mean projection gives
$`\|z_h\|_1+\|d_h\|_1=O(1)`$, $`\|z_h\|_2+\|d_h\|_2=O(M_h)`$.
Split $`\mathcal K_h`$ at distance $`\delta`$ into near and far parts. The near row and column integrals are $`O(\delta^{1-s})`$ by $`\max(h,|X-Y|)\ge|x-y|/2`$. For fixed $`\delta`$ the far part is bounded from $`L^1`$ to $`L^2`$.
Thus $`\mathcal K_h z_h,\mathcal K_h d_h`$ are $`o_{L^2}(M_h)`$. Hence
$`z_h=f_h/m_h+o_{L^2}(M_h)`$, $`d_h=\eta/m_h+o_{L^2}(M_h)`$.
All the mass of $`f_h^2/M_h^2`$ concentrates at the origin, and the integral of $`\eta^2/M_h^2`$ tends to zero on every closed interval away from the entrance.
The estimate $`m_h\to m,\ w_h\to w`$ is uniform by the absolute row integral bound.

Since $`W_h`$ is bounded by a constant times $`|x-y|^{-b}`$, the same splitting applies to the integral operator part. Thus $`Q_h(z_h,z_h)/M_h^2\to w_0/A^2`$ and $`Q_h(z_h,d_h)/M_h^2\to0`$. The diagonal part of the latter follows because the concentration points differ.
For the endpoint value, the $`L^2`$ norm of $`k_h(1,\cdot)`$ is $`O(M_h)`$ and its square concentrates at the entrance. The endpoint equation therefore gives $`z_h(1)=o(M_h^2)`$.
The remaining linear terms are all $`o(M_h^2)`$, using the $`L^2`$ bound on the weights from $`b<1/2`$.
This proves the assertion. The next section sharpens the result near the pole.

## 5. Uniform expansion across the pole and the constant term

Let $`I=[0.23,0.26]`$, $`b_0=1/4`$ and $`D(b)=2w_0/A^4`$.
Write $`R(b)`$ for the regular part obtained by separating the singular term in §2. In other words, extend

$$
 R(b)=K(b)+\frac{D(b)}{1-4b}\quad (b<b_0)
$$

holomorphically to $`I`$. For $`b\ge b_0`$ the definition of $`R`$ does not require a finite limit $`K`$.
The following holds uniformly throughout $`I`$.

$$
 \boxed{\displaystyle C_n(b)=-D(b)n^{4b-1}H_n^{(4b)}+R(b)+o(1).}
 \tag{P}
$$

### Proof retaining the singular lattice term

Use the same $`p=9/5`$ as in §2. All convergence below is uniform on $`b\in I`$.
Since $`s\le0.52<1/p`$, we have $`f_h\to f`$ in $`L^p`$ and $`k_h\to k`$ even in the supremum of the rowwise $`L^p`$ norms.
Indeed, apply cell comparison to the power $`sp`$ and use $`|v-w|^p\le|v^p-w^p|`$ for nonnegative arguments.
In particular, $`m_h-m=O(h^a)`$ uniformly, and $`L_h-L=O(h^a)`$ in the $`L^p`$ operator norm.
Contractivity of the inverse for real exponents gives $`z_h\to z`$ in $`L^p`$.

Furthermore, $`\mathcal K_h-\mathcal K`$ converges in norm even in $`L^p\to L^9`$.
At distances $`d=|x-y|\le2h`$ the kernel difference is bounded by $`C d^{-s}`$, and farther away by $`C h d^{-1-s}`$.
This one-dimensional majorant has $`L^p(-1,1)`$ norm $`O(h^{1/p-s})`$. Thus Young's inequality applies.
Distinguishing the denominator from the one in $`u_h`$ of [03](03_operator_correction.en.md), we obtain

$$
 \widetilde u_h=z_h-f_h/m_h=(\mathcal K_h z_h-A_h)/m_h\longrightarrow u
 \quad\text{in }L^9
$$

Convergence of the endpoint value $`z_h(1)`$ follows from the equation.
Indeed, a constant times $`[y(1-y)]^{-0.52}`$ dominates $`\int k_h(1,y)f_h(y)/m_h(y)\,dy`$, and for the action on $`\widetilde u_h`$ we can use row convergence in $`L^{9/8}`$.

For the lattice weights, $`W_h\to W`$ in $`L^{9/4}`$. This follows from $`|W_h|\le C d^{-b}`$ and pointwise convergence off the diagonal. Similarly, $`e_h,T_h`$ converges in $`L^{9/4}`$.
To apply dominated convergence with varying exponents, take a convergent subsequence for any $`b_n\in I`$ and use its limiting exponent.
With $`w_h=\int W_h(x,y)\,dy`$ the row integral bound of [02](02_asymptotic_expansion.en.md) §1 still applies in the range $`b<1`$, giving $`\|w_h-w\|_\infty=O(h^t)`$.
Indeed, the comparison of the two monotone terms there only requires $`t>0`$.
Thus all off-diagonal quadratic terms and all linear terms converge.
For the diagonal quadratic term we have

$$
 \int w_h z_h^2-\frac{w_0}{A^2}M_h^2
 =\int (w_h/m_h^2-w_0/A^2)f_h^2
 +\int w_h(2f_h\widetilde u_h/m_h+\widetilde u_h^2).
$$

By the endpoint estimate of §2 and $`X\ge\max(h,x)`$, the integrand of the first integral
is bounded by $`C X^{0.47-1.04}\le C x^{-0.57}`$.
For the second integral, use convergence in $`L^p,L^9`$. The right-hand side therefore converges to the regular part in §2.

Finally, $`\|\eta\|_p=O(h^{1/p-s})`$ follows from $`\|\eta\|_1\le2h^a`$ and $`\|\eta\|_\infty\le h^{-s}`$.
We have $`d_h\to0`$ in $`L^p`$ and $`d_h-\eta/m_h=\mathcal K_h d_h/m_h\to0`$ in $`L^9`$.
Thus the only diagonal product in $`Q_h(z_h,d_h)`$ requiring separate treatment is $`f_h\eta`$.
On $`x\le1/2`$ we have a bound on $`\eta=O(h)`$, and on $`x>1/2`$ a bound on $`f_h`$. This product also vanishes in $`L^1`$.
In the normalization, $`|A_h-A|=O(h^a)`$ and $`M_h^2\le n^{0.04}(1+\log n)`$ show that the product tends to zero.
This proves (P).

### A second scale from harmonic sums

Set $`v=4b-1`$ and $`g(v)=\zeta(1+v)-1/v`$, with $`g(0)=\gamma_{\rm E}`$ denoting Euler's constant.
Integral comparison gives the uniform estimate

$$
 M_h^2=\frac{n^v-1}{v}+n^v g(v)+O(n^{-1}).
$$

Indeed, by monotonicity, $`H_n^{(1+v)}-\int_1^n x^{-1-v}dx`$ differs from its limit at infinity by at most $`n^{-1-v}`$. For $`v>0`$ the limit equals $`g(v)`$.
The series of cell differences converges locally uniformly on $`\Re v>-1`$, so the same formula extends to $`v\le0`$.
At $`v=0`$ interpret the quotient as $`\log n`$.

Thus, setting $`\lambda=(4b-1)\log n`$, $`\phi(\lambda)=(e^\lambda-1)/\lambda`$ and $`\phi(0)=1`$, we obtain uniformly for bounded $`\lambda`$

$$
 \begin{aligned}
 C_n(b)={}&-D(b_0)\phi(\lambda)\log n+R(b_0)\\
           &-D(b_0)\gamma_{\rm E}e^\lambda
             -\tfrac14 D'(b_0)(e^\lambda-1)+o(1).
 \end{aligned}
$$

This follows by substituting $`b=b_0+\lambda/(4\log n)`$ into (P) and Taylor expanding $`D,R,g`$.
Since $`\phi`$ is positive on the entire real axis, the sign is eventually negative in this window of width $`1/\log n`$.
This scale differs from the width $`n^{-(1-4\beta_*)}`$ at the zero of the transport coefficient.

### Enclosure of the constant term

The bound for the regular part in §2 gives $`|R|<10^{11}`$ on the same complex disk. We can therefore apply the interpolation of §3 to $`R`$ using the same nodes.
At each node we compute $`(\Theta+D)/(1-4b)`$ using real balls. Division is valid because all nodes satisfy $`b<1/4`$.
At $`u=1`$ we evaluate each Lagrange interpolation term including the radius at the node and add the remainder given by the formula in §3.
The [end of the record](results/pole.txt) gives

$$
 \begin{aligned}
 0.1412021807989965144&<D(1/4)<0.1412021807989965145,\\
 2.225917&<R(1/4)<2.225919,\\
 2.144413&<R(1/4)-D(1/4)\gamma_{\rm E}<2.144415 .
 \end{aligned}
$$

The middle quantity on the last line is the limit of $`C_n(1/4)+D(1/4)\log n`$.
