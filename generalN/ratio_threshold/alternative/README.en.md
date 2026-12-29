# Two cut-sum estimates

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Rational verification](check.py) · [Output](results.txt)

The following results hold uniformly for $`0<b\le111/500=0.222`$, including $`b=0.22,0.221,0.222`$. We bound the cut sums here. Determining the sign of the transport coefficient requires bounds on other terms as well.

## Notation and finite-dimensional identities

Set $`s=2b,\ \alpha=1-s,\ u=1-2s>0,\ h=1/n,\ x_i=ih`$. Taking $`k_j=(f_j/f_n)^2`$ gives $`k_n=1`$ and

$$
1\le k_j/k_{j+1}\le ((j+1)/j)^s,\qquad
1\le k_j\le x_j^{-s},\qquad \rho=h\sum_{p=1}^n k_p .
$$

For two points $`x=x_i,\ t=x_j`$ write $`m=\min(x,t),\ \ell=\max(x,t)`$ and define the cut sums

$$
G(x,t)=m(1-\ell),\quad
M_h(x,t)=h^2\!\!\sum_{p\le \min(i,j),\ q>\max(i,j)}k_{q-p},\quad
H_j=h\sum_{p=1}^j(k_p-\rho)
$$

Define them for $`0\le i,j\le n`$ and interpolate the second argument of $`M_h`$ linearly between adjacent grid points. Denote the matrices indexed by interior points by $`G,M_h`$.

For any vector $`v`$ let $`(\nabla v)_i=v_i-v_{i+1}`$ and take the inner product $`\langle v,w\rangle=h\sum v_iw_i`$. Define $`L`$ by

$$
(Lv)_p=h\sum_{q\ne p}k_{|p-q|}(v_p-v_q)
$$

For $`p<q`$ expand $`v_p-v_q=\sum_{p\le i<q}(\nabla v)_i`$ to obtain

$$
\langle v-\overline v,w-\overline w\rangle=(\nabla v)^T G(\nabla w),\qquad
\langle v,Lw\rangle=(\nabla v)^T M_h(\nabla w)
$$

Indeed, precisely the pairs $`p\le\min(i,j),\ q>\max(i,j)`$ cross both cuts $`i,j`$.

For $`LF=k-\rho`$ with $`\overline F=0`$, set $`\nu=\nabla F,\ \eta=\nabla k`$. Then $`M_h\nu=G\eta=H`$, as can be seen by taking $`v`$ to be the indicator of the first $`i`$ points. Thus

$$
\boxed{\displaystyle
\langle k,F\rangle=\frac{\operatorname{Var}(k)}{\rho}+
 \sum_{i=1}^{n-1}\nu_i A_i,\qquad
 A_i=\sum_{j=1}^{n-1}\left(G(x_i,x_j)-\frac{M_h(x_i,x_j)}{\rho}\right)\eta_j .
} \tag{1}
$$

Indeed, $`\eta^T M_h\nu=\eta^T G\eta=\operatorname{Var}(k)`$. When substituting upper bounds for $`A_i`$ in (1) use $`\nu_i\ge0`$. This follows by the [minimum principle for the gradient matrix](../../general_coupling/ratio/README.en.md). The same reasoning applies whenever $`k_j`$ is positive and nonincreasing.

## 1. Bounding $`A_i`$ by partial sums

For any $`n\ge2,\ 1\le i<n`$ put $`x=x_i`$. Then

$$
\boxed{\displaystyle
 A_i\le\frac{s^2}{\alpha u}\,x(1-x^u)+s x(h^\alpha-h).
} \tag{2}
$$

We can relax the last term to $`s x h^\alpha`$. Section 1.3 adds a local cap and shows how to remove the grid error.

### 1.1. Cumulative ratios of discrete distributions

At $`t=x_j`$,

$$
\frac{h}{\rho}\sum_{p\le j}k_p\le t^\alpha . \tag{3}
$$

For positive sequences $`a_p,b_p`$ with nondecreasing ratio $`a_p/b_p`$, we have $`a_p b_q\le b_p a_q`$ for all $`p\le j<q`$. Summing and rearranging gives $`\sum_{p\le j}a_p/\sum_p a_p\le\sum_{p\le j}b_p/\sum_p b_p`$.

First take $`a_p=k_p,\ b_p=x_p^{-s}`$. The ratio is nondecreasing by hypothesis. Next put $`a_p=x_p^{-s}`$ and $`b_p=h^{-1}\int_{(p-1)h}^{ph} z^{-s}dz`$. Then

$$
 b_p/a_p=\int_0^1(1-v/p)^{-s}\,dv
$$

is nonincreasing in $`p`$. Even the improper integral at $`p=1`$ is finite because $`s<1`$. The second comparison ends with the cumulative ratio $`t^\alpha`$ of the continuous pure-power distribution, proving (3).

### 1.2. Cut location and grid error

Since $`q-p\le q`$ we have $`k_{q-p}\ge k_q`$. With $`r=\max(i,j)`$,

$$
 M_h(x,t)\ge m h\sum_{q>r}k_q=m\big((1-\ell)\rho-H_r\big).
$$

Applying (3) yields

$$
 G(x,t)-M_h(x,t)/\rho \le m H_r/\rho
 \le K_x(t),\qquad K_x(t)=m(\ell^\alpha-\ell)\ge0 .
$$

Also $`z_j=x_j^s k_j`$ is nondecreasing and $`z_j\le1`$. Here $`z_j`$ is the square of the amplitude ratio used in the [row lemma](../finite/row.en.md). Since $`k_{j+1}\ge z_j x_{j+1}^{-s}`$,

$$
 0\le\eta_j\le z_j(x_j^{-s}-x_{j+1}^{-s})\le x_j^{-s}-x_{j+1}^{-s}.
$$

The function $`K_x`$ is nondecreasing for $`0\le t\le x`$, has derivative $`x(\alpha t^{-s}-1)\ge-sx`$ for $`x<t\le1`$ and is continuous at $`t=x`$. Thus for $`x_j\le t\le x_{j+1}`$ we have $`K_x(x_j)\le K_x(t)`$ if $`j<i`$, and $`K_x(x_j)\le K_x(t)+sxh`$ if $`j\ge i`$. Therefore

$$
\begin{aligned}
 A_i &\le\sum_{j=1}^{n-1}K_x(x_j)\int_{x_j}^{x_{j+1}}s t^{-s-1}\,dt\\
 &\le\int_0^1K_x(t)s t^{-s-1}\,dt+sxh\int_h^1s t^{-s-1}\,dt .
\end{aligned}
$$

Split the first integral at $`t=x`$ to obtain

$$
\frac{s}{\alpha} x^\alpha(x^\alpha-x)
+s x\left(\frac{1-x^u}{u}-\frac{1-x^\alpha}{\alpha}\right)
=\frac{s^2}{\alpha u}\,x(1-x^u).
$$

The second term is $`s x(h^\alpha-h)`$. This proves (2).

### 1.3. Local cap and first-cell correction

Let $`h\le Y\le1`$ and assume $`z_j\le Z\le1`$ for every $`j`$ with $`x_j\le Y`$. For example at $`Y=x_r`$ take $`Z=z_r`$. Set $`w(t)`$ equal to $`Z`$ on $`0\le t\le Y`$ and to $`1`$ on $`Y<t\le1`$. For $`x_j\le t\le x_{j+1}`$ we then have $`w(t)\ge z_j`$. The cutoff $`Y`$ need not be a grid point. Define

$$
 I_Y(x)=\int_0^Y K_x(t)s t^{-s-1}\,dt=
 \begin{cases}
   s(x^\alpha-x)Y^\alpha/\alpha,&Y\le x,\\
   s x\left(Y^u/u-Y^\alpha/\alpha-s x^u/(\alpha u)\right),&Y\ge x.
 \end{cases}
$$

Retain $`z_j`$ in the upper bound on $`\eta_j`$ from §1.2 and replace it by $`w(t)`$. This gives

$$
 \boxed{\displaystyle A_i\le I_1(x)-(1-Z)I_Y(x)+s x(h^\alpha-h).} \tag{2a}
$$

Only $`j\ge i`$ requires an error allowance. Subtracting the integral over $`[0,h]`$ also gives

$$
 A_i\le \int_0^1 w(t)K_x(t)s t^{-s-1}\,dt
 -Z\int_0^hK_x(t)s t^{-s-1}\,dt+sxh\int_x^1s t^{-s-1}\,dt .
$$

Since $`h\le x`$,

$$
 \int_0^hK_x(t)s t^{-s-1}\,dt=
 \frac{s h^\alpha}{\alpha}(x^\alpha-x),\qquad
 sxh\int_x^1s t^{-s-1}\,dt=sxh(x^{-s}-1).
$$

Thus

$$
 \boxed{\displaystyle
 A_i\le I_1(x)-(1-Z)I_Y(x)
 -s x(x^{-s}-1)\left(\frac{Z h^\alpha}{\alpha}-h\right).
 } \tag{2b}
$$

By $`Z\ge z_1=h^s k_1\ge h^s`$ we have $`Z h^\alpha/\alpha\ge h`$, so no grid error needs to be added. In particular $`Z=1`$ gives $`A_i\le I_1(x)=s^2 x(1-x^u)/(\alpha u)`$. With several local caps choose any nondecreasing step function satisfying $`z_j\le w(x_j)`$ and $`h^s\le w(t)\le1`$. The same argument gives $`A_i\le\int_0^1 w(t)K_x(t)s t^{-s-1}\,dt`$.

#### Linear interpolation of coarse-grid bounds

The ratio

$$
 \frac{K_x(t)}x=
 \begin{cases}
 t^\alpha-t,&0<x\le t,\\
 t(x^{-s}-1),&t\le x\le1
 \end{cases}
$$

is nonincreasing in $`x`$. Hence $`D(x)=\int_0^1 w(t)K_x(t)s t^{-s-1}\,dt/x`$ is nonincreasing too. Define $`D(0)`$ by the right limit, which exists since $`0\le D(x)\le I_1(x)/x\le s^2/(\alpha u)`$.

On the coarse grid $`0=y_0<y_1<\dots<y_L=1`$ choose $`d_j\ge D(y_{j-1})`$ using the left endpoint of each interval. The linear interpolation of the nodal values $`0,y_1d_1,\ldots,y_Ld_L`$ bounds $`xD(x)`$ from above. Indeed, for $`y_{j-1}\le x\le y_j`$ both $`d_{j-1}`$ and $`d_j`$ are at least $`D(x)`$. On the first interval use $`x d_1`$. One may omit some local caps when constructing an upper bound $`d_j`$. The values $`d_j`$ themselves need not be nonincreasing.

### 1.4. Sharpness of the leading coefficient

For the continuum pure power $`k(p)=p^{-s}`$ with $`\rho=1/\alpha`$, the continuum counterpart of (1) is

$$
A(x)=\int_0^x\int_x^1
 [1-\alpha(q-p)^{-s}] (p^{-s}-q^{-s})\,dq\,dp .
$$

Setting $`B(v)=v^\alpha-v`$ gives

$$
 A(x)=\int_0^x p^{-s}[B(x-p)-B(1-p)]\,dp
 +\int_x^1 q^{-s}[B(q)-B(q-x)]\,dq .
$$

The first term is $`O(x^{2\alpha})`$ as $`x\downarrow0`$ because $`0\le B(x-p)\le x^\alpha`$ and $`0\le B(1-p)\le p`$. Dividing the second term by $`x`$ and extending its integrand by zero outside its interval gives an absolute bound of $`q^{-s}(q^{-s}+1)`$. Indeed, $`0\le q^\alpha-(q-x)^\alpha\le x q^{-s}`$, and since $`2s<1`$ we may apply dominated convergence. Thus

$$
 \lim_{x\downarrow0}\frac{A(x)}x
 =\int_0^1 q^{-s}(\alpha q^{-s}-1)dq
 =\frac{s^2}{\alpha u}.
$$

In the finite setting fix rational $`x\in(0,1)`$ and choose a sequence of sizes $`n`$ for which $`nx`$ is an integer. With $`k_p=x_p^{-s}`$ one has $`A_{nx}\to A(x)`$. Indeed, expanding the cut sums of (1) gives $`h^2\sum_{p\le nx<q}(1-k_{q-p}/\rho)(k_p-k_q)`$. At points $`w\in((p-1)h,ph],\ v\in((q-1)h,qh]`$ in the corresponding cells we have $`k_p\le w^{-s},\ k_q\le v^{-s}`$. Since $`v-w\le h(q-p+1)\le 2h(q-p)`$, also $`k_{q-p}\le2^s(v-w)^{-s}`$. Thus $`C(1+(v-w)^{-s})w^{-s}`$ bounds the absolute integrand and is integrable on $`0<w<x<v<1`$. The limit follows by $`\rho\to1/\alpha`$ and dominated convergence. Consequently we cannot uniformly reduce only the leading coefficient in (2) while retaining the functional form and a grid error vanishing at fixed $`x`$.

## 2. Comparison with the continuum cut sum

Let $`M_*`$ be the continuum pure-power cut sum

$$
 M_*(x,y)=\int_0^{\min(x,y)}\int_{\max(x,y)}^1(v-w)^{-s}\,dv\,dw
$$

If $`0\le x\le y\le1`$,

$$
 M_*(x,y)=
 \frac{1-(1-x)^{1+\alpha}-y^{1+\alpha}+(y-x)^{1+\alpha}}{\alpha(1+\alpha)} .
$$

Assume $`h\le 2^{-18}`$, $`\delta=1/4096`$, $`\delta\le y\le1-\delta`$ and $`x=x_i`$. Then $`M_h`$ with linear interpolation in its second argument satisfies

$$
\boxed{\displaystyle M_h(x,y)\le(1+1/25000)\,M_*(x,y).} \tag{4}
$$

### 2.1. Comparison at grid points

When $`x,y`$ are both grid points, for each pair $`p<q`$ take $`(w,v)`$ uniformly over the product of the two corresponding cells of length $`h`$. Then $`\mathbb E(v-w)=h(q-p)`$. Convexity gives

$$
 k_{q-p}\le (h(q-p))^{-s}\le\mathbb E[(v-w)^{-s}] .
$$

The integral is finite even at the common corner of adjacent cells since $`s<1`$. Multiply by cell areas and sum to obtain $`M_h(x,y)\le M_*(x,y)`$.

### 2.2. Interpolation between grid points

Both sides vanish at $`x=0,1`$. By reflection $`(x,y)\mapsto(1-x,1-y)`$ assume $`0<x\le y`$. Let $`[a,c]`$ be the interpolation interval of length $`h`$ containing $`y`$. Since $`x`$ is a grid point we can take $`x\le a`$. On the interval the function $`g(z)=M_*(x,z)`$ satisfies

$$
 g'(z)=-\frac{z^\alpha-(z-x)^\alpha}{\alpha},\qquad
 g(y)\ge x(1-y).
$$

The derivative is nondecreasing up to the right endpoint, and the right derivative is finite even when $`a=x`$. Let $`P`$ be the line joining the endpoint values. Then

$$
 P(y)-g(y)\le\frac{(y-a)(c-y)}{h}\,[g'(c)-g'(a)]
 \le \frac h4[g'(c)-g'(a)] .
$$

Indeed, use the right-endpoint slope for $`g(c)-g(y)`$ and the left-endpoint slope for $`g(y)-g(a)`$ in the first inequality. Grid-point comparison gives $`M_h(x,y)\le P(y)`$.

- If $`x\ge y/2`$, subadditivity of $`r^\alpha`$ gives $`g'(c)-g'(a)\le h^\alpha/\alpha`$. Thus the relative error is at most $`h^{1+\alpha}/(2\alpha\delta(1-\delta))`$.
- If $`x<y/2`$, then $`z\ge y-h`$ implies $`g''(z)=(z-x)^{-s}-z^{-s}\le s x(y/2-h)^{-1-s}`$. Thus the relative error is at most $`s h^2/(4(1-y)(y/2-h)^{1+s})`$.

Set $`\bar h=2^{-18},\ \bar s=111/250,\ \underline\alpha=139/250`$. Splitting the latter case into $`y\le1/2`$ and $`y>1/2`$ gives the following three bounds respectively.

$$
 \frac{\bar h^{1+\underline\alpha}}{2\underline\alpha\,\delta(1-\delta)}<14\cdot10^{-6},
 \qquad
 \frac{\bar s\bar h^2}{2(\delta/2-\bar h)^{1+\bar s}}<2\cdot10^{-6},
 \qquad
 \frac{\bar s\bar h^2}{4\delta(1/4-\bar h)^{1+\bar s}}<5\cdot10^{-8}.
$$

Each can be verified entirely in rational arithmetic by comparing positive quantities raised to power $`250`$. Since these are separate cases, their maximum bounds the error uniformly, proving (4).

## Reproduction

Run at the repository root.

~~~sh
python -B generalN/ratio_threshold/alternative/check.py
~~~

The three constant bounds use rational arithmetic. A separate test checks both expansions of (1) and the sign convention on rational sequences for small $`n`$. This checks the implementation of the identity. The all-size argument is given above.
