# A lemma bounding the diagonal entries of the linear coefficient in the gradient

**English** · [日本語](../../ja/generalN/residual_proof/diagonal.md) · [Project overview](../../README.md)

## 1  Conclusions

Assume $`n\ge500`$. We use the notation $C,X,A,B,R,t,G,W$ and eigenvectors $`v_i`$ of Part I of `toeplitz_proof/report.md`. In particular, $B$ is unnormalized.
All statements below concern **diagonal entries in the eigenbasis of $C$**.

$$
\begin{gathered}
\lambda_i=\lambda_i(C),\quad p_i=v_i^{\mathsf T}e_1,\quad
l_i=v_i^{\mathsf T}t,\quad
e_i^*=2np_i^2-2,\quad f_i^*=2nl_i^2/R-2,\\
a_i=v_i^{\mathsf T}[X,A]v_i,\quad
d_i=v_i^{\mathsf T}[X,B/R]v_i,\quad v_i^*=a_i/2+d_i,\qquad
\mathbb E h=n^{-1}\sum_i h_i .
\end{gathered}
$$

Here $`a_i`$ is a diagonal entry of a matrix, distinct from the gradient variable. Suppressing indices, we obtain the following uniform bounds.

| $h$ | Upper bound on $`\mathbb E h^2`$ |
|---|---:|
| $`d-.30\lambda`$ | .405 |
| $`v^*-.45\lambda`$ | .634 |
| $`e^*+3d-.90\lambda`$ | 4.32 |
| $`f^*-1.5v^*-1.105\lambda`$ | 2.24 |
| $`e^*`$ | 1.43 |
| $a$ | 2.27 |
| $`f^*-1.78\lambda`$ | .65 |

The terminating decimals denote exact rational numbers. The norms are squared and divided by $n$. The table excludes off-diagonal entries.

## 2  A simultaneous representation of the diagonal entries

Let $S$ be the lower shift and put $`c_i=v_i^{\mathsf T}Sv_i`$, $m=n+1$ and
$`w_{ik}=v_i^{\mathsf T}(mI/2-X)v_k`$. By §§2–4 of Part I,

$$
p_i>0,\quad l_i=q_i p_i>0,\quad
w_{ik}\ge0,\quad
wp=(n-1)p/2,\quad wl=(n+1)l/2-u,\quad
u_i=v_i^{\mathsf T}\mathbf 1\ge0,\quad
nq_i p_i^2=1+c_i .
$$

Let $`\sigma_i=\pm1`$ denote the reflection parity. On the extended interval $`0,\ldots,m`$ of Part I, using the matrix $`W=W(\lambda)`$ and its inverse $`L=W^{-1}`$, write

$$
z=e^{-\lambda},\quad r=L_{00},\quad
H_\sigma=r+\sigma L_{0m},\quad q_\sigma=1/H_\sigma
$$

Set $`q_i=q_{\sigma_i}(\lambda_i)`$ and $`\bar q_i=q_{-\sigma_i}(\lambda_i)`$. In each row $i$, evaluate $r$ at $`\lambda_i`$ as well.
Let $`\delta_{ik}=\lambda_i-\lambda_k`$.
All sums below run only over $`\sigma_k=-\sigma_i`$. The other entries of $`w_{ik}`$ vanish.

$$
\theta_i=2p_i\sum_k w_{ik}p_k
   \frac{\bar q_i-q_k}{\delta_{ik}},\qquad
\varepsilon_i=-\sigma_i L_{0m}/r,\qquad
b_i=\frac{q_i\theta_i}{\bar q_i(1+c_i)}.
$$

**The key point** is that both endpoints of the divided difference use **the same reflection parity** $`-\sigma_i`$. With $`\varepsilon=\varepsilon_i,\ c=c_i,\ b=b_i`$ we have

$$
\begin{aligned}
a_i&=r\{(1-\varepsilon^2)c+(1-\varepsilon)^2(1+c)b\},\\
d_i&=\frac{c-(1+c)b}{rR},\\
e_i^*+2&=2(1+c)r(1-\varepsilon),\qquad
f_i^*+2=\frac{2(1+c)}{r(1-\varepsilon)R}.
\end{aligned} \tag{1}
$$

Indeed, the matrix $Q$ of Part I in the eigenbasis of $C$ is $`\operatorname{diag}(q_i)`$. Put $`P=S-S^{\mathsf T}`$.
Take the commutator of $`\{Q,A\}=\{Q^{-1},B\}=P`$ with $X$ and extract diagonal entry $i$. Since $`[X,P]=S+S^{\mathsf T}`$,
$`A_{ik}=2p_ip_k/\delta_{ik}`$ and $`B_{ik}=2l_il_k/\delta_{ik}`$, we have

$$
 q_i a_i=c_i+2p_i\sum_k w_{ik}p_k\frac{q_i-q_k}{\delta_{ik}},
 \qquad
 q_i^{-1}R d_i=c_i+2l_i\sum_k w_{ik}l_k\frac{q_i^{-1}-q_k^{-1}}{\delta_{ik}} .
$$

Using $`a_i=4p_i\sum_k w_{ik}p_k/\delta_{ik}`$ and $`R d_i=4l_i\sum_k w_{ik}l_k/\delta_{ik}`$, split the numerators at $`\bar q_i`$ and $`\bar q_i^{-1}`$, respectively, to get

$$
 \tfrac12(q_i+\bar q_i)a_i=c_i+\theta_i,\qquad
 rR d_i=c_i-(q_i/\bar q_i)\theta_i.
$$

Combining this with $`q_i^{-1}=r(1-\varepsilon_i)`$ gives (1).

Writing $`z_i=\exp(-\lambda_i)`$, we have

$$
\frac{n}{n+1}(2-z_i/2)\le 1+c_i\le 2-z_i/2. \tag{2}
$$

To verify this, put $`x=2-2\cos t`$ and $`w(x)=(\log x+\lambda)/(x-z)`$ and denote the mean over the circle by $`\langle\cdot\rangle`$. If $`v_i`$ has Fourier polynomial $V$, then $`(z_i-x)V`$ is the polynomial of the difference sequence of Part I, §2.1, with endpoint coefficients $`p_i,\sigma_i p_i`$. This sequence minimizes the quadratic form of $W$ with the endpoints fixed. Hence

$$
2p_i^2 q'_{\sigma_i}(\lambda_i)
 =\left\langle (x-z_i)^2\,\partial_\lambda w(x)\, |V|^2\right\rangle
 =2-2c_i-z_i .
$$

The last equality uses $`(x-z)^2\partial_\lambda w=x-z-z\log(x/z)`$ and $`\langle\log(x/z_i)|V|^2\rangle=0`$. Equation (2) follows from $`0\le q'_\sigma\le q_\sigma`$ and $`nq_i p_i^2=1+c_i`$.

## 3  Derivatives for fixed reflection parity

Here $`\lambda\in[-\log4,2\log n]`$. For $`W_j=W_{0j}`$ as defined in Part I, §2,

$$
W_j=\int_0^\infty\frac{e^{-jy}}{z+2\cosh y-2}\,dy,\qquad
W_0=\frac{\arccos(z/2-1)}{\sqrt{z(4-z)}},\quad
W_1=(1-z/2)W_0-\lambda/2 .
$$

At $z=4$ take the continuous extension. We have $`\gamma=\sqrt z\,W_0\ge1`$, and for $`z\le.01`$ we have $`\gamma\ge1.5`$. This follows from $`\gamma=\arccos(\sqrt z/2)/\sqrt{1-z/4}`$.
We use the endpoint estimates in Part I, §2.2. By $`m\sqrt z\ge1`$ and $`W_m\le1/(mz)`$,

$$
 |L_{0m}|\le\frac{W_m}{W_0(W_0-W_m)}
 \le\frac{1}{m\gamma(\gamma-1/(m\sqrt z))}
 \le1.34/m. \tag{3}
$$

The last estimate follows from $`z\le.01`$ implying $`\gamma\ge1.5`$, and otherwise from $`m\sqrt z>50`$.

A prime denotes differentiation with respect to $`\lambda`$. We prove two estimates.

$$
 0\le q'_\sigma\le .72 q_\sigma,\qquad q'_\sigma\le 2.5 . \tag{4}
$$

Let $U$ minimize the norm below among polynomials with endpoint coefficients $`(1,\sigma)/\sqrt2`$ and degree at most $m$, where $`\|U\|_W^2=\langle w|U|^2\rangle`$. We have $`q_\sigma=\|U\|_W^2`$ and
$`q'_\sigma=\langle h w |U|^2\rangle`$. With $`xw=\phi(\lambda+\log x)`$ and
$`\phi(y)=y/(1-e^{-y})`$, we obtain

$$
 h=\partial_\lambda\log w=\frac1{\lambda+\log x}-\frac1{\exp(\lambda+\log x)-1},\qquad
 h_0=\frac1{\lambda+\log4}-\frac1{\exp(\lambda+\log4)-1}\le h\le1 .
$$

The function $h$ is nonincreasing in $x$. The sign of the derivative reduces to $`|2\sinh(y/2)|\ge|y|`$. Also $`0<h_0\le1/2`$.

### 3.1  Lower bound and trial values

Since $1/r$ is the minimum over polynomials with constant coefficient $1$ of the squared norm $`\|\cdot\|_W^2`$, the mean logarithm argument of Part I, §2.2 gives

$$
 r\le \exp\langle\log(1/w)\rangle,\qquad q_\sigma\ge 1/(r+1.34/m). \tag{5}
$$

The function $`x\mapsto 1/w=\int_0^1 x^s z^{1-s}\,ds`$ is increasing. Thus we can bound $`\langle\log(1/w)\rangle`$ above by the right-endpoint sum on a uniform partition of $`[0,\pi]`$.

For $`\xi=e^{it}`$ and $`v\in[0,1]`$ take the trial polynomial
$`V=(1-v\xi+\sigma\xi^{m-1}(\xi-v))/\sqrt2`$.
Write $`T=\|V\|_W^2`$ and $`T'=\langle hw|V|^2\rangle`$, differentiating with $v$ held fixed.
Setting $`t_*=(1+v^2)W_0-2vW_1`$ gives

$$
 T=t_*+\sigma E,\qquad
 E=\int_0^\infty
 \frac{e^{-(m-2)y}(e^{-y}-v)^2}{z+2\cosh y-2}\,dy,\qquad
 0\le E'\le E\le\frac{(1-v)^2/(n-1)+2/(n-1)^3}{z}.
$$

The final bound uses $`(e^{-y}-v)^2\le(1-v)^2+y^2`$. For $v=1$ we have
$`E=1/n-zW_n\le1/n`$, $`t_*=\lambda+zW_0`$ and $`t_*'\le1`$.
We use $`W_0'=(1+(2-z)W_0)/(4-z)`$ and $`W_1'=(1-z/2)W_0'+zW_0/2-1/2`$. At $z=4$ we take $`W_0=1/2,\ W_0'=1/3`$.

### 3.2  Two upper bounds for the derivative

Put $D=V-U$. By minimality, $`D\perp_W U`$ and $`\|D\|_W^2=T-q_\sigma`$.
The inner product of the normalized vectors $V,U$ is $`\sqrt{q_\sigma/T}`$. Therefore

$$
 \frac{q'_\sigma}{q_\sigma}\le
 \frac{T'}{T}+(1-h_0)\sqrt{1-q_\sigma/T}. \tag{6}
$$

Indeed, the two nonzero eigenvalues of the difference of the rank-one projections onto these unit vectors are $`\pm\sqrt{1-q_\sigma/T}`$ (both zero if the projections coincide). Multiply by $`0\le h-h_0\le1-h_0`$ and take the trace.
Alternatively, expand the quadratic form using $U=V-D$ and split the cross term into contributions from $`h-h_0`$ and the constant $`h_0`$ to obtain

$$
 q'_\sigma\le T'+2\sqrt{(1-h_0)(T'-h_0 T)(T-q_\sigma)}
             +(1-2h_0)(T-q_\sigma). \tag{7}
$$

This uses $`(h-h_0)^2\le(1-h_0)(h-h_0)`$ and $`\langle V,D\rangle_W=T-q_\sigma`$.

### 3.3  Interval checks

The function `slopes` in the accompanying `diagonal.py` starts at $`-\log4`$ with step $1/150$ and covers the range up to $20$. At each left endpoint $`\lambda_0`$, if $`\lambda_0<4`$ we fix $`v=W_1/W_0`$, otherwise $v=1$. The right-endpoint sum in (5) uses 256 equal subintervals. Since $r$ is nonincreasing as $`\lambda`$ increases and $`m^{-1}\le\min(1/500,\sqrt{z(\lambda_0)})`$, the lower bound at the left endpoint works on the entire interval.
The quantity $T$ is nondecreasing. To bound $T,T'$ above, multiply their left-endpoint upper bounds by $`\exp(1/150)`$. In addition to $`T'\le T`$, we have $`W''\le W'`$. The latter follows from the representation
$`w=\int_0^\infty db/((x+b)(z+b))`$, since after differentiation with respect to $`\lambda`$ the integrand has logarithmic derivative $`(z-b)/(z+b)\le1`$.
Take the lower bound on $`h_0`$ at the right endpoint. Outward rounding on every interval gives upper bounds in (6) and (7) strictly below $.687$ and $2.40$ respectively.

### 3.4  Analytical estimates for $`\lambda\ge20`$

With $`Y=-\log x`$ we have $`\langle Y\rangle=0,\ \langle Y^2\rangle=2\zeta(2)<3.29`$. The second moment follows by summing squared Fourier coefficients.
For $`y\le .65`$ we have $`\log(1-y)\ge-y-y^2`$, as can be checked from the derivative and endpoint values.
Since $`\phi(s)\ge s`$ and $`(\log\phi)'\le1`$,

$$
\begin{aligned}
 \langle\log\phi(\lambda-Y)\rangle
 &\ge\log\lambda-\frac{3.29}{\lambda^2}
       -\langle(Y-.65\lambda)_+\rangle\\
 &\ge\log\lambda-\frac{3.29}{\lambda^2}-.68e^{-.325\lambda}.
\end{aligned}
$$

The last line follows by integrating, for $`s\ge1`$, the bound $`\Pr(Y>s)=(2/\pi)\arcsin(e^{-s/2}/2)\le .34e^{-s/2}`$.
Combining this with (5), $`1/m\le e^{-\lambda/2}`$ and $`\langle\log x\rangle=0`$ gives

$$
 q_\sigma\ge\lambda-3.29/\lambda-.68\lambda e^{-.325\lambda}-1.34\lambda^2 e^{-\lambda/2}
 >\lambda-.22 .
$$

Indeed, if $`1/r\ge\lambda-\delta>0`$ we can take $`q_\sigma\ge(\lambda-\delta)/(1+1.34(\lambda-\delta)/m)`$.
With $v=1$ we obtain $`T\le \lambda+.001,\ T'\le1.001`$ using $`zW_0\le2\sqrt z`$.
The triangle inequality for the $W'$ norm gives $`q'_\sigma\le(\sqrt{1.001}+\sqrt{.221})^2<2.5`$. This proves (4).

## 4  An interval for the common variable $`b_i`$

Let $`y_i=\lambda_i+\log4`$ and $`D_i=|\varepsilon_i|`$.
By $`h\ge h_0`$ the ratio $`q_\sigma(\lambda)/\phi(\lambda+\log4)`$ is nondecreasing. The divided difference at fixed parity therefore satisfies

$$
 \frac{\bar q_i-q_k}{\lambda_i-\lambda_k}
 \ge \bar q_i\frac{\phi(y_i)-\phi(y_k)}
                    {(y_i-y_k)\phi(y_i)}
 \ge \bar q_i\frac{y_i-1+e^{-y_i}}{y_i^2}.
$$

On the right, use the continuous extension at $`y_i=0`$, namely $1/2$. The second inequality uses $`y_k\ge0`$ and convexity of $`\phi`$. For $`y\ge0`$ the inequality $`\phi''\ge0`$ follows from $`(y-2)e^y+y+2\ge0`$.
By (4) the divided difference is also bounded above by the smaller of $2.5$ and $`.72(\bar q_i+q_k)/2`$. The latter uses the fact that the logarithmic mean is at most the arithmetic mean.

Applying the identities for $wp,wl$ to the positive weights gives

$$
 (1-1/n)\frac{y_i-1+e^{-y_i}}{y_i^2}
 \ \le b_i\le\
 \min\left\{2.5\,r(1+D_i),\ .72\frac{1+D_i/n}{1-D_i}\right\}. \tag{8}
$$

For example, substituting the arithmetic mean bound gives the intermediate expression
$`.72((n-1)+(n+1)q_i/\bar q_i)/(2n)`$. The function on the left is
proportional to $`\int_0^1 (1-t)e^{-ty_i}\,dt`$, so it is nonincreasing in $`y_i`$.

## 5  Bounding sums over eigenvalues for every size

Index the eigenvalues by $i$ in descending order. Write $`z_i=4\sin^2(\pi s_i/2)`$. Then
the Dirichlet–Neumann comparison in §1 of `codex_proof/small_gradient.md` gives

$$
 (i-1)/n\le s_i\le i/(n+1),\qquad
 \lambda_1\le2\log n.
$$

For $`x\in[(i-1)/n,i/n]`$ we have $`s_i\in[x-1/500,x+1/500]`$, and for $`i\ge2`$ we have $`s_i\ge x/2`$. Even for $i=1$ the inequality $`\pi s_1\ge\sqrt{z_1}\ge1/n`$ gives $`s_i\ge x/4`$. Thus to bound the mean of each square, partition $`[0,1]`$, take an upper bound over every admissible $`s_i`$ on each subinterval, multiply by its length and sum.

The function `integrate` in `diagonal.py` takes partition points $`j/2000\ (1\le j\le2000)`$ and $`1/(2000\cdot 2^j)\ (1\le j\le15)`$. The function `bounds` bisects the allowed interval of $`s_i`$ as needed until the corresponding interval for $`\lambda_i`$ has width at most about $.12$.
On each interval we enclose $r$ using the upper bound from (5) and the lower bound from $`1/r\le W_0-W_1^2/W_0`$. The latter uses the trial polynomial with constant coefficient 1 given by $`1-(W_1/W_0)\xi`$. Both bounds are nondecreasing in $z$ as estimates for $r$.
Using (3) and $`m^{-1}\le\min(1/500,\sqrt z)`$, bound $`D_i`$ above, then apply (2) and (8).
In (1) and each linear combination in the table, fixing either variable in $b,c$ leaves an affine expression in the other. The four corners of their rectangle therefore suffice to bound the square above. Use interval arithmetic for the remaining quantities.

Below the first partition point $`\delta=1/(2000\cdot2^{15})`$, put $`Y=2\log(2/x)`$ so that $`\lambda_i\le Y`$. We have
$`1/r\le\lambda_i+z_i W_0\le Y+2`$, $`r\le4`$,
$`D_i\le1.34(2\log n+2)/n<.04`$, $`b_i<.76`$.
Thus (1) gives $`|a_i|\le11,\ |d_i|\le1.54(Y+2)`$, $`|e_i^*|\le18.64`$ and $`|f_i^*|\le2.55(Y+2)+2`$. The absolute values of all seven expressions under test are at most $7(Y+2)$, so the integral of each square is at most $`49\delta(Z^2+4Z+8)<.002`$, where $`Z=2\log(2/\delta)+2`$.

The calculation yields the following upper bounds.

| $h$ | Upper bound on $`\mathbb E h^2`$ |
|---|---:|
| $d$ | .695 |
| $`v^*`$ | 1.30 |
| $`e^*+3d-.35\lambda`$ | 5.30 |
| $`f^*-1.5v^*-1.4\lambda`$ | 2.49 |
| $`e^*`$ | 1.43 |
| $a$ | 2.27 |
| $`f^*-1.78\lambda`$ | .65 |

Finally adjust the coefficients in the $`\lambda`$ direction. We have $`H_n=\sum_{i\le n}1/i`$ and

$$
\begin{aligned}
 3.25 &\le \mathbb E\lambda^2=2R-2H_n/n\le3.29,\\
 \mathbb E(\lambda d)&=1+1/n-2H_n/(nR)\ge .983,\qquad
 \mathbb E(\lambda v^*)=\mathbb E(\lambda d)+(n-1)/(2n)\ge1.482,\\
 \mathbb E(\lambda e^*)&=0,\qquad
 \mathbb E(\lambda f^*)=2t^{\mathsf T}Ct/R\le8\zeta(3)/R<5.856 .
\end{aligned}
$$

The second line follows from $`\langle C,[X,A]\rangle=-\langle X,[C,A]\rangle`$ and the corresponding identity for $B$. We used $`H_{500}<6.8,\ R_{500}>1.6429,\ \zeta(2)<1.645,\ \zeta(3)<1.2021`$ and the monotonicity of $`H_n/n`$. The first 500 terms and integral comparisons verify the numerical constants above.
Expanding the squares and changing the coefficient of $`\lambda`$ gives the table in §1.

## 6  Running the check

Run `python -X utf8 -B diagonal.py` in this directory. It uses Arb interval arithmetic from python-flint at 112-bit precision. Leave optimization off because the final tests use `assert`. The proof uses no numerically measured eigenvalues or diagonal entries.
