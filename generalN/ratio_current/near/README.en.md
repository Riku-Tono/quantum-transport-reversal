# Signed comparison of squared amplitudes matched at the origin

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md)

[Checking the signed quadratic term](cells.en.md) · [Stationary points](stationary.en.md) · [Distance from the one-breakpoint family](distance.en.md) · [Interval calculations](verify.py) · [Verification record](results.txt)

Let $`b=\beta=b_*`$ and $`u=u_*`$ be the critical exponent and breakpoint in the [one-breakpoint theorem](../../ratio_tide/upper/README.en.md). Take any measurable function satisfying $`0\le\alpha\le\beta`$ and set $`F(x)=\exp\int_x^1\alpha(y)\,dy/y`$. We assume no bound on the amplitude or the number of switches and no balance condition between the two sides. Define

$$
\begin{aligned}
 t&=1/1024,\qquad a=.998,\qquad F_*=(u/\min(x,u))^\beta,\\
 L&=\beta\log(u/t)-\log(F(t)/F(u)),\qquad P=\log(F(u)/F(a)),\\
 s&=e^{2L}-1+e^{2L}(1-e^{-2P}).
\end{aligned}
$$

**Theorem.** If $`s\le .066`$, then $`H[F]\ge0`$, with equality only for $`F=F_*`$. In particular, $`L+P\le .0319`$ suffices. Furthermore, if $`s\le .007`$, in particular if $`L+P\le .00348`$, then $`F_*`$ is the only first-order stationary point. The second assertion also excludes stationary points with $H>0$ in that range. The sufficient conditions follow from $`s\le e^{2(L+P)}-1`$.

## 1. Measures of the steps on the two sides

If $`s\le.0015`$, then $`L+P\le s/[2(1-s)]<.001`$, so the [earlier local theorem](../../ratio_swell/global/README.en.md) applies. Indeed, $`2L\le e^{2L}-1`$ and $`2P\le(1-e^{-2P})/(1-s)`$. Henceforth assume $`.0015\le s\le.066`$. Since $L,P<.1$, we can use the [endpoint replacements](../../ratio_reef/comparison/README.en.md). Make the right tail constant, normalize to $F(a)=1$ and set the exponent on the left interval $(0,t)$ to $`\beta`$. Call the resulting profile $`F_0`$. If $`H[F]\le0`$, then $`H[F_0]\le0`$. First-order stationary points already have this form by the [extension from the origin and the sign on the tail](../../ratio_reef/comparison/stationary.en.md). Here $`F_0(t)=e^{P-L}(u/t)^\beta>4`$.

Match the multiplicative factors at the origin and write

$$
 \widetilde F=e^{L-P}F_0=F_*\sqrt{1+s h},\qquad
 h(x)=\int \sigma_r h_r(x)\,d\mu(r),\quad h_r(x)=\mathbf1_{r<x}
$$

Use $`\sigma_r=1`$ for $t<r<u$ and $`\sigma_r=-1`$ for $u<r<a$. The probability measure $`\mu=|dh|`$ assigns mass $`\ell=(e^{2L}-1)/s`$ to the left and $`1-\ell`$ to the right. The function $h$ increases from $0$ to $`\ell`$, then decreases to $`2\ell-1`$. If $`M\ge\max(\ell,1-\ell)`$, both $`|h|`$ and the difference between the maximum and minimum of $h$ are bounded by $M$.

In the [expansion about the reference profile](../../ratio_reef/comparison/method.en.md), take $m$ equal to $s$ and retain the notation $`A,C,z,\lambda,D,R,c,d`$ from that section. To distinguish the Laplacian from the exponent deficit $L$, denote it by $`\mathcal L`$. Write $`P_*=F_*^2`$ for the squared amplitude and $U$ for the operator of the quadratic form with three factors. Set $`a_h=\int P_*h/A`$. Since $`H[F_*]=0`$, the linear term for a step, including the endpoint contribution, is $`-S_*(r)/2`$. We obtain

$$
\begin{aligned}
 H[\widetilde F]&=sJ+s^2 q(s),\qquad J=\tfrac12\int |S_*(r)|\,d\mu(r),\\
 q(s)&=q_{\rm dir}+d\frac{c+s j}{1+s a_h}
    +\langle R+s R_2,w\rangle-\langle w,\widetilde U w\rangle,\qquad
 w=(\mathcal L+s\mathcal L_h)^{-1}D.
\end{aligned}\tag{1}
$$

The [sensitivity enclosure](../../ratio_reef/comparison/balanced.en.md) determines the sign of $`S_*`$. To compute $`q_{\rm dir}`$, hold $z$ fixed, including its endpoint value, and integrate each three-factor term in $H$ after multiplying it by

$$
 \kappa=\frac{\prod_{k=1}^3\sqrt{1+s h_k}-1-\tfrac{s}{2}\sum_{k=1}^3 h_k}{s^2}.
$$

We obtain $j$ by applying the same factor to the integrand of $I/A$. The remainder in the expansion above is $`R_2=(\widetilde R-sR)/s^2`$.

## 2. Quadratic terms from the three factors

Sort the three arguments in decreasing order. For $B$ the arguments are $1,x,1-x$. For the other terms they are $d,v,d+v$ with $`d+v\le1`$. For $W$ cancel the common part of the two antiderivatives. The smallest argument is at most $.5$, so $`0\le h_3\le\delta=\mu(r<.5)`$. Setting $`h_3=0`$ first gives

$$
 \kappa_0=-\frac{(h_1-h_2)^2}{4(1+s(h_1+h_2)/2+\sqrt{(1+s h_1)(1+s h_2)})},
 \qquad |\kappa_0|\le .135(h_1-h_2)^2 .
$$

The partial derivative with respect to $`h_3`$ satisfies

$$
 \frac{\sqrt{(1+s h_1)(1+s h_2)/(1+s h_3)}-1}{2s}
 \in[-(1-\ell/2)/2,\ \ell/2].
$$

The lower bound follows from $`h_i\ge-(1-\ell)`$ and $`(1+s h_3)^{-1/2}\ge1-s\ell/2`$. Hence $`|\kappa|\le .135 M^2+\delta/2`$. The positive and negative parts of the reference expression each have total mass less than $2.69$ by [§2 of the earlier comparison](../../ratio_reef/comparison/method.en.md). When restoring the smallest argument, we can therefore bound the loss for each step at $r<.375$ by $`2.69(1/2+\ell/4)<2.02`$.

For a step at $`.375\le r<.5`$, the bound $.75$ suffices. Indeed, only the region where even the smallest argument is at least $.375$ contributes. We have $`F_*(.375)^2<1.35`$. The function $`Z=z-z(1)\ge0`$ is nonincreasing and $`\int Z<.554`$, so $Z(.375)<1.48$. The contribution from $B$ is at most $`.125\cdot1.35`$. In the remaining terms the domain $`d,v\ge.375,\ d+v\le1`$ has area $1/32$ and $`F_*(d+v)=1`$. The combined contribution of $T,E$ is at most

$$
 1.35\left((2+2\cdot .625)\cdot1.48/32+.625\cdot .25\cdot .554\right)
$$

In the last term we integrated $Z(1-d-v)$ first. For $W$, when $x<y=x+d$ we have $`(\Delta z)^2\le Z(x)^2`$, and the integral of the absolute value is at most $`2\cdot1.35\cdot3.24/32`$. Multiply the sum by the derivative bound $.5$.

Let $`C_r^+`$ bound the positive mass of the reference expression for which the two largest arguments straddle the step at $r$. The difference $`h_1-h_2`$ equals the left mass between these arguments minus the right mass between them. In the square, the cross term between the two sides is nonpositive. On each side, the squared interval mass is at most the product of the total mass on that side and the interval mass. Taking $i,j$ independently from $`\mu`$ therefore gives

$$
 q_{\rm dir}\ge-\mathbb E_{i,j}
 [b_i+.135 C_i^+\mathbf1_{\sigma_i=\sigma_j}],\quad
 b_i=2.02\mathbf1_{i<.375}+.75\mathbf1_{.375\le i<.5}.
 \tag{2}
$$

## 3. Signed cross terms accounting for the error in the principal solution

Set $`\|v\|_{\mathcal L}^2=\langle v,\mathcal L v\rangle`$ and denote the dual norm on the mean-zero subspace by $`\|\cdot\|_*`$. Since $`\mathcal L\ge1`$, we have $`\|\cdot\|_*\le\|\cdot\|_2`$. The [mixed-term bound](../../ratio_swell/global/hessian.en.md) and the [reference operator comparison](../../ratio_reef/comparison/method.en.md) give

$$
 \|\widetilde U\|_{\mathcal L\to *}\le .715(1+sM)^{3/2}<.8,\qquad
 \|\widetilde U-U\|_{\mathcal L\to *}\le1.12sM.
$$

The second inequality uses the bound $(1+sM)^{3/2}-1$ for the variation of the three-factor product. Set $`\kappa_i=.135 M^2+.5\mathbf1_{i<.5}`$. The quantities $`D_i,R_i,c_i,d_i`$ correspond to the unsigned steps $`h_i`$, so $`\mathbb E\sigma_i D_i=D`$ and similarly for the other terms. With $V=sM$ we obtain

$$
 |j|\le.532\mathbb E\kappa_i,\qquad
 \|R_2\|_*\le\mathbb E B_i,\quad
 B_i=7.41\kappa_i+\frac{2.92}{1-V}\left((1+V)\,.532\kappa_i+M|c_i|\right).
$$

Indeed, $`1.45+3\cdot1.05+2\cdot.82\cdot1.71<7.41`$, and the remaining reflected term is $`P_*[j(1+s h)+c(h-a_h)]/(1+s a_h)`$. Here $`|h-a_h|\le M`$.

For each step, the [interval checks](cells.en.md) use a mean-zero trial function $`w_i`$ to certify the following bounds and enclose the last inner product.

$$
 \|D_i-\mathcal Lw_i\|_2\le\epsilon_i,\quad
 \|w_i\|_{\mathcal L}\le m_i,\quad
 \|R_i-2Uw_i\|_2\le r_i,\quad
 K_{ij}=\langle R_i-Uw_i,w_j\rangle
$$

Set $`w_0=\mathbb E\sigma_i w_i`$. For $`\mathcal L_{h_i}`$ in the $`\mathcal L\to *`$ norm and for $`|a_{h_i}|`$, respectively, use the upper bounds

$$
 \eta_i=\begin{cases}1&i<.5,\\ \min(1,1.71(1-i)P_*(i))&i\ge.5,\end{cases}\quad
 A_i=\min(1,(1-i)P_*(i)/1.56)
$$

Here $i$ is the cut coordinate. Use the left endpoint of each band of the measure when computing its upper bound. For $`i\ge.5`$, the left and right intervals have disjoint interiors. The diagonal row sum of the kernel is at most $`(1-i)P_*(i)`$. The off-diagonal part consists of two mutually transposed integral operators connecting the left and right intervals. Its norm is bounded by the Hilbert–Schmidt norm on one triangular region, $`(1-i)P_*(i)/\sqrt2`$.

Define

$$
\begin{aligned}
 p_i&=\begin{cases}Mm_i & M\le .6875,\\
 (1.25\eta_i^2+m_i^2/1.25)/2 & M>.6875,\end{cases}
 & e_i&=\frac{\epsilon_i+s p_i}{1-V},\qquad
 g_i=(.5 A_i^2+2|c_i|^2)/2 .
\end{aligned}
$$

In fact, both $`M\mathbb E m_i`$ and $`\mathbb E\eta_i\mathbb E m_i`$ bound $`\|\mathcal L_h w_0\|_*`$ from above. Hence $`\mathbb E p_i`$ is also an upper bound. It follows that $`\|w-w_0\|_{\mathcal L}\le\mathbb E e_i`$. We also have $`|a_h c|\le\mathbb E g_i`$. We use these absolute-value bounds only for higher-order corrections.

Substituting $`w=w_0+(w-w_0)`$ into (1) and combining with (2) yields $`q(s)\ge-\mathbb E_{i,j}D_{ij}`$, where

$$
\begin{aligned}
 D_{ij}={}&-\sigma_i\sigma_j(K_{ij}+c_i d_j)
 +b_i+.135 C_i^+\mathbf1_{\sigma_i=\sigma_j}\\
 &+\frac{s(g_i+.532\kappa_i)|d_j|}{1-V}
 +s B_i m_j+1.12 V m_i m_j\\
 &+(r_i+sB_i+2.24 V m_i)e_j+.8 e_i e_j .
\end{aligned}\tag{3}
$$

In particular, we retain the signs of $`K_{ij}`$ and $`c_i d_j`$. The boundedness of the steps and the uniform integral and norm bounds above justify interchanging all superpositions.

## 4. Allocating the sensitivity gain separately on each side

The [proof of the lower sensitivity bound](../../ratio_reef/comparison/balanced.en.md) gives, for $`x=|y-u|\le.1`$,

$$
 |S_*(y)|\ge 1.67 x + c x^2-.000023,\qquad
 c=4\ (y<u),\quad c=-5\ (y>u).
$$

For $`x\ge.1`$, the lower bounds are $.20$ on the left and $.10$ on the right. To obtain the stronger left bound, we checked the same cumulative sums over $[t,1160/2048]$.

On each side separately, order the cuts by increasing distance from $u$ and let $z$ denote the cumulative mass on that side. The ratio of squared amplitudes at $u$ is $`1+s\ell`$. After moving outward through cumulative mass $z$, the ratio is $`1+s\ell-sz`$. The logarithmic change in this ratio is at most $`2\beta|d\log y|`$. Thus with $`v=sz/(1+s\ell)`$ and $`k=1/(2\beta)`$ we have

$$
 x\ge u[1-(1-v)^k]\quad\text{left},\qquad
 x\ge u[(1-v)^{-k}-1]\quad\text{right}.
$$

These bounds apply even across intervals of zero density. We have $`uk>1.45,\ 2.17<k<2.18`$. For $`s\in[h,S]`$ and $`\ell\le p`$, second-order Taylor bounds give the following lower bounds for $x/s$ on the left and right respectively.

$$
 G_L=\frac{1.45z}{1+Sp}(1-.59Sz),\qquad
 G_R=\frac{1.45z}{1+Sp}\left(1+\frac{1.58hz}{1+S}\right).
$$

Use $p=1$ when the left side carries more mass and $p=.5$ when the right side carries more.

Choose the caps $`c_L=1.75,\ c_R=1.5`$ and estimate the part of $J/s$ corresponding to $`\min(|S_*|/s,c_{\rm side})`$. For the masses $`v_0=\ell,1-\ell`$ on the two sides, respectively, this part is bounded below on each side by

$$
 \tfrac12\int_0^{v_0}\min(c_{\rm side},[1.67G+c'G^2-.000023/h]_+)\,dz,
 \qquad c'=4h,\ -5S
$$

The quadratic is increasing for $`x\le.1`$, and outside that range $`Sc_{\rm side}`$ is at most the corresponding lower bound. The integrand is also nondecreasing for $`0\le z\le1`$. To use the remaining sensitivity, symmetrize (3) and subtract the following amount for each coordinate.

$$
 \tfrac14[|S_*(i)|/S-c_{\rm side}]_+
$$

The lower bounds on sensitivity in each interval come from the function `side_weights` in the [earlier cumulative-sum check](../../ratio_reef/comparison/check.py).

Write $`D_{LL},D_{LR},D_{RR}`$ for the corrected maxima for left–left, left–right and right–right pairs. From the sum of the two integral lower bounds, subtract

$$
 D_{LL}\ell^2+2D_{LR}\ell(1-\ell)+D_{RR}(1-\ell)^2
$$

This gives a lower bound for $`H[\widetilde F]/s^2`$. The [verification program](verify.py) divides the range of $`\ell`$ into 2,048 equal subintervals. For each subinterval it rounds $M$ up in increments of $1/32$ to cover the entire subinterval. For the integrals it uses left-endpoint sums with step $1/2048$ and rounds the upper limit of integration down. As the [record](results.txt) shows, the lower bound exceeds $.008$ on every $s$ interval. This excludes every candidate satisfying $`H[F]\le0`$ in the range under consideration.
