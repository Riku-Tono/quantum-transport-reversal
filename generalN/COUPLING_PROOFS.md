# How the finite-chain threshold reduces to a continuum problem

[General chain lengths](README.md) · [Finite-to-continuum comparison](ratio_crest/upper/cutoff.en.md) · [Positivity at 0.228](ratio_peak/positive/README.en.md) · [Derivative estimate](ratio_peak/slope/README.en.md)

This guide covers three steps completed by 29 December 2026. The numerical lower bound below records that stage of the proof. See the [project overview](../README.md) for subsequent bounds. The links to the detailed derivations give the auxiliary estimates and the accompanying programs.

Two different events occur at the critical exponent. The minimum of the continuum functional reaches zero. **Every finite chain still has a strictly positive coefficient at that exponent.** A positive correction from the first lattice cell explains how those statements can coexist.

## The quantity being bounded

Let $`n=N-1\ge2`$. Write $`\mathcal F_b`$ for the positive sequences that satisfy

$$
\left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1
\qquad (j\ge1).
$$

For the [transport coefficient](general_coupling/audit/README.en.md) $`c_N[f]`$, define

$$
\begin{aligned}
\rho_n&=\frac1n\sum_{j=1}^n\left(\frac{f(j)}{f(n)}\right)^2,
& H_n&=\frac{\rho_n^2 f(n)c_N[f]}{2n},\\
b_{\rm sup}&=\sup\{b\ge0:\ c_N[f]>0\ \text{for all }N\ge3,\ f\in\mathcal F_b\}.
\end{aligned}
$$

There is no restriction on the number of changes of slope. Log-convexity is unnecessary. The continuum class $`\mathcal A_b`$ consists of positive profiles with $F(1)=1$ and $`1\le F(x)/F(y)\le(y/x)^b`$ for $`0<x\le y\le1`$. Equivalently,

$$
\log F(x)=\int_x^1\alpha(t)\,\frac{dt}{t},\qquad 0\le\alpha(t)\le b\quad\text{almost everywhere}.
$$

Let $`m_\infty(b)=\min_{\mathcal A_b} H[F]`$ and let $`b_\infty`$ be its first zero. The [compactness and convergence argument](ratio_wave/global.en.md) gives existence, continuity, $`b_\infty<0.23`$ and $`b_{\rm sup}\le b_\infty`$. The three steps here give

$$
\begin{aligned}
b_{\rm sup}&=b_\infty,\qquad c_N[f]>0\quad(f\in\mathcal F_{b_\infty},\ N\ge3),\\
H_n&>10^{-3},\qquad c_N[f]>0.000591872\,n/f(n)\qquad(0\le b\le0.228),\\
b_{\rm sup}&>0.228+\frac1{241127}=\frac{13744489}{60281750}>0.228004147192143559.
\end{aligned}
$$

None of these steps selects a globally optimal breakpoint profile.

### The continuum functional

All unqualified integrals are on $(0,1)$. Write $P=F^2$, $`A=\int P`$, $`d=|x-y|`$, $Rv(x)=v(1-x)$ and $`\Delta v=v(x)-v(y)`$. Define $`L_Pv(x)=\int P(d)\Delta v\,dy`$ and solve $`L_Pz=P-A`$ with $`\int z=0`$. For $x<y$, set

$$
\begin{aligned}
G_d(p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\\
T(x)&=F(1-x)G_{1-x}(x),\qquad I=\int T,\qquad
B_{\rm out}=\tfrac12\int F(x)F(1-x)\,dx,\\
W(x,y)&=F(d)\big[G_d(1-y)-G_d(x)\big],\\
e(x)&=F(x)\int (y-x)F(d)F(y)\,dy,\qquad
Q(v,w)=\int_{x<y}W(x,y)\Delta v\,\Delta w\,dx\,dy.
\end{aligned}
$$

Extend $W$ by symmetry. The [continuum formula, §2](ratio_wave/variation/README.en.md) becomes

$$
H[F]=B_{\rm out}+\langle T,z-z(1)\rangle
       +\langle e,2z-Rz\rangle-Q(z,z).
$$

## 1. Why the first lattice cell matters

For $`0.226\le b\le b_\infty`$, put $h=1/n$ and $`\tau=f(1)/f(n)`$. Interpolate $F(jh)=f(j)/f(n)$ linearly in log–log coordinates. On $0<x<h$, choose $`F(x)=\tau(h/x)^b`$. This leaves every sampled value unchanged and gives $`F\in\mathcal A_b`$. Let $`F_h(x)=F(h\lceil x/h\rceil)`$. Then $`\int F_h^2=\rho_n`$. The normalization of $`H_n`$ uses the fact that $`c_N`$ is homogeneous of degree $-1$ in the amplitudes.

The correction in the [transfer formula](ratio_crest/upper/transfer.en.md) has a definite sign. In fact $`I\ge1/2`$ by comparison with $F=1$, and $`A\le1/(1-2b)<1.852`$. Since $`F\ge F_h`$, the first cell alone gives

$$
\frac{I}{A^2}>0.145,\qquad
\int(F^4-F_h^4)\ge h\tau^4\left(\frac1{1-4b}-1\right)>9h\tau^4.
$$

The sharper estimate needed here is

$$
\left|H_n-H[F]-\frac I{A^2}\int(F^4-F_h^4)\right|
\le h\tau^2(30000+24\tau),\qquad h\le1/4.
$$

**Separating the singular part.** Use $`\delta`$ for a lattice value minus its continuum counterpart, $s=2b$, $a=1-s$, $`\eta=h\tau^2`$ and $`P_h=F_h^2`$. The lattice Laplacian uses $`P(\max(h,|X-Y|))`$ with $X,Y$ the right endpoints of the cells. Let $K$ be the integral operator with kernel $P(d)$ and $m=K1$. The mean-zero lattice solution is $`z_h`$. Subtracting its equation from the continuum equation and rearranging gives

$$
v=\delta z-\delta P/A,\qquad
L_Pv=(1-m/A)\delta P+K\delta P/A-\delta A-(\delta L)z_h.
$$

The first-cell integrals $`\int_0^h F^j=h\tau^j/(1-jb)`$ for $jb<1$ and a shift by one cell give $`\|\delta P\|_1\le2\eta`$ and $`\|\delta L\|_{2\to2}\le16\eta`$. On $`x\ge h`$, $`|\delta P|\le s\tau^2h/x`$. Together with the first cell this yields

$$
\|x^a\delta P\|_2^2\le\tau^4
\left(\frac{h^{1+2a}}{1+2a-2s}+\frac{s^2h^2}{1-2s}\right)<9\eta^2.
$$

Use $`0\le m-A\le2x^a`$ and the inverse norm at most one on mean-zero functions. Including the mean of $v$ gives $`\|v\|_2\le88\eta`$ and $`\|\delta z\|_1\le90\eta`$. The endpoint equation, split at $1/2$, gives $`|\delta z(1)|<1350\eta`$.

**Recovering the sign.** The diagonal of $Q$ contains $`\mu(x)=\int W(x,y)\,dy`$, with $`\mu(0)=I`$. The identity

$$
z_h^2-z^2-\frac{P_h^2-P^2}{A^2}
=2(z-P/A)\frac{\delta P}A+v(z_h+z+\delta P/A)
$$

isolates the only fourth-power term. The minus sign on $Q$ in $H$ turns it into the positive correction above. Replacing $`\mu`$ by $I$ there costs at most $`40\|P\|_2\|x^a\delta P\|_2\le480\eta`$ before division by $A^2$.

For the other kernels, the lattice version of $F(d)$ is zero on the diagonal. Its maximum row error in $L^1$ is at most $`6h\tau`$. In a product with a second distance kernel, split the integral at distance $h$ from the second center. Cauchy–Schwarz on the short interval gives a total error bound of $`13\eta`$ for a continuum second factor and $`6\eta`$ for a lattice factor. This gives $`\|\delta W\|_{\mathrm{rows},1},\|\delta T\|_1\le130\eta`$. The [full accounting, §§2.2–2.4](ratio_crest/upper/cutoff.en.md) also includes the shift in the discrete endpoint equation.

| Contribution | Absolute error divided by $`\eta`$ |
|---|---:|
| $`B_{\rm out}`$ | $10$ |
| Entrance term with $T$ | $`130\cdot100+2\cdot88+1.3\cdot8+2\cdot1350`$ |
| Linear term with $e$ | $`300+540+20\tau`$ |
| Quadratic remainder | $`260\cdot16+3\cdot8\cdot90+2(68\cdot2+88\cdot12)+480`$ |
| Endpoint shift | $`6\cdot200+6\cdot4\cdot3+2.6\tau`$ |
| Total | $`27192.4+22.6\tau`$ |

**Combining the two amplitude ranges.** If $`\tau\ge180`$, then $`\tau\le n^b`$ implies $`n\ge4`$. The polynomial below is increasing from $7962$ at $180$, so

$$
H_n>H[F]+h\tau^2(0.145\cdot9\tau^2-30000-24\tau)
\ge H[F]+7962h\tau^2.
$$

This comparison holds before using the sign of $H[F]$. For $`b\le b_\infty`$ that sign is nonnegative. For $`\tau\le180`$ the [bounded-ratio proof](ratio_crest/cap/README.en.md) gives $`H_n>1/1000`$ through $b=0.23$. The [earlier positivity result](ratio_surf/positive/README.en.md) covers $`b\le0.226`$. These cases include $`b=b_\infty`$ itself. Combined with the reverse bound from the continuum analysis, this proves equality and attainment of $`b_{\rm sup}`$.

## 2. Certifying positivity at 0.228

Take $b=57/250$, $s=2b$, $k=P$, $`\rho=A`$ and $Z(x)=x^s k(x)$. The two monotonicities, $k$ nonincreasing and $Z$ nondecreasing, allow a bound on a whole class of profiles from a few point values. The certificate proves $H[F]>1/1000$ on that class. Section 1 then gives the same bound on each finite lattice. Since $`\rho_n\le1/(1-2b)`$, the factor in the bound for $`c_N[f]`$ is $2(1-2b)^2/1000=0.000591872$. Inclusion of the admissible classes covers all smaller exponents.

### From an integral equation to cuts

The [adjacent-difference comparison, §2](ratio_surf/positive/README.en.md) gives, in the lattice limit,

$$
z(x)-z(y)\ge\frac{25}{64}\big(k(x)-k(y)\big),\qquad 0<x<y<1.
$$

The constant uses $2(1/2)^{1-s}/(1-s)<64/25$. Take an almost everywhere convergent subsequence of the $L^2$ limit and then use continuity away from zero. Write $`\nu=-dz`$ and $`\eta_k=-dk`$ for the two positive measures. For cuts $x,t$, integrate $k(q-p)$ over $`0<p<\min(x,t)`$ and $`\max(x,t)<q<1`$ to obtain $M(x,t)$. Define

$$
A_c(x)=\int\big(\min(x,t)-xt-M(x,t)/\rho\big)\,\eta_k(dt).
$$

Integrate the equation for $z$ up to $t$. Represent each difference $z(p)-z(q)$ by the mass of $`\nu`$ between $p$ and $q$. The resulting identities are

$$
\begin{aligned}
\int_0^t(k-\rho)&=\int M(x,t)\,\nu(dx),\\
\langle z,L_kz\rangle&=\frac{\operatorname{Var}(k)}{\rho}+\int A_c\,d\nu,
\qquad \operatorname{Var}(k)=\int(k-\rho)^2.
\end{aligned}
$$

For the second identity, integrate the first against $`\eta_k`$ to obtain $`\operatorname{Var}(k)`$, and use the kernel $`\min(x,t)-xt`$ for the covariance of $z$ and $k$. The products of differences are nonnegative and the integrals finite by $L^2$ integrability.

Let $J(x)$ integrate $(q-p)F(q-p)F(p)F(q)$ over $p<x<q$. For $J^r$ reflect $(p,q)$ to $(1-q,1-p)$ in the integrand. Write $`T_c(x)=\int_0^x T(y)\,dy`$. Adding and subtracting any multiple $`c_\ast`$ of the energy yields

$$
\begin{aligned}
H&=B_{\rm out}-\frac{c_\ast}{\rho}\operatorname{Var}(k)
+\int(2J+J^r+T_c-c_\ast A_c)\,d\nu+\mathcal D,\\
\mathcal D&=\int_{p<q}\big(c_\ast k(q-p)-W(p,q)\big)
                       (z(p)-z(q))^2\,dp\,dq .
\end{aligned}
$$

### Bounding a box of profiles

Use $L=1024$, $`\delta=1/L`$, $Y=17/32$ and $`T_0=1/4`$. In program order the four positions are $`(v_1,v_2,v_3,v_4)=(\delta,Y,T_0,D)`$, where $`D=w_3/32\ge Y`$. Before a fourth point is needed, $D=Y$. Enclose $`Z(v_i)`$ by $`[\ell_i,u_i]`$ in units of $10^{-3}$. Monotonicity gives

$$
L_0(x)=\max\left(1,\max_i\ell_i\max(x,v_i)^{-s}\right)
\le k(x)\le\min\left(x^{-s},\min_i u_i\min(x,v_i)^{-s}\right).
$$

For the upper cut kernel $U$, omit the constraint at $`v_1`$ from the upper envelope. For fixed $t$, the kernel $`M_U`$ built from $U$ is convex on either side of $t$. Chords between upper bounds at nodes enclose it from above. See the [inner cut refinement](ratio_peak/positive/inner.en.md).

Use right-end and midpoint lower bounds $`f_i,g_i`$ for $`\sqrt{L_0}`$ on cell $i$. Round powers down in units of $10^{-8}$ and amplitudes down in units of $1/1280$. Convexity within each cell makes $`g_i`$ a lower bound on the cell average. Round $`\max(1,0.9999 f_i^2)`$ down to units of $10^{-5}$ to get $w$. Repeat without $D$ to obtain $`w_0`$ and round $`\int w_0`$ down to get $`A_0`$. Omitting $D$ in this last step preserves the denominator correction below.

### Using the full length of each row

Write $`N_0(z_0)=\int_{z_0}^1 F(t)G_t(1-t)\,dt`$ and $`D_0(z_0)=\int_{z_0}^1 k(t)\,dt`$. Define

$$
\begin{aligned}
d_0&=\int_Y^1(k-w_0),\qquad \gamma=8/25,\\
\Psi&=\int_{5/32}^Y0.7(x-5/32)(u_2 x^{-s}-k(x))\,dx,\\
E(z_0)&=\min\{0.19(z_0-0.065)_+,0.065,0.24(1-z_0)\}.
\end{aligned}
$$

For an applicable [coefficient row](ratio_peak/positive/coefficients.csv) $`(1000u,1000\ell,10^6 C)`$ with $`u\ge u_2`$ and $`\ell\le\ell_1`$, the [triangle calculation](ratio_peak/positive/triangle.py) proves

$$
\begin{aligned}
C'&=C-\max(0,0.021-0.105(u-\ell))(u-u_3),\\
N_0(z_0)&\le(C'+\gamma d_0-\Psi)D_0(z_0)-E(z_0).
\end{aligned}
$$

The improvement uses level sets of $u-Z(x)$. For heights up to $`u-u_3`$ the right endpoint reaches at least $`T_0`$. Restricting the maximum of the corresponding prefix sums to those endpoints gives the subtraction in $C'$. The [endpoint audit](ratio_peak/positive/audit.py) and the [row argument, §3](ratio_peak/positive/README.en.md) extend the interior comparison to both ends.

Let $`\bar c`$ be the minimum applicable $C'$ rounded up to thousandths. Use it only if $`\bar c<c_{\rm ref}`$ and $`\gamma A_0\le\bar c`$, where $`c_{\rm ref}`$ is the [reference row bound](ratio_peak/positive/rowref.py). Then

$$
c_\ast=\min(c_{\rm ref},\bar c+\gamma d_0-\Psi),\qquad
c_0=\bar c-0.091(u_2-\ell_1)\le c_\ast.
$$

An [upper bound on the penalty](ratio_peak/positive/extra.py) for $`\gamma d_0`$ supplies $`c\ge c_\ast`$ after capping at $`c_{\rm ref}`$. Retain $E$ only if the rounded test penalty plus $`\bar c`$ is at most $`c_{\rm ref}`$. In the reference-only case use $`c_0=c_\ast=c=c_{\rm ref}`$ and omit $`d_0,\Psi,E`$.

For a fixed starting point $p$, set $h=1-p$, $m=2-3b$ and $d=q-p$. Apply $`F(ht)\le h^{-b}F(t)`$ to three factors. The resulting decomposition is

$$
\begin{aligned}
c_\ast k(d)-W(p,p+d)\ge{}&
c_0(1-h^m)k(d)+F(d)G_d(p)\\
&+c_0h^m\big(k(d)-k(d/h)\big)\\
&+h^m\big(c_\ast k(d/h)-F(d/h)G_{d/h}(1-d/h)\big).
\end{aligned}
$$

The first two lines are nonnegative. For $`p>\delta`$ use a lower bound $`\omega`$ on them and the [tangent inequality](ratio_peak/positive/tangent.py) $`\omega(\Delta z)^2\ge2\omega t\Delta z-\omega t^2`$ on each rectangle. The last line may change sign, but its integral from any $d'$ to $h$ is at least $h^{m+1}E(d'/h)$, or zero when the margin is omitted. The weight $(z(p)-z(p+d))^2$ is nondecreasing in $d$. Stieltjes integration by parts and the $25/64$ comparison recover the [additional lower bound](ratio_peak/positive/margin.py) $`\int R_E(q)\nu(dq)`$ with

$$
R_E(q)=\frac{50}{64}\int_\delta^q (1-p)^3
 E\!\left(\frac{q-p}{1-p}\right)[w(p)-U(q)]_+\,dp .
$$

The [short-row estimate](ratio_peak/positive/short.en.md) handles $`p\le\delta`$ separately. It uses the direct quadratic contribution only while the coefficient is provably positive, and the suffix bound thereafter.

### The contradiction certified by the weights

For a cut on a cell boundary, two cells $i<j$ contribute at least $`L^{-3}(j-i-1/4)f_{j-i+1}g_i g_j`$ to $J$. The amplitude-weighted position within a cell, measured in cell widths, lies between $(1-b)/(2-b)>1/4$ and $1/2$. This proves the distance bound. Reverse the midpoint factors for $J^r$. For $2J$ alone, reserve the first-cell excess above $`f_1`$ for a separate positive term. Inside each cell, concavity of the cut integral follows from $`(dF(d))'\ge(1-b)F(d)`$ and $`-bF(x)/x\le F'(x)\le0`$ almost everywhere. Linear interpolation of endpoint lower bounds therefore suffices. The [positive terms, §5](ratio_peak/positive/README.en.md) include the cell sums for $`T_c`$ and the reflected factors in $`B_{\rm out}`$.

Nonnegative dual weights turn the cut bounds into a constant $`B_0`$ and a linear lower bound $`\int Vk`$. The [distance refinement](ratio_peak/positive/refine.py) treats the slack $U-k$ and the correction from $`\Psi`$ separately. Suppose $`H\le1/1000`$. If $`D_1\le B_0+\int Vk-1/1000`$, then $`P_0=\max(0,D_1)/c\le\operatorname{Var}(k)/\rho`$. For $`0\le g\le\bar cP_0/A_0`$, the inequalities $`\rho-A_0\ge d_0`$ and $`\gamma A_0\le\bar c`$ give

$$
\frac{c_\ast}{\rho}\operatorname{Var}(k)
\le\frac{\bar c}{A_0}\int(k-A_0)^2-g(\rho-A_0-d_0)-P_0\Psi .
$$

Use the three-position $`w_0`$ for the denominator correction and the four-position $w$ for the cell ranges. Below $2^{-20}$ integrate the power bounds analytically. Split each of the remaining 20 dyadic bands into 2048 intervals. On $`[\delta,1/8]`$ take the tighter of independent interval bounds and the [secant bound, §4](ratio_break/large/README.en.md) from monotonicity of $Z$.

The [saved replay](ratio_peak/positive/replay.txt) covers 21 closed ranges of $Z(Y)$ and 19,887 terminal boxes. Of these, 33 were empty and 18,560 used a split at the fourth point. Both children retain their common boundary. When first selected, $D$ is fixed for all descendants and its admissible range is rounded outwards from

$$
\max(\ell_2,D^s)\le Z(D)\le \min(1,u_2(D/Y)^s).
$$

Each nonempty row stores 73 dual weights scaled by $10^8$. Numerical linear algebra may propose them. The [verifier](ratio_peak/positive/verify.py) checks nonnegativity and the dual inequalities at every node using integer arithmetic, then makes the final comparison with rational numbers. The smallest floor of $10^8$ times the **conditional** lower bound was $100005$, exceeding $100000$. This contradicts the starting assumption in every nonempty box. The unconditional conclusion is $H>1/1000$.

## 3. Moving the exponent to the right

Fix any $`\ell`$ with $`\ell(1)=0`$ and $`0\le\ell(x)-\ell(y)\le\log(y/x)`$ for $`0<x<y\le1`$. Write $`F_b=\exp(b\ell)`$. Varying $`\ell`$ over this fixed class parametrizes the entire admissible class at each positive $b$. A bound uniform in $`\ell`$ therefore passes to the minimum without differentiating an optimizer.

Take $`b_0=0.228`$, $`b_1=0.2281`$, $`s_0=2b_0`$, $`s=2b_1`$, $a=1-s$, $r=1-2s$, $`q=1-b_1`$, $t=s/a$ and $c=3.69$. Set $`U=(2\ell-c)P`$, $`L=L_P`$ and $`\mathcal K=L_U`$. Solve on the mean-zero space

$$
Lu=U-\int U,\qquad Lw=\mathcal K z.
$$

Differentiate $Lz=P-A$. The terms proportional to $c$ cancel, leaving $`\dot z=u-w`$. With $`\|z\|_L^2=\langle z,Lz\rangle`$ and $`D=2/(s_0(1-s_0))-c`$, the [interval-average estimates](ratio_crest/sensitivity/lower.en.md) give

$$
\begin{aligned}
\|z\|_2^2\le\|z\|_L^2&\le Z^2=t^2a(1/r+t/(r+a)),\qquad
\|P-A\|_2/A\le k=s/\sqrt r,\\
\langle z,Lu\rangle&\le M=t^2a\left[2/r^2+D/r+t\left(2/(r+a)^2+D/(r+a)\right)\right].
\end{aligned}
$$

Keep $T$ together with the endpoint identity $`Aw(1)=(\mathcal K z)(1)+\langle RP,w\rangle`$. Apply the [row bound](ratio_crest/caprow/README.en.md) to $Q(z,u)$. With $`\dot Q`$ denoting the derivative of the kernel alone,

$$
\begin{aligned}
-\dot H\le{}&1.21M+|\dot Q(z,z)|+2|Q(z,w)|\\
&+\langle T-(I/A)RP+2e-Re,w\rangle-(I/A)(\mathcal K z)(1).
\end{aligned}
$$

**Kernel and endpoint.** For $`X=-\log d`$, monotonicity in $`\ell(d)`$ gives

$$
0\le U(d)+c\le \rho(d)=c+(2X-c)d^{-s_0}+2(s-s_0)X^2d^{-s}.
$$

The bound uses the smaller exponent for a negative coefficient and $`d^{-s}-d^{-s_0}\le(s-s_0)Xd^{-s}`$ for a positive one. The nonincreasing convex function $`\rho`$ vanishes at $1$. Its extension by zero has a positive semidefinite integral kernel by the triangular-kernel decomposition. Thus on the mean-zero space

$$
\begin{aligned}
R_0&=\int\rho=\frac2{(1-s_0)^2}-\frac c{1-s_0}+c+\frac{4(s-s_0)}{a^3}<c,\\
0&\le\mathcal K+c\,\mathrm{Id}\le L_\rho\le2R_0\,\mathrm{Id},\qquad
\|w\|_2\le\|w\|_L\le W_0=cZ.
\end{aligned}
$$

At the endpoint, $`z(1)\ge1-A`$ and monotonicity gives $`z(1-d)-z(1)\le t/(1-d)`$. Only $U(d)>0$ can give a negative contribution to $`(\mathcal K z)(1)`$, so $`d<d_0=\exp(-c/2)`$. The limit of the first row gives $`I/A\le0.605`$. Hence

$$
-(I/A)(\mathcal K z)(1)\le W_1=\frac{0.605\,Jt}{1-d_0},
\qquad J=\int_0^1 d^{-s}(2X-c)_+\,dd=\frac2{a^2}e^{-ac/2}.
$$

**Reflection and the mixed term.** Both $T$ and $RP$ are nondecreasing, so $`\langle T,RP\rangle\ge IA`$. With $V=1/q-q/(1+q)$, use $`I\le I_0=V/q`$ and $`\|T\|_2\le T_0=\sqrt{1/a-1/(a+1)}/q`$. The positive and negative parts of $e/F$ are bounded by $(1-x)^{1+a}/(1+a)$ and $Vx^{1+a}$ respectively. Squaring and integrating gives

$$
\begin{aligned}
\|e\|_2^2&\le E_0^2=\frac6{a(1+a)^3(2+a)(3+a)}+\frac{V^2}{3+2a-s},\\
\|T-(I/A)RP+2e-Re\|_2&\le F_0=\sqrt{T_0^2+(k^2-1)I_0^2}+3E_0.
\end{aligned}
$$

Cancel the common integration range in $`G_d(1-y)-G_d(x)`$ before applying the power envelope. Subadditivity of the power $q$ gives $`|W(x,y)|/F(d)\le|1-x-y|^q/q`$. Let $`K(x,y)=|1-x-y|^{2q}`$ and $`Z_c(x)=\int_0^x z`$. Then $`Z_c\ge0`$ with zero endpoints. Two integrations by parts give

$$
\iint K(x,y)z(x)z(y)\,dx\,dy
=2q(2q-1)\iint |1-x-y|^{2q-2}Z_c(x)Z_c(y)\,dx\,dy\ge0.
$$

The mixed derivative is integrable since $2q>1$. Each row of $K$ integrates to at most $1/(1+2q)$. Cauchy–Schwarz and the [nonincreasing-weight bound, §4](ratio_crest/sensitivity/lower.en.md) now give

$$
\begin{aligned}
|Q(z,w)|&\le Q_zW_0,\qquad Q_z=\frac{Z}{q\sqrt{1+2q}},\\
|\dot Q(z,z)|&\le Q_d=\frac{2Z^2}{q}\int_0^1 d^{q-1}(1-qd)
\big[(1-d)(-\log d+1/q)+d\big]\,dd .
\end{aligned}
$$

The [rational calculation](ratio_peak/slope/check.py) rounds square roots up and bounds negative exponentials by reciprocals of degree-29 Taylor sums for positive exponentials. It gives a uniform constant

$$
-\dot H\le L_\ast=1.21M+Q_d+(F_0+2Q_z)W_0+W_1<241.127.
$$

Consequently $`m_\infty(b)\ge1/1000-L_\ast(b-0.228)`$ on $[0.228,0.2281]$. At $b=0.228+1/241127$ this is still strictly positive. Continuity and Section 1 give the strict lower bound for $`b_{\rm sup}`$ stated at the start.

## Replaying the checks

Run from the repository root with Python, NumPy and assertions enabled. The two short rational checks come first. The remaining five commands check the row bounds, the coefficient table and the saved positivity witnesses.

~~~sh
python -X utf8 -B generalN/ratio_crest/upper/cutoff.py
python -X utf8 -B generalN/ratio_peak/slope/check.py
python -X utf8 -B generalN/ratio_peak/positive/rowref.py
python -X utf8 -B generalN/ratio_peak/positive/triangle.py
python -X utf8 -B generalN/ratio_peak/positive/check_triangle.py
python -X utf8 -B generalN/ratio_peak/positive/audit.py
python -X utf8 -B generalN/ratio_peak/positive/verify.py
~~~

For a partial replay append one or more part numbers from 0 through 20 to `verify.py`. Omit `--generate` during replay because it rewrites the stored data. The [first](ratio_peak/positive/parts/witness_00.csv.gz) and [last](ratio_peak/positive/parts/witness_20.csv.gz) parts illustrate the file naming scheme. Each compressed CSV row begins with four lower bounds, four upper bounds, the fourth-point index and the scaled floor or `empty`.

Compare with the saved [transfer](ratio_crest/upper/cutoff.txt), [derivative](ratio_peak/slope/results.txt), [row](ratio_peak/positive/rows.txt) and [witness](ratio_peak/positive/replay.txt) logs. The triangle check covers 286 coefficient rows for 49 upper endpoints on a 4096-cell mesh. It uses direct sums for 1,228 selected cells and arbitrary-precision integer recurrences for all 887,172 suffix comparisons. It shares the table and some arrays with the primary check. These programs check specified inequalities and stored certificates. The argument still depends on the analytic reductions, rounding rules and [integer range estimates, §7](ratio_peak/positive/README.en.md).
