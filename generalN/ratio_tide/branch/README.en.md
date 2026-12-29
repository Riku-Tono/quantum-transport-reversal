# Determining the critical exponent for one breakpoint over all positions and exponents

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

For position $`v`$ and exponent $`b`$, define

$$
 F(x)=(v/\min(x,v))^b,\quad h(b,v)=H[F],\quad h(b,0)=1/2
$$

The [comparison over all positions](../global/README.en.md) treats a single exponent $`b_*`$. We now prove the following uniform slope bound.

$$
 \boxed{\partial_b h(b,v)<-8v\qquad
 0.228\le b\le0.230,\quad 0<v\le1.} \tag{1}
$$

Consequently, for $`0.228\le b\le b_*`$,

$$
 h(b,v)\ge0.04(v-u_*)^2+8v(b_*-b).
$$

For $`b\le0.228`$ we can also use [positivity for all profiles from the previous chapter](../../ratio_peak/positive/README.en.md). Thus **in the family that starts with a pure power and then becomes constant, no position reaches zero before $`b_*`$**. At $`b_*`$ the only zero occurs at $`u_*`$, where (1) gives a crossing into negative values. For each $`v`$ there is at most one zero in this exponent interval. The proof here makes no monotonicity claim for general profiles with two or more switches.

[Rational verification](check.py) · [Output](results.txt)

## 1. Decomposing the exponent derivative

Use the [variation formula](../../ratio_wave/variation/README.en.md) and the [derivative estimate from the previous chapter](../../ratio_peak/slope/README.en.md). Set $`s=2b,\ a=1-s,\ r=1-2s,\ q=1-b,\ p=1-3b,\ K=s/a`$ and $`\ell=\max(0,\log(v/x))`$. Then $`P=F^2,\ A=\int P=1+vK`$. Let $`L_j`$ denote the Laplacian with kernel $`j(|x-y|)`$ and set $`L=L_P`$. Take the mean-zero solution of $`Lz=P-A`$, let $`R`$ denote reflection, and write $`Q(f,g)=\int_{x<y}W(x,y)\Delta f\Delta g`$ with $`\Delta f=f(x)-f(y)`$. With $`T`$ the entrance function before accumulation and $`I=\int T`$, we have

$$
 H=B+\langle T,z-z(1)\rangle+\langle 2e-Re,z\rangle-Q(z,z),\quad
 B=\tfrac12\int F(x)F(1-x)\,dx.
$$

Here we choose constants that depend on position and exponent.

$$
 c=\frac{2v}{a^2 A},\qquad U=2P\ell-c(P-1),\qquad \int U=c.
$$

Since $`bc<1`$, $`U`$ is nonnegative, nonincreasing and convex, and vanishes for $`x\ge v`$. Indeed, it is a nondecreasing convex function of $`\ell`$. Take the mean-zero solutions of $`L u=U-c,\ Lw=(L_U-c\,{\rm Id})z=:\mathcal K z`$. From $`\dot P=cP+U-c`$ we obtain $`\dot z=u-w`$. Both $`z,u`$ are nonincreasing. Differentiation is justified as in the [earlier $`L^2`$ differentiation argument](../../ratio_crest/sensitivity/lower.en.md), since the logarithmic factors can be absorbed inside the open range $`b<1/4`$. Using dots also for differentiation of the weights alone, we obtain

$$
 \begin{aligned}
 \dot h={}&D_{\rm dir}-\dot Q(z,z)+D_u-2Q(z,u)\\
 &-\langle T-(I/A)RP+2e-Re,w\rangle+2Q(z,w)+(I/A)(\mathcal K z)(1),\\
 D_{\rm dir}={}&\dot B+\langle \dot T,z-z(1)\rangle+\langle 2\dot e-R\dot e,z\rangle,\\
 D_u={}&\langle T,u-u(1)\rangle+\langle 2e-Re,u\rangle .
 \end{aligned} \tag{2}
$$

Here we used the endpoint identity $`Aw(1)=(\mathcal K z)(1)+\langle RP,w\rangle`$.

## 2. Aligning signs in the quadratic term by reflection

The function $`z_s=z+Rz`$ is nonincreasing on the left half. Indeed, on the interval $`0<x<1/2`$ the kernel after reflection is

$$
 k(x,y)=P(|x-y|)+P(1-x-y)
$$

For fixed $`y`$ this kernel is nondecreasing for $`x<y`$ and nonincreasing for $`x>y`$. The latter property follows from $`x-y\le1-x-y`$ and convexity. The right-hand side $`P+RP-2A`$ is nonincreasing on the left half.

We verify monotonicity and the difference bound. On both the original interval and the half interval the row sum $`m(x)`$ equals $`\int_0^xP+\int_0^{1-x}P`$ and is at most $`2.6`$. Writing $`L'`$ for the Laplacian, we see that $`I_{\rm op}-L'/6`$ preserves nonincreasing functions. For the indicator of an interval starting at the left endpoint, use the monotonicity of the kernel above for points on the same side of the jump. For points across the jump use the fact that the two row sums add to at most 6. Then pass to the limit by step approximation. Since $`1\le L'\le5.2`$ on the mean-zero subspace, a geometric series shows that the inverse also preserves monotonicity. Moreover, for a nonincreasing solution $`f`$ and $`x<y`$,

$$
 (L'f)(x)-(L'f)(y)\le\max_{x\le t\le y}m(t)\,(f(x)-f(y)).
$$

Indeed, for an indicator whose jump lies outside this interval the left-hand side is nonpositive. If the jump is at $`t\in[x,y]`$, the left-hand side is bounded above by the sum $`m(t)`$ obtained by approaching $`t`$ from both sides. Nonnegative superposition gives the result. At interior points away from the origin, $`L^2`$ continuity of the kernel rows gives a continuous representative.

For $`0<x<y,\ x+y\le1`$ write $`\Delta^r`$ for the difference at the reflected pair $`(1-y,1-x)`$. Then $`\Delta z\ge\Delta^r z\ge0`$. On this triangle $`W`$ is nonnegative and changes sign under reflection. The same holds for $`\dot W`$, as seen by differentiating $`G_d(1-y)-G_d(x)`$ after canceling the common range. Hence $`\dot Q(z,z)\ge0`$. We also have $`\Delta u\ge\Delta^r u`$. Since $`U`$ is convex, the same half-interval argument applies to $`u+Ru`$. Thus

$$
 \Delta z\Delta u-\Delta^r z\Delta^r u
 \ge (\Delta z-\Delta^r z)\Delta u\ge0 .
$$

Set $`\tau=10^{-3},\ d=\tau v,\ M=A+v\tau^a/a-d`$. Restricting to $`0<x<d\le y\le1-d`$, we have $`m(t)\le M`$ for $`0<t\le d`$. From $`|P'(1-t)|\le0.5,\ |P'(t)|\ge0.456/d`$ we obtain

$$
 \Delta z-\Delta^r z\ge0.998(P(x)-P(d))/M,\qquad
 \Delta u\ge(U(x)-U(d))/M.
$$

## 3. Weight retained on the short side

Set $`h_0=1-x`$. The positive first term of $`W`$ is at least $`h_0^2`$ times the row at the origin with the distance divided by $`h_0`$. Indeed, all three amplitudes increase in this comparison. The row at the origin is at most $`t^{-b}/q`$ at distance $`t`$. Restricting $`y`$ to $`[d,1-d]`$ removes intervals of length at most $`d/h_0`$ on each side, for a loss of at most $`2d^q/q^2`$. For the second term, setting $`l=y-x`$ gives

$$
 \int_d^{1-d} F(l)G_l(x)dy
 \le\frac{d^q}q\left(\frac{2d}a+\frac1{1+a}\right)
$$

Here we used $`F(t+l)\le F(l)`$ inside $`G`$. Consequently,

$$
 \int_d^{1-d}W(x,y)dy\ge I-4.4d^q-3.4d .
$$

We used $`I\le1.122`$ here. In addition,

$$
 I=\tfrac32\int_0^1 y F(y)\int_0^y F(t)F(y-t)\,dt\,dy
 \ge\tfrac12+0.543v^3+0.44v(1-v^2).
$$

This representation uses the symmetry of the integral. The contribution from $`y\le v`$ is $`v^3\,{\rm B}(q,q)/(2q)`$. At $`b=0.228`$ the first five terms of the expansion of $`(1-t)^{-b}`$ on $`[0,1/2]`$ give a coefficient greater than $`1.043`$. For $`y>v`$, bound the product below by the sum minus one. The inner integral is at least $`y+2vb/q`$.

Let $`I_-`$ be a positive lower bound for $`I-4.4d^q-3.4d`$ obtained from these estimates. Substituting $`x=d\exp(-y)`$ gives

$$
 \frac{2Q(z,u)}v\ge
 \frac{2\cdot0.998 I_-\tau^r}{M^2}
 \left[(2\log(1/\tau)-c)(1/r-2/a+1)+2/r^2-2/a^2\right].\tag{3}
$$

Apart from the common factor $`\tau^{-s}`$, the two differences being integrated are $`e^{sy}-1`$ and $`(2\log(1/\tau)-c)(e^{sy}-1)+2ye^{sy}`$.

## 4. Bounding the solution norm by interval averages

Let $`L_0`$ be the Laplacian with kernel $`P(\max(x,y))`$ and set $`Jf=f-x^{-1}\int_0^x f`$. By the [interval-average identity](../../ratio_crest/sensitivity/lower.en.md), $`J`$ is an isometry on the mean-zero subspace and

$$
 JL_0 f=m_0 Jf,\qquad m_0=xP(x)+\int_x^1P .
$$

The inverse $`L_0^{-1}`$ preserves nonincreasing functions by the same indicator argument as in §2. Since $`f=L_0^{-1}z`$ is also nonincreasing, comparing the two kernels pairwise gives

$$
 \|z\|_2^2=\langle f,L_0z\rangle\le\langle f,Lz\rangle
 =\langle z,L_0^{-1}(P-A)\rangle .
$$

Hence $`\|z\|_2^2\le\int (JP/m_0)^2`$. For $`x=vy<v`$ we have $`JP=-Ky^{-s},\ m_0=A-Kv y^a`$. When squaring $`1/m_0\le(1+Kv y^a)/A`$ use $`y^{2a}\le y^a`$. For $`x>v`$ we have $`JP=-Kv/x,\ m_0=1`$, so

$$
 \|z\|_2^2\le Z^2:=
 \frac{K^2v}{A^2}\left(\frac1r+\frac{2Kv+(Kv)^2}{r+a}\right)+K^2v(1-v).
$$

Since $`U`$ is convex and decreases to zero, the [decomposition into triangular kernels](../../ratio_crest/sensitivity/lower.en.md) gives $`0\le L_U\le2c\,{\rm Id}`$. Thus $`\|w\|_2\le\|w\|_L\le cZ`$. We also have $`(\mathcal K z)(1)\le-c z(1)\le c(A-1)`$. Use the estimates in §§3–4 of the previous chapter on [linear forms, reflection and the mixed term](../../ratio_peak/slope/README.en.md) with $`b_1=0.23`$. The norm bound for the linear form is below $`4.25`$, and for the mixed term we bound $`\|z\|_2`$ by $`Z`$ above. An upper bound for the second line of (2) is

$$
 D_w=\left(4.25+\frac{2Z}{q\sqrt{1+2q}}\right)c Z+0.605\,c(A-1).\tag{4}
$$

## 5. Linear terms contributing in the positive direction

For $`Ly=g-\int g`$ suppose $`g`$ is nonincreasing with $`g(1)=0`$. Setting $`Y=y-y(1)`$, the endpoint formula gives $`Y\ge0,\ \int Y\le\int g`$. Moreover, on any interval $`(0,x)`$ starting at the left endpoint, $`\int_0^x Y\le\int_0^x g`$ holds. Indeed, integrating the equation over that interval and using $`P\ge1`$ gives $`\int_0^x y\le\int_0^x(g-\int g)`$. The upper bound therefore remains valid with any nonnegative nonincreasing weight. For $`z`$ take $`g=P-1`$ and for $`u`$ take $`g=U`$.

Write $`J_1=\int xP(x)dx=1/2+v^2 b/(2-2b)`$. The positive part of $`e(x)=F(x)\int(y-x)F(|x-y|)F(y)dy`$ is at most $`F(x)J_1`$. Bounding the magnitude of the negative part above by the pure power gives $`x^{2-3b}{\rm B}(q,1+q)<0.87`$. For the latter, use $`V`$ in §3 of the [previous chapter](../../ratio_peak/slope/README.en.md). Since $`T`$ is nondecreasing, the inequality for the mean of a product gives

$$
 D_u\le 2c+2J_1\int FU
 =2c+2J_1 v\{2/p^2-c(1/p-1/q)\}.\tag{5}
$$

Here we used $`1.122+0.87<2`$. Since $`e`$ has integral zero, we may subtract the endpoint value from $`u`$.

For the direct derivative we have $`\dot B\le\int F\ell\int F\le v/q^3`$. To bound $`\dot T`$, replace the three amplitudes and the three logarithms by their respective pure-power upper bounds. This gives the upper bound

$$
 \dot T_{\rm pow}(x)=\frac{x^q(1-x)^{-b}}q \left(\frac1q-\log x-\log(1-x)\right)
$$

Indeed, the pure-power primitive for $`G_d`$ is $`[t(t+d)]^q/q`$. Differentiating the upper bound with respect to $`x`$, we can cancel the $`-1/x`$ from the parentheses against the product of $`q/x`$ from the logarithmic derivative of the prefactor and $`1/q`$ from the parentheses. Thus the upper bound is nondecreasing. Hence $`\int\dot T(z-z(1))\le\dot I_{\rm pow}(A-1)`$.
For the pure power, write $`\mathcal B={\rm B}(q,q)`$ and let $`\mathcal B'`$ denote differentiation with respect to $`b`$. Splitting the integral in half gives

$$
 \mathcal B\le2^{2b}/q<1.8,\qquad
 \mathcal B'\le (2^{2b}/q)(2\log 2+1/q)<5 .
$$

Thus bounding $`\dot I`$ by its pure-power value gives $`\dot I\le\mathcal B'/(2q)+\mathcal B/(2q^2)<5`$. The magnitude of the negative part of $`\dot e(x)`$ is bounded by the pure-power integral as follows.

$$
 x^{2-3b}\{\mathcal B'/2+(3\mathcal B/2)\log(1/x)\}<3.6
$$

For the positive part of $`\dot e(x)`$, let $`d`$ be the distance and use $`F(x+d)\le F(d),\ \ell(x+d)\le\ell(d)`$ to obtain the upper bound

$$
 F(x)\{\ell(x)J_1+2v^2/(2-s)^2\}
$$

Consequently,

$$
 D_{\rm dir}/v\le q^{-3}+5K+2J_1(p^{-2}-q^{-2})
  +4v^2(1/p-1/q)/(2-s)^2+3.6K.\tag{6}
$$

## 6. Endpoint rounding and finite sizes

[check.py](check.py) checks every product cell of exponent width $`10^{-4}`$ and position width $`1/200`$ in rational arithmetic. Upper and lower endpoints for each variable are applied successively to nonnegative factors, differences and denominators. In (3) use $`\tau^r>0.544,\ \log(1000)>6.9,\ \tau^q<0.005,\ \tau^a<0.024`$ throughout. By their integral representations, $`1/r-2/a+1`$ and $`2/r^2-2/a^2`$ are increasing functions of $`b`$. Writing $`c/v`$ as $`2/(a^2 A)`$ gives continuity even at $`v=0`$. After subtracting the contributions of (4)–(6) from the lower bound for $`2Q(z,u)/v`$, the smallest certified value is **8.150162**. This proves (1).

On the finite lattice set $`n=N-1\ge2`$ and $`f(j)=\min(j,vn)^{-b}`$. Normalization gives the original $`F(j/n)`$. The earlier result for all profiles covers $`b\le0.228`$. For $`0.228\le b\le b_*`$, the case $`\tau_n=f(1)/f(n)\le180`$ follows from the [amplitude-ratio theorem](../../ratio_crest/cap/README.en.md). In the remaining cases $`v>1/n`$ and, for $`x<1/n`$, we have $`F(x)=\tau_n(nx)^{-b}`$. Substituting this $`F`$ itself into §§1–3 of the [strict finite-size inequality](../../ratio_crest/upper/cutoff.en.md) gives $`H_n>H[F]\ge0`$. This includes breakpoints between lattice sites. At $`v=0`$ take the constant sequence. The same calculation with $`0.145\cdot9-30000/180^2-24/180>0.245`$ yields, for $`\tau_n\ge180`$,

$$
 H_n>H[F]+0.245\,v^{4b}n^{-(1-4b)}
$$

If $`v\le1/2`$ then $`0.04(v-u_*)^2>0.001`$, and if $`v\ge1/2`$ then $`v^{4b}\ge1/2`$. Combining these with the existing lower bounds for the other cases, we obtain, for $`0\le b\le b_*`$ and every size in this family,

$$
 H_n>\min(0.001,\,0.12\, n^{-(1-4b)}),\qquad
 c_N[f]>0.002(1-2b)^2 n^{4b}/f(n)
$$

as claimed.

If the upper limit $`b`$ exceeds $`b_*`$, choose exponent $`\beta\in(b_*,\min(b,0.23))`$ and position $`v=u_*`$. Then (1) gives $`H<0`$. Convergence of the sampled sequences gives negativity at sufficiently large finite sizes. An [explicit finite counterexample](../upper/README.en.md) is also available. Hence the critical exponent for all-size positivity over the one-breakpoint family with exponents $`0\le\beta\le b`$ is exactly $`b_*`$.

Reproduction uses only the Python standard library.

~~~sh
python -B generalN/ratio_tide/branch/check.py
~~~
