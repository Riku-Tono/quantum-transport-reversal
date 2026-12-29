# The leading finite-lattice correction is always nonnegative

**English** · [日本語](transfer.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

The [earlier finite transfer](../../general_coupling/finite_negative.en.md) bounded differences of solutions of the limiting equation in $`L^2`$. The singularity at zero gave error exponent $`1/2-2b`$. We now isolate the largest term of this difference and retain it on the diagonal of the quadratic form. First we give a bound for general admissible profiles.

## 1. Statement

Set $`0\le b\le0.23,\ s=2b,\ a=1-s,\ q=1-b,\ h=1/n,\ n\ge4`$. For $`0<x\le y\le1`$ assume

$$
 1\le F(x)/F(y)\le(y/x)^b,\quad
 1\le C=F(1)\le1.1,\quad A=\int_0^1 F^2<2,\quad \int_0^1 F^4<16
$$

For $`C=1`$ the last two conditions hold automatically. Allowing $`C>1`$ accommodates constant rescalings of the particular one-breakpoint profile used here. Extend $`F`$ constantly beyond $`1`$. Set $`X=h\lceil x/h\rceil,\ F_h(x)=F(X),\ g=F^2,\ g_h=F_h^2,\ A_h=\int g_h`$. For the sampled sequence $`f(j)=F(jh)/F(h)`$ define

$$
 H_h=\frac{A_h^2 c_{n+1}[f]}{2n F(h)}
$$

The notation $`H=H[F]`$, $`T,I`$ and related quantities follows the [continuum definitions](../../ratio_surf/upper/derivation.en.md), §1. Then

$$
 \boxed{\left|H_h-H-\frac I{A^2}\int_0^1(F^4-F_h^4)\right|
          \le 150000\, h^{1/2-b}.}
 \tag{1}
$$

With amplitudes normalized to $`F(1)=1`$, $`H_h`$ coincides with the quantity $`H_n`$ in the [earlier minima](../../ratio_wave/global.en.md), §1. Monotonicity makes the leading term of (1) nonnegative and bounds the integral by $`\int_0^h F^4\le1.1^4 h^{1-4b}/(1-4b)`$. For $`b>1/6`$ the remainder has a larger exponent.

## 2. Decomposing the difference of solutions

Use the [finite transfer identity](../../general_coupling/finite_negative.en.md), §1. Set $`k(x,y)=g(|x-y|),\ k_h(x,y)=g(\max(h,|X-Y|))`$ with integral operators $`K,K_h`$, row integrals $`m,m_h`$ and $`L=m-K,\ L_h=m_h-K_h`$. Solve $`Lz=g-A,\ L_h z_h=g_h-A_h`$ with zero mean. Write $`\Delta`$ for lattice minus continuum and set $`\epsilon=h^a,\ \theta=h^{1/2-b}`$. Since $`k,k_h\ge1`$ the mean-zero inverses have $`L^2`$ operator norm at most $`1`$. Each row of either kernel has $`L^2`$ norm at most $`7`$. The continuum squared integral is a sum over two sides. Even adding the lattice diagonal $`h g(h)^2`$ keeps this below $`3\cdot16`$. Thus

$$
 \|z\|_2,\|z_h\|_2\le4,\qquad |z|\le g+30,\qquad |z_h|\le g_h+30.
$$

The last two bounds follow by dividing each equation by its row sum. The quantity $`m-A`$ lies between $`0`$ and $`\int_0^x g\le3x^a`$.

Comparing right-endpoint sums and shifting distances on either side by one grid spacing gives

$$
 \|\Delta g\|_1\le3\epsilon,\quad
 \|\Delta g\|_{4/3}\le3h^{3/4-s}\le 3\theta,\quad
 \sup_x\int|\Delta k(x,y)|\,dy\le12\epsilon,\quad
 \|\Delta L\|_{2\to2}\le24\epsilon .
$$

The first two follow by using $`|g-g_h|^p\le g^p-g_h^p`$ and $`\int_0^h g^p\le1.1^{2p} h^{1-ps}/(1-ps)`$. For the third, at distance $`jh`$ bound a one-sided cell integral by the difference of integrals over $`[(j-1)h,jh]`$ and $`[jh,(j+1)h]`$. Indeed the true distance varies over an interval of length $`h`$. On the left use the left integral minus $`h g(jh)`$, and on the right use $`h g(jh)`$ minus the right integral. Summing both sides and the diagonal gives at most $`4\int_0^h g`$. The last bound follows by symmetry.

The ratio constraint gives $`|\Delta g|\le g\min(1,sh/x)\le g(h/x)^a`$, hence $`\|x^a\Delta g\|_2\le4\epsilon`$. Set

$$
 v=\Delta z-\Delta g/A,\qquad
 Lv=(1-m/A)\Delta g+K\Delta g/A-\Delta A-(\Delta L)z_h .
$$

The norm of $`K`$ from $`L^1`$ to $`L^2`$ is at most $`7`$. The mean of $`v`$ has magnitude at most $`3\epsilon`$. Hence

$$
 \boxed{\|v\|_2\le(3+12+21+3+96)\epsilon=135\epsilon},\qquad
 \|\Delta z\|_1\le138\epsilon,\quad
 \|\Delta z\|_{4/3}\le138\theta .
 \tag{2}
$$

Also $`|z-g/A|\le34`$ follows from $`z=(g-A+Kz)/m`$ and $`|m-A|g/(Am)\le3\cdot1.21`$.

In the endpoint row $`m(1)=A`$ and

$$
 A\Delta z(1)=-\Delta A+\int k(1,y)\Delta z(y)dy+
 \int\Delta k(1,y)(z_h(y)-z_h(1))dy .
$$

For $`y\le1/2`$ use $`k(1,y)\le2,\ |\Delta k(1,y)|\le5h`$. For $`y\ge1/2`$ use $`|\Delta g(y)|\le 2h,\ |z_h(y)|\le32`$. In the former range the lattice distance is at least $`1/4`$ and $`s\cdot1.21\cdot4^{1+s}<5`$. Thus

$$
 |\Delta z(1)|\le (3+7\cdot135+12+5(4+32)+12\cdot64)\epsilon
 <2000\epsilon .
$$

## 3. Quadratic and linear forms

Let $`Q`$ be the bilinear form of the Laplacian with symmetric kernel $`W`$ and set $`\mathcal E(j)=\langle e,j\rangle`$. In the lattice version replace $`a(x,y)=F(|x-y|)`$ by $`a_h(x,y)=F(|X-Y|)`$, taking for $`X=Y`$ the value $`a_h=0`$. This diagonal convention differs from that for $`k_h`$. For amplitude-only differences in the [earlier estimates](../../general_coupling/finite_negative.en.md), §2, use

$$
 \sup_x\|a_h(x,\cdot)-a(x,\cdot)\|_2\le20\theta,\qquad
 \|F_h-F\|_2\le8\theta
$$

Indeed the squared integrals are bounded respectively by $`4\int_0^h F^2,\ \int_0^h F^2`$. The row-product comparison in that section therefore gives

$$
 \begin{aligned}
 \|W\|_{\rm rows,2},\ \|W_h\|_{\rm rows,2}&\le16,&
 \|\Delta W\|_{\rm rows,2},\ \|\Delta T\|_2&\le600\theta,\\
 \|E_h-E\|_{L^2([0,1]^2)}&\le100\theta,&
 |B_h-B|&\le100\theta .
 \end{aligned}
$$

Specifically $`W=a M`$ with $`M=\int(2v-x-y)a(x,v)a(y,v)dv`$ and $`|M|,|M_h|\le8,\ |\Delta M|\le176\theta`$. We have $`T(x)=-W(x,1)`$. For $`E=dF(d)F(x)F(y)`$ use $`|dF(d)-d'F(d')|\le1.1 |d-d'|^q`$. Also $`B_h=(C/2)\int F_h(x)a_h(x,1)\,dx`$. These estimates suffice for $`C\le1.1`$. From $`|T|\le8F(1-x),\ |e|\le1.1\sqrt2 F`$ we also get $`\|T\|_4\le16,\ \|e\|_4\le4`$.

Let $`K_W`$ be the integral operator with kernel $`W`$ and set $`\mu=K_W1`$. Then $`\mu(0)=I,\ |\mu(x)-I|\le20x^q`$. The [distance-integral comparison](../../ratio_next/upper/README.en.md), §4.3, applies to $`G(d,p)=\int_0^p(2t+d)F(t)F(t+d)dt`$ using only $`0\le G\le1.1^2/q<2`$ and $`|G(d,p)-G(d,p')|\le4|p-p'|^q`$. The first uses the pure-power antiderivative $`[t(t+d)]^q/q`$ and the second uses $`(2t+d)F(t+d)\le2.2`$.

First change only the kernel in $`Q_h(z_h,z_h)`$ to $`W`$, at cost at most $`1200\cdot16\theta`$. By (2) the change from $`\langle z,K_W z\rangle`$ to $`\langle z_h,K_W z_h\rangle`$ is at most $`16\cdot8\cdot138\epsilon`$. For the diagonal use the identity

$$
 z_h^2-z^2-\frac{g_h^2-g^2}{A^2}
 = 2(z-g/A)\frac{\Delta g}A+v(z_h+z+\Delta g/A)
$$

By $`|\mu|\le16`$ and $`\|z_h+z+\Delta g/A\|_2\le12`$ the absolute integral after multiplying both sides by $`\mu`$ is bounded by $`16(68\cdot3+135\cdot12)\epsilon`$. Also $`\int|\mu-I||g_h^2-g^2|\le40\|g\|_2\|x^a\Delta g\|_2\le640\epsilon`$. This yields the leading term of (1).

## 4. Endpoint shift and total error

Take the [lattice identity](../../general_coupling/finite_negative.en.md) and solve

$$
 L_h d_h=r_h,\qquad r_h(p)=
 \begin{cases}
 g((n-p)h)-g((n+1-p)h)&(p<n),\\
 g(1)-g(h)&(p=n)
 \end{cases}
$$

with zero mean. Then $`\|r_h\|_1=2h(g(h)-g(1))\le3\epsilon`$. Absolute lattice sums give $`\|r_h\|_2\le3 h^{1/2-s}\le3,\ \|r_h\|_{4/3}\le3h^{3/4-s}\le3\theta`$. With mean projection $`\Pi`$ we have $`L_h+\Pi=1+L_{k_h-1}`$. Its inverse is nonnegative and symmetric with unit row sums, hence contractive in all three norms $`1,4/3,2`$. Thus $`d_h`$ satisfies the same bounds.

Writing $`d_h=(r_h+K_h d_h)/m_h`$ gives $`\|K_h d_h\|_2\le21\epsilon`$. For $`x<1/2`$ we have $`X\le1/2+h`$, hence $`|r_h|\le5h`$. Elsewhere $`|z_h|\le32`$, so

$$
 \int|z_h d_h|\le(4\cdot21+32\cdot3+5\cdot4)\epsilon=200\epsilon.
$$

This controls the two endpoint-shift terms. With $`R`$ denoting reflection, the identity reads

$$
 H_h=B_h+\int T_h(z_h-z_h(1))+\mathcal E_h(2z_h-Rz_h)
      -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h).
$$

Remove the lattice subscripts and last two terms to obtain $`H`$. Multiply each number below by $`\theta`$ to bound the error excluding the leading term. For changes of solution in the linear form use Hölder with exponents $`4`$ and $`4/3`$.

|Contribution|Coefficient of the error bound|
|---|---:|
|$`B`$|$`100`$|
|$`T`$|$`600\cdot36+16(138+2000)`$|
|$`\mathcal E`$|$`200\cdot12+4\cdot3\cdot138`$|
|$`Q`$|$`1200\cdot16+16\cdot8\cdot138+16(68\cdot3+135\cdot12)+640`$|
|Last two terms|$`16\cdot200+16\cdot4\cdot3+4\cdot3+200\cdot4`$|

The sum is $`130856<150000`$, proving (1). In the final $`200\cdot4`$ we relaxed $`\|d_h\|_2\le3`$ to a bound of $`4`$.

## 5. Isolating the constant for a single breakpoint

Take $`F(x)=\min(x,u)^{-b}`$, $`u>1/2`$ and $`p=4b>0,\ r=1-p`$ under the hypotheses of (1).

$$
 Z(p)=\sum_{j\ge1}\left(\int_{j-1}^j t^{-p}dt-j^{-p}\right).
$$

All terms are positive and the tail after term $`M`$ is at most $`M^{-p}`$. Indeed for $`j\ge2`$ each term is at most $`(j-1)^{-p}-j^{-p}`$. On lattice cells with $`j\le\lfloor nu\rfloor`$ the right-endpoint error for $`F^4`$ equals $`h^r`$ times the corresponding term. Elsewhere the pure-power error bounds it, so for $`n\ge4`$

$$
 0\le Z(p) h^r-\int(F^4-F_h^4)
 \le h^r\lfloor nu\rfloor^{-p}\le4h .
$$

Consequently

$$
 \boxed{H_h=H+\frac I{A^2}Z(4b)n^{-(1-4b)}+R_n,\qquad
 |R_n|\le151000\,n^{-(1/2-b)}.}
 \tag{3}
$$

The [upper-bound check](README.en.md) uses this form. For a general coupling satisfying $`F(x)=c x^{-b}`$ near zero, the same leading term holds after multiplying $`Z`$ by $`c^4`$. By monotonicity, over the remaining interval the right-endpoint error for any fixed profile is $`O(h)`$.
