# First-order stationarity at all single-breakpoint locations

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Computational errors](bounds.en.md) · [Interpolation over position intervals](interpolation.en.md) · [Verification](check.py)

Take $`b=b_*`$, $`F_u(x)=(u/\min(x,u))^b`$ and $`h(u)=H[F_u]`$. At $`u=0`$ use the constant profile. For the critical location $`u_*`$ and exponent use the exact values enclosed by the [established intervals](../../ratio_tide/upper/README.en.md).

$$
 \boxed{\quad h'(u)<0\quad(0<u<u_*),\qquad
 h'(u_*)=0,\qquad h'(u)>0\quad(u_*<u<1).\quad}
$$

This extends the [previous local derivative signs](../../ratio_swell/branch/README.en.md) to **all locations**. In addition to known unique global minimality in this family, it excludes positive stationary values. The proof combines the analytical estimates below with computer-assisted bounds from finite sums and their errors.

**Consequences for general profiles.** Define [sensitivity](../../ratio_wave/variation/README.en.md) by $`S_F(t)=DH_F[\mathbf1_{x<t}]`$. Since $`u h'(u)=b S_{F_u}(u)`$, stationarity at an interior breakpoint requires $`u=u_*`$. Indeed continuity forces sensitivity to vanish where the signs switch. At $`u_*`$ the [known sensitivity signs](../../ratio_crest/sensitivity/README.en.md) establish stationarity. At $`u=1`$, [single-breakpoint nonnegativity](../../ratio_tide/global/README.en.md) and the [positive terminal sign](../../ratio_peak/stationary/tail.en.md) exclude stationarity.

Moreover every nonconstant stationary profile [starts with a pure power](../../ratio_swell/stationary/window.en.md). Thus any nonconstant stationary profile other than the candidate must have local exponent $`\alpha`$ strictly between $`0,b`$ on a set of positive measure, or reach $`0`$ and subsequently return to $`b`$. Intermediate values and multiple switches are outside this theorem.

The [application to general profiles](distance.en.md) sets $`R=1/1600,\ a_0=0.998`$ and proves for every other nonconstant stationary point

$$
 \min_{0<r\le1}\operatorname{osc}_{[R,a_0]}\log(F/F_r)>0.00002
$$

This lower bound applies to the central distance from every single breakpoint. For [distant profiles](far.en.md), setting $`u=\sup\{x:F(x)>1\},\ v=R F(R)^{1/b}`$ gives for every nonconstant stationary point $`v/u>0.045`$ and $`\log F(v)\le b\log(u/v)<0.71212`$.

## 1. Direct inequality for small locations

Let $`0<u\le1/100`$. Set $`P=F_u^2,\ A=\int P=1+k,\ C=\int(F_u-1),\ J=\int xP(x)dx`$. With $`F=F_u`$, $`s=2b`$ and $`p_i=\int_0^u F^i=u/(1-ib)`$,

$$
 0.84u<k<0.852u,\qquad C<0.3u,\qquad
 2J=1+\frac{s}{2-s}u^2<1.00004,\qquad B\le A/2<0.505 .
$$

Use the notation for [monotonicity and variation of the primal solution](../../ratio_swell/stationary/terminal.en.md). Write $`z`$ for the primal solution and $`w`$ for its derivative under $`F\exp(\theta \mathbf1_{x<u})`$. Use $`Z=z-z(1),\ V=w-w(1)`$ and let $`L_p`$ be the Laplacian with kernel $`p(d)=\mathbf1_{d>u}`$.

$$
 Lw=2(\mathbf1_{x<u}-u+L_pz).
$$

Both $`z,w`$ are mean zero and nonincreasing. We have $`\int Z=-z(1)\le k`$. To bound $`\ell=\int V=-w(1)`$ write $`R`$ for reflection. The endpoint identity is

$$
 A w(1)=\langle RP,w\rangle+2[(1-u)z(1)-\langle Rp,z\rangle-u] .
$$

Since $`\langle RP,w\rangle\ge-k\ell`$ and $`\langle Rp,z\rangle=-\int_{1-u}^1 z\le uk`$,

$$
 \ell\le 2(u+k)<3.704u.
$$

For nonnegative nonincreasing $`j`$ we have $`\langle j,w\rangle\le\langle j,Lw\rangle`$ and $`\int j Z\le\int j(P-1)`$ because the kernel is at least 1 and both differences have the same sign. Since $`L_p z(x)\le Z(x)`$, taking $`j=F-1`$ yields

$$
 \int(F-1)V\le (2+\ell)C+2\int(F-1)(P-1)
 \le (2+\ell)C+2(p_3-p_2-p_1+u)<2.81u.
$$

Here $`p_3<3.226u,\ p_2>1.84u,\ p_1>1.29u`$. Thus $`e\le JF,\ -e\le B`$ and monotonicity of $`T`$ give

$$
 \langle 2e-Re,w\rangle\le 2J(\ell+2.81u)+B\ell<8.4u,\qquad
 \langle T,V\rangle\le I\ell<2.27u .
$$

We used the [row comparison](../../ratio_crest/caprow/README.en.md) $`I\le0.605A`$ and $`A<1.009`$.

**Main negative term.** Set $`D=1+2k<1.018`$, giving $`m_L\le D`$. For $`x<u<y\le1-u`$,

$$
 z(x)-z(y)\ge (P(x)-1)/D,\qquad
 w(x)-w(y)\ge\frac2D\left(1+\frac{1-2u}{D}(P(x)-1)\right).
$$

Indeed $`-dz\ge(-dP)/D`$. Also on $`0<x<u`$ the decrease in $`(L_p z)(x)=\int_{x+u}^1(z(x)-z(y))dy`$ is at least $`(1-2u)(-dz)`$. Use monotonicity elsewhere and the mass of 2 from the jump of $`-d(Lw)`$ at $`u`$. For unbounded profiles truncate $`P`$, apply monotonicity and pass to the limit in $`L^2`$.

On the same region $`W(x,y)\ge1-x-y`$. Reduce all factors $`F`$ in the remaining integral of the primitive difference to 1. Integrating this lower bound over $`u\le y\le1-u`$ gives at least $`(1-2u)^2/2`$. For the negative region the [row estimate](../../ratio_swell/stationary/origin.en.md) $`1.18x`$ bounds the loss by $`1.18\int x ZV\le1.18k\ell`$. Hence

$$
 \begin{aligned}
 2Q(z,w)&\ge\frac{2(1-2u)^2}{D^2}\left[k+\frac{1-2u}D(p_4-2p_2+u)\right]-2.36k\ell\\
 &>(18.59-0.08)u .
 \end{aligned}
$$

In the last line we used $`p_4>u/0.0816,\ p_2<u/0.54`$.

**Differentiating only the weights.** We have $`\dot B=p_1<1.3u`$. Split $`\langle\dot T,Z\rangle`$ by the three product positions. The term for $`d=1-x<u`$ is, by $`G\le1.3,\ Z(x)\le k/(1-u)`$, at most $`1.32kp_1`$. In $`G`$ for $`t<u`$ use $`(2t+d)F(t+d)\le1+u^{1-b}`$ and for $`t+d<u`$ use $`2u^{1-b}`$. By $`\int RF Z\le1.3 k`$ the sum is bounded by

$$
 \langle\dot T,Z\rangle
 \le[1.32+1.3(1+3u^{0.77})]kp_1<0.031u .
$$

On the negative side of $`W`$ cancel the common range and allow up to three times the absolute value. Thus $`-\dot Q(z,z)\le3\cdot1.18\int xZ^2\le1.77k^2<0.013u`$.

As in §3 on [the three direct derivative directions](../../ratio_swell/stationary/prefix.en.md) set $`x<y,\ d=y-x`$ and bound the solution difference above by $`2Z(x)+Z(1-y)`$. For $`x<u`$ use $`dF(d)\le yF(y)`$ and $`dF(d)F(y)\le1`$. For $`y<u`$ use $`Z(1-y)\le k/(1-u)`$ and $`dF(d)\le u^{0.77}`$. For $`d<u`$ use $`\|P\|_2\le3.54,\ \|Z\|_2\le2.5`$. In that order,

$$
 \langle 2\dot e-R\dot e,z\rangle\le
 2J(p_3-p_1)+kp_1+u^{0.77}p_1(2p_3+1.02kp_1)+26.6u p_1 < 2.31u .
$$

Hence

$$
 S_{F_u}(u)<(1.3+0.031+2.31+0.013+8.4+2.27-18.59+0.08)u<-4u .
$$

## 2. Center and right endpoint

By the [preceding chapter](../../ratio_swell/branch/README.en.md), for $`0.626697\le u\le0.705697,\ u\ne u_*`$ we have $`h'(u)/(u-u_*)>0.17`$. For $`0.998\le u<1`$, $`h(u)\ge0`$ and the terminal sensitivity theorem imply $`S_{F_u}(u)>2/385`$.

On the two remaining intervals $`[0.01,0.626697]`$ and $`[0.705697,0.998]`$ we evaluate the first variation under breakpoint motion directly. See [primal and response errors](bounds.en.md) and [interval coverage](interpolation.en.md).
