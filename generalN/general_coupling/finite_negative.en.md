# Proving negativity at a specific finite size

**English** · [日本語](finite_negative.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html) · [Latest theorem](../ratio_current/README.en.md)

## Result

Together with the [interval proof for the continuum coefficient](extremal/README.en.md), fix the following **single infinite sequence**.

$$
 b=\frac{2297}{10000},\qquad m=2^{1024},\qquad
 P(x)=1+\frac{15b}{8-b}x^8-\frac{24b}{10-b}x^{10}
        +\frac{10b}{12-b}x^{12},
$$

$$
 F(x)=x^{-b}P(x)\ (0<x\le1),\qquad F(x)=F(1)\ (x>1),
 \qquad f(r)=\frac{F(r/m)}{F(1/m)}.
$$

It satisfies $`f(1)=1`$, is positive, nonincreasing, convex and log-convex, and is regularly varying with index zero.
By the logarithmic derivative calculation of the preceding section,

$$
 (r/(r+1))^b\le f(r+1)/f(r)\le1\qquad(r=1,2,\ldots).
$$

Nevertheless,

$$
 \boxed{c_{2^{1024}+1}[f]<0.}
$$

This $`N`$ is an explicit finite integer guaranteeing negativity. The smallest counterexample size remains unknown.
For the pure power law with the same $`b`$ the [earlier theorem](../beta_positivity/proof.md) proves positivity at all sizes.

## 1. Comparing grid and integral on the same function space

First take arbitrary $`n`$ and put $`h=1/n,\ X=h\lceil x/h\rceil,\ Y=h\lceil y/h\rceil`$.
Write $`f_n(r)=F(rh)/F(h)`$ and substitute $`n=m`$ at the end.
Take $`s=2b,\ \epsilon=h^{1/25}`$ throughout. We rely on $`1\le F(x)\le1.1 x^{-b}`$, monotonic decrease of $`F`$ and $`1/2-s>1/25`$.
Following the [continuum definitions](extremal/README.en.md), write
$`g=F^2,\ A=\int g,\ k(x,y)=g(|x-y|)`$, $`Lz=g-A`$.
On the grid use $`g_h=g(X)`$, $`A_h=\int g_h`$, $`k_h=g(\max(h,|X-Y|))`$,
$`L_h z_h=g_h-A_h`$. The solutions have mean zero. Both inverse operators have norm at most 1 on that subspace.

The continuum weight $`W`$ of $`x<y`$ has the following representation. Set $`a(x,y)=F(|x-y|)`$.

$$
 W(x,y)=a(x,y)M(x,y),\qquad
 M(x,y)=\int_0^1(2v-x-y)a(x,v)a(y,v)\,dv .
$$

Indeed the interval $`[x,y]`$ cancels by reflection, leaving the previous integral.
In $`W_h`$ replace coordinates by grid right endpoints and use $`a_h(x,y)=F(|X-Y|)`$ (zero if $`X=Y`$). This recovers the original triangle sum excluding the diagonal exactly.
Define $`E_h,T_h,B_h`$ by the same substitution. Use $`Q_h`$ also as a bilinear form and denote the exit linear form by
$`\mathcal E_h(j)=\int_{x<y} E_h(x,y)(j(x)-j(y))\,dx\,dy`$.

Count grid indices $`p=1,\dots,n`$ from the exit. Set $`b_h(p)=g((n-p)h)`$ ($`p<n`$) and $`b_h(n)=g(1)`$.
Let $`d_h`$ be the mean-zero solution of $`L_h d_h=b_h-\mathcal Rg_h`$ and let $`\mathcal R`$ denote reflection.
We have $`L_h(ne_n)=nA_h e_n-b_h`$, and
the same substitution as in [(1)–(2) of the power-law proof](../beta_positivity/proof.md) gives

$$
\begin{aligned}
 H_h:=\frac{A_h^2 c_{n+1}[f_n]}{2n F(h)}
 &=B_h+\int T_h(z_h-z_h(1))+\mathcal E_h(2z_h-\mathcal R z_h)\\
 &\quad-Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h).
\end{aligned}
$$

Here the original grid amplitude is $`F(ph)`$. The amplitude $`f_n`$ is $`1/F(h)`$ times the original. Since $`c_N`$ has degree $`-1`$, the denominator on the left includes $`F(h)`$. By reflection the cross term $`Q_h(z_h,\mathcal R z_h)`$ vanishes.
Removing the subscript $`h`$ and the final two terms from this formula gives $`H`$.

## 2. Coarse explicit error constants

Write $`\|\cdot\|_{\rm rows,2}`$ for an upper bound on the $`L^2`$ norms of the kernel rows.
The $`L^2`$ norm of $`g,g_h`$ is at most 8, the row norm of $`k,k_h`$ at most 10, and both the row norm of $`a,a_h`$ and the $`L^2`$ norm of $`F,F(X)`$ at most 2.
For instance $`\int_0^1 F^4\le 1.1^4/0.08`$. On the grid add two one-sided right-endpoint sums and, when necessary, $`h g(h)^2`$ from the same cell.
Also, on either side the integral of the square of $`a,a_h`$ is at most $`A=\int_0^1 F^2<2`$. For $`A<2`$ use the [polynomial integrals](extremal/results.txt). Within a cell $`a_h`$ is zero.

$$
 \|g-g_h\|_2\le8\epsilon,\quad \|F-F(X)\|_2\le 8\epsilon,\qquad
 \|k-k_h\|_{\rm rows,2},\ \|a-a_h\|_{\rm rows,2}\le20\epsilon .
$$

Prove these estimates with $`|u-v|^2\le |u^2-v^2|`$ for nonnegative values.
The right-endpoint sum discrepancies are at most $`\int_0^h F^4`$ or $`\int_0^h F^2`$.
For row comparisons, the true distance on a cell at distance $`jh`$ belongs to $`[(j-1)h,(j+1)h]`$. The integral of the absolute deviation of a monotone function from its value at $`jh`$ is bounded by the difference of integrals over the left and right intervals of length $`h`$. Summing telescopes, leaving only the initial cell integral on each side. Including the common cell, the bounds $`4\int_0^h F^4`$ or $`4\int_0^h F^2`$ suffice.

Row sums and symmetry give $`\|L-L_h\|_{2\to2}\le40\epsilon`$.
Hence $`\|z\|_2,\|z_h\|_2\le8`$ and
$`\|z-z_h\|_2\le(8+40\cdot8)\epsilon\le330\epsilon`$.
The quantity $`b_h-\mathcal Rg_h`$ consists of adjacent differences and one final jump, with absolute sum $`2(g(h)-g(1))`$. Thus
$`\|d_h\|_2\le2\sqrt h\,g(h)\le4\epsilon`$.
The endpoint equation gives $`|z_h(1)|\le100`$ and
since $`A(z(1)-z_h(1))=A_h-A+\int k(1,y)(z-z_h)(y)dy+\int(k-k_h)(1,y)(z_h(y)-z_h(1))dy`$,

$$
 |z(1)-z_h(1)|\le [8+10\cdot330+20(8+100)]\epsilon\le6000\epsilon .
$$

The quantity $`M,M_h`$ is at most 8. By Cauchy–Schwarz the difference is
at most $`(4h\cdot4+2\cdot2\cdot20\cdot2\epsilon)\le176\epsilon`$. Hence

$$
 \|W\|_{\rm rows,2},\|W_h\|_{\rm rows,2}\le16,\qquad
 \|W-W_h\|_{\rm rows,2}\le 600\epsilon .
$$

This applies also to $`T,T_h`$ at the endpoint. Each quadratic form has operator norm at most twice its row norm.

The function $`uF(u)`$ increases and for $`0\le v\le u`$ we have
$`0\le uF(u)-vF(v)\le (u-v)F(u)\le1.1(u-v)^{1-b}`$. At zero use the limiting value.
Replacing successive factors in $`E=dF(d)F(x)F(y)`$ gives
$`\|E-E_h\|_{L^2([0,1]^2)}\le100\epsilon`$, $`\|E\|_2,\|E_h\|_2\le5`$, $`|B-B_h|\le100\epsilon`$.
Twice the $`L^2`$ norm of the kernel suffices as a bound for the linear form.

Substitution bounds each error by the corresponding constant below times $`\epsilon`$.

|Contribution|Constant|
|---|---:|
|$`B`$|$`100`$|
|$`T`$|$`600(8+100)+16(330+6000)`$|
|$`\mathcal E`$|$`200\cdot24+10\cdot3\cdot330`$|
|$`Q`$|$`1200\cdot64+32\cdot16\cdot330`$|
|Two terms of $`d_h`$|$`(32\cdot8+10)\cdot4`$|

## 3. Substitution for the finite counterexample

Thus $`|H_h-H|<10^6 h^{1/25}`$.
At $`n=2^{1024}`$ we have $`h^{1/25}<2^{-40}`$. Combining this with the [Arb enclosure](extremal/results.txt) gives

$$
 H_h<-10^{-5}+10^6\,2^{-40}<0 .
$$

Restoring the positive normalization factor yields the stated counterexample. We bounded a specific finite sum directly, without inferring the size from a negative limit.

At this fixed finite size the inverse and finite sum depend continuously on the parameters. Reducing $`b`$ slightly therefore preserves negativity for the same profile family. The supremum $`b_{\rm sup}`$ of the values $`b`$ guaranteeing positivity for all sequences is **strictly** less than $`0.2297`$.
