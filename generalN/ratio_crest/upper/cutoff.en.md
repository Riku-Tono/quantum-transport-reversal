# Positivity at large amplitude ratios and equality of the critical exponents

**English** · [日本語](cutoff.md) · [Appendix index](../../../APPENDICES.md)

Write $`B=b_\infty`$ in the notation of the [earlier minimization problem](../../ratio_wave/global.en.md). We prove **positivity at every size for $`0.226\le b\le B`$ when the amplitude ratio satisfies $`f(1)/f(n)\ge180`$**. We impose no further restrictions on the local exponent in the interior or the number of switches. We then combine this result with the proof for smaller amplitude ratios.

## 1. Extending the grid to the left by a power law

Set $n=N-1$ and $h=1/n$. Take any positive amplitude sequence satisfying the adjacent-ratio constraint

$$
 (j/(j+1))^b\le f(j+1)/f(j)\le1
$$

Define $F(jh)=f(j)/f(n)$ and interpolate linearly in log-log coordinates between neighboring grid points. Set $`\tau=F(h)=f(1)/f(n)`$. To the left of the first grid point prescribe

$$
 F(x)=\tau(h/x)^b,\qquad 0<x<h
$$

This leaves every grid value unchanged. We have $F(1)=1$ and $`1\le F(x)/F(y)\le(y/x)^b`$ for $`0<x\le y\le1`$, so $`F\in\mathcal A_b`$. When $`b\le B`$ we can use $`H[F]\ge0`$. This step does not assume $`b_{\rm sup}=B`$.

In the [transfer theorem](transfer.en.md), $`F_h`$ is the right endpoint sample and $`H_h`$ is the normalized grid coefficient. Since $`c_N`$ is homogeneous of degree $-1$ under positive rescaling, the following identity holds without assuming $f(1)=1$ for the original sequence.

$$
 H_h=\frac{A_h^2 f(n)c_{n+1}[f]}{2n},\qquad
 A_h=\frac1n\sum_{j=1}^n(f(j)/f(n))^2 .
$$

The profile $F$ is nonincreasing and we can integrate it exactly over the first cell. Since $`b\le B<0.23`$, we have $`A=\int F^2\le1/(1-2b)<1.852,\ \int F^4\le1/(1-4b)\le12.5`$. All three amplitude factors are at least 1, giving $`I\ge1/2`$. Thus

$$
 \frac I{A^2}>0.145,\qquad
 \int_0^1(F^4-F_h^4)
 \ge h\tau^4\left(\frac1{1-4b}-1\right)>9h\tau^4 .
 \tag{1}
$$

Here we used $`b\ge0.226`$. Set $`s=2b,\ a=1-s,\ q=1-b`$. In what follows $g=F^2$ and $`g_h=F_h^2`$.

## 2. Controlling the remainder by the first grid amplitude

Let $`h\le1/4,\ \tau=F(h),\ \eta=h\tau^2`$. For the normalization $F(1)=1$, we recast (1) of the [transfer theorem](transfer.en.md) in the following form.

$$
 \boxed{\left|H_h-H-\frac I{A^2}\int(F^4-F_h^4)\right|
            \le h\tau^2(30000+24\tau).}
 \tag{2}
$$

We use the notation of the transfer theorem, with $`\Delta`$ denoting grid minus continuum. In particular, $`g=P,\ g_h=F_h^2`$.

### 2.1. The solution and endpoint

Use $`\int_0^h F^k\le h\tau^k/(1-kb)`$. The argument for shifts in distance in §2 of the transfer theorem yields

$$
 \|\Delta g\|_1\le2\eta,\qquad
 \|\Delta k\|_{\rm rows,1}\le8\eta,\qquad
 \|\Delta L\|\le16\eta .
$$

Moreover $`|\Delta g|\le\tau^2(h/x)^s`$ for $x<h$ and $`|\Delta g|\le s\tau^2 h/x`$ for $`x\ge h`$. Consequently,

$$
 \|x^a\Delta g\|_2^2\le\tau^4
 \left(\frac{h^{1+2a}}{1+2a-2s}+\frac{s^2h^2}{1-2s}\right)<9\eta^2.
$$

From $`m-A\le2x^a`$ and the equation for $`v=\Delta z-\Delta g/A`$ we obtain

$$
 \|v\|_2\le(2+6+14+2+64)\eta=88\eta,\qquad
 \|\Delta z\|_1\le90\eta .
$$

At the endpoint in the same section, $`\int k(1,y)|\Delta g(y)|dy\le2\|\Delta g\|_1+2h A\le8\eta`$, so

$$
 |\Delta z(1)|\le(2+7\cdot88+8+5(4+32)+8\cdot64)\eta<1350\eta.
$$

### 2.2. The distance kernel and the diagonal

In this paragraph distinguish the kernel $`a(x,y)=F(|x-y|)`$ from the exponent $a$. We have $`\|\Delta a\|_{\rm rows,1}\le6h\tau`$ and

$$
 \int|\Delta a(x,v)|a(v,y)dv\le13\eta,\qquad
 \int|\Delta a(x,v)|a_h(v,y)dv\le6\eta .
$$

Indeed, the first row sum is at most $`4\int_0^h F`$. This remains true at $x=0$ if we set $`a_h(0,v)=F_h(v)`$. The second integral bound follows directly from $`a_h\le\tau`$. For the first integral the part with $`|v-y|\ge h`$ is at most $`6\eta`$. On the remainder use $`|\Delta a|\le a+a_h`$. Over this interval of length at most $2h$, the integrals of the squares of $a(x,v),a(v,y)$ are each at most $`2\int_0^h F^2\le4\eta`$, since a symmetric interval of width $2h$ about the corresponding center maximizes each integral. By Cauchy–Schwarz the integral of $aa$ is at most $`4\eta`$, and the integral of $`a_h a`$ is bounded by $`\tau\cdot 2\int_0^h F<3\eta`$.

For $M$ in §3 of the transfer theorem the difference is at most $`4h\cdot4+2(13+6)\eta\le60\eta`$, and $`|M|\le1/q\le1.3`$. Therefore

$$
 \|\Delta W\|_{\rm rows,1},\|\Delta T\|_1
 \le1.3\cdot6h\tau+2\cdot60\eta\le130\eta .
$$

For $`x\le1/2`$ we have $`|\Delta a(x,1)|\le5h,\ a_h(x,1)\le2`$, so $`|\Delta T(x)|\le130\eta`$ also holds. Moreover $`\|W\|_{\rm rows,2}\le3,\ |\mu|\le2`$ and $`\|W_h\|_{\rm rows,2}\le6`$. Indeed, in the continuum $`|W|\le F(d)/q`$, so the absolute integral of each row is at most $2^b/q^2<2$ and its root mean square is at most $2/q<3$. In every term of the grid quantity $`G_d`$ we have $`(2j+d)h F((j+d)h)\le2`$. The right endpoint sum after multiplication by $F(jh)$ is at most $2/q<2.6$.

### 2.3. Difference of the linear forms

Write $`e=FJ,\ J(x)=\int(y-x)a(x,y)F(y)dy`$, using $J$ for this integral only here. We have $`|J|,|J_h|\le1.3`$. For $`d=|x-y|,\ D=|X-Y|`$,

$$
 |dF(d)-DF(D)|\le h(a(x,y)+a_h(x,y))
$$

The second term on the left is zero when $D=0$. The coordinate order cannot reverse, so $`\|\Delta J\|_\infty\le6h+1.3h\tau\le7.3h\tau`$. The first term uses the row $L^2$ norms of $`a,a_h`$ and $`\|F\|_2`$. The second uses $`\|\Delta F\|_1\le1.3h\tau`$.

With $`Y=2z-Rz,\ Y_h=2z_h-Rz_h`$ we have $`|Y_h|\le3\tau^2+90`$ and $`\int F_h|Y_h|\le17`$. Hence

$$
 |\langle\Delta e,Y_h\rangle|
 \le1.3^2h\tau(3\tau^2+90)+17\cdot7.3h\tau
 \le6h\tau^3+300\eta .
$$

We have $`\int F|\Delta g|\le\int_0^h F^3+\tau\|\Delta g\|_1\le5.3h\tau^3`$. Splitting the interval into $[0,1/2]$ and the remainder gives $`\int RF|\Delta g|\le 2\|\Delta g\|_1+2h\int F\le7\eta`$. Combining these estimates with the bound on $v$ gives

$$
 |\langle e,\Delta Y\rangle|\le 2\cdot3\cdot88\eta+
       1.3(2\cdot5.3h\tau^3+7\eta)\le14h\tau^3+540\eta.
$$

### 2.4. Remaining terms and total error

Sum the terms using the decomposition in Sections 3–4 of the [transfer theorem](transfer.en.md). In this section write $`B_{\rm out,h}`$ for the term $`B_h`$ to distinguish it from the critical exponent $B$. Since $`B_{\rm out,h}=(1/2)\int F_h a_h(x,1)`$, the product estimate in §2.2 bounds its change by $`(13+6)\eta/2\le10\eta`$. For the entrance term,

$$
 \begin{aligned}
 \int|\Delta T|\cdot |z_h-z_h(1)|
   &\le130\eta(4+32)+130\eta(32+32),\\
 \int T|\Delta z|&\le 2\cdot88\eta+1.3\cdot8\eta .
 \end{aligned}
$$

The first line splits the domain at $`x\le1/2`$. The second uses $`T\le1.3F(1-x)\le1.3g(1-x)`$ and $`\|T\|_2\le2`$. We also have $`I|\Delta z(1)|\le2\cdot1350\eta`$.

In the quadratic form the kernel change contributes an error bounded by $`2\cdot130\cdot16\eta`$. The off-diagonal contribution from the change in solution involves the integral operator $`K_W`$ and is bounded by $`\|W\|_{\rm rows,2}(\|z\|_2+\|z_h\|_2)\|\Delta z\|_1\le3\cdot8\cdot90\eta`$. On the diagonal,

$$
 z_h^2-z^2-\frac{g_h^2-g^2}{A^2}
  =2(z-g/A)\frac{\Delta g}A+v(z_h+z+\Delta g/A) .
$$

We again use $`\|z-g/A\|_\infty\le34`$ and $`\|z_h+z+\Delta g/A\|_2\le12`$, multiplying by $`\|\mu\|_\infty\le2`$. Furthermore,

$$
 \int|\mu-I|\cdot|g_h^2-g^2|
 \le40\|g\|_2\|x^a\Delta g\|_2\le480\eta .
$$

For the endpoint shift, the right-hand side $`r_h`$ of the equation for $`d_h`$ satisfies $`\|r_h\|_1=2h(\tau^2-1)\le2\eta`$. Hence $`\|d_h\|_1\le2\eta`$ and $`\|K_h d_h\|_2\le14\eta`$. The same partition as in §4 of the transfer theorem gives

$$
 \int|z_h d_h|\le(4\cdot14+32\cdot2+5\cdot4)\eta\le200\eta .
$$

Thus $`|Q_h(z_h,d_h)|\le(6\cdot200+6\cdot4\cdot3)\eta`$ and $`|\mathcal E_h(d_h)|\le1.3\tau\cdot2\eta`$. Dividing the errors by $`\eta`$ gives the following bounds.

|Term|Bound on the constant part|Bound on the coefficient of $`\tau`$|
|---|---:|---:|
|$`B_{\rm out}`$|$10$|0|
|$T$|$`130\cdot100+2\cdot88+1.3\cdot8+2\cdot1350`$|0|
|$`\mathcal E`$|$300+540$|20|
|$Q$|$`260\cdot16+3\cdot8\cdot90+2(68\cdot2+88\cdot12)+480`$|0|
|Two terms involving $`d_h`$|$`6\cdot200+6\cdot4\cdot3`$|2.6|

The total is at most $`27192.4+22.6\tau`$, proving (2). [Rational check](cutoff.py) · [Record](cutoff.txt)

## 3. The large-amplitude-ratio theorem

When $`\tau\ge180`$, the bound $`n^b\ge\tau`$ ensures $`n\ge4`$. Applying (1) and (2) to the chosen power-law extension gives

$$
 H_h>H[F]+h\tau^2(0.145\cdot9\tau^2-30000-24\tau)
      \ge H[F]+7962h\tau^2 >0 .
 \tag{3}
$$

The expression in parentheses is increasing for $`\tau\ge180`$ and equals $7962$ at $`\tau=180`$. For every admissible grid sequence in this range, the corresponding continuum profile at the same exponent thus gives a stricter positivity test. The comparison requires no particular single-breakpoint profile.

The [earlier positivity theorem](../../ratio_surf/positive/README.en.md) covers $`0\le b\le0.226`$. For the remaining range $`0.226\le b\le B`$, the [bounded-amplitude-ratio theorem](../cap/README.en.md) gives positivity at every size for sequences with $`\tau\le180`$. Together with (3) this proves positivity even at $b=B$. The [general upper bound](../../ratio_wave/global.en.md) gives $`b_{\rm sup}\le B`$, so

$$
 \boxed{b_{\rm sup}=b_\infty,\qquad c_N[f]>0\quad(f\in\mathcal F_{b_\infty},\ N\ge3).}
$$

Thus the supremum for positivity at all sizes is attained. To determine the critical exponent for general couplings it remains, at this stage, to minimize the continuum functional. This theorem makes no assumption about whether its minimizer has a single breakpoint. The [subsequent global proof](../../ratio_current/README.en.md) settles that question.
