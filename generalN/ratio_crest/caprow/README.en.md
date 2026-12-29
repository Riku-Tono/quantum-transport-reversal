# Suffix sums at exponent 0.230 and improvements from row position

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`b=23/100,\ s=2b=23/50,\ t=1-b=77/100,\ n\ge2^{24}`$. As in the [general row lemma](../row/README.en.md), $`a_d=f(d)/f(n)`$ satisfies $`a_n=1`$ and $`(d/(d+1))^b\le a_{d+1}/a_d\le1`$. The row lemma below needs no upper bound on $`a_1`$.

## 1. Available coefficients

Set $`m=n-p+1,\ r=m/n,\ k_d=a_d^2`$. Interpolate $`a(x)`$ linearly in log–log coordinates, extending constantly to the left of the first point, and write $`k(x)=a(x)^2,\ Z(x)=x^s k(x)`$. The [first term of the row](../../general_coupling/ratio/README.en.md) is

$$
 W^+_{p,d}=a_dG_d(m-1-d),\qquad
 G_d(M)=\frac1{n^2}\sum_{j=1}^M(2j+d)a_j a_{j+d}.
$$

Thus for the original $`W_{p,p+d}`$ subtract $`a_dG_d(p-1)`$ after applying the bounds below.

**Reference constants by upper endpoint at $`Y`$.** Use $`0.565\le c\le0.605`$. In the [weighted triangle sum](../../ratio_next/row/README.en.md), §§1–2, set $`Y=17/32,\ p_0=1000,\ K=8192`$. In each row of the [previous table](../../ratio_break/large/rows.py) increase $`1000c`$ by $`6`$ and check all 26 rows by [integer arithmetic](rowref.py). In each box choose the entry covering the upper bound on $`Z(Y)`$ to obtain $`c`$. The [log](rows.txt) gives a final upper bound of at most $`-4200\cdot10^{-6}`$. For $`r\ge1/16`$ we have $`m\ge2^{20}>16384`$. Thus the factor $`r^{2-b}`$ of §2 remains available, and for every $`D=1,\ldots,m-1`$,

$$
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le r^{2-b}c\sum_{d=D}^{m-1}k_d
 \le r^{2-3b}c\sum_{d=D}^{m-1}k_d .
$$

**Triangle coefficient table.** Set $`\delta=1/1024,\ X=5/32,\ Y=17/32,\ \gamma=8/25`$. For each row of the [dedicated table](coefficients.csv), $`(1000u,1000\ell,10^6 C)`$, if $`\ell\le Z(\delta),\ Z(Y)\le u`$ use

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\quad L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\quad
 \Psi=\frac7{10}\int_X^Y(x-X)(U-k),\qquad
 c_\triangle=C+\gamma\Delta-\Psi
 \end{aligned}
$$

For instance the entry $`\ell=0.750,\ u=0.900`$ gives $`C=0.573080`$. We verified $`0.54\le C\le0.76`$, $`\Psi\le0.091(u-\ell)<0.04`$ and $`\Delta\le(1-Y)(Y^{-s}-1)`$, hence $`1/2<c_\triangle<1`$.

Set $`c_{\ast}=\min(c,c_\triangle)`$, using $`c_{\ast}=c`$ when the triangle table is omitted. For every row and every suffix,

$$
 \boxed{\displaystyle
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le \begin{cases}
 r^{1.31}c_{\ast}\displaystyle\sum_{d=D}^{m-1}k_d,&r\ge1/2,\\
 r^{1.31}(c_{\ast}+0.00015)\displaystyle\sum_{d=D}^{m-1}k_d,&1/16\le r<1/2,\\
 0.020\displaystyle\sum_{d=D}^{m-1}k_d,&r<1/16.
 \end{cases}}
 \tag{1}
$$

The same coefficient applies with nonnegative, nondecreasing weights on the terms. For every $`r`$ the coefficient $`c_{\ast}`$ itself also bounds the ratio.

## 2. Proof at the changed exponent

Apply the triple-product secants, long-distance denominator correction and monotone prefix comparison from the [general row lemma](../row/README.en.md), §§2–5, unchanged. The hypotheses $`0<b<1/2`$ and, in each row, $`Y^s\le u,\ \ell\ge0.6`$ hold. Recompute everything from endpoint powers to the triangle table at the new exponent. Thus for $`\delta\le z\le3/4`$,

$$
 \mathcal N(z)-c_\triangle\mathcal D(z)<-4\cdot10^{-6},\qquad
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\quad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

Check the constants for transfer to finite sums. We have $`W^+_{p,d}/k_d\le r^{2t}(1-d/m)^t/(t a_d)`$. If $`r<1/16`$ then $`16^{-77/50}/t<0.020`$, verified by $`5000^{50}<77^{50}16^{77}`$. If $`r\ge1/16`$ then $`m\ge2^{20}`$. For $`d/m\ge3/4`$ we have $`(1/4)^t/t<1/2`$. For $`(d-1)/m<\delta`$ too, $`s>4/9`$ implies $`a_d^2\ge k(\delta+2^{-20})>0.6\cdot16>4/t^2`$. Thus at both ends $`W^+_{p,d}/k_d\le r^{2-3b}/2`$.

In the remaining range $`z=(D-1)/m\in[\delta,3/4]`$ we have $`3/((1-s)t)<8`$ and $`k(z)\le1024^s<25`$. By the rectangle comparison in §1.1 of the same lemma,

$$
 \frac1m\sum_{d=D}^{m-1}W^+_{p,d}\le r^{1.31}(\mathcal N(z)+8/m),\qquad
 K_m=\frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-25/m .
$$

Here $`\mathcal N(z)+8/m\le c_\triangle K_m+33/m-4\cdot10^{-6}`$, and if $`r\ge1/2`$ then $`33/m\le33/2^{23}<4\cdot10^{-6}`$. Also, throughout $`r\ge1/16`$,

$$
 \frac{33}{mK_m}\le\frac{33}{2^{20}/4-25}<0.000126<0.00015 .
$$

Together with the reference estimate this gives (1).

## 3. Verification

The [main check](triangle.py) uses coefficient scale $`S=10^6`$ and $`N=4096`$ subdivisions. Since $`4096^s<46`$, intermediate signed prefix sums in §5 of the lemma use $`3\cdot2176\cdot46\cdot20S^2<2^{63}`$. For the final sum even with $`U_i<46`$ the bound $`(1200+4)NS^2<2^{63}`$ suffices. All other integer ranges and rounding are unchanged. The [cross-check](check_triangle.py) separately computes triangle integrals on selected cells for each upper endpoint and checks starting points in every row using arbitrary-precision Python integers.

~~~sh
python -B generalN/ratio_crest/caprow/rowref.py
python -B generalN/ratio_crest/caprow/triangle.py
python -B generalN/ratio_crest/caprow/check_triangle.py
~~~

See the [triangle verification log](results.txt). Add `--generate` to `triangle.py` only to regenerate the table.
