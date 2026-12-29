# Correcting the endpoint residual to enclose the zero at breakpoint 0.6661973

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Fix $`u=0.6661973`$. Denote the nearby zero of the [previously defined](../../ratio_break/upper/README.en.md) continuum quantity $`H(b,u)`$ by $`\beta(u)`$. Every terminating decimal here is an exact rational number. The [calculation](results.txt) gives

$$
 \boxed{0.22963485289499052<\beta(0.6661973)<0.22963485289499095},
 \qquad
 \boxed{b_{\rm sup}<0.22963485289499095}.
$$

The first interval has width $`4.3\cdot10^{-16}`$. Its left endpoint gives no lower bound for $`b_{\rm sup}`$ under general couplings. We assume no optimality of this breakpoint.

For any integer $`m\ge2^{2048}`$ take $`N=m+1,\ f_{u,b}(j)=\min(j,um)^{-b}`$, leaving $`um`$ unrounded. With $`F(x)=\min(x,u)^{-b},\ A_m=m^{-1}\sum_{j=1}^m F(j/m)^2`$ define

$$
 H_m=\frac{A_m^2 c_{m+1}[f_{u,b}]}{2mF(1/m)}
$$

We certify even the finite-grid signs at both endpoints.

| $`b`$ | $`H_m`$ at $`u=0.6661973`$ |
|---|---:|
| $`b_- = 0.22963485289499052`$ | $`>3.08\cdot10^{-16}`$ |
| $`b_+ = 0.22963485289499095`$ | $`<-1.15\cdot10^{-15}`$ |

In particular,

$$
 b_+\le b\le0.229634853628
 \quad\Longrightarrow\quad
 c_{m+1}[f_{0.6661973,b}]<0<c_{m+1}[f_{2/3,b}] .
$$

## 1. Solving again only at the endpoint

Use the integrals and partition from [the previous §2](../../ratio_break/upper/README.en.md). Recall the notation

$$
 s=2b,\quad a=1-s,\quad q=1-b,\quad C=u^{-b},\quad
 P=F^2,\quad A=\int P,\quad M_4=\int P^2,\quad V=\sqrt{M_4-A^2}.
$$

Set $`k(x,y)=P(|x-y|)`$ and $`Lv(x)=\int k(x,y)(v(x)-v(y))\,dy`$. Use the mean-zero solution of $`Lz=P-A`$. For a trial solution $`v`$ let the residual be $`D=Lv-P+A`$ with $`\epsilon\ge\|D\|_2`$. The endpoint coefficient of the linear term is $`-I=-\int T(x)\,dx`$. Since the endpoint row has diagonal $`A`$, set

$$
 v_*(x)=v(x)\ (0<x<1),\qquad
 v_*(1)=v(1)-D(1)/A,\qquad
 H[v_*]=H[v]+I D(1)/A .
$$

This gives $`D_*(1)=0`$ without changing the interior residual. A constant shift leaves $`H`$ unchanged. Indeed $`\int F(x)J(x)\,dx=0`$ by antisymmetry and $`\int U(x)\,dx=0`$ by symmetry of $`W`$. We may thus center $`v_*`$ and set $`e=v_*-z`$.

Because $`k\ge C^2`$, the mean-zero subspace satisfies $`L\ge C^2\mathrm{Id}`$. With $`\|v\|_L^2=\langle v,Lv\rangle`$,

$$
 \|e\|_2\le\epsilon/C^2,\quad
 \|e\|_L\le\epsilon/C,\quad \|z\|_L\le V/C,\quad
 |e(1)|=\frac{|\int(P(1-y)-A)e(y)\,dy|}{A}
 \le\frac{V\epsilon}{AC^2}.
$$

From $`F(t)\le Ct^{-b}`$ we obtain $`0\le G(d,p)\le C^2[p(p+d)]^q/q\le C^2/q`$. Thus $`|T(x)|\le (C^2/q)F(1-x)`$, and $`dF(d)\le C,\ \int F\le C/q`$ gives $`|J|\le C^2/q`$ as well. Taking the difference of two values of $`G`$ yields

$$
 |W(x,y)|\le(C^2/q)F(d)\le(C/q)k(x,y).
$$

The absolute value of the bilinear form for the quadratic term is therefore at most $`(C/q)\|v\|_L\|w\|_L`$. The interior linear term is bounded by $`(C^2/q)\sqrt A(1+2+1)\|e\|_2`$ and the endpoint term by $`I|e(1)|`$. Hence

$$
 \left|H-\left(H[v]+\frac{I D(1)}A\right)\right|
 \le\frac{\epsilon}{C^2}
 \left(\frac{4C^2\sqrt A}q+\frac{I V}A+\frac Cq(2V+\epsilon)\right).
 \tag{1}
$$

At $`b_1=0.229634852894991`$ the computed value of $`H[v]`$ is approximately $`+1.37914\cdot10^{-12}`$ and the correction about $`-1.41703\cdot10^{-12}`$. Retaining the sign of the correction matters.

## 2. Trial solution and quadrature errors

The [integer coefficient table](trial.json) has three rows. On the intervals with widths $`(1-u,2u-1,1-u)`$ use local coordinate $`0<t<1`$. For $`i=0,1,2`$ take

$$
 v(x)=\mathbf1_{i=0}x^{-s}/A+p_i(t)
 +\sum_{\lambda\in\{a,2a-1,3a-1,4a-1\}}
 \{t^\lambda p_{i,\lambda}(t)+(1-t)^\lambda r_{i,\lambda}(1-t)\}.
$$

In each row the first 15 entries are the ascending coefficients of $`p_i`$, followed by four groups of seven for $`p_{i,\lambda}`$ and four groups of seven for $`r_{i,\lambda}`$. Divide all entries by $`10^{18}`$. Use the left limit for $`v(1)`$. The absolute coefficient sum per row is less than 10.

Follow §§2–3 of the [previous triangulation and quadrature error proof](../../ratio_break/upper/README.en.md), adjusting the complex-strip constants for the polynomial degree. Set $`Z=\int kv,\ U=\int W(x,y)(v(x)-v(y))\,dy`$. For the quadratic term of $`H[v]`$ integrate $`vU-I x^{-2s}/A^2`$ and add back $`I/((1-2s)A^2)`$. Use $`t=\sigma(z)=e^z/(1+e^z)`$ and similarly for the inner variable, complexifying only one variable at a time.

- In $`|\Im z|\le2.4`$ each base has modulus between $`1/3`$ and three times the real value corresponding to the real part. The derivative factor of the transformation is at most 9. Since $`\lambda+6<14`$, the bound $`10\cdot3^{14}+2<4.8\cdot10^7`$ gives $`|v|\le4.8\cdot10^7 x^{-s}`$. Right-hand sides below use the real coordinates corresponding to the real parts.
- We have $`|k|\le2d^{-s},\ |W|\le160d^{-b}`$. Before the derivative factor 9, inner absolute integrals are bounded for $`Z`$ by $`3\cdot2\cdot4.8\cdot10^7\cdot19<5.5\cdot10^9`$, for $`J`$ by $`50`$ and for $`U`$ by $`3\cdot160\cdot4.8\cdot10^7(4x^{-s}+8)\le2.8\cdot10^{11}x^{-s}`$. Use $`3\cdot10^{12}x^{-s}`$ for the inner boundary integral. For $`J`$ and endpoint $`Z(1)`$ omit the factor $`x^{-s}`$.
- With $`m(x)=\int k(x,y)\,dy`$ we have $`|m(x)|\le24`$. In the first interval $`m(x)-A=x^a/a-C^2x`$ and $`a>s`$, so singular terms cancel in $`m(x)v(x)-P(x)`$. The regular terms of $`v`$ sum to at most $`10\cdot3^{14}`$ even in the other intervals. Hence $`|D|\le7\cdot10^9`$. The boundary integral for $`D^2`$ is at most $`9\cdot5\cdot10^{19}`$ and for $`vU`$ it is at most $`9\cdot4.8\cdot10^7\cdot2.8\cdot10^{11}/(1-2s)<1.58\cdot10^{21}`$. The remaining terms of $`H[v]`$ sum to at most $`10^{15}`$. Thus $`2\cdot10^{21}`$ suffices for all outer boundary integrals.
- On the real axis $`|v|\le11x^{-s}`$ and the nonsingular part is bounded by 10 as before. Retain the previous tail constants, using the new strip bound for $`D^2`$ alone.

Let $`B\min(t,1-t)^{-\gamma}`$ bound the real-axis integrand before substitution and $`M`$ bound the boundary integral. For spacing $`\eta`$ and maximum index $`n`$ the error is bounded by

$$
 \frac{2M}{\exp(4.8\pi/\eta)-1}
 +\frac{4B e^{-(1-\gamma)n\eta}}{1-\gamma}.
$$

| Integral | $`B`$ | $`\gamma`$ | $`\eta`$ | $`n`$ | Error bound |
|---|---:|---:|---:|---:|---:|
| Inner |4000|$`s`$|0.198|525|$`2\cdot10^{-20}`$|
| Outer $`D^2`$ |$`5\cdot10^{19}`$|0|0.120|1360|$`1.1\cdot10^{-33}`$|
| Outer $`H[v]`$ after correction |20000|$`3b`$|0.120|1360|$`2.4\cdot10^{-17}`$|
| Outer $`I`$ |8|$`b`$|0.120|1360|$`1.1\cdot10^{-33}`$|

For inner $`Z,U`$ multiply both $`B`$ and the error in the table by $`x^{-s}`$. The positive outer sum $`S`$ satisfies $`S[x^{-2s}]=S[(1-x)^{-2s}]<100`$. Denote quantities after inner quadrature by hats. Then

$$
 \epsilon=\sqrt{(\sqrt{S[\widehat D^2]}+2\cdot10^{-19})^2+1.1\cdot10^{-33}},
 \qquad |D(1)-\widehat D(1)|<2\cdot10^{-20}.
$$

The total quadrature error in $`H[v]`$, in order of outer integration, inner integration and replacement of $`I`$, is bounded by

$$
 2.4\cdot10^{-17}+2\cdot10^{-20}\cdot100(11+1.1\cdot33)
       +113\cdot1.1\cdot10^{-33}<1.2\cdot10^{-16}.
$$

The [quadrature code](quad.py) uses 210-bit Arb intervals and splits outer indices $`k`$ into three disjoint sets by $`|k|\bmod3`$. We obtain $`S[\widehat D^2]<3.5720\cdot10^{-30}`$, $`\epsilon<1.891\cdot10^{-15}`$ and a right-hand side in (1) below $`2.946\cdot10^{-14}`$. Thus

$$
 -6.747\cdot10^{-14}<H(b_1,u)<-8.311\cdot10^{-15}.
$$

## 3. Secants in the exponent and transfer to the finite grid

Set $`b_0=0.229634852896`$. Apply (1) also to the [first block of the earlier calculation](../../ratio_break/upper/results.txt). The record omits $`I(b_0)`$, but by $`|I_b|<32`$ we can enlarge the present $`I(b_1)`$ by radius $`32(b_0-b_1)`$. Indeed, expanding the integral of $`T`$ gives a triple product of $`F`$. If $`\Lambda`$ is the sum of $`-\log\min(x,u)`$ over its arguments, the factor from differentiating in $`b`$ satisfies $`\Lambda\le e^{0.15\Lambda}/0.15`$. Thus for $`\beta=b+0.15`$,

$$
 |I_b|\le I(\beta)/0.15
 \le\frac{u^{-3\beta}}{0.15(1-\beta)^2}
 <\frac{1.2^3}{0.15\cdot0.62^2}<32.
$$

Use the errors in [§3 of the earlier proof](../../ratio_break/upper/README.en.md). The inner constant is $`4\cdot10^{-17}`$, the outer error for $`D^2`$ is $`7\cdot10^{-28}`$, and the total error for $`H[v]`$ is $`4\cdot10^{-13}`$. After correcting the endpoint,

$$
 -1.44370\cdot10^{-10}<H(b_0,u)<-1.42537\cdot10^{-10}.
$$

On $`b_0-2\cdot10^{-12}\le b\le b_0`$ use the [second derivative bound](../../ratio_break/variation/branch.en.md) $`|H_{bb}|<1.4\cdot10^6`$. By the mean value theorem,

$$
 -H_b(b,u)\in D_b :=
 \frac{H(b_1,u)-H(b_0,u)}{b_0-b_1}
 +[-2.8,2.8]\cdot10^{-6}
 \subset(141.1988,143.0736).
$$

The [checker](verify.py) uses the unrounded intervals and adds the grid uncertainty to both sides of $`H(b_1,u)+(b_1-b_\pm)D_b`$. In the present range $`b\le0.229634853628`$, §4 of the [previous transfer](../../ratio_break/upper/README.en.md) gives

$$
 |H_m-H|\le427704\,m^{-(1/2-2b)}<4\cdot10^{-20}
 \qquad (m\ge2^{2048}).
$$

This proves the two signs stated at the outset. The nearby continuum zero is unique and $`\beta(u)\in b_1+H(b_1,u)/D_b`$.

For monotonic decrease of $`H(b,u)`$ from $`b_0`$ to the right through $`b\le0.229634853628`$, and for $`140<-H_b<144`$ at $`u=2/3`$, use [the earlier secant bound (2)](../../ratio_break/narrow.en.md). At the latter breakpoint $`H(b_0,2/3)>1.05433\cdot10^{-7}`$, so from $`b_+`$ to the right endpoint the grid lower bound is

$$
 1.05433\cdot10^{-7}-144(0.229634853628-b_0)-4\cdot10^{-20}>0.
$$

This separates the signs of the two breakpoints over the entire interval without assuming monotonicity of finite $`H_m`$. The sequence $`f_{u,b}`$ is nonincreasing and log-convex, with $`j^bf_{u,b}(j)`$ nondecreasing. At fixed $`m`$ continuity preserves strict negativity at $`b_+`$ for slightly smaller exponents. Thus the supremum for general couplings is strictly below $`b_+`$.

## 4. Reproduction

Use Python and python-flint 0.9.0 from the repository root. The following two commands suffice when using [partial sum 0](part0.json), [partial sum 1](part1.json), [partial sum 2](part2.json) and the previous records.

~~~sh
python -B generalN/ratio_wave/upper/verify.py
python -B generalN/ratio_wave/upper/check.py
~~~

The [separate cross-check](check.py) evaluates coefficients by sums of powers and $`G`$ by differences of antiderivatives. It found agreement in 99 small sums integrating both inner directions directly, as well as the sums of $`B,T,I,X2`$ over all 8,163 outer points. See the [comparison output](check.txt) and [proof-check output](results.txt).

To recompute the double quadrature, run these three commands before the two above. They overwrite the supplied partial sums. Omit `--save` to compare only the output.

~~~sh
python -B generalN/ratio_wave/upper/quad.py 0 --save
python -B generalN/ratio_wave/upper/quad.py 1 --save
python -B generalN/ratio_wave/upper/quad.py 2 --save
~~~

To reproduce the older calculation as well, compare D2, D1 and H for the central example in the [previous procedure](../../ratio_break/upper/README.en.md). [Trial solution generation](choose.py) uses NumPy weighted least squares for exploration. It reproduced the table in the original environment. The proof fixes the rounded integer table.
