# The 46 reference profiles at exponent 0.229 and their adjoint residuals

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Results](summary.csv) · [Integer trial coefficients](trials.txt) · [Quadrature sums](sums.txt) · [Cell lower bounds](fields.csv) · [Density upper bounds](upper.csv) · [Verification](check.py)

Set $`b=229/1000,\ s=2b,\ a=1-s,\ q=1-b`$. For each $`i=54,\ldots,99`$ choose one location satisfying $`i/100-10^{-6}<u^s\le i/100`$, written as $`u=U/10^6`$.

$$
 F(x)=(u/\min(u,x))^b,\quad P=F^2,\quad A=\int P=1+su/a,\quad
 j=\int xP(x)\,dx=1/2+\frac{su^2}{2(2-s)} .
$$

For $`H,L,U_W,G,T,e,W,I,B`$ follow the [continuum formulas](../../ratio_wave/variation/README.en.md). Here $`U`$ is a location integer and $`U_W`$ the signed-kernel Laplacian. Write $`R`$ for reflection. For each profile use the centered primal and adjoint trial functions $`v,l`$ to define

$$
 \begin{aligned}
 V&=Lv-P+A,\qquad
 E_l=Ll-T-2e+Re+2U_W v+(I/A)RP,\\
 v_1&=v(1)-V(1)/A,\qquad
 H_v=B+\langle T,v-v_1\rangle+\langle e,2v-Rv\rangle-\langle v,U_Wv\rangle .
 \end{aligned}
$$

Use $`v_1`$ as the endpoint value. The columns Rhi and Rlhi bound $`\epsilon=\|V\|_2,\ \eta=\|E_l\|_2`$ above, and Hlo and Hhi enclose **all three quantities $`H[F],H_v,H_v-\langle l,V\rangle`$**. At all 46 points,

$$
 H[F]\ge0.062872,\qquad
 \epsilon\le0.000060,\quad\eta\le0.000098.
$$

These are results for individual single-breakpoint profiles without interpolation assumptions between points. For general profiles choose one reference for each interval containing $`Z(1/1024)`$ and treat the remainder by variation.

## 1. Trial functions and finite sums

The [coefficients](trials.txt) are space-separated. Each row begins with $`i,U,d_0,k,m,10^{15}I_0`$. Sorting $`0,u,1-u,1`$ in ascending order defines three intervals with local coordinate $`t`$ on each.

$$
 p(t)=p_0(t)+\sum_{j'=1}^k
 \big[t^{\lambda_{j'}} p_{j'}(t)+(1-t)^{\lambda_{j'}}r_{j'}(1-t)\big],
 \qquad\lambda_{j'}=j'a-\mathbf1_{j'\ge2}.
$$

We have $`d_0\le8,\ k,m\le4`$. Divide integers by $`10^{15}`$. For $`p_0`$ read $`d_0+1`$ entries, and for $`p_1,\ldots,p_k`$ and $`r_1,\ldots,r_k`$ read $`m`$ entries each, in ascending power order. The first half gives the three intervals of the primal trial function $`p`$, the second the three intervals of the adjoint $`p_{\rm ad}`$. Here $`p_{\rm ad}`$ denotes a distinct function, independent of differentiation. Before subtracting means,

$$
 v=p+P/A,\qquad
 l=p_{\rm ad}+j(2F+RF)/A-I_0(2P+RP)/A^2 .
$$

Add the singular terms on all intervals. Absolute coefficient sums per interval are below 435 for the primal and 887 for the adjoint. We make no accuracy assumption on least squares in [candidate generation](fit.py).

The [quadrature program](sums.cpp) uses §§1–3 and 5 of the [94-point single-breakpoint partition and trapezoidal rule](../../ratio_tide/global/quadrature.en.md). Enclose $`b`$ in the ball $`0.229\pm10^{-16}`$ and take $`u`$ as an exact rational. Use maximum index 555 and spacing 0.151 outside, 218 and 0.268 inside. For each $`x`$ evaluate $`K v=\int P(|x-y|)v(y)\,dy,\ J=e/F,\ U_W v,\ K l,\ RJ`$ on the same partition. Obtain $`RJ`$ by reversing the reflected integration direction. For $`V(1)`$ evaluate $`K v(1)`$ by the same inner quadrature. Constant differences eliminate the means. For $`H_v`$ the remaining constant term in $`e(2v-Rv)`$ also integrates to zero by $`\int e=0`$.

For $`H_v`$ subtract from $`vU_W v`$ the leading left endpoint term $`IP^2/A^2`$ and restore the integral $`\int P^2=1+2su/(1-2s)`$. For the adjoint, as in §3 of the [earlier endpoint correction](../../ratio_surf/upper/derivation.en.md), evaluate

$$
 E_0=Ll-T-2e+Re+2U_Wv+(I_0/A)RP-2(I-I_0)P/A
$$

We have $`\|E_l-E_0\|_2\le3\sqrt{\int P^2}\,|I-I_0|/A`$. The table verifies $`|I-I_0|<10^{-8}`$. For $`E_0`$ enclose $`I`$ with the finite sum of $`T`$ enlarged by $`10^{-12}`$.

### Error constants

In the 94-point quadrature notation let $`\operatorname{Trap}(M,h)+\operatorname{Tail}(B,\gamma,n,h)`$ be the error in each row. Sum two rows for $`H_v`$. In the inner integrals multiply $`Kv,U_Wv`$ additionally by $`x^{-s}`$ and $`Kl`$ by $`\theta^{-s},\ \theta=\min(x,1-x)`$. No multiplier is needed for $`J,RJ`$.

|Integral| $`M`$ | $`B`$ | $`\gamma`$ | Error bound |
|---|---:|---:|---:|---:|
|Inner $`Kv`$ | $`10^{10}`$ |8000| $`s`$ | $`1.1\cdot10^{-9}`$ |
|Inner $`J,RJ`$ |2000|24| $`s`$ | $`3.2\cdot10^{-12}`$ |
|Inner $`U_Wv`$ | $`4\cdot10^{11}`$ |22000| $`s`$ | $`3\cdot10^{-9}`$ |
|Inner $`Kl`$ | $`2\cdot10^{10}`$ |33000| $`s`$ | $`4.4\cdot10^{-9}`$ |
|Outer $`V^2`$ | $`10^{19}`$ | $`10^8`$ |0| $`10^{-23}`$ |
|Outer $`E_0^2`$ | $`10^{25}`$ | $`1.5\cdot10^{10}`$ | $`s`$ | $`2.2\cdot10^{-9}`$ |
|Outer corrected integrand of $`H_v`$ | $`4\cdot10^{19}`$ | $`7\cdot10^6`$ | $`s`$ | $`10^{-11}`$ |
|Remainder of the same integrand | $`4\cdot10^{19}`$ | $`10^4`$ | $`3b`$ | $`6\cdot10^{-7}`$ |
|Outer $`T,B`$ |2000|5| $`b`$ | $`10^{-20}`$ |

**Complex strip.** The powers of $`p,p_{\rm ad}`$ have exponents at most 8 and $`887\cdot3^8<5.83\cdot10^6`$. Thus before centering we can use $`|v|\le6\cdot10^6 x^{-s},\ |l|\le6\cdot10^6\theta^{-s}`$. For $`m(x)=\int P(|x-y|)\,dy`$ the estimate $`|m-A|\le24x^a`$ and its reflection remove the singular power $`x^{-s}`$ from $`mv-P`$. Hence we can use the complex bounds for $`Kv,J,U_W v,V^2,H_v`$ from the 94-point proof. Bound $`Kl`$ by $`9\cdot3\cdot2\cdot6\cdot10^6\cdot38`$. For $`E_0`$ use $`|U_Wv|\le3\cdot160\cdot6\cdot10^6\cdot12\,x^{-s}`$ and $`|m|\le24`$ to obtain at most $`10^{11}\theta^{-s}`$, giving $`9\cdot10^{22}\cdot26<10^{25}`$ for the square.

**Real axis.** Absolute coefficient sums and $`887+3j/A+3I_0/A^2<890`$ give $`|v|\le436x^{-s},\ |l|\le890\theta^{-s}`$ before centering. With at most six inner subintervals use for the tails of $`Kv,U_Wv,Kl`$ respectively $`6\cdot436\cdot3,\ 6\cdot436\cdot2\cdot4,\ 6\cdot890\cdot6`$. The bound $`|V|<10^4`$ follows from $`|m|\le2.6,\ |m-A|\le3x^a,\ |Kv|\le436\cdot19`$. Denoting the row sum of $`W`$ by $`m_W`$, we have $`|m_W|\le2.6,\ |m_W-I|\le20x^q`$. Hence

$$
 \left|vU_Wv-IP^2/A^2\right|\le
 \left(436^2\cdot2.6+20+436^2\cdot1.3\cdot8\right)x^{-s}.
$$

Even dividing by $`a`$ to include total outer interval lengths gives less than $`7\cdot10^6`$. The remainder satisfies $`1.3(1+5\cdot436)/(1-3b)<10^4`$. Singular terms in $`P,RP`$ for the adjoint combine with $`m-A`$ or $`m_W-I`$. For what remains, $`|Kl|\le890\cdot38,\ |U_Wv-IP/A|\le435\cdot2.6+20+436\cdot1.3\cdot8`$ and $`|T|,|e|,|Re|\le2\theta^{-b}`$ give $`|E_0|\le50000\theta^{-b}`$. For outer widths use $`2\cdot50000^2/a<1.5\cdot10^{10}`$.

### Propagating errors

Write $`\mathcal S`$ for the outer finite sum. Hats indicate finite inner sums. By $`\mathcal S[x^{-2s}]\le\mathcal S[P^2]/u<50`$ and its reflection we have $`\mathcal S[\theta^{-2s}]<100`$. Hence

$$
 \epsilon\le\sqrt{\mathcal S[\widehat V^2]+10^{-23}}+10^{-7},
 \qquad
 \eta\le\sqrt{\mathcal S[\widehat E_0^2]+2.2\cdot10^{-9}}+10^{-6}.
$$

In the second estimate use $`10(4.4\cdot10^{-9}+3\cdot3.2\cdot10^{-12}+2\cdot3\cdot10^{-9})`$ inside and include $`E_l-E_0`$. For $`H_v`$ bound the inner error by $`50\cdot436(3\cdot3.2\cdot10^{-12}+3\cdot10^{-9})`$ plus twice the error in $`V(1)`$. Including outer errors from the table and the error in $`I`$ leaves less than $`0.00015`$. By (1) of the [adjoint correction identity](../../ratio_surf/upper/derivation.en.md) and $`\|l\|_2<2.2`$, subtract another $`5\epsilon`$ to obtain a lower bound on all three opening quantities, or add it for an upper bound.

Columns of [sums.txt](sums.txt) give $`i,U,\mathcal S[\widehat V^2]`$ with an upper bound for the sum, the upper bound on $`|\widehat V(1)|`$, the lower endpoint and absolute upper bound of the corrected finite sum for $`H_v`$, the upper bound on $`\mathcal S[P^2]`$, lower endpoints and absolute upper bounds for $`\mathcal S[T],\mathcal S[B]`$, the upper bound on $`\mathcal S[\widehat E_0^2]`$ and the center and radius of $`\widehat V(1)/A`$. Round the last center outward in units of $`10^{-9}`$ and add two units on each side, checking for margin $`1.2\cdot10^{-9}`$ beyond the radius. Use this to bound $`v_1`$.

## 2. Trial density and cell bounds

The [cell calculation](fields.cpp) adapts the [grid sensitivity density estimates](../../ratio_crest/sensitivity/mesh.en.md) to centered primal and adjoint functions. The density here is **the trial density**. Any discrepancy from true sensitivity must be accounted for. Set $`d+t=w,\ Y=2v-Rv,\ \Delta_d v(x)=v(x)-v(x+d)`$ and define

$$
 \begin{aligned}
 C_d(x)&=(\Delta_d v(x))^2,\qquad
 R_d(t)=\int_0^{1-w} C_d-\int_t^{1-d} C_d,\\
 J_0(d,t)&= F(d)F(t)F(w)\big[(2t+d)(v(1-d)-v_1-R_d(t))
                  +d(Y(t)-Y(w))\big],\\
 D_v(r)&= F(r)F(1-r)+2P(r)\left[l(r)-(I/A)(v(1-r)-1-v_1)
                   -\int_0^{1-r}\Delta_r v\,\Delta_r l\right]\\
 &\quad+\int_0^{1-r}(J_0(r,t)+J_0(t,r))\,dt+\int_0^r J_0(d,r-d)\,dd.
 \end{aligned}
$$

Here $`D_v`$ is the log-amplitude derivative density with $`v,l`$ fixed and $`v_1=(1+\langle RP,v\rangle)/A-1`$ varying with the coefficients in $`H_v-\langle l,V\rangle`$. Exclude independent variation of $`F(1)`$. Under uniform scaling of the entire $`F`$ including the endpoint, $`H_v`$ is homogeneous of degree three and $`V`$ of degree two. The contribution from $`F(1)`$ alone is $`B-2I/A`$. Thus

$$
 \boxed{\int_0^1 D_v=3H_v-2\langle l,V\rangle-B+2I/A
       \ \ge\ 3\,\mathrm{Hlo}-\mathrm{Bhi}+2I/A.}
$$

The lower bound uses that three times the previous deduction $`5\epsilon`$ exceeds $`2\|l\|_2\epsilon`$. Restore table units before use.

### Trial values and moments

Set $`N_g=2048,\ h=1/N_g,\ B_j=[jh,(j+1)h]`$. Compute means by integrating each power $`t^\lambda`$ as $`1/(1+\lambda)`$. Split cells at trial interval boundaries and bound the regular part using the narrower of a sum of monomial intervals and the midpoint value expanded using the derivative interval. At local coordinate zero use only the former. Evaluate powers by the same binary decomposition and binomial series as above.

Write the left regular parts as $`v_0,l_0`$ and the right one as $`l_1`$. Then

$$
 \begin{array}{ll}
 v(x)=v_0(x)+P(x)/A,\quad
 l(x)=l_0(x)+2jF(x)/A-2I_0P(x)/A^2, &0<x\le2h,\\
 l(x)=l_1(x)+jF(1-x)/A-I_0P(1-x)/A^2, &1-2h\le x<1 .
 \end{array}
$$

The remaining reflected factor is constant and included in the regular tables. Using the endpoint $`F(h)`$ and regular intervals, we verified that in cell 0 $`v`$ is positive and $`l`$ negative. The same check gives negative $`l`$ in the last cell. For the cell 0 lower bound on $`v`$ add to the lower bound on $`v_0`$ the quantity $`P(h)/A`$.

In cell 0 bisect $`(2^{-k-1}h,2^{-k}h]`$ for $`k=0,\ldots,86`$, extending the last subinterval to the origin. Divide each of the next 11 cells into 16 equal pieces. On each subinterval bound the regular parts by their ranges and integrate $`v,l,v^2,vl,l^2`$ by primitives of $`F^k`$ for $`k=0,\ldots,4`$. Obtain $`l^2`$ in the last cell similarly from moments of reflected $`F`$. No pointwise upper bound on singular values is assumed.

### Three directional integrals

For $`d\in B_i,\ x\in B_j`$, $`x+d`$ falls in cell $`i+j,i+j+1`$. Put $`n=N_g-i`$. For $`i>0`$ integrate $`C_d`$ over its first $`n-1`$ full cells. Bound the last partial cell below by zero and above by the full width. In the first 12 cells only where $`v(x)>0,\ l(x)<0`$ is verified, denote the enclosure of $`v(x+d)`$ by $`v'`$ and of $`l(x+d)`$ by $`l'`$. Use

$$
 \overline{v^2}-2\bar v v'+(v')^2,\qquad
 \overline{vl}-\bar v l'-\bar l v'+v'l'
$$

to enclose means of squares and cross products. Bars denote precomputed cell means. Elsewhere multiply intervals of differences. For the final two cross-product cells use a magnitude bound on $`\Delta v`$. For $`\Delta l`$ combine leftmost two cell ranges with absolute integrals in the last two cells.

For $`C_d`$ denote the integral enclosure over the first $`j`$ cells by $`P_j`$. When $`t\in B_j`$ bound $`R_d(t)`$ above after canceling the common part by

$$
 P_{\min(j+1,n-j)}^{+}-
 \left(P_{n-1}-P_{\max(j+1,n-j)}\right)^{-}_{+}
$$

Superscripts $`+`$ and $`-`$ denote upper and lower endpoints, and subscript $`+`$ denotes positive part. For the lower bound take the positive part of the lower endpoint of $`P_{\max(0,n-j-2)}`$ minus the upper endpoint of $`P_n-P_j`$. For each nonnegative integral also use upper bound $`4\|v\|_2^2`$. When $`i=0`$ use only this constant.

- To bound $`J_0`$ below we need a lower bound on $`Y(t)`$ and an upper bound on $`Y(w)`$. At the endpoint use the cell 0 lower bound on $`v`$. For upper bounds take absolute values of the terms from $`T,E`$. When $`t`$ falls in cell 0 compute the mean of $`F(t)v(t)`$ from a primitive. When $`w`$ falls in either final cell use the first two cell bounds at the origin for the integral of $`|v(1-w)|`$.
- With $`d`$ or $`t`$ fixed integrate along the respective axis. On partial cells meeting $`w=1`$ extend the bounds to include zero. For fixed $`w\in B_k`$, each of the first $`k-1`$ cells in $`d`$ uses the enclosure of the two possible $`t`$ cells. For the rest use the entire interval $`t\in B_0`$ and a subinterval in $`B_1`$. In $`B_0`$ a bound involving both $`F(t)v(t)`$ and $`F(t)`$ adds two nonnegative upper bounds. Elsewhere when only the cell 0 factor in $`d`$ or $`t`$ has singular $`F`$, first bound the coefficient excluding the common factor, then multiply both bounds by its mean.
- All integrals above apply at indices $`2\le k\le2044`$ of the 2,048-cell grid. In this range a pair involving cell 0 cannot simultaneously encounter another factor's singularity. For $`D_v`$ see lower bounds in [fields.csv](fields.csv) and upper bounds in [upper.csv](upper.csv).

Use the center-radius method of §5 of [finite-sum rounding](../../ratio_tide/global/quadrature.en.md). In final triangle accumulation check each component has magnitude at most $`10^5`$. Rows, columns and diagonals together have at most $`3N_g+4`$ terms. After multiplication by $`h`$ the error is bounded by $`(3N_g+4)2^{-53}\cdot4\cdot10^5<10^{-6}`$. Expand each side by $`10^{-6}`$ before integer rounding.

## 3. Integrals at both ends

### Left end

Take $`\delta=2h,\ m_k=\int_0^\delta F^k=\delta F(\delta)^k/(1-kb),\ Z=\|v\|_2,\ L=\|l\|_2`$. Here $`l_0^-`$ is the regular-part lower bound above. We have $`v\ge-2,\ -1<v_1\le0`$, with $`v>2`$ and $`Y>0`$ on the left and $`v\le0`$ on the right. Integrate $`2Pl`$ directly, use nonnegativity of the reflected term and bound the cross product by $`4ZL`$ to obtain

$$
\begin{aligned}
 \int_0^\delta D_v \ \ge\ &
 2l_0^- m_2+4jm_3/A-4I_0m_4/A^2-8ZL m_2\\
 &-(2+4Z^2)(2/q+6\delta)m_1\\
 &-(24\delta Z+6Z+20\delta)m_1-4\delta m_3/A .
\end{aligned}
$$

The second line combines $`T`$ and the quadratic term. After removing $`F(r)`$, weight integral bounds for fixed $`d`$ are $`1/q`$, for fixed $`t`$ are $`1/q+2\delta`$ and for fixed $`w`$ are $`4\delta`$. In line three use for $`E`$ the estimates $`\|Y\|_2\le3Z`$, $`\|P\|_2<4`$ and $`dF(d)\le1`$. For the negative side at fixed $`w`$ use $`|Y(w)|\le2P(w)/A+10`$ and $`\int dF(d)F(w-d)\le2w`$. Rounding downward gives column Slower.

### Right end

Take $`\ell=3h,\ m=0.0085,\ n=0.054,\ Z=1.74,\ L=2.2,\ A_+=1.85,\ v_+=1.1,\ R_0=0.039Z`$. In this paragraph norms and similar quantities denote upper bounds. We have $`\int_0^\ell F<m,\ \int_0^\ell P<n,\ \int_0^\ell |v|<R_0`$. For $`r\ge1-\ell`$ we have $`|v(r)|\le v_+,\ l(r)<0,\ v(1-r)>0`$, in particular $`F(r)=1`$.

At fixed $`w=r`$ the coefficient in $`E`$ of $`v(1-r)`$ is
$`\int_0^r d F(d)F(r-d)\,dd\le rA/2\le2I/A`$. Cancel it against the single term $`-2(I/A)v(1-r)`$. The two moving arguments in the cross product range over disjoint intervals, bounding the absolute integral by $`2ZL`$. After these steps each term of $`D_v`$ integrated over $`[1-\ell,1]`$ satisfies the following bounds.

|Term|Integral bound|
|---|---|
|Single term| $`m+4ZL\ell+2\ell`$ |
| $`T`$ | $`2m(R_0+\ell)+2m(v_++1)\ell+2(3.46Z+A_+)\ell`$ |
| $`E`$ | $`2\ell\sqrt n Z+3v_+\ell m+R_0m+4v_+\ell m+2R_0m+(3\sqrt{A_+}Z+v_+A_+)\ell`$ |
|Quadratic term| $`16m Z^2\ell+4A_+(Z^2+v_+^2\ell)\ell`$ |

The terms from $`T,E`$ are ordered by fixed $`d,t,w`$. For fixed $`d`$ or $`t`$ the free variable lies in $`[0,\ell]`$. For $`T`$ at fixed $`w`$ use $`\|P\|_2<3.46`$. On the positive side of the quadratic term with fixed $`w`$ the interval $`x\in[t,1-d]`$ has length at most $`\ell`$ and $`x+d\ge1-\ell`$, giving $`\int_t^{1-d} C_d\le 2(Z^2+v_+^2\ell)`$. The [rational check](check.py) puts the table sum below $`0.11`$.

## 4. Table units and reproduction

- In every table the first column t denotes $`i=54,\ldots,99`$. Cell tables separately index i from zero. U, bounds, squared integrals and residuals use units of $`10^{-6}`$, except I0 in units of $`10^{-15}`$.
- In [summary.csv](summary.csv), z2hi and l2hi bound the squared integrals of the trial functions above. In [fields.csv](fields.csv) they bound cell means of squares. Columns F, z and l give cell ranges except all three in cell 0 and l in the final cell, which give mean enclosures. Column z denotes the trial function $`v`$.
- Dlo and Dhi bound $`D_v`$ below and above. Bhi, TEhi, Qhi and Qrhi bound respectively the reflected product, the sum of absolute integrals of the two components from $`T,E`$ and two nonnegative quantities from the first and second integrals of $`R_d`$. **Zeros in the first two and last three cells of these six columns are unused fields** with no claim about the values.
- [heads.csv](heads.csv) is an intermediate table from the cell check. Columns give position, $`A,v_1`$, two squared integrals, ranges of three regular parts at the two ends and $`I_0`$ in that order.

From the project root Python can reapply analytical errors to the saved tables. Additional recomputation uses C++17 and IEEE 754 binary64 with rounding to nearest. Disable fast math, reassociation and fused multiply-add contraction. In a Windows Visual C++ development environment run

~~~powershell
python -B generalN/ratio_reef/lower/check.py
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_reef/lower/sums.cpp
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_reef/lower/fields.cpp
python -B generalN/ratio_reef/lower/check.py --fields .\fields.exe
python -B generalN/ratio_reef/lower/check.py --fields .\fields.exe --sums .\sums.exe
~~~

For this study we recomputed the finite sums at 46 points and compared all 94,208 cells by [regenerating the cell table](replay.txt). The last command also recomputes finite sums and compares them to saved values. If rounding differs on a different platform, use a separate working copy, specify both executables and add `--build` to regenerate tables in that environment. Run the higher-level checks on those tables as well.
