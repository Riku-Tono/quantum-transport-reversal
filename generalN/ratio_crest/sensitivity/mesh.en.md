# Enclosing the sensitivity density on 8192 cells

**English** · [日本語](mesh.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Bound from below the trial density $`D_0`$ obtained from (2) of the [global sign theorem](README.en.md). Use interval enclosures for the critical exponent, breakpoint and $`I`$. The mesh $`N=8192,\ h=1/N`$ is for integration and unrelated to physical chain size. At shared boundaries of $`B_i=[ih,(i+1)h]`$ for $`0\le i<N`$ one-sided limits suffice.

## 1. Enclosing functions and products

The [ball calculation](mesh.py) keeps the coefficients and powers of the [earlier trial functions](../../ratio_surf/upper/derivation.en.md), §2. Constants fixed at $`b_0=0.22963485289499074,\ u_0=0.66619729175,\ s_0=2b_0`$ carry subscript $`0`$. Use the main trial solution $`v`$ before centering and $`l`$ after subtracting the adjoint trial function's mean. Compute means by integrating each power $`t^{p+k}`$ using $`1/(1+p+k)`$. The additive constant in $`l`$ thus introduces no sensitivity error.

Split $`B_i`$ at $`1-u_0,u_0`$ as needed. In local coordinates enclose powers by their endpoints and coefficient polynomials over the whole interval. In the first piece $`v`$ after removing $`x^{-s_0}/A_0`$ has absolute value below $`4`$. Elsewhere the absolute value is below $`4`$. After removing from $`l`$ the endpoint singularities of the [previous formula](../../ratio_surf/upper/derivation.en.md), the regular part has absolute value below $`6`$ on the first two and last three cells. It includes small positive powers.

In cell zero keep the regular intervals and singular terms of $`v,l`$ separate. For cell means of $`v,l,v^2,vl,l^2`$ expand the singular products, retain the regular coefficients as intervals and apply

$$
 h^{-1}\int_0^h x^{-t}dx=h^{-t}/(1-t)
$$

Treat $`l^2`$ on the last cell similarly. Summing over all cells verifies $`\|v\|_2<2,\ \|l\|_2<3`$. Only these calculations and the singular cells below use cell averages.

Write $`v_i,l_i,F_i`$ for cell intervals and angle brackets $`\langle v_i\rangle`$ for the hull of cells $`i,i+1`$. For $`F`$ use the true ranges of $`b,u`$. For $`v_0`$ use only the lower bound, and for $`F_0`$ only the mean in cell zero. For $`Y(t)=2v(t)-v(1-t)`$ we need only a lower bound in cell zero and an upper bound in the last cell.

## 2. Integration at fixed distance

Take $`d\in B_i,\ i\ge1`$ and $`n=N-i`$. If $`x\in B_j`$ then $`x+d`$ belongs to cells $`i+j,i+j+1`$. Bound $`C_d(x)=(v(x)-v(x+d))^2`$ by the interval $`(v_j-\langle v_{i+j}\rangle)^2`$. In the last partial cell $`j=n-1`$ use zero below and $`(v_{n-1}-v_{N-1})^2`$ above. In the first cell $`j=0`$ expand using the cell means of $`v^2,v`$ and $`\langle v_i\rangle`$. For the product $`v(x)v(x+d)`$ in the squared difference we need $`v(x)>0`$. The lower bound on $`v_0`$ is $`h^{-s_0}/A_0-4>0`$.

Let $`L(k),U(k)`$ be lower and upper bounds on the integral of $`C_d`$ from cell zero through cell $`k-1`$. For $`t\in B_j,\ w=d+t<1`$ cancel the overlap in $`R`$ of (2), adding the integral from $`0`$ to $`\min(t,1-w)`$ and subtracting the integral from $`\max(t,1-w)`$ to $`1-d`$. Thus

$$
 R(d,t)\le U(\min(j+1,n-j))-
  \big(L(n-1)-L(\max(j+1,n-j))\big)_+ .
$$

Here $`L`$ accumulates cell lower bounds. The difference on the right sums the lower bounds of complete cells in the removed interval. Separately use $`R\le4\|v\|_2^2\le16`$ and for $`i=0`$ use only this bound.

Next for $`2\le i\le N-4`$ bound the following from above.

$$
 \int_0^{1-d}\Delta_d v\,\Delta_d l\,dx
$$

On ordinary cells $`1\le j\le n-3`$ use the product of the two difference intervals. In the first cell use the averages $`\overline{vl},\bar v,\bar l`$ to form

$$
 \overline{vl}-\bar v\langle l_i\rangle-\bar l\langle v_i\rangle+
       \langle v_i\rangle\langle l_i\rangle
$$

Multiply the upper endpoint by $`h`$. Both $`v>0`$ and $`l<0`$ hold in cell zero. The latter follows for $`X=x^{-b_0}\ge h^{-b_0}`$ from $`l(x)\le6+X-0.6X^2<0`$. The last two cells have total length at most $`2h`$ and $`x+d`$ lies in the final two cells. Multiply the upper bound on $`|\Delta_dv|`$ by an upper bound on

$$
 2h\sup_{B_{n-2}\cup B_{n-1}}|l|+h\sup_{B_{N-2}}|l|
 +\int_{B_{N-1}}|l|
$$

For the last integral add the regular-part bound and the absolute integrals of the two singular terms. This bounds all terms of $`D_0`$ except $`J`$ from below.

## 3. Integration in three directions

For $`d\in B_i,\ t\in B_j,\ w=d+t\le1`$ take $`F(w)`$ from cells $`i+j,i+j+1`$ and bound $`Y(w)`$ above on the same cells. Bound $`R`$ above as in §2. This gives for $`J(d,t)`$ the lower bound $`J_{ij}`$. When $`i+j=N-1`$ the cell meets the triangle boundary, so take the minimum with zero. For $`i=0`$ or $`j=0`$ first factor out the singular $`F(d)`$ or $`F(t)`$, form a lower bound and multiply by that factor's cell mean. Then $`J_{ij}`$ bounds the average from below. Omit the pair $`i=j=0`$.

Take $`r\in B_k,\ 2\le k\le N-4`$.

- For the integral at $`d=r`$ use $`h\sum_j J_{kj}`$, and at $`t=r`$ use $`h\sum_i J_{ik}`$. The first cell is fully included and the last only partially.
- When $`w=r`$, on $`0\le d\le(k-1)h`$ the condition $`d\in B_i`$ gives $`t\in B_{k-i-1}\cup B_{k-i}`$. On the remaining part with $`0\le t\le h`$ we have $`d\in B_{k-1}\cup B_k`$. Finally $`h<t\le r-(k-1)h`$ implies $`d\in B_{k-1}`$. Thus use the lower bound

$$
 h\left[\sum_{i=0}^{k-2}\min(J_{i,k-i-1},J_{i,k-i})
      +\min(J_{k-1,0},J_{k,0})+\min(0,J_{k-1,1})\right]
$$

When one variable lies in cell zero we can first remove the singular factor and take the smaller of both lower bounds. Equivalently take the minimum after multiplying by the same positive cell mean. The code uses the same mean interval for both candidates and takes the lower endpoint of each product.

Adding these sums to §2 bounds $`D_0`$ below on each cell. Every cell meeting $`[0.65,0.68]`$ satisfies $`D_0>1.5`$. Cell $`k_{\ast}=5457`$ contains $`u_{\ast}`$. Exclude it and integrate the lower bounds to the left and right. For $`r`$ outside $`[0.65,0.68]`$ discard the portion in $`k_{\ast}`$. The remaining lower bound is piecewise linear and attains its minimum at cell endpoints. If a boundary $`0.65,0.68`$ falls inside a cell, the complete central cells from that boundary cell up to but excluding $`k_{\ast}`$ already give $`1.5(0.013-2h)>0.01`$.

## 4. Rounding and verification

The [main verifier](verify.py) encloses function ranges with 140-bit Arb, scales by $`S=2^{18}`$ and rounds lower endpoints down and upper endpoints up to integers. For products take all four endpoint products and round the minimum and maximum outwards. All integrals first accumulate integer sums across cells and only then divide.

Storage bounds are as follows. The endpoints used for $`v,l,F,P`$ have magnitude below $`100`$. Averages replacing singular endpoint values satisfy $`|\bar v|,|\bar l|<200`$ and $`\overline{v^2},|\overline{vl}|<10^5`$, verified using $`h^{-s_0}/(1-s_0)`$ and $`h^{-2s_0}/(1-2s_0)`$ respectively. Bounds on $`C_d`$ and products of differences are $`40000`$ for ordinary cells and $`2\cdot10^5`$ even for the first cell. Thus accumulated sums are at most $`2\cdot10^5 NS`$. Cap the upper bound for $`R`$ at $`16`$. The lower bound is at least $`-16`$. The estimates $`|F_i|<10,\ |P_i|<100`$ follow from powers at $`N=8192`$. In $`J`$ the triple product is below $`1001`$ and the remaining parentheses below $`1100`$. The average cross-term upper bound in §2 has magnitude at most $`50000`$. Even the largest product satisfies $`10^7S^2<2^{63}`$ and row sums satisfy $`2\cdot10^6NS<2^{63}`$. Convert back to cell averages before the final cumulative integration as well.

Use Python, NumPy and python-flint 0.9.0. The $`8192`$-row integer table alone needs about 512 MiB of memory.

~~~sh
python -B generalN/ratio_crest/sensitivity/verify.py
~~~

Add `--save` to regenerate the [density table](density.csv). All entries except cell indices are scaled by $`S`$. The column `single` bounds the part excluding $`J`$ from below. Columns `d`, `t` and `w` bound the directional integrals from below, `lower` sums these four bounds and `cross_upper` bounds the product-of-differences integral of §2 from above. Verification is independent of the CSV. [Main log](results.txt)

The [auxiliary check](check.py) recomputes all interval margins by arbitrary-precision integer prefix sums and checks the transfer constants with rationals. Direct evaluation using the previous functions checks range consistency at 16,384 points across all cells. Some functions and coefficients are shared with the main verifier. [Cross-check log](check.txt)

~~~sh
python -B generalN/ratio_crest/sensitivity/check.py
~~~
