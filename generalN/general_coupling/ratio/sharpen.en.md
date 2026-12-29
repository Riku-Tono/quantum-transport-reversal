# Supplement. Extending the adjacent-ratio exponent cap to 0.2005

**English** · [日本語](sharpen.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use the notation and checks of the [base proof](README.en.md). Use subscript 0 for $`b_0=1/5`$ and
set $`b=401/2000,\ s=2b,\ t=1-b,\ a=1-2b`$.
Even at this $`b`$, for every size and admissible sequence we have

$$
 H>1/200,\qquad
 c_N[f]>\frac{a^2}{100}\frac n{f_n}>0.0035\frac n{f_n}.
$$

The script [check_sharpen.py](check_sharpen.py) verifies the constants below in rational arithmetic.
Run the base proof and this supplement in sequence.

~~~sh
python -B generalN/general_coupling/ratio/check.py
python -B generalN/general_coupling/ratio/check_sharpen.py
~~~

## 1. Estimates that carry over

Sections 1–4 of the base proof hold with exponent $`b`$. Specifically, take
$`\rho\le1/a`$ and $`\mu\le M=h^a-h`$ and make the replacement

$$
 C=\frac95\operatorname{sd}(((ph)^{-s})_p)\le2.71,\qquad B_0\le1/[t(1+t)]<0.70
$$

Here $`B_0`$ denotes the quantity in (3) of the base proof.
This uses $`2^b/t^2<9/5`$ and the fact that the standard deviation of $`x^{-s}`$ under uniform sampling is $`s/(a\sqrt{1-2s})`$.
Also $`2^{-t}/t<18/25`$. Restricting to $`n\ge512`$, the trapezoidal constant is

$$
 \left(\frac{m+1}n\right)^{2t}
 \left(\frac1{t(1+t)}+\frac{1/(1+t)-1/2}{tm}\right)<7/10
$$

The left side increases in $`1\le m\le n-1`$, so substitute $`m=n-1\ge511`$.
Thus for the constant $`c`$ in (4) we may use $`18/25`$ for $`n\le512`$ and $`7/10`$ for $`n\ge512`$.

## 2. Comparing only the loss after completing the square

Set $`z=y^b a_q,\ z_0=\min(1,y^{b_0}a_q)`$. Using $`z_0`$ requires no original adjacent-ratio condition on the entire sequence.
$`y^{b_0}\le z_0\le1`$, $`z\le z_0`$,
$`y^{1-b}z=y a_q\ge y^{1-b_0}z_0`$,
The key property is $`(1-y)a_q\ge(1-y)z_0 y^{-b_0}`$.

Write $`R_q^{(b)}(u)`$ for the right-endpoint sum in (5) of the base proof with the exponent made explicit.
For $`u\ge0`$,

$$
 R_q^{(b)}(u)-R_q^{(b_0)}(u)
 \le R_q^{(b)}(0)-R_q^{(b_0)}(0)
 \le \Delta=\Pi_b(0)-\Pi_{b_0}(0),
$$

$$
 \Pi_\sigma(0)=L_0^2\left(\frac1{1-4\sigma}-\frac2{1-2\sigma}+1\right),
 \qquad L_0=28/25.
$$

Indeed for $`r=p/q`$ the subtracted term $`2u(1-r)r^{-b}`$ increases with the exponent.
Freeze it at the original value and, for $`0\le A_0\le A,\ D\ge0`$, use
$`[A-D]_+^2-[A_0-D]_+^2\le A^2-A_0^2`$ to obtain the first inequality.
For the second, the difference of summands at $`u=0`$ is a product of decreasing nonnegative functions,
$`L_0^2(r^{-s}-r^{-s_0})(r^{-s}+r^{-s_0}-2)`$, so its integral bounds the right-endpoint sum.

At $`0<x\le1`$ we have $`x^a-x^{a_0}\le(s-s_0)x^a\log(1/x)\le d=(s-s_0)/a`$.
Thus by $`R_q^{(b_0)}(u)\le\Pi_{b_0}(0)`$ and the comparison at the start of §2, for each $`q`$

$$
 y^a z^2 R_q^{(b)}(y^t z)
 \le y^{a_0}z_0^2 R_q^{(b_0)}(y^{t_0}z_0)+d\Pi_{b_0}(0)+y^a\Delta. \tag{S1}
$$

## 3. Finite range and large sizes

For $`2\le n\le512`$ increase the loss bound in §5 of the base proof
by $`\tfrac58(d\Pi_{b_0}(0)+\Delta)`$.
The increase of $`M`$ over $`M_0`$ is at most $`d`$. Also
the square of $`x^{-s}-x^{-s_0}`$ is nonincreasing, so its right-endpoint sum is bounded by its integral. By the triangle inequality for standard deviations,

$$
 C-C_0\le \frac95
 \sqrt{\frac1{1-2s}-\frac2{1-s-s_0}+\frac1{1-2s_0}}
 < \frac95\cdot0.016 .
$$

Here $`C_0`$ is the corresponding standard deviation at exponent $`b_0`$ multiplied by $`9/5`$.
The absolute partial derivatives of $`( (1-h)/2-CM)/(1+M)`$ with respect to $`M,C`$ are bounded by $`4,1`$ respectively.
Subtracting all increases from the lower bound $`1/10`$ in §5 of the base proof still leaves

$$
 \frac1{10}-\frac58(d\Pi_{b_0}(0)+\Delta)-4d-\frac95\cdot0.016>0.025798
$$

In particular the positive term has positive numerator, justifying the lower bound on $`\lambda`$.

For $`n\ge512`$ apply (6) of §6.1 of the base proof to $`z_0`$ with lower bound $`0.033216-1.622994/512`$.
The first-cell improvement in §6.2 carries over unchanged, because the expression on the right of (S1) is
the **right-endpoint sum with the original exponent**.
The improvement is at least $`0.9\cdot(63/128)h^{1/5}`$ and absorbs the upper bound $`3.41h^{599/1000}`$ on the new $`(B_0+C)\mu`$.
Finally, from $`h\sum_q y^a\le 1/(1+a)+h`$,

$$
 H\ge 0.033216-\frac{1.622994}{512}
 -\frac{25}{42}\left(d\Pi_{b_0}(0)+\left(\frac1{1+a}+\frac1{512}\right)\Delta\right)
 \gt 0.005671>1/200.
$$

Together with the [constant checks](sharpen.txt) this proves the result.
