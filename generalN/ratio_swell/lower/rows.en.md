# Row comparison and lower bounds on tail sums

**English** · [日本語](rows.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Assume $`F(1)=1`$ with $`F`$ positive and nonincreasing and $`Z(x)=x^sF(x)^2`$ nondecreasing. Set $`k=F^2`$, $`\delta=1/1024,\ T_0=1/4,\ Y=17/32`$ and

$$
 b=\frac{37}{162},\qquad s=\frac{37}{81},\qquad
 t=1-b=\frac{125}{162},\quad a=1-s=\frac{44}{81},\quad r=1-2s=\frac7{81}.
$$

Apply the proof of the [continuous triangle comparison](../../ratio_tide/positive/rows.en.md) at this exponent. The quantities being compared are

$$
 N_0(z)=\int_z^1 F(x)\int_0^{1-x}(x+2y)F(y)F(x+y)\,dy\,dx,\qquad
 D_0(z)=\int_z^1 k(x)\,dx .
$$

We recomputed the coefficients and lower bounds without reusing the numbers from the preceding chapter's table.

## 1. Triangle integral

Assume $`0.6\le\ell_1\le Z(\delta),\ Z(Y)\le u_2,\ Z(T_0)\le u_3\le u_2`$. Use the step-function lower bound $`w_0`$ formed from three positions, $`d_0=\int_Y^1(k-w_0)`$ and

$$
 \gamma=8/25,\quad
 \Psi=0.7\int_{5/32}^Y(x-5/32)(u_2x^{-s}-k(x))\,dx
$$

For $`x\ge Y`$ we have $`w_0(x)\le\max(1,Z(Y)x^{-s})`$. Write the rows of the [coefficient table](coefficients.csv) as $`(1000u,1000\ell,10^6 C)`$. For $`u\ge u_2,\ \ell\le\ell_1`$ take

$$
 C'=C-\max(0,0.021-0.105(u-\ell))(u-u_3),\qquad
 \bar c\ge C',\qquad c_\triangle=\bar c+\gamma d_0-\Psi .
$$

For the 49 values $`1000u=760,765,\ldots,1000`$ and 286 cases in total, the [triangle check](triangle.py) uses $`543808\le10^6 C\le609683`$ and verifies $`c_\triangle\ge\bar c-0.091(u_2-\ell_1)\ge0.52`$.

For $`z\in[\delta,3/4]`$, at each node $`4096z=4,\ldots,3072`$ round down the sum of the first two terms in (1) of §§2–3 of the preceding chapter at the two heights $`\ell_1=\ell,u`$. In the [saved table](suffix.npz) the nodes array contains signed 32-bit integers of shape $`(286,2,3069)`$. Interpolate affinely in height, add the margin from $`(\bar c-C')(1-z)`$ and take the smaller endpoint value on each cell. Then take the maximum over applicable rows. For all rows we also check and use

$$
 c_\triangle D_0(z)-N_0(z)
 \ge\min(0.19(z-0.065)_+,0.065,0.24(1-z))
$$

Extension between nodes follows because the upper bound is affine on triangles or rectangles with the starting point and the right endpoint of the level set as variables.

For $`z<\delta`$ use $`F(x)\ge\sqrt{0.6}\,1024^b>3`$ for $`x\le\delta`$ together with the inner integral upper bound $`1/t`$ to retain the difference at $`\delta`$. For $`z\ge3/4`$ use $`\int_z^1(1-x)^t/t\,dx`$. As in §4 of the preceding chapter the difference is at least $`0.26(1-z)`$. Use $`4^{125}>(1/(0.26t(1+t)))^{162}`$ for the last rounding. The at_grid routine returns lower bounds in units of $`10^{-6}`$ for all 4,096 cells, using zero for the four cells with $`z<\delta`$.

## 2. Reference constants

Without a lower bound on $`Z(\delta)`$ we use only $`Z(Y)\le u`$ to prove $`N_0(z)\le c_{\rm ref}D_0(z)`$ for every starting point. The [reference constant check](rowref.py) uses the weighted sum of squares in §5 of the previous chapter. Set $`K=24576,\ p_0\in\{2850,3000,3075\}`$ and bound

$$
 T(x)=\frac32 x^b\int_0^{1-x} y^{-b}R(x,y) B_u(x+y)\,dy,\qquad
 B_u(w)=\min(w^t,\sqrt u\max(w^t,w/Y^b))
$$

from above by cell constants. Here $`R`$ is the ratio using $`v(x)=\min(x,p_0/K)^b`$ in that section. Bound the weighted tail averages of $`T`$ and $`x^{-s}`$ from above for every starting point. For each of the 252 upper endpoints $`1000u=749,\ldots,1000`$ select one of the three values of $`p_0`$. Check coverage of all 43 pairs of upper endpoint and coefficient used by the [main check](verify.py), with coefficients from 558 to 600 in thousandths. A verified pair suffices if its upper endpoint is at least the one used and its coefficient is at most the one used.

### Rounding the primitives

At an endpoint $`x=j/K`$ scale $`x^b`$ by $`10^{13}`$ and determine the floor by integer comparison. Use $`x^{1-hb}=x/(x^b)^h`$ for $`h=1,2`$ to form lower and upper bounds on the primitives. For $`h=2`$ round each cell mass outward to scale $`D=10^9`$. For $`h=1`$ use summation by parts to reduce accumulated error.

Let $`P_j=(j/K)^t`$ and let $`l_j`$ be the floor of its lower bound multiplied by $`D`$. We have $`0\le DP_j-l_j<2`$. Indeed, rounding $`x^b`$ up changes $`x/x^b`$ by at most $`x^{1-2b}10^{-13}\le10^{-13}`$, and the division error is also below $`10^{-13}`$.

Fix a cell of $`x`$. On each consecutive range of $`y`$ using one of the two branches of $`B_u`$, evaluate $`R`$ at the left endpoint in $`x`$ and the right endpoint in $`y`$. Evaluate each branch of $`B_u`$ at the upper distance endpoint. Excluding $`\sqrt u`$, denote the exact value of this product by $`w_j`$. Then $`w_j`$ is nondecreasing and $`0\le w_j\le1.5\cdot1.2=1.8`$. Thus for any $`m<n`$ summation by parts gives

$$
 D\sum_{j=m+1}^n w_j(P_j-P_{j-1})
 \le\sum_{j=m+1}^n w_j(l_j-l_{j-1})+4 .
$$

Indeed, the positive contribution of the error at the right endpoint is below $`2w_n`$. On the right side the weights multiplying nonnegative differences can be rounded further upward. Add 4 for each branch and multiply by an upper bound on $`\sqrt u`$ on the branch that requires it. For $`x^b`$ use the upper bound at the right endpoint and finally multiply by $`3/(2t)=243/125`$.

The important integer products have upper bounds $`1.8D^2`$ for the weighted sum on each branch and $`4.004D^2<2^{63}`$ for the tail numerator of $`T`$. The former follows from $`l_K-l_0=D`$. The latter follows by checking that the upper bound on $`T`$ is below 4 and the sum of the cell-mass upper bounds for $`a x^{-s}`$ is below $`1.001`$. For triangle accumulations use the same integer ranges as in §6 of the previous chapter.

## 3. Cross-check

The [separate calculation](check_triangle.py) compares power endpoints using integers, computes 1,228 selected cells without convolution and cross-checks 41,752 slope pairs. For all 286 rows it also makes 887,172 tail-sum comparisons by backward recurrence with arbitrary-precision integers, checking 1,774,344 saved values across both heights. The table and slope arrays are shared with the main check.

~~~sh
python -B generalN/ratio_swell/lower/rowref.py
python -B generalN/ratio_swell/lower/triangle.py
python -B generalN/ratio_swell/lower/check_triangle.py
~~~

[Check log](rows.txt) · [Proof on the full domain](README.en.md)
