# Raising the all-size lower bound for general couplings

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

**Theorem.** Set $`b_0=47/206=0.2281553398\ldots`$. Suppose a positive sequence $`f`$ satisfies the following inequalities for every $`j`$.

$$
 (j/(j+1))^{b_0}\le f(j+1)/f(j)\le1
$$

Then for $`n=N-1\ge2,\ \rho_n=n^{-1}\sum_{j=1}^n(f(j)/f(n))^2`$,

$$
 H_n=\frac{\rho_n^2 f(n)c_N[f]}{2n}>0.001,\qquad
 c_N[f]>0.000591196\, n/f(n).
$$

By [transfer from continuous profiles](../../ratio_crest/upper/cutoff.en.md) and the [all-lattice theorem](../../ratio_crest/cap/README.en.md) for amplitude ratios at most 180, it suffices to prove $`H>0.001`$ throughout the continuous problem at the same exponent. The final coefficient uses $`\rho_n\le1/(1-2b_0)`$. By inclusion the result also holds for $`0\le b\le b_0`$. There are no restrictions on the number or positions of switches.

[Main check](verify.py) · [Row comparison](rows.en.md) · [Row log](rows.txt) · [Replay of stored weights](replay.txt) · [Exponent calculation](slope.py)

## 1. Formulas carried forward

Use the cut identity from [§§1–6 of the previous chapter](../../ratio_peak/positive/README.en.md). Set $`s=2b,\ a=1-s,\ r=1-2s,\ k=F^2,\ Z=x^s k,\ \rho=\int k`$ and $`\nu=-dz`$.

$$
 H=B-\frac{c_*}\rho\operatorname{Var}(k)+
 \int(2J+J^r+T-c_*A)\,d\nu+
 \int_{p<q}(c_*k(q-p)-W(p,q))(\Delta z)^2\,dp\,dq .
$$

With $`L=1024,\ \delta=1/L,\ T_0=1/4,\ Y=17/32,\ D=w_3/32\ge Y`$, the four positions enter the code in the order $`(\delta,Y,T_0,D)`$. At each position $`v_i`$ set $`\ell_i\le Z(v_i)\le u_i`$ and

$$
 L_0(x)=\max(1,\max_i\ell_i\max(x,v_i)^{-s}),\qquad
 U(x)=\min(x^{-s},\min_{i>1}u_i\min(x,v_i)^{-s}).
$$

Except for the changes below, use the midpoint estimates, tangents, variance correction by row comparison, dual inequality, and final integration by a secant and a single switch from the previous chapter. The reference rows and triangular comparison were [verified separately](rows.en.md) at this exponent. Apart from the refinement of the cut matrix, §§2–4 below also apply to the [separate proof at exponent 0.229](../cap/README.en.md).

## 2. Cut matrix and cut error

**Matrix.** In evaluating $`M_U`$ at the nodes we refined the distance bands from $`1/32`$ to $`1/L`$. First use only the constraints for $`i=2,4`$. At the right endpoint $`y`$ of a cell, round up

$$
 w=\min(1,\min_{i=2,4}u_i\max(1,y/v_i)^s)
$$

This gives the upper bound $`w x^{-s}`$ on that cell, with $`w`$ in units of $`10^{-6}`$. Form node values of the second primitive $`\int_0^z(z-x)w(x)x^{-s}dx`$ and round the rectangular integral upward using a four-term difference. For the deduction involving $`u_2-u_3`$ up to $`T_0`$, use the [previous formula](../../ratio_peak/positive/inner.en.md). Apply the convexity used in interpolation to the original nonincreasing $`U`$.

The implementation uses floors scaled by $`10^{13}`$ for the primitives $`\int x^{-s}`$ and $`\int x^{1-s}`$. The error including division by the exponent is below three units, so add $`+3,-3`$ to the respective differences and round outward to scale $`10^{11}`$. The one-sided error is at most two units per cell. Accumulate both using the same $`w`$, subtracting an additional four times the number of cells from the downward-rounded value. The total is below $`2\cdot10^{17}`$.

**Moving average.** In the [notation of the cut estimate](../../ratio_peak/positive/inner.en.md) set $`C(q)=\int_0^q k/\rho,\ D_0(p)=1-C(1-p)`$. Take $`h=u_3`$ for $`q\le T_0`$ and $`h=u_2`$ for $`q\le1/2`$. Then

$$
 C(q)\le \frac{h q^a}{a\int_0^1\max(h x^{-s},L_0(x))\,dx}.
$$

Indeed, with $`z=Z(q)`$, raise the left integral to $`zq^a/a`$ and lower the right integral to $`\int_q^1\max(zx^{-s},L_0)`$. This ratio is nondecreasing in $`z`$, and when $`z=h`$ we have $`L_0(x)\le h x^{-s}`$ for $`x<q`$. This reduces $`\mu,\lambda`$ from the previous chapter. In the denominator integrate the pure power on the first cell only and use right endpoint lower bounds elsewhere. Also, $`D_0`$ is convex with $`D_0(0)=0`$, so $`w^{-2}\int_0^wD_0`$ is nondecreasing. For the coefficient $`\beta`$ when $`w\le1/2`$ we may also use

$$
 \frac{8\int_{1/2}^1(x-1/2)U(x)dx}{\int L_0}
$$

Retain floors of $`0.95,0.8,0.65`$ for $`\lambda,\mu,\beta`$ respectively.

**Difference between two positions.** We have $`\eta=-dk=s Z(t)t^{-1-s}dt-t^{-s}dZ(t)`$. Let $`\widehat K`$ be the nonnegative upper bound multiplying $`\eta`$ for $`T_0\le t\le Y`$ in the [previous chapter](../../ratio_peak/positive/inner.en.md). We first bound the kernel above against a positive measure, so the same bound can be used in the deduction involving $`dZ`$. For $`0<x\le1/2`$,

$$
 \frac{\widehat K}x t^{-s}\ge Y^{-s}\min(1,T_0/x)\,m ,
$$

$$
 m=\min\left\{Y^a-Y,\
 0.95 l^a-l,\ \frac{0.95 l^a}{1+a}-0.675 l\ :\ l=T_0,1/2\right\}.
$$

For $`t\le1/2`$ use concavity of $`K^\lambda/w`$ from the previous chapter in $`w=\min(x,t)`$. The endpoint lower bounds are concave in $`l=\max(x,t)`$ as well. For $`t>1/2`$ use $`t^a-t`$. Thus we can deduct the lower bound above multiplied by $`(\ell_2-u_3)_+`$. The `more` routine in [inner.py](inner.py) combines this with the improved coefficients. Use weight $`(1-j/256)_+`$ for the additional deduction from $`\mu`$ and $`1-(j/512)^3`$ for the overall update. Both are convex combinations of valid upper bounds.

## 3. Integrating the row remainder

The [row comparison](rows.en.md) gives a cellwise lower bound $`E`$ on $`c_\triangle D_0(z)-N_0(z)`$. In this section $`D_0`$ denotes the row denominator. Even when reducing the coefficient to $`c_*=\min(c_{\rm ref},c_\triangle)`$, $`D_0\le2`$ allows us to use

$$
 \widetilde E=(E-2(\bar c+\mathrm{penalty}-c_{\rm ref})_+)_+
$$

The implementation expresses `penalty` in thousandths. No deduction is needed when the reference constant is larger. Set this entire term to zero when the table is unused. Use zero for $`z<\delta`$.

For the contribution with $`p>\delta`$ in §4 of [integration by parts in the row](../../ratio_peak/positive/README.en.md), add the following to the cut lower bound.

$$
 2\int_\delta^q (1-p)^{3-3b}
 \widetilde E\!\left(\frac{q-p}{1-p}\right)
 \frac{(L_0(p)-U(q))_+}{D_+(q)}\,dp
$$

By the [solution difference inequality](../../ratio_peak/positive/short.en.md) we can use an upper bound on the degree for $`x\le q`$ in the denominator. The degree increases up to $`1/2`$ and is symmetric, so with $`w=\min(q,1/2)`$ we can use

$$
 D_+(q)=\min\left(2.56,\ \int U+\int_0^w U-w\right)
$$

For both integrals bound the first cell above by $`u_3x^{-s}`$ and use left endpoints elsewhere. Replace each upper bound by the running maximum up to the node.

In [boost.py](boost.py) associate node $`j`$ with a $`q`$ interval covering the full range $`(j\pm1)/L`$. Since the ratio $`(q-p)/(1-p)`$ is nonincreasing in $`p`$ and nondecreasing in $`q`$, two endpoint values determine the relevant cells. Obtain the minimum margin by covering the interval with two possibly overlapping dyadic intervals of equal length. The value is zero for pairs that include $`q\le p`$. For the other factors use the right endpoint for $`p`$ and the left endpoint for $`U(q)`$. Discard the final part $`p>896/L`$. The sum of nonnegative terms is at most $`300000\cdot25\cdot10^5\cdot1024`$.

## 4. Inside the first cell

Use $`R_J`$ and $`R_Q`$ from the [short-distance terms](../../ratio_peak/positive/short.en.md). For the integral over $`x<\xi=2^{-20}`$ distinguish two cases according to $`Z(\xi)`$.

- If $`Z(\xi)\le0.97u_1`$, then $`k(x)\le0.97u_1 x^{-s}`$ throughout $`x<\xi`$.
- If $`Z(\xi)\ge0.97u_1`$, then $`k(d)\ge0.97u_1d^{-s}`$ throughout $`d\ge\xi`$. Thus we can reevaluate the quadratic remainder at each distance in $`[\xi,1/16]`$.

In the second case `finer` in [refine.py](refine.py) uses the tangent at $`1/2000`$. In each distance band $`(x,y]`$ take $`k(d)\ge w`$ and $`k(d)\le X`$, rounding the square root of $`w`$ up to obtain

$$
 g=\frac{[c_0w-(M-3x/4)\sqrt w]_+}{D_+(y)^2},\quad
 t=(1-X/2000)_+,\quad
 g(k-X)_+^2\ge g\{t(2-t)k^2-2Xt k\}.
$$

Here $`D_+`$ is the short-distance upper bound from the previous chapter. The justification for discarding the remainder at distances below the positive bands is also unchanged. For $`d\ge\delta`$ take the larger of $`w`$ and the previous lower bound. Divide each dyadic band into 64 equal parts of widths that are integer multiples of $`2^{-26}`$. We have $`g\le400,\ 2Xt\le1000`$ with scale $`10^6`$. Accumulate the linear coefficient from the band sums using Python integers. Apply this only if the first cell passes the convexity and other checks with $`k\ge4`$. Take the larger of the two integral upper bounds and compare it with the bound without splitting. The single value $`Z(\xi)`$ determines the branch, allowing comparison outside the integral.

## 5. Certificate and critical exponent for general couplings

Following [§7 of the previous subdivision rules](../../ratio_peak/positive/README.en.md), cover the domain of values at four positions with closed intervals. We rechecked all 16,693 leaves in the 21 files ([part 0](parts/witness_00.csv.gz) through [part 20](parts/witness_20.csv.gz)), including 28 empty leaves and 15,399 using four points. The minimum floor of $`10^8`$ times the conditional lower bound was 100,037. This contradicts $`H\le1/1000`$ and gives the unconditional conclusion $`H>1/1000`$. Only proposing the weights depends on numerical linear algebra. The saved integer weights are used to check every cut.

In the [exponent derivative from the previous chapter](../../ratio_peak/slope/README.en.md) set $`b_0=47/206,\ b_1=0.22816,\ c=3.69`$. A [rational check of the same formulas](slope.py) confirmed the assumptions and $`L<242.254`$. Thus for any fixed admissible logarithmic profile $`\ell`$, $`dH[\exp(b\ell)]/db\ge-L`$. From the range where the continuous minimum is positive and the [agreement with the finite problem](../../ratio_crest/upper/cutoff.en.md) we obtain

$$
 b_{\rm sup}=b_\infty>\frac{47}{206}+\frac1{242254}
 =\frac{2846536}{12476081}>0.22815946770464218.
$$

~~~sh
python -B generalN/ratio_tide/lower/rowref.py
python -B generalN/ratio_tide/lower/triangle.py
python -B generalN/ratio_tide/lower/check_triangle.py
python -B generalN/ratio_tide/lower/verify.py
python -B generalN/ratio_tide/lower/slope.py
~~~

[Exponent computation log](slope.txt). The main check uses Python and NumPy. To replay individual parts, specify part numbers from 0 to 20.
