# The single-breakpoint critical exponent and the general-coupling upper bound

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`F(x)=\min(x,u)^{-b}`$ and $`H(b,u)=H[F]`$. On $`J=[0.666179,0.666216]`$, the equation $`H(\beta(u),u)=0`$ defines the [critical exponent branch](../../ratio_wave/variation/convexity.en.md). Denote its unique minimizer by $`u_{\ast}`$ and its value by $`b_{\ast}=\beta(u_{\ast})`$. We obtain the enclosure

$$
 \boxed{\begin{aligned}
 0.666197291756451 &<u_{\ast}<0.666197291756648,\\
 0.22963485289499073204934399949 &< b_{\ast} <0.22963485289499073204934400884 .
 \end{aligned}}
$$

By [equality of thresholds](../../ratio_crest/upper/cutoff.en.md) we have $`b_{\rm sup}\le b_{\ast}`$. Thus the right endpoint in the second line gives an upper bound for general couplings. Its left endpoint alone gives no general lower bound.

**Stationary points.** Extend to $`K=[0.66591,0.66688]`$ and fix $`b=b_{\ast}`$. For $`u\in K`$, both $`H(b_{\ast},u)`$ and its endpoint-normalized counterpart $`u^{3b_{\ast}}H(b_{\ast},u)`$ decrease strictly to the left of $`u_{\ast}`$ and increase strictly to the right. Thus there is no other single-breakpoint stationary point in $`K`$. [Curvature and sign proof](curve.en.md)

**Finite-size comparison.**

$$
 v=0.66619729175,\quad w=0.66619729175655,\quad
 \bar b=0.2296348528949907320493440089 .
$$

For positive coupling sequences $`f_{u,n}(j)=\min(j,un)^{-\bar b}`$, every integer $`n=N-1\ge 2^{1150}`$ satisfies

$$
 \boxed{c_{n+1}[f_{w,n}]<0<c_{n+1}[f_{v,n}].}
$$

Both sequences satisfy the adjacent-ratio constraint. Keep the breakpoint $`un`$ unrounded and specify it separately at each size. The size bound is sufficient to separate the signs.

## 1. From derivatives to location and exponent

[Quadrature and residual correction](derivation.en.md) · [Verification](verify_peak.py) · [Results](results.txt)

Set $`b_c=0.22963485289499073204934`$ and add two functions for differentiation and the adjoint to the [previous](../../ratio_crest/upper/README.en.md) primal trial solution. Correct the derivative residual by an adjoint inner product. For the value cancel terms diverging at both ends of the adjoint residual. Arb enclosures give

$$
 \begin{aligned}
 5.89478\cdot10^{-22}&<H(b_c,v)<5.89960\cdot10^{-22},\\
 -6.32141\cdot10^{-12}&<H_u(b_c,v)<-6.25149\cdot10^{-12}.
 \end{aligned}
$$

We use unrounded balls in the calculations below. By the earlier $`|b_{\ast}-b_c|<2\cdot10^{-23}`$ and $`|H_{bu}|<3740`$, the enclosure for $`g=H_u(b_{\ast},v)`$ is the ball for $`H_u(b_c,v)`$ with radius enlarged by $`3740\cdot2\cdot10^{-23}`$. Previously $`|u_{\ast}-v|<8\cdot10^{-11}`$. On $`|u-v|\le10^{-10}`$, which contains both points, we now obtain $`m=0.951<H_{uu}(b_{\ast},u)<0.969=M`$.

Hence $`u_{\ast}\in v-g/[m,M]`$. Moreover,

$$
 \frac{g^2}{2M}\le L=H(b_{\ast},v)-H(b_{\ast},u_{\ast})\le\frac{g^2}{2m}.
$$

Indeed, evaluate the lower quadratic approximation around $`v`$ at $`u_{\ast}`$ and the upper one at the interior point $`v-g/M`$. This yields $`2.0164\cdot10^{-23}<L<2.1010\cdot10^{-23}`$. We have $`H(b_{\ast},u_{\ast})=0`$ and at fixed location $`v`$ the [exponent derivative](../../ratio_surf/upper/results.txt) satisfies $`-H_b\in D=[142.13485,142.13504]`$, hence

$$
 \beta(v)\in b_c+\frac{H(b_c,v)}D,\qquad
 b_{\ast}\in b_c+\frac{H(b_c,v)-L}D .
$$

This proves the initial enclosure. Also $`0.22963485289499073204934414731<\beta(v)<0.22963485289499073204934415071`$, giving a strictly positive gap between the value at the old position $`v`$ and the minimum.

## 2. Different signs at the same exponent and size

Since $`|w-u_{\ast}|<10^{-13}`$ we have $`0\le H(b_{\ast},w)\le M(w-u_{\ast})^2/2`$. By $`|b_{\ast}-\bar b|<4\cdot10^{-23}`$,

$$
 \begin{aligned}
 H(\bar b,v)&\in H(b_c,v)+(b_c-\bar b)D,\\
 H(\bar b,w)&=H(\bar b,v)-L+H(b_{\ast},w)+R,\qquad
 |R|\le3740\cdot4\cdot10^{-23}|w-v|.
 \end{aligned}
$$

For the last error, bound the four-corner difference by a double integral of the mixed derivative. The check gives $`H(\bar b,v)>1.9673\cdot10^{-23},\ H(\bar b,w)<-5.02\cdot10^{-27}`$.

By (1) of the [finite-size transfer](../../ratio_crest/upper/transfer.en.md), for $`u=v,w`$ the error in $`H_h=A_h^2c_{n+1}[f_{u,n}]/(2n F(1/n))`$ is

$$
 |H_h-H(\bar b,u)|\le20 n^{-(1-4\bar b)}+151000 n^{-(1/2-\bar b)}
 <1.261\cdot10^{-27}\qquad(n\ge2^{1150}).
$$

Here $`A_h=n^{-1}\sum_{j=1}^nF(j/n)^2`$ and the exponent of $`F`$ is $`\bar b`$. We used $`I<1.5,\ A>1.8,\ C<1.1,\ 1-4\bar b>0.08`$ to bound the leading term above. Both signs persist on finite grids.

## 3. Verification

Run the following commands from the repository root with Python and python-flint.

~~~sh
python -B generalN/ratio_peak/upper/curve.py
python -B generalN/ratio_peak/upper/verify_peak.py
python -B generalN/ratio_peak/upper/compare.py
~~~

[Curvature record](curve.txt) · [Derivative, exponent and finite signs](results.txt) · [Independent formula comparison](compare.txt)

The [supplementary check](compare.py) compares direct sums against the reflected formula at representative inner nodes, then recomputes constant, endpoint, mass and moment sums at the 6,453 outer derivative nodes. These checks test implementation. The error proof uses analytical inequalities and ball arithmetic. The checks above read saved sums. To repeat the four quadratures run the following first. Omit `--save` to display results while keeping the saved sums.

~~~sh
python -B generalN/ratio_peak/upper/tilt.py 0 --save
python -B generalN/ratio_peak/upper/tilt.py 1 --save
python -B generalN/ratio_peak/upper/refined.py --save
python -B generalN/ratio_peak/upper/pairing.py --save
~~~

These cover the [even derivative sum](sum0.json) and [odd derivative sum](sum1.json), [new adjoint residual](residual.txt) and [new adjoint inner product](pairing.txt). The primal trial value, primal residual and previous adjoint data for the derivative correction use the saved sums from [the preceding §5](../../ratio_crest/upper/README.en.md). We recomputed the four new quadratures. The optional [derivative candidate search](fit.py) and [adjoint candidate search](fit_dual.py) require NumPy. Verification encloses the residuals of the saved integer tables.
