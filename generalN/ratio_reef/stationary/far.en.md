# Excluding distant stationary points by the ratio of the initial scale to the terminal location

**English** · [日本語](far.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Main theorem](README.en.md) · [Local exclusion](distance.en.md) · [Envelope check](far.py) · [Terminal interval check](far.cpp) · [Output](far.txt)

Set $`b=b_*`$ and $`R=1/1600`$. For **every nonconstant first-order stationary point**, regardless of the sign of $`H`$, define

$$
 u=\sup\{x:F(x)>1\},\qquad
 v=\left(\lim_{x\downarrow0} x^b F(x)\right)^{1/b}=R F(R)^{1/b}
$$

Then

$$
 \boxed{\quad \frac vu>0.041,\qquad
 \log F(v)\le \int_0^u(b-\alpha(x))\frac{dx}{x}
 = b\log(u/v)<0.7335 .\quad}
$$

Here $`u`$ is the terminal location where the amplitude reaches 1. The scale $`v`$ comes from the leading power coefficient at the origin. Breakpoints need not be finite in number. Indeed, the [previous initial interval](../../ratio_swell/stationary/window.en.md) gives $`F=(v/x)^b`$ on $`(0,R)`$. We have $`R\le v\le u`$ and the exponent deficit identity follows by direct integration over $`(R,u)`$. The bound on $`\log F(v)`$ uses $`\alpha\le b`$. Sections 3–4 sharpen these to $`v/u>0.045`$ and $`b\log(u/v)<0.71212`$.

For the [distance measured in the center](distance.en.md), $`m`$ is no greater than the full oscillation relative to $`F_v`$, namely $`\log F(v)`$. Thus any other nonconstant stationary point requires $`0.00002<m<0.7335`$. This still leaves the intervening range open.

## 1. Fourth moment upper bound

Take $`s=0.46`$ and $`\rho=R/u,\ t=v/u`$. For $`z=x/u`$ the squared amplitude $`P=F^2`$ satisfies

$$
 P(uz)\le \Phi_{t,\rho}(z)=
 \begin{cases}
 (t/z)^s &0<z\le \rho,\\
 \min((t/\rho)^s,z^{-s})&\rho<z\le1.
 \end{cases}
$$

Initially use the pure power law, then $`F(uz)\le F(R)`$ and $`F(uz)\le z^{-b}`$. The right side is nondecreasing in $`t`$ and nonincreasing in $`\rho`$. Indeed $`\Phi_{t,\rho}(z)=\min\{z^{-s},(t/\min(z,\rho))^s\}`$.

Assume $`t\le\theta,\ u\le U`$ and put $`D=1600U\theta,\ M=D^s>4`$. The envelope $`\Phi_{\theta,R/U}`$ comprises an initial pure power, a plateau of length $`(1-\theta)/D`$ and height $`M`$, and a final power $`z^{-s}`$. Set $`V_4=\int_0^1(P-4)_+^2`$ and integrate this envelope to get

$$
 \begin{aligned}
 V_4/u\le E(\theta,U)
 &=16\cdot4^{-1/s}\left(\frac1{1-2s}-\frac2{1-s}+1\right)\\
 &\quad-\frac{1-\theta}{D}
 \left[M^2\left(\frac1{1-2s}-1\right)
       -8M\left(\frac1{1-s}-1\right)\right].
 \end{aligned}
$$

The first term integrates $`z^{-s}`$ alone. For $`z<1/D`$ we may omit positive parts since $`M>4`$. The second term accounts for compressing the pure power integral on this interval by a factor $`\theta`$ at the start and replacing the rest by the constant $`M`$.

Since $`E(0.031,1)<0.346`$, even the known [necessary condition](../../ratio_swell/stationary/moments.en.md) $`V_4>0.35u`$ gives $`t>0.031`$. Similarly $`E(0.041,1/2)<0.349`$, so for $`u\le1/2`$ we obtain $`t>0.041`$.

## 2. Terminal location in the right half

Apply the preceding [terminal calculation](../../ratio_swell/stationary/terminal.en.md) and [moment proof for unbounded profiles](../../ratio_swell/stationary/moments.en.md) unchanged. Retain the notation $`B_4,N_{36}`$ and put $`k=\int(P-1)`$. With $`N_{36}>0`$,

$$
 \frac{2S_F(u)}{uN_{36}}+\frac{V_4}{u}\ge\frac{2B_4}{N_{36}} .
$$

For $`u=1`$ take the left limit. Stationarity implies $`S_F(u)\le0`$ so if $`t\le0.041`$,

$$
 \frac{2B_4}{N_{36}}\le \frac{V_4}{u}\le E(0.041,U)\qquad(u\le U).
$$

The [additional check](far.cpp) takes each interval $`u\in[i/128,(i+1)/128],\ i=64,\ldots,127`$ and fixes $`U=(i+1)/128`$. Calling lower from the [existing checker](../../ratio_swell/stationary/check.cpp) in mode 4 gives a lower bound on $`2B_4/N_{36}-0.35`$. Restore $`0.35`$ and subtract the upper bound on $`E(0.041,U)`$. Vary $`u`$ and $`f=k/(u\cdot23/27)\in[0,1]`$, bisecting intervals with insufficient margin. Retaining the original partition coefficients and 640 amplitude intervals, the lower bound for the difference exceeded $`3.84\cdot10^{-6}`$ across 3,323 boxes. This contradicts the displayed inequality and gives $`v/u>0.041`$ throughout.

Finally use $`b<0.229635`$ and $`0.229635\log(1/0.041)<0.7335`$. Follow the [previous arithmetic conditions](../../ratio_swell/stationary/README.en.md). Run from the repository root.

~~~powershell
python -B generalN/ratio_reef/stationary/far.py
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_reef/stationary/far.cpp /Fe:reef-far.exe
.\reef-far.exe
~~~

The code includes the earlier C++ file, renaming its main function previous_main. MSVC warns C4715 because the old function lacks an explicit final return. The additional check never calls it.

## 3. Extending the initial interval again using the necessary ratio bound

We have obtained $`v/u>0.041`$. Substituting in (1) of the [earlier short-distance formula](../../ratio_swell/stationary/window.en.md) shows that **every nonconstant stationary point has an initial pure power interval longer than $`1/1024`$**. Let the initial interval first end at $`y`$ and suppose $`y\le R'=1/1024`$. Set $`M=F(y),\ X=1/M,\ \beta=0.229634`$. Since $`v=yM^{1/b}`$, for $`0\le x\le X`$,

$$
 u\le\min\big(1,R'/(0.041\, x^{1/\beta})\big)=u_+ .
$$

Moreover on $`y\le t\le u`$ we have $`F(t)\le\min(M,(u/t)^{0.23})`$. To bound the earlier $`k=\int(F^2-1)`$, bound the squared integral over $`(0,y)`$ by $`p`$ and extend the remaining upper estimate to $`(0,u)`$. This gives

$$
 p=\min(0.044,R'/(0.54x^2)),\qquad
 k\le\min\left(0.852,\frac{23}{27}u_+(1-x^{54/23})+p\right)
$$

For $`x=0`$ omit candidates with $`x`$ in the denominator.

The [checker](extend.py) covers the entire range by $`X\in[x,x+1/5000]`$ and uses in the earlier (1) the value $`\beta`$ and upper bounds above on $`p,k`$. We checked applicability of $`e=0.02449,\ j=139/32`$ and the preceding monotonicity requirements. All 5,000 intervals give $`S_F(y)/(yM^4)<-0.032`$, so stationarity extends the pure power interval further. This rules out $`y\le R'`$.

## 4. Reapplying the fourth moment estimate

We can now take $`R'=1/1024`$. In the Section 1 envelope set $`s=79/172>2b_*`$, $`D=1024U\theta`$ and $`\theta=0.045`$. At $`U=1/2`$ we have $`M>4`$ and $`E(0.045,1/2)<0.340`$. Thus for $`u\le1/2`$ the earlier $`V_4>0.35u`$ rules out the assumed ratio. For $`u\ge1/2`$ we **retain every previous constant in the terminal lower bound** of Section 2 and update only the envelope upper bound. The second pass of the [same check](far.cpp) gives a lower margin exceeding $`3.19\cdot10^{-6}`$ across 1,874 boxes. Thus

$$
 \boxed{v/u>0.045,\qquad b\log(u/v)<0.71212}
$$

The last constant bounds $`0.229635\log(1/0.045)`$ above. Since the pure power now extends from the original $`R`$ to $`R'`$, in the [distance theorem](distance.en.md) we can compute $`v`$ by replacing $`R`$ with $`R'`$. Both choices give the same value and the same minimum oscillation.

~~~powershell
python -B generalN/ratio_reef/stationary/extend.py
~~~
