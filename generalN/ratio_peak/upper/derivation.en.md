# Single-breakpoint derivatives and values from adjoint residuals

**English** · [日本語](derivation.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Fix $`b=b_c=0.22963485289499073204934`$ and $`u=v=0.66619729175`$. Set $`F(x)=\min(x,u)^{-b}`$ and $`P=F^2,\ C=F(1),\ A=\int P,\ s=2b,\ q=1-b`$. Use the notation of the [continuum functional and adjoint formula](../../ratio_surf/upper/derivation.en.md) and [differential equation](../../ratio_break/variation/certificate.en.md). [Error check](verify_peak.py) · [Results](results.txt)

## 1. Two corrections for the derivative

Multiply only amplitudes on $`x>u`$ by $`e^t`$ and denote differentiation at $`t=0`$ by a dot. Then $`H_u=-(b/u)\dot H`$. Solve $`Lz=P-A`$ and denote the trial functions for $`z,\dot z`$ by $`a,w`$. For $`a`$ use the [previous primal trial solution](../../ratio_crest/upper/target.py). For $`w`$ use the [integer table](tangent.json) in the same basis, dividing coefficients by $`10^{18}`$. In the first interval replace the singular term $`x^{-s}/A`$ by $`\rho x^{-s}/A`$. Here $`\rho=-\dot A/A`$.

$$
 V=La-P+A,\quad D=Lw+\dot L a-\dot P+\dot A,\quad
 a_{\ast}(1)=a(1)-V(1)/A,\quad
 w_{\ast}(1)=w(1)-(D(1)+\rho V(1))/A .
$$

Keep the interior representation and subtract constants for zero mean. Both endpoint residuals for $`a_{\ast},w_{\ast}`$ vanish. Let $`H_t[a,w]`$ denote the derivative evaluated with trial solutions. Write the interior coefficients as $`B,\ T+2e-Re,\ Q(z,z)=\langle z,U z\rangle`$ and the endpoint as $`-I z(1)`$. The term $`Q`$ enters $`H`$ negatively. Take $`\lambda`$ as the [previous fixed trial adjoint](../../ratio_crest/upper/README.en.md). Subtracting its mean leaves $`\langle\lambda,D\rangle`$ unchanged.

$$
 \begin{aligned}
 h_t&=H_t[a,w]+\frac{I D(1)+(\dot I+\rho I)V(1)}A-\langle\lambda,D\rangle,\\
 \mathcal R&=L\lambda-\left(T+2e-Re-2Ua-\frac I A RP\right).
 \end{aligned}
$$

The previous chapter gives $`\|V\|_2\le\epsilon=1.775\cdot10^{-15}`$ and $`\|\mathcal R\|_2\le\eta=4.525\cdot10^{-8}`$. Set $`c=1.09`$ and write $`e_0=a_{\ast}-z,\ e_1=w_{\ast}-\dot z`$.

$$
 \begin{aligned}
 Le_0&=V,& Le_1&=D-\dot L e_0,\\
 A e_0(1)&=\langle RP,e_0\rangle,&
 A e_1(1)&=\langle RP,e_1\rangle+\langle R\dot P,e_0\rangle-\dot A e_0(1).
 \end{aligned}
$$

Thus $`E=\epsilon/c,\ X=E/c,\ Y=3.05X/1.8`$ bound the energy norm of $`e_0`$, its $`L^2`$ norm and its endpoint error, respectively. For $`e_1`$ the $`L^2`$ norm is at most $`(\|D\|_2+1.18X)/c^2`$.

In $`h_t-\dot H`$ the part containing $`e_1`$ becomes, on inserting the endpoint identity,

$$
 \langle L\lambda-\mathcal R,e_1\rangle
 -\frac I A\left(\langle R\dot P,e_0\rangle-\dot A e_0(1)\right).
$$

The second part collects all endpoint terms. Self-adjointness gives $`\langle L\lambda,e_1\rangle=\langle\lambda,D-\dot L e_0\rangle`$, in which $`\langle\lambda,D\rangle`$ cancels against the correction. The remaining terms are

$$
 \langle\dot T+2\dot e-R\dot e,e_0\rangle-\dot I e_0(1)
 -\dot Q(e_0,2z+e_0)-2 Q(\dot z,e_0).
$$

Here $`\dot Q`$ differentiates only the weights.

By §1 of the [previous norm estimates](../../ratio_crest/upper/README.en.md), $`U_0=0.94`$ bounds $`Q`$ in the energy norm, and $`\|z\|_L<2.8`$, $`\|\dot z\|_L\le Z_t=(1.4+1.18\cdot2.8/c)/c<4.1`$. At most two of the three arguments exceed $`u`$, so $`\dot Q`$ carries a factor at most 2, as does the linear term. For mean-zero $`\lambda`$,

$$
 \|\lambda\|_2\le \frac{6.5+1.5\cdot3.05/1.8+2 U_0\cdot2.81c+\eta}{c^2}<13 .
$$

Indeed, on the adjoint right-hand side $`L^{-1}`$ has $`L^2`$ norm at most $`1/c^2`$ and $`L^{-1}Ua`$ has $`L^2`$ norm at most $`U_0\|a\|_L/c`$. Combining gives

$$
 \begin{aligned}
 |h_t-\dot H| \le{}&2(6.5X+1.5Y)+2U_0 E(5.6+E+Z_t)\\
 &+13\cdot1.18X+\eta(\|D\|_2+1.18X)/c^2
 +1.5(1.4X+\dot A Y)/A<8.29\cdot10^{-14}.
 \end{aligned}
$$

## 2. Quadrature errors for the derivative

We used §4 of the [earlier triangle partition and logistic trapezoidal rule](../../ratio_wave/variation/README.en.md) and §4 of the [detailed constants](../../ratio_break/variation/certificate.en.md). For strip $`|\Im z|\le2.4`$ denote the boundary integral bound by $`M`$ and the real-axis bound before transformation by $`B_0\min(x,1-x)^{-\gamma}`$. With spacing $`d`$ and largest index $`n`$ the error bound is

$$
 2M/(\exp(4.8\pi/d)-1)+4 B_0 \exp(-(1-\gamma)nd)/(1-\gamma).
$$

The [derivative quadrature](tilt.py) uses inner parameters $`(d,n)=(0.202,475)`$ and outer parameters $`(0.15,1075)`$. For the quadratic term of $`H_t`$ in the table subtract $`(\dot I+2\rho I)x^{-2s}/A^2`$ and restore its exact integral.

|Quantity|$`M`$|$`B_0`$|$`\gamma`$|Error bound|
|---|---:|---:|---:|---:|
|Inner|$`5\cdot10^{13}`$|2000|$`s`$|$`8.2\cdot10^{-19}`$|
|Outer $`D^2`$|$`10^{24}`$|$`10^{21}`$|0|$`4.4\cdot10^{-20}`$|
|Outer $`H_t`$|$`10^{24}`$|200000|$`3b`$|$`4.3\cdot10^{-16}`$|
|Outer $`\dot I+2\rho I`$|$`10^{24}`$|200000|$`b`$|$`4.4\cdot10^{-20}`$|
|Outer $`\lambda D`$|$`10^{24}`$|200000|$`2\cdot0.22963485289499074`$|$`4.4\cdot10^{-20}`$|

On the real axis $`|a|,|w|\le13x^{-s}`$. Replacing the earlier row constant $`12`$ by $`13`$ allows replacing the quadratic term's $`150`$ by $`180`$ and $`192,576`$ by $`208,624`$. Except for $`J,\dot J`$ the inner bounds need the additional factor $`x^{-s}`$. For $`D`$ the singular coefficient $`\rho(m-A)+\dot m-\dot A`$ is $`O(x^{1-s})`$ in the first interval and we have $`\int d^{-s}y^{-s}dy\le19`$, so the real-axis bound $`2000`$ suffices. The magnitude of $`\lambda`$ is at most 26 times the distance to the nearer endpoint raised to the power $`-2\cdot0.22963485289499074`$.

In the complex strip $`12\cdot3^{14}+2<5.8\cdot10^7`$. Replacing the earlier $`650000`$ by $`5.8\cdot10^7`$, the inner bound before applying the integral transformation factor 9 is, for $`K w+\dot K a`$, $`2\cdot10^{10}`$ and for $`U_{\dot W}(a)`$, $`1.1\cdot10^{12}x^{-s}`$. Hence $`|D|<3\cdot10^{10}`$, and the outer quadratic boundary integral satisfies $`9\cdot3\cdot5.8\cdot10^7\cdot1.1\cdot10^{12}\cdot13<10^{23}`$. For the adjoint use $`1.3\cdot10^7`$ with the same endpoint power. The remaining linear and correction terms are each below $`10^{17}`$.

Take $`\delta=8.2\cdot10^{-19}`$, let $`\widehat D`$ denote the residual with the inner integral approximated and $`S`$ the positive outer quadrature sum. By the earlier weighted moment estimate $`S[x^{-2s}]<100`$,

$$
 \|D\|_2\le\sqrt{(\sqrt{S[\widehat D^2]}+10\delta)^2+4.4\cdot10^{-20}}
 <2.2\cdot10^{-10}.
$$

The quadrature error for $`H_t-\langle\lambda,D\rangle`$ is

$$
 [100(39+3C\cdot39)+26\cdot200]\delta
 +4.3\cdot10^{-16}+114\cdot4.4\cdot10^{-20}<1.86\cdot10^{-14}.
$$

Add endpoint and integrated mass errors directly to the balls. This encloses $`H_u=-(b/u)\dot H`$.

## 3. Updating the adjoint for the functional value

To evaluate $`H`$ itself use §§1–3 of the [trial functions and error derivation](../../ratio_surf/upper/derivation.en.md) with $`b=b_c`$, $`I_0=1.098951342678496402107562`$, $`J_0=C^2((1-u^2)/2+u^2/(2-s))`$ and the [adjoint coefficients](dual.json). Absolute coefficient sums are below 23 per row, preserving the strip bound. Section 4 improves the real-axis tail estimate. We recomputed the [residual](refined.py) and [inner product](pairing.py) by quadrature.

|Quantity|Spacing|Largest index|Error bound|
|---|---:|---:|---:|
|Inner adjoint residual|0.205|371|$`2.1\cdot10^{-13}`$|
|Outer squared adjoint residual|0.130|882|$`2.6\cdot10^{-24}`$|
|Inner product, inner integral|0.157|890|$`1.9\cdot10^{-29}`$|
|Inner product, outer integral|0.143|940|$`4.2\cdot10^{-26}`$|

The total error in the inner product $`\langle\lambda_{\rm new},V\rangle`$ is bounded by $`26\cdot200\cdot1.9\cdot10^{-29}+4.2\cdot10^{-26}<1.41\cdot10^{-25}`$. The primal trial value and squared residual use the [preceding primal sums](../../ratio_crest/upper/README.en.md). The primal trial value error excluding the inner product is at most $`7\cdot10^{-26}`$. With the new adjoint residual bound $`\eta_{\rm new}`$ the overall error apart from endpoint ball estimates is

$$
 \frac{\epsilon}{C^2}\left(\eta_{\rm new}+\frac{C}{q}\epsilon\right)+2.11\cdot10^{-25}.
$$

## 4. Reducing real-axis tails

**Six inner intervals.** Write the interval length as $`l`$ and the local variable's distance to the nearer endpoint as $`\mu`$, and set $`d=|x-y|`$. Use the earlier bound $`l d^{-s} y^{-s}\le3 x^{-s}\mu^{-s}`$. In the primal equation $`k\le1.21d^{-s}`$, $`|a|\le11x^{-s}`$ and $`|W|\le2d^{-s}`$, so after removing the factor $`x^{-s}\mu^{-s}`$ the bound for $`Ka`$ is $`6\cdot1.21\cdot11\cdot3`$ and for $`Ua`$ it is $`6\cdot2\cdot11\cdot4=528`$. For the $`J=e/F`$ row use $`1.21y^{-s}`$. Thus $`B_0=600`$ suffices. Retain the earlier $`(0.155,900)`$ for the inner primal trial value, with error below $`1.2\cdot10^{-29}`$. For the derivative replace $`11`$ by 13 and multiply each row by at most 3. Then $`B_0=2000`$ suffices.

**Outer primal trial value.** Denote the distance from $`x`$ to the nearer endpoint by $`\theta`$ and the corresponding local distance in each of the three intervals by $`\mu`$. Then $`\theta\ge0.33\mu`$. The earlier bounds give $`|T|\le2\theta^{-b}`$, $`|e|\le3\theta^{-b}`$, $`|a|\le11\theta^{-s}`$ and $`|a(1)|\le11`$. The constant and linear terms thus total at most $`150\theta^{-3b}`$. The absolute value of $`a Ua-I x^{-2s}/A^2`$ is bounded, by $`|a^2-x^{-2s}/A^2|\le150x^{-s}`$, $`|\int W(x,y)a(y)dy|\le176`$, $`|\int W(x,y)dy-I|\le20x^q`$ and $`|\int W(x,y)dy|\le6`$, by $`3000\theta^{-s}`$.

Real-axis truncation concerns only omitted nodes, so $`\mu\le\exp(-1805\cdot0.122)<10^{-90}`$. Therefore $`(150\cdot0.33^{-3b}+3000\cdot0.33^{-s}\mu^b)\mu^{-3b}<500\mu^{-3b}`$. With $`B_0=500`$ the outer error is below $`1.2\cdot10^{-26}`$. Including inner and mass errors gives

$$
 1.2\cdot10^{-26}+1.2\cdot10^{-29}\cdot100(11+33C)+113\cdot8.4\cdot10^{-33}<7\cdot10^{-26}.
$$

**Uniform bound for the real-axis adjoint residual.** Set $`y=1-x`$. In §3 of the [earlier residual calculation](../../ratio_surf/upper/derivation.en.md), in the expression

$$
 R_0=L\lambda_{\rm new}-T-2e+Re+2Ua+(I_0/A)RP
             -2(I-I_0)x^{-s}/A
$$

cancel both $`x^{-s},y^{-s}`$ and $`x^{-b},y^{-b}`$.

First let $`J_0=\int rP(r)dr`$ and $`J(x)=\int (r-x)F(|r-x|)F(r)dr`$. The function $`r F(r)`$ on $`[0,1]`$ has Hölder exponent $`q`$ and constant at most $`C`$. Even across the breakpoint, compare the secant with one translated toward the origin and the secant of the line $`Cr`$. Indeed, in $`rF(r)=\max(r^q,Cr)`$ each term obeys this bound. Odd extension allows constant $`2C`$. Thus $`|J(x)-J_0|\le2C^2 x^q/q`$ and $`|e(x)-J_0 x^{-b}|\le5`$. Also in the integral for $`G(y,1-y)`$,

$$
 |(2r+y)F(r+y)-2rF(r)|\le |(r+y)F(r+y)-rF(r)|+yF(r+y)\le2C y^q.
$$

Adding the omitted final length $`y`$ gives $`|G(y,1-y)-2J_0|\le (2C^2/q+2C^2)y^q`$. Therefore $`|T(x)-2J_0 y^{-b}|<9`$.

$$
 M=-I_0(2x^{-s}+y^{-s})/A^2+J_0(2x^{-b}+y^{-b})/A
$$

With this definition $`|\lambda_{\rm new}-M|\le30`$, since each interval's polynomial part is bounded by 23 in magnitude and the bases in the terms extended beyond the interval are at least $`0.33`$. Let $`m`$ be the row integral of $`P(d)`$. Then $`|m-A|\le3\theta^{1-s}`$ and $`|M|\le4\theta^{-s}`$. Thus $`m\le4`$ and $`|K\lambda_{\rm new}|\le 2\cdot26\cdot38`$ give $`|L\lambda_{\rm new}-AM|\le2200`$. Also $`|Ua-I x^{-s}/A|\le260`$ and $`|RP-y^{-s}|\le1`$ hold as before. Combining these estimates cancels all four power coefficients and gives $`|R_0|\le3000`$. Hence the outer integral of the square admits $`M_{\rm strip}=3\cdot10^{26},\ B_0=10^8,\ \gamma=0`$. This gives the outer error in Section 3.
