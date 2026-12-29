# How close can a nonconstant stationary point be to the constant profile?

**English** · [日本語](isolation.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use the [earlier stationarity conditions](../../ratio_crest/global.en.md). Fix $`0.227\le b\le0.230`$ and normalize the endpoint to $`F(1)=1`$. For $`0\le\alpha\le b`$, any nonconstant profile satisfying

$$
 \alpha=b\ \text{on }\{S_F<0\},\qquad
 \alpha=0\ \text{on }\{S_F>0\}
$$

almost everywhere must satisfy

$$
 \boxed{\|F^2-1\|_{L^2(0,1)}>0.0015}
 \tag{1}
$$

This applies whether $`F(0+)`$ is finite or infinite. Local uniform convergence implies convergence of $`F^2`$ in $`L^2`$, so the constant profile is isolated among stationary points.

## 1. Uniform expansion near the constant profile

Assume $`P=F^2,\ \delta=\|P-1\|_2\le0.0015`$ without imposing any cap on $`F(x)`$. Using the [adjoint equation](../../ratio_wave/variation/README.en.md) and [sensitivity density](../../ratio_crest/sensitivity/README.en.md) we prove the two estimates below.

$$
 \begin{aligned}
 |S_F(r)-(4r-2r^2)|&\le70\delta\quad (0<r<1),\\
 D_F(x)&=(1-2x)p(F(x))+2x(F(x)+P(x))+\mathcal E(x),\\
 p(X)&=3X^3+3X^2-2X^4,\qquad
 |\mathcal E(x)|\le120\delta F(x)^4\quad(0<x\le1/2).
 \end{aligned} \tag{2}
$$

**Rows and solutions.** We have $`\|P\|_2,\|F\|_2,A\le1.002,\ \|F-1\|_2\le\delta/2`$. Set $`K_x=P(|x-\cdot|),\ m(x)=\int K_x`$. Then $`\|K_x-1\|_2\le\sqrt2\delta`$ gives $`0\le m-1\le\sqrt2\delta`$. The inverse on the mean-zero space has norm at most $`1`$, giving $`\|z\|_2\le\delta`$. The row equation yields

$$
 |z(x)-(P(x)-1)|\le2.5\delta P(x),\qquad |z(1)|\le A-1\le\delta .
$$

Here we used $`m z=P-A+\langle K_x-1,z\rangle`$ and §2 of [monotonicity of the primal solution](README.en.md). For $`y\ge1/2`$ we have $`P(y)-1\le\sqrt2\delta,\ |z(y)|\le4\delta`$.

Subtract $`1`$ from the product of two amplitudes. On any interval where both arguments have slope $`\pm1`$ in the integration variable, its absolute integral is at most $`1.001\delta`$. Thus $`G(d,p)`$ differs from its constant-profile value $`p(p+d)`$ by at most $`2.01\delta`$. A difference of two $`G`$ also reduces to one integration interval, so the same applies. Set $`e_0(x)=1/2-x`$. This comparison gives

$$
 \begin{aligned}
 \|T-x\|_2,\ |I-1/2|&\le2.6\delta,\qquad |I/A-1/2|\le3.1\delta,\\
 |e/F-e_0|&\le1.22\delta,\qquad\|e-e_0\|_2\le1.5\delta,\\
 \sup_x\|W(x,y)-(1-x-y)\|_{L^2(dy)}&\le2.74\delta,\qquad\|L_W\|\le2.02 .
 \end{aligned}
$$

For $`e/F`$ we used the distance factor's row $`L^2`$ difference $`\sqrt2\delta/2`$ and the other factor's $`L^2`$ difference $`\delta/2`$. For $`W`$ we used the same row difference and $`2.01\delta`$.

The constant-profile adjoint solution is $`\lambda_0(x)=1-2x`$. With $`L=L_{P}`$ the distance Laplacians satisfy $`\|L-L_1\|\le2\sqrt2\delta`$. Adding the difference in the right-hand sides and the norm of $`(L-L_1)\lambda_0`$ gives

$$
 \|\lambda-\lambda_0\|_2
 \le(2.6+3\cdot1.5+2\cdot2.02+3.61+2\sqrt{2/3})\delta
 <17\delta,\qquad\|\lambda\|_2\le0.61 .
$$

Here $`3.61\delta`$ is an upper bound for $`(I/A)P(1-x)-1/2`$ in $`L^2`$.

**Sensitivity.** Set $`h=\mathbf1_{x<r}`$ and use the [adjoint derivative formula](../../ratio_wave/variation/README.en.md) (2). For $`B,T,e,W`$ the differences of the direct variations are bounded respectively by $`1.01\delta,\, 6\delta,\, 10\delta,\,7\delta^2`$. Indeed, for $`T`$ use three times $`T`$ with $`\|z-z(1)\|_2\le2\delta`$. For $`e`$ the norm of $`3F(x)\int F(|x-y|)F(y)dy`$ is at most $`3.1`$ and $`\|2z-\mathcal Rz\|_2\le3\delta`$. For $`W`$ take three times the absolute kernel. Here $`\mathcal R`$ denotes reflection. The remaining three differences are bounded as follows.

$$
 \begin{array}{ll}
 2Ph\lambda & 2(17+0.61)\delta,\\
 \text{Product of differences}& 2\cdot 2.02\cdot0.61\delta,\\
 \text{Endpoint term}& 2(3.1+0.505(1+2\cdot1.002))\delta
 \end{array}
$$

For the product of differences we used the Laplacian with distance kernel $`Ph`$ and norm at most $`2.02`$. Combining gives the first estimate in (2).

**Density.** Let $`0<x\le1/2`$. Then $`|T(x)-x|\le3\delta,\ |e(1-x)-e_0(1-x)|\le2\delta`$. Also

$$
 |L_W z(x)-(1/2-x)(P(x)-1)|\le 5.1\delta P(x).
$$

Indeed the row equation gives $`|z|\le P`$. The row sum difference, change in $`z`$ and integral term allow $`2.74+2.5/2+1.01=5`$. Since $`|(I/A)P(1-x)-1/2|\le4\delta`$ and $`|\langle K_x,\lambda\rangle|\le\sqrt2\cdot0.61\delta`$, the row equation gives

$$
 \left|\lambda(x)-(1-2x)(F(x)+1-P(x))\right|\le 25\delta P(x)
$$

The sum of error coefficients is $`3+2\cdot1.22+2+2\cdot5.1+4+\sqrt2\cdot0.61+\sqrt2<25`$. For the last term, when dividing by $`m`$ we used $`|F+1-P|\le P`$. Thus the part of the density formula multiplied by $`2P`$ differs from

$$
 2P(x)\big((1-2x)(F(x)+1-P(x))+1/2\big)
$$

by less than $`2(25+3.1+0.505\cdot5+4\cdot0.61)\delta P(x)^2<67\delta P(x)^2`$.

In the notation of §4 on [the three directions of direct variation](README.en.md) set $`Y=2z-\mathcal Rz`$. Factor out the fixed $`F(x)`$ and use the remaining amplitude product's $`L^2`$ norm $`\le1.002`$. For the $`2t+d`$ part each of the two directions with varying $`d`$ contributes at most $`2\cdot1.002\cdot(2+4\delta)\delta`$. Indeed $`|R_0|\le4\delta^2`$, and $`z(1-d)-z(1)`$ has $`L^2`$ norm at most $`2\delta`$. For direction $`d=x`$ we have $`|z(1-x)-z(1)|\le5\delta`$, so in this direction alone replace $`2`$ in parentheses by $`5`$. For the $`d(Y(t)-Y(t+d))`$ part the terms with varying arguments total at most $`4\cdot1.002\cdot3\delta`$ over all three directions. The coefficient of the remaining fixed $`Y(x)`$ is

$$
 \int_0^{1-x}d F(d)F(d+x)\,dd-\int_0^x d F(d)F(x-d)\,dd
 =\frac{1-2x}2+\eta,\qquad|\eta|\le2.01\delta .
$$

By $`|Y(x)-2(P(x)-1)|\le9\delta P(x)`$ this product has error at most $`9\delta P(x)`$. Together with $`F(1-x)-1\le\delta`$ this shows that the full direct variation differs from

$$
 F(x)\{1+(1-2x)(P(x)-1)\}
$$

by at most $`42\delta F(x)^4`$. Summing these estimates gives (2).

## 2. Contradiction with stationarity

By (2), $`S_F(r)>0`$ holds for $`r\ge1/20`$. Hence stationarity implies $`\alpha=0`$ in this range. Suppose the profile is nonconstant.

**Divergence at the origin.** By §2 of the [origin asymptotics](../../ratio_wave/global.en.md) there is an initial pure power interval. Denote its maximal length by $`s`$. Then $`s\le1/20`$. On $`(0,s)`$ we have $`F(x)=F(s)(s/x)^b`$. Integrating (2) gives

$$
 \frac{S_F(s)}{s F(s)^4}
 \le \frac3{0.31}+\frac3{0.54}
    +0.1\left(\frac1{0.77}+\frac1{0.54}\right)
    -\frac{1.8-0.18}{1-4\cdot0.227}<0 .
$$

Thus the pure power interval would extend farther right.

**Boundedness at the origin.** Let $`M=F(0+)`$. If $`p(M)<-0.18M^4`$ then (2) gives $`D_F<0`$ near the origin, hence $`S_F<0`$, forcing the exponent to equal $`b`$ and contradicting boundedness. Therefore

$$
 p(M)/M^4=3/M+3/M^2-2\ge-0.18,\qquad M<2.5.
$$

By monotonicity of the left-hand side $`p(F(x))\ge-0.18F(x)^4`$ holds everywhere.

Let $`u=\sup\{x:F(x)>1\}`$. We have $`0<u\le1/20`$ and $`F(u)=1`$. On $`0<x<u`$ we have $`F(x)^4\le\min(40,u/x)`$, giving $`\int_0^u F^4\le u(1+\log40)<5u`$. Also on $`u/2\le x\le u`$ we have $`1\le F(x)\le 2^{0.23}<1.2`$, hence $`p(F(x))\ge4`$. From (2),

$$
 S_F(u)\ge 0.9\cdot4\cdot(u/2)-0.36\int_0^u F^4>0 .
$$

Stationarity forces zero exponent even to the left of $`u`$, contradicting the definition of $`u`$. This proves (1).
