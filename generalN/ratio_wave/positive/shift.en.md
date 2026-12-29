# Bounding the cut loss by a moving average

**English** · [日本語](shift.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Use the [previous notation](../../ratio_break/large/README.en.md). Set $`n=N-1,\ h=1/n,\ h\le h_0=2^{-24}`$, $`m=1024,\ \delta=1/m,\ Y=17/32,\ d=1/2`$ and $`s=2b,\ \alpha=1-s,\ r=1-2s,\ K=s^2/(\alpha r)`$. Assume $`\ell_1\le Z(\delta)\le u_1,\ \ell_2\le Z(Y)\le u`$, with $`u_1\le u`$. Here $`\Lambda,\beta`$ are auxiliary coefficients for the normalized masses in the first and second parts respectively. Let $`c`$ be the row constant in the main proof. The [auxiliary check](shift.py) computes the inequality constants and integer arrays bounding the cuts.

## 1. Two bounds on mass measured from the endpoints

Let $`\rho=\int_0^1 k_h`$ and define

$$
 C(q)=\int_0^q k_h(v)\,dv/\rho,\qquad D(p)=1-C(1-p).
$$

First, for $`0\le q\le d`$,

$$
 C(q)\le\Lambda q^\alpha,\qquad
 \frac{19}{20}\le\Lambda\le1 .
 \tag{1}
$$

The choice $`\Lambda=1`$ always works by §1.1 of the [cumulative-ratio lemma](../../ratio_threshold/alternative/README.en.md) and concavity of $`q^\alpha`$. If we also verify $`u\ge Y^s`$ we can use any value in the above range satisfying

$$
 \Lambda\ge\frac{u}{\alpha+s u^{1/s}}
$$

Indeed, at a grid point $`0<q=jh\le Y`$ put $`z=Z(q)`$. Let $`R,T`$ denote the right-endpoint sums of $`(ih)^{-s}`$ over $`1\le i\le j,\ j<i\le n`$ respectively, including width $`h`$. Before normalization the first part has mass at most $`zR`$ and the second at least $`zT+D_0`$, where

$$
 D_0=\int_{u^{1/s}}^1(1-u v^{-s})\,dv
     =1-\frac u\alpha+\frac s\alpha u^{1/s}.
$$

This follows from $`z\le u`$, $`k_i\ge\max(1,z(ih)^{-s})`$ for $`i>j`$ and the fact that $`[1-u v^{-s}]_+`$ is nondecreasing and vanishes for $`v\le Y`$. Since $`R/(R+T)\le q^\alpha,\ R+T\le1/\alpha`$,

$$
 C(q)\le\frac{zR}{z(R+T)+D_0}
 \le q^\alpha\frac{u}{u+\alpha D_0}.
$$

As $`d+h_0\le Y`$, linear interpolation and concavity extend (1) between grid points.

Next, for $`0<w\le d`$,

$$
 \int_0^w D(p)\,dp\le\frac{\beta w^2}{2},
 \quad \frac{13}{20}\le\beta\le1,\quad
 \beta\ge\min(1,10/(9A)).
 \tag{2}
$$

Here $`A`$ is a positive lower bound for $`\rho`$. In the check, using the amplitude lower bound $`f'_j`$ of each coarse cell gives $`A=0.9999\sum_{j=1}^m (f'_j)^2/m`$. The grid shift estimate in the main proof justifies this choice. Since $`k_h`$ is nonincreasing, $`D(p)\le p`$. Also $`k_h(x)\le x^{-s}`$ and

$$
 1-(1-p)^\alpha\le\alpha(p+p^2/3)\qquad(0\le p\le d)
$$

give $`D(p)\le(p+p^2/3)/A`$. To verify the last inequality it suffices to check $`p=d`$ since $`[1-(1-p)^\alpha-\alpha p]/p^2`$ is nondecreasing. This monotonicity follows by applying Taylor's integral remainder to the nondecreasing second derivative of $`1-(1-p)^\alpha`$. Integration gives $`(1+2w/9)/A\le 10/(9A)`$ and hence (2).

## 2. Shift between two cuts

For grid points $`x,t`$ put $`w=\min(x,t),\ l=\max(x,t)`$ and $`G(x,t)=w(1-l)`$. Shifting the distance index in the cut sum $`M_h`$ gives

$$
 G(x,t)-M_h(x,t)/\rho
 =h\sum_{j=1}^{w/h}\big[C(l-jh)+D(jh)-l\big]
 \le\int_0^w\big[C(l-p)+D(p)-l\big]\,dp .
 \tag{3}
$$

Indeed, row $`j`$ uses distances from $`l/h+1-j`$ to $`n-j`$. The expression in brackets is nonincreasing in $`p`$ since its derivative is $`(k_h(1-p)-k_h(l-p))/\rho\le0`$ almost everywhere.

Suppose $`x\le d`$. When $`t\le d`$, equations (1)–(3) and $`(l-p)^\alpha\le l^\alpha-\alpha p l^{-s}-\alpha s p^2 l^{-s-1}/2`$ give the following upper bound for (3).

$$
 \widehat K_x(t)=
 w(\Lambda l^\alpha-l)
 -\frac{w^2}{2}(\Lambda\alpha l^{-s}-\beta)
 -\frac{\Lambda\alpha s}{6}w^3 l^{-1-s}.
 \tag{4}
$$

For $`t>d`$ retain the earlier bound $`\widehat K_x(t)=x(t^\alpha-t)`$. On $`0\le t\le x`$ the derivative of (4) with respect to $`t`$ is a concave quadratic in $`t`$. Its endpoint values are respectively

$$
 x^\alpha(\Lambda-x^s)\ge0,\qquad
 x^\alpha\{\Lambda(1-\alpha-\alpha s/2)-(1-\beta)x^s\}\ge0 .
$$

Here we used $`\Lambda d^{-s}\ge1`$. Thus the derivative is nonnegative on this interval. For $`x<t<d`$ the derivative is at least $`x(\Lambda\alpha t^{-s}-1)\ge-x`$. To see nonnegativity of (4) in this range, fix $`t`$ and view (4) as a function of $`w`$. The same endpoint bounds apply on $`0\le w\le t`$. For $`t>d`$ the derivative is bounded below by $`-sx`$. At $`t=d`$ any downward jump is at most $`\beta x^2/2\le x/4`$ by (4).

As before, with $`t_j=jh,\ \eta_j=k_j-k_{j+1}`$ we have $`0\le\eta_j\le Z(t_j)\int_{t_j}^{t_{j+1}}s t^{-s-1}\,dt`$. Set $`W(t)`$ equal to $`u`$ for $`t\le Y`$ and $`1`$ farther right. Within each interval $`Z(t_j)\le W(t)`$. Using the derivative estimates to pass from grid to integral gives

$$
 A_i=\sum_{j<n}(G(x,t_j)-M_h(x,t_j)/\rho)\eta_j
 \le \int_0^1 W(t)\widehat K_x(t)s t^{-1-s}\,dt+x(h_0^\alpha+h_0),
 \qquad x=ih\le d .
 \tag{5}
$$

Indeed, for $`t_j<x`$ we need no error allowance. Elsewhere the excess due to the slope is at most $`xh\int_x^1 s t^{-1-s}dt\le xh^\alpha`$. The interval with a jump needs the additional allowance $`s(d-h_0)^{-1-s}\cdot hx/4\le hx`$. Extending the lower integration limit to zero uses $`\widehat K_x\ge0`$.

## 3. Integration and bounds at the nodes

For $`0<x\le d`$ define three functions.

$$
 \begin{aligned}
 X(x)&=s\left(\frac{x^r}\alpha+\frac{d^r-x^r}{r}\right),\\
 Y_c(x)&=C_0x^r-C_1x-C_2x^2,\qquad
 Z_c(x)=D_0' x^\alpha-D_1'x,\\
 C_0&=\frac{\alpha}{2}\left(\frac{s}{2-s}+\frac12\right)
       +\frac{\alpha s^2}{6}\left(\frac1{3-s}+\frac1{1+2s}\right),\\
 C_1&=\frac{\alpha}{4}d^{-2s},\qquad
 C_2=\frac{\alpha s^2}{6(1+2s)}d^{-1-2s},\qquad
 D_0'=\frac1{2-s},\qquad D_1'=\frac{d^{-s}}2 .
 \end{aligned}
$$

The earlier bound using only $`Y`$ is

$$
 B(x)=uK(1-x^r)+(1-u)s\left(\frac{1-Y^r}{r}-\frac{1-Y^\alpha}{\alpha}\right).
$$

Dividing the right-hand side of (5) by $`x`$ gives

$$
 D_{\rm new}(x)=B(x)-u\left[(1-\Lambda)X(x)+\Lambda Y_c(x)-\beta Z_c(x)\right]
                   +h_0^\alpha+h_0 .
 \tag{6}
$$

This integrates the difference between (4) and the old expression separately over $`t\le x`$ and $`x<t\le d`$. The functions $`X`$, $`Y_c`$ and $`Z_c`$ correspond respectively to $`w l^\alpha`$, $`\alpha w^2 l^{-s}/2+\alpha s w^3 l^{-1-s}/6`$ and $`w^2/2`$ multiplied by $`s t^{-1-s}/x`$ and integrated over $`0<t<d`$.

The function $`D_{\rm new}`$ is nonincreasing for $`0<x\le d`$. Dividing the part depending on $`x`$ by $`u`$ gives

$$
 -\Lambda(K+C_0)x^r+\beta D_0'x^\alpha
 +(\Lambda C_1-\beta D_1')x+\Lambda C_2 x^2.
$$

The coefficients satisfy $`C_1\le(13/20)D_1'`$ and $`\alpha D_0'd^s+2C_2d^{2-r}\le(19/20)r(K+C_0)`$. Multiply the derivative by $`x^{1-r}`$ to obtain the claim.

Thus for the loss ratio at coarse node $`j`$ with $`j\delta\le d`$, evaluate both the old bound and (6) at the preceding endpoint $`(j-1)\delta`$ and take the smaller value. Both are valid over the adjacent coarse cells, except that at $`j\delta=d`$ formula (6) is unavailable in the cell to the right. Use the earlier bound from that point onward. To facilitate solving the weighted dual inequalities, the code multiplies the improvement by $`1-(j\delta/d)^6`$ and rounds it down. The factor lies in $`[0,1]`$ and vanishes at $`j\delta=d`$. Even with different factors at neighboring nodes, each ratio is valid in both adjacent cells. Linear interpolation of the nodal loss therefore gives an upper bound.

## 4. Origin correction and integer arithmetic

As before, use the ratio from the second node at the first node as well, evaluating it at $`x=\delta`$. For the correction over $`(0,\delta]`$ use

$$
 D_{\rm new}(x)-D_{\rm new}(\delta)
 \le u(K+6/25)(\delta^r-x^r)
$$

Indeed, $`C_0\le6/25`$ and $`\alpha D_0'\delta^{-s}\ge D_1'`$ imply that the sum of terms other than the one in $`x^r`$ is nondecreasing here. For the earlier bound [equation (4) in the previous chapter](../../ratio_break/large/README.en.md) allows us to omit $`6/25`$ on the right. Thus the same correction bound works for any convex combination. In place of the previous origin correction (5), subtract the following in the main proof.

$$
 \boxed{\displaystyle E=\frac{c u_1 u\, (K+6/25)r\,\delta^{\alpha+r}}
                             {\alpha(\alpha+r)(1-\delta)}.}
$$

The [checker](shift.py) bounds (6) from above by rounding $`X,Y_c`$ downward and $`Z_c`$ upward. The chosen $`\Lambda,\beta`$ themselves meet the conditions of (1) and (2). Floating-point estimates of fractional-power floors are confirmed by integer power comparisons on both sides. Use scales $`P=10^9`$ from the main proof and $`T=10^6`$ here. Check that the absolute entries of every array are at most $`5P`$. Sums of products with $`\Lambda,\beta`$ are at most $`10PT`$. Even after division and multiplication by the upper endpoint scaled by $`1000`$, the result is at most $`10000P`$. Multiplying the difference between bounds by the factor scaled by $`T`$ still gives at most $`40PT<2^{63}`$.

See the [constant-check output](shift.txt). The main checker handles per-region upper bounds and the final decision.

~~~sh
python -B generalN/ratio_wave/positive/shift.py
~~~
