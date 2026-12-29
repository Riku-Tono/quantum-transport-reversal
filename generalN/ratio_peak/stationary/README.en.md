# Length of the initial power law required of a competitor to the single-breakpoint candidate

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Restore the exponent to its cap starting at the origin. This decreases the objective up to a fixed length **regardless of the profile beyond that point**. If another profile beats or ties the single-breakpoint candidate, we can therefore choose the positive-height stationary point required for comparison to follow an exact power law over a prescribed initial interval. This avoids having to examine bounded stationary points or stationary profiles whose switches accumulate at the origin.

[Isolation of the constant profile](isolation.en.md) shows that every nonconstant stationary point, including bounded ones, satisfies $`\|F^2-1\|_2>0.0015`$.

[The constant right interval](tail.en.md) shows that every stationary point with $`H\ge0`$ is constant from $`0.998`$ onward.

[The stronger result using the right endpoint lemma](extend.en.md) extends the values of $`R`$ in the table to $`2^{-18},9/2^{20},2^{-16}`$ in row order. We first prove the basic estimates.

## 1. Theorem and consequences

Use the [continuum problem definitions](../../ratio_wave/variation/README.en.md) and [sensitivity density](../../ratio_crest/sensitivity/README.en.md).
Set $`F(1)=1,\ \log F(x)=\int_x^1\alpha(y)dy/y,\ 0\le\alpha\le b`$.
Here $`S_F(r)=DH_F[\mathbf 1_{x<r}]=\int_0^r D_F(x)dx`$ denotes differentiation with respect to log amplitude.

|Exponent range $`b`$|Guaranteed length $`R`$|Lower bound on the coefficient in (1) from the [check](results.txt)|
|---|---|---|
|$`[0.227,0.230]`$|$`2^{-26}`$|$`1.06`$|
|$`[0.228,0.230]`$|$`2^{-24}`$|$`1.36`$|
|$`[0.2296,0.230]`$|$`2^{-22}`$|$`1.48`$|

**Theorem.** In the tabulated range suppose that for some $`0<r\le R`$ we have $`\alpha=b`$ almost everywhere on $`(0,r)`$. Then with $`M=F(r)`$,

$$
 \boxed{S_F(r)<-\frac I{A^2}\,r M^4.} \tag{1}
$$

The third column gives replacements for $`1`$ on the right. Evaluate $`A=\int F^2,\ I=\int T`$ on the profile in question. This includes $`M=1`$. The local exponent of $`F`$ beyond $`r`$ is subject only to admissibility.

**Direction of exponent restoration.** For any admissible $`G`$ with exponent $`\alpha_G`$, replace only the exponent from the origin through $`r`$ by $`b`$ and call the result $`G_r`$. We have $`G_r(r)=G(r)`$. Almost everywhere on $`0<r\le R`$,

$$
 \frac{d}{dr}H[G_r]=\frac{b-\alpha_G(r)}r\,S_{G_r}(r).
$$

Indeed, on closed intervals away from the origin the log amplitude varies uniformly Lipschitz continuously in $`r`$. Under linear interpolation of the exponent the difference in $`H`$ is the integral of $`(b-\alpha_G)S/x`$ over the interpolation parameter and positions between the two switches. By [joint continuity of sensitivity](../../ratio_surf/local/README.en.md), $`H[G_r]`$ is absolutely continuous on this closed interval, yielding the formula. As $`r\downarrow0`$, $`G_r`$ converges locally uniformly to $`G`$. By [continuity](../../ratio_wave/global.en.md) and $`I/A^2\ge(1/2)(0.54)^2>1/7`$,

$$
 \boxed{H[G]-H[G_R]\ \ge\ \frac17\int_0^R(b-\alpha_G(r))\,G(r)^4\,dr.} \tag{2}
$$

Hence a global minimizer follows a pure power law on $`(0,R)`$. This also holds for a local minimizer in the topology of locally uniform convergence. Indeed let the maximal initial pure power length be $`s`$, taking $`s=0`$ if absent. If $`s<R`$, then as $`r\downarrow s,\ r>s`$ we have $`G_r\to G`$ and yet $`H[G_r]<H[G_s]=H[G]`$.

**First-order stationary points.** By stationarity we mean the following almost everywhere.

$$
 \alpha_F=b\ \text{on }\{S_F<0\},\qquad
 \alpha_F=0\ \text{on }\{S_F>0\}
 \tag{3}
$$

Any initial pure power interval must extend beyond $`R`$. Otherwise at its maximal length $`s\in(0,R]`$, (1) gives $`S_F(s)<0`$, and continuity and (3) extend the interval farther right. By §2 of the [origin asymptotics](../../ratio_wave/global.en.md) this applies to all stationary profiles diverging at the origin. Equation (4) there is independent of the value of $`H`$.

**Choosing another solution at positive height.** At $`b=b_{\ast}=\beta(u_{\ast})`$ suppose a profile distinct from $`F_{\ast}`$ satisfies $`H[G]\le0`$. With $`R=2^{-22}`$, (2) gives $`H[G_R]\le0`$, and if $`G_R=F_{\ast}`$ the right side of (2) would be positive, a contradiction. Restrict continuous paths between $`F_{\ast},G_R`$ to the closed convex set in log amplitudes whose initial interval $`(0,R)`$ has fixed exponent $`b`$. Applying §3 of the [earlier mountain-pass proof](../../ratio_crest/global.en.md) on this set gives a positive-height profile $`V`$ satisfying stationarity on $`(R,1)`$. The same lower bound $`\frac12(2^{-38}\cdot10^{-19})^2`$ for the height suffices. Since (1) holds for every $`0<r\le R`$, this $`V`$ is **stationary even without the restriction**. Its right end is constant since $`S_V(1-)=3H[V]+2I/A-B>0`$.

Thus when seeking this positive stationary point there is no need to impose a lower bound on $`V(2^{-22})`$. Only the case $`V(x)=V(2^{-22})(2^{-22}/x)^b`$ for $`0<x\le2^{-22}`$ remains. Positivity of $`H[V]`$ distinguishes it from the candidate. This alone does not preclude bounded stationary points.

## 2. Comparing rows of the primal solution

We now prove (1). Let $`0<x\le r\le R=\varepsilon^2,\ \varepsilon\le 2^{-11}`$ and set

$$
 P=F^2,\quad q_j=(1-0.230j)^{-1},\quad p=\int_0^rP,\quad
 J=\int_0^1 yP(y)dy,\quad B=\tfrac12\int F(y)F(1-y)dy .
$$

From $`\sqrt r M^2\le1,\ \int_0^r F^j=rM^j/(1-jb)`$ we obtain $`p\le q_2 rM^2\le2\varepsilon`$. We may use $`1/2\le J\le B\le I\le2,\ B\le A/2<1`$. For $`J\le B`$ integrate the following over $`y<1/2`$.
$`(F(y)-F(1-y))(yF(y)-(1-y)F(1-y))\le0`$
For $`B\le I`$ see §2 of the [earlier estimate](../../ratio_wave/global.en.md).

Denote the mean-zero solutions of the [primal and adjoint equations](../../ratio_wave/variation/README.en.md) by $`z,\lambda`$. Section 1 of the [earlier row bounds](../../ratio_crest/sensitivity/rate.en.md) gives

$$
 \|P\|_2,\|z\|_2\le3.54,\quad \|\lambda\|_2\le48,\quad
 Z(x)=z(x)-z(1)\ge0
$$

and $`z`$ is nonincreasing. Reducing the kernel in row $`Lz(1)=1-A`$ to $`1`$ gives $`1-A\le z(1)\le0`$, hence $`\|Z\|_2\le5`$. Set $`K_x(y)=P(|x-y|),\ m(x)=\int K_x`$. Then $`A\le m(x)=m(1-x)\le A+p`$.

$$
 \|K_x-K_0\|_2=\|K_{1-x}-K_1\|_2\le6.13\sqrt r M^2,\qquad
 \|K_x-K_r\|_2\le7.08\sqrt r M^2.
$$

For the first inequality bound by the sum of squares on $`(0,x)`$ and the difference of squares on $`(x,1)`$, so the total squared integral is at most $`3\int_0^r P^2`$. For the second the integrated sum of squares on $`(0,r)`$ is at most $`3\int_0^r P^2`$ and the integrated difference of squares on $`(r,1)`$ at most $`\int_0^r P^2`$.

Consequently,

$$
 \begin{aligned}
 Z(r)&\le M^2-1+18\varepsilon M^2,\qquad Z(1-x)\le25\varepsilon M^2,\\
 \left|z(x)-z(r)-\frac{P(x)-M^2}{m(x)}\right|
 &\le34\varepsilon M^2,\qquad
 Z(x)\le M^2-1+\frac{P(x)-M^2}A+52\varepsilon M^2 .
 \end{aligned} \tag{4}
$$

The first inequality uses $`L_{P-1}z(1)\le0`$ and
$`-L_{P-1}z(r)\le\int_0^rK_r Z\le3.54\sqrt r M^2\cdot5`$
Here $`L_{P-1}`$ is the Laplacian with distance kernel $`P-1`$. The second estimate subtracts rows $`1-x`$ and $`1`$ using $`P(1-x)-1\le x`$ and $`p|z(1)|\le2\varepsilon`$. The third subtracts rows $`x`$ and $`r`$, with $`p|z(r)|\le8\sqrt r M^2`$ following from $`\sqrt r |z(r)|\le4`$. The first three imply the last. Hence

$$
 \|\Delta_x z\|_{L^2(0,1-x)}
 \le\|Z\|_{L^2(0,r)}\le4\sqrt r M^2,\qquad
 \left|\int_0^{1-x}\Delta_x z\,\Delta_x\lambda\right|
 \le400\varepsilon M^2 .
 \tag{5}
$$

Here $`\Delta_x z(y)=z(y)-z(y+x)`$. For nonnegative $`Z`$ bound the squared difference by the difference of squares.

## 3. Bounding the adjoint solution from above

Write $`L_W=U_W`$. Then $`W(x,y)`$ is nonnegative on $`x+y\le1`$ and $`|W(x,y)|\le1.3 F(|x-y|)`$. By §3 of the [row-sum estimate](../../ratio_crest/upper/transfer.en.md) we have $`\int W(x,y)dy\ge I-20\varepsilon`$. For $`y<r`$ the absolute row sum is bounded by $`1.3\cdot2q_1 rM\le4\varepsilon`$, and after multiplying by $`Z(y)`$ the absolute integral is at most $`1.3\sqrt{2p}\cdot5\le13\varepsilon M^2`$. For $`y\ge r`$ use
$`z(x)-z(y)=z(x)-z(r)+Z(r)-Z(y)`$
In the last difference only $`y>1-x`$ contributes negatively, with $`|W|\le2`$ and $`0\le Z(r)-Z(y)\le2M^2`$. Thus (4) gives

$$
 \begin{aligned}
 L_W z(x)&\ge\frac{I-24\varepsilon}{A+p}(P(x)-M^2)-85\varepsilon M^2\\
 &\ge(1-50\varepsilon)\frac IA(P(x)-M^2)-85\varepsilon M^2 .
 \end{aligned} \tag{6}
$$

Here we used $`85=2\cdot34+13+4`$ and $`I\ge1/2`$.

Next set $`Q=\langle z,L_W z\rangle`$ and integrate the adjoint equation against the primal solution. Write $`\mathcal R`$ for reflection.

$$
 \langle P,\lambda\rangle=\langle T,z\rangle+
 \langle e,2z-\mathcal Rz\rangle-2Q-\frac IA\langle\mathcal RP,z\rangle .
$$

Bound each term as follows.

* The function $`T(x)=F(1-x)G(1-x,x)`$ is nondecreasing. Indeed set $`d=1-x`$. The derivative of $`G(d,1-d)`$ with respect to $`d`$ is bounded almost everywhere by $`\int_0^x F^2-(1+x)F(x)`$. Inside the integral the derivative of $`F(t+d)`$ is nonpositive. Away from zero in $`d`$, local absolute continuity permits integration. By $`\int_0^x F^2\le q_2 x F(x)^2`$ and $`xF(x)\le x^{0.77}\le(1+x)/2`$ this derivative is nonpositive. Thus $`\langle T,z\rangle\le0`$. Also $`\langle\mathcal RP,z\rangle=\langle\mathcal RP-1,z\rangle\ge-(A-1)^2`$.
* The expression $`\langle e,2z-\mathcal Rz\rangle`$ is the integral on $`0<u<v<1`$ of $`E(u,v)=(v-u)F(v-u)F(u)F(v)`$ times $`2(Z(u)-Z(v))+Z(1-v)-Z(1-u)`$. The identity $`\int_{u<v} E=I/3`$ follows by exchanging $`u`$ and $`v-u`$. For the upper bound take $`IZ(r)`$ plus the integrals of $`2Z(u)`$ on $`u<r`$ and $`Z(1-v)`$ on $`v>1-r`$. At fixed $`u`$ the row integral of $`E`$ is bounded by $`F(u)J`$. At fixed $`v>1-r`$ the column integral is at most $`2q_1`$. Hence the extra term satisfies $`(2\sqrt p+2q_1\sqrt r)\cdot5\le28\varepsilon M^2`$.
* Since $`W(1-v,1-u)=-W(u,v)`$, $`-Q`$ is the quadratic form at the reflected solution $`-\mathcal Rz`$. This solution too is nonincreasing, so §1 of the [row suffix coefficient](../../ratio_crest/caprow/README.en.md) gives $`-Q\le0.605\langle z,Lz\rangle`$. Indeed, for each right endpoint sampled row drop the second term of $`W`$ and apply the weight $`(\Delta_d(-\mathcal Rz))^2`$, nondecreasing in distance. As in §1 of the [earlier continuum passage](../../ratio_crest/sensitivity/lower.en.md), reflected grid solutions converge in $`L^2`$ to the reflected continuum solution, and the operators converge too. Furthermore $`L\ge1`$ gives

$$
 \langle z,Lz\rangle\le\int(P-A)^2
 =(A-1)(M^2-A)+\int(P-1)(P-M^2)
 \le (A-1)(M^2-1)+12.5\varepsilon M^2 .
$$

In the last step $`y\ge r`$ makes the last product nonpositive, and the remaining integral uses $`\int_0^rP^2\le q_4\varepsilon M^2`$.

Also use $`T(x)\le2\varepsilon,\ e(x)\le F(x)J,\ -e(1-x)\le(1+\varepsilon)B`$. The last two follow by monotonicity of $`yF(y)`$. In $`-e(1-x)`$ bound upward by $`(1-y)F(1-y)`$ and use $`\int(1-y)F(1-y)F(y)dy=B`$. Substitute into

$$
 m(x)\lambda(x)=T(x)+2e(x)-e(1-x)-2L_Wz(x)
              -(I/A)P(1-x)+\langle K_x,\lambda\rangle
$$

The absolute value of $`\langle K_x-P,\lambda\rangle`$ is at most $`7\cdot48\varepsilon M^2`$. From $`B-I/A+I(A-1)^2/A\le I(A-1)`$ and $`A\le m(x)\le A+2\varepsilon`$,

$$
 \boxed{\begin{aligned}
 \lambda(x)\le{}&
 -\frac{2I}{A^2}(1-52\varepsilon)(P(x)-M^2)\\
 &+\frac1A\left[2JF(x)+I(A-1)+
 (I+1.21(A-1))(M^2-1)+600\varepsilon M^2\right].
 \end{aligned}} \tag{7}
$$

For the negative leading coefficient combine $`1-50\varepsilon`$ in (6) with $`A/m(x)\ge1-2\varepsilon`$. The error coefficient
$`2+1+2\cdot85+2\cdot18+28+1.21\cdot12.5+7\cdot48<600`$
has the stated bound.

## 4. Three directions of direct variation

In the [density formula](../../ratio_crest/sensitivity/README.en.md) (2) call the sum of the first term $`F(x)F(1-x)`$ and the three directional integrals of $`J(d,t)`$ by the name $`D_{\rm dir}(x)`$. Write the integrand symbol as $`\mathcal J(d,t)`$ to distinguish it from the moment $`J`$. Set $`w=d+t`$ and $`Y=2Z-\mathcal R Z`$.

$$
 \begin{aligned}
 R_0(d,t)&=\int_0^{1-w}(\Delta_d z)^2-\int_t^{1-d}(\Delta_d z)^2,\\
 \mathcal J(d,t)&=F(d)F(t)F(w)\left[(2t+d)\{Z(1-d)-R_0(d,t)\}
                    +d\{Y(t)-Y(w)\}\right].
 \end{aligned}
$$

We use the following upper bounds.

$$
 \frac{D_{\rm dir}(x)}{F(x)}
 \le 1+J\left(4(M^2-1)+2\frac{P(x)-M^2}A\right)
              +400\varepsilon M^2 . \tag{8}
$$

**$`d=x`$ and $`w=x`$.** In both cases $`d\le r`$, so (4) and (5) give $`Z(1-d)+|R_0(d,t)|\le(25+16)\varepsilon M^2`$. After factoring out $`F(x)`$ the other two amplitudes have product with $`L^1`$ norm at most $`A`$ and $`L^2`$ norm at most $`3.54`$. Also
$`Y(t)-Y(w)\le2Z(t)+Z(1-w)`$.
For $`d=x`$ the right-hand side has $`L^2`$ norm at most $`15`$, bounding both terms together by $`2A(25+16)\varepsilon M^2+60r<153\varepsilon M^2`$. For $`w=x`$ the argument of $`Z(1-w)`$ is fixed and $`Z(1-x)\le25\varepsilon M^2`$. Thus $`2xA(25+16)\varepsilon M^2+ 40x +25xA\varepsilon M^2<\varepsilon M^2`$ suffices.

**$`t=x`$.** Factor out $`F(x)`$ and for $`R_0`$ use

$$
 -R_0(d,x)\le\int_{1-d-x}^{1-d} Z(y)^2dy,\qquad
 (2x+d)F(d)F(d+x)\le 2F(d)
$$

If $`d\le1/2`$ then for $`y\ge1/2-r`$ we have $`Z(y)\le10`$. If $`d\ge1/2`$ then $`F(d)\le1.2`$ and, after exchanging integration order, the $`d`$ integration interval has length at most $`x`$. Together these give $`(200q_1+2.4\cdot25)x<400r`$.

Both $`Z(1-d)`$ and $`Z(1-w)`$ are bounded above for arguments at least $`r`$ by $`Z(r)`$. The remaining part lies in $`d>1-2r`$. With weight $`2F(d)`$ add $`2\cdot2.4\cdot5\sqrt r\le24\varepsilon`$ for both terms together. For $`2Z(x)`$ use (4) and apply

$$
 \int_0^{1-x}(2x+d)F(d)F(d+x)\,dd\le J+2xA,\qquad
 \int_0^{1-x}d F(d)F(d+x)\,dd\le J
$$

Thus the upper bound excluding the $`J`$ term in (8) is $`(400\varepsilon+24+2\cdot18+2\cdot52+4A\varepsilon)\varepsilon M^2<166\varepsilon M^2`$. Adding $`F(1-x)\le1+\varepsilon`$ and the bounds for all directions yields (8).

## 5. Enclosing the remaining single variable

With $`Z(1-x)\ge0`$ the density formula gives

$$
 D_F(x)\le D_{\rm dir}(x)+
 2P(x)\left(\lambda(x)+I/A+400\varepsilon M^2\right)
$$

Substitute (7) and (8). Set $`t=1/M,\ v=1/I`$ and use $`\int_0^r F^j=r M^j/(1-jb)`$ to obtain

$$
 \begin{aligned}
 \frac{A^2 S_F(r)}{I r M^4}
 &\le-4(1-52\varepsilon)\left(\frac1{1-4b}-q_2\right)+U(t,A,v),\\
 U(t,A,v)
 &=6q_3 A t\\
 &\quad+2q_2 A\left[A t^2+(1+1.21v(A-1))(1-t^2)\right]\\
 &\quad+q_1 A^2 t\left[v t^2+2(2(1-t^2)-1/A)_+\right]\\
 &\quad+\varepsilon v\left[400q_1 A^2 t+2q_2 A(600+400A)\right].
 \end{aligned} \tag{9}
$$

Here $`(x)_+=\max(0,x)`$. For the cubic terms combine $`2JF^3/A`$ and $`4JF^3/A`$ and use $`J/I\le1`$. For the linear terms drop the part multiplying $`J`$ when negative, otherwise apply $`J/I\le1`$ again.

For $`y\ge r`$ we have $`F(y)\le\min(M,y^{-0.230})`$. Integrating the square of this upper bound over the full interval and adding $`p`$ gives

$$
 A\le1+\frac{23}{27}(1-t^{54/23})+2\varepsilon
 \le a(t)=1+0.852(1-t^{12/5})+2\varepsilon .
$$

Also by $`I\ge B\ge1/2+\int(F-1)\ge1/2+(A-1-p)/(M+1)`$,

$$
 v\le V(t,A)=
 \frac1{(1-2\varepsilon)(1/2+(A-1)t/(1+t))}.
$$

On $`0\le t\le1`$ the quantity $`A V(t,A)`$ is nondecreasing in $`A`$. In $`U`$ every term containing $`v`$ also carries a factor $`A`$, hence $`U(t,A,v)\le U(t,a(t),V(t,a(t)))`$.

The [rational check](check.py) sets $`t=u^5`$ and subdivides $`u\in[0,1]`$ into 4,096 equal pieces. On each closed interval bound $`a(t)`$ above by its left endpoint value and insert that value for $`A`$. In $`V`$ use the left endpoint for $`t`$. Use the left endpoint also for $`1-t^2`$ and the right endpoint for the nonnegative factors $`t,t^2`$. On every interval the right side of (9) lies below $`-1`$. The computation requires only the Python standard library and reads no saved quadrature values. The analytical proof uses the earlier row bounds and other estimates identified above.

~~~sh
python -B generalN/ratio_peak/stationary/check.py
~~~
