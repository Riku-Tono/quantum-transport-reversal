# A constant interval of length at least 0.002 at the right endpoint

**English** · [日本語](tail.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`0\le b\le0.230`$ and $`F\in\mathcal A_b`$, with $`F(1)=1`$. Write $`H=H[F]`$ and use the notation of the [primal and adjoint equations](../../ratio_wave/variation/README.en.md). For every profile we prove

$$
 \boxed{\begin{aligned}
 \frac{2I}A-B&\ge\frac{867}{3850},\\
 S_F(x)&>3H+\frac2{385}\qquad(499/500\le x<1)
 \end{aligned}} \tag{1}
$$

Thus every first-order stationary point with $`H\ge0`$ is constant from $`0.998`$ onward, extending a little farther left by continuity. Even $`H\ge-2/1155`$ suffices.

**Reducing the test range even for negative values.** Let $`c=499/500,\ \tau=\int_c^1\alpha(r)dr/r=\log F(c)`$. Multiply the exponents on $`(c,1)`$ simultaneously by $`(1-\theta)`$ to obtain $`F_\theta`$. The profile $`F^0=F_1`$ is constant on that part alone by construction. Exponent variation and (1) give

$$
 \frac{d}{d\theta}H[F_\theta]\le-\tau(3H[F_\theta]+2/385),\qquad
 \boxed{H[F^0]+\frac2{1155}\le e^{-3\tau}\left(H[F]+\frac2{1155}\right)} .
$$

Hence $`H[F]\le0`$ implies $`H[F^0]\le0`$ and if also $`\tau>0`$ then $`H[F^0]<0`$. This operation tests the sign even for large negative initial values. Together with the [initial correction](README.en.md) (2), at exponent $`b_{\ast}`$ it suffices to test for a better profile or another tie with the single-breakpoint candidate by fixing the exponent on $`(0,2^{-22})`$ to $`b_{\ast}`$ and on $`(0.998,1)`$ to $`0`$. Another tying profile cannot become the candidate itself, since any change on either interval gives a strictly negative final value.

## 1. Comparing the triple product and exit term

Set $`C=\int_0^1 F`$. Obtain $`B\ge C-1/2`$ by integrating $`(F(v)-1)(F(1-v)-1)\ge0`$. Furthermore,

$$
 I\ge B+(C-1)/2 . \tag{2}
$$

Indeed, by §2 of the [triangle interchange](../../ratio_wave/global.en.md),

$$
 I=\frac32\int_0^1 w^2\int_0^1 F(w)F(wv)F(w(1-v))\,dv\,dw.
$$

When the three factors are reduced in turn to $`1,F(v),F(1-v)`$, the decrease in their product is at least the sum of the individual decreases. Thus $`I-B`$ is at least

$$
 \frac32\int_0^1 w^2\left(F(w)-1+\frac2w\int_0^w F(y)dy-2C\right)dw
 =\frac{C-1}2
$$

Set $`s=0.46,\ a=1-s=0.54,\ q=1-s/2=0.77`$. For $`P=F^2`$, both $`u=P/A`$ and $`v=a x^{-s}`$ are nonincreasing densities with integral $`1`$, and $`u/v`$ is nondecreasing. Hence the integral of $`(u-v)/(\sqrt u+\sqrt v)`$ is nonnegative. Indeed subtracting from the reciprocal denominator its value at the negative-to-positive crossing leaves the integral unchanged and makes the integrand nonnegative pointwise. Thus $`C\ge\sqrt{a A}/q`$, giving

$$
 2I/A-B\ge (2/A-1)(C-1/2)+(C-1)/A
 \ge \frac{\sqrt a}{q}\left(\frac3{\sqrt A}-\sqrt A\right)+\frac12-\frac2A .
$$

The derivative of the right side multiplied by $`A^2`$ is nonincreasing. Thus the minimum over $`1\le A\le1/a`$ occurs at an endpoint. The smaller endpoint value occurs at $`A=1/a`$ and equals $`867/3850`$.

## 2. Primal and adjoint solutions near the right endpoint

Take $`0<h=1-x\le1/500`$. Apply §2 of the [earlier interval-average estimates](../../ratio_crest/sensitivity/lower.en.md) and §§3–4 of [the reflected product estimates](../slope/README.en.md) with $`s=0.46`$. The bounds on $`z`$, $`P`$, $`T,e`$ and $`Q(z,w)`$ use only an upper bound on $`b`$. In $`Q(z,w)`$, $`w`$ may be any mean-zero function. Then

$$
 \begin{aligned}
 \|z\|_L\le2.332,\qquad \|P\|_2/A\le a/\sqrt{1-2s}<1.91,\qquad
 \|T-(I/A)RP+2e-Re\|_2&<2.025+3\cdot0.738,\\
 |Q(z,w)|&<1.900\|w\|_L \quad (w\ne0).
 \end{aligned}
$$

Testing the adjoint equation against $`\lambda`$ gives $`\|\lambda\|_2\le\|\lambda\|_L\le8.04`$. The function $`Z=z-z(1)`$ is nonnegative and nonincreasing. By $`1-A\le z(1)\le0`$ we obtain $`\|Z\|_2^2=\|z\|_2^2+z(1)^2<2.5^2`$ and in particular $`Z(y)\le2.5/\sqrt y`$. We also use the bounds below.

$$
 P(x)\le1.01,\qquad F(1-2h)\le1.01,\qquad
 \int_0^h F\le h^q/q<\min(0.011,0.243\sqrt h),\qquad
 \int_0^h P<0.065,\qquad \sqrt h<0.045.
$$

Put $`K_x(y)=P(|x-y|),\ m=\int K_x`$, giving $`A\le m\le A+0.065\le1.92`$. To combine the two terms involving $`\lambda`$ in the sensitivity density, on $`0<y<h`$ define $`g(y)=z(y)-z(y+x)`$ and extend it by zero elsewhere. Then $`\|g\|_2\le\|z\|_2+(A-1)\sqrt h<2.38`$.

$$
 \begin{aligned}
 \lambda(x)-\int_0^{h}\Delta_x z\,\Delta_x\lambda
 &=\frac{T(x)+2e(x)-e(h)-2L_Wz(x)-(I/A)P(h)}m+\langle k,\lambda\rangle,\\
 k(y)&=K_x(y)/m-1-g(y)+g(y-x).
 \end{aligned}
$$

Here we used $`\int\lambda=0`$. Since $`g\ge0`$ and on the support of $`g(\cdot-x)`$ we have $`\|K_x/m\|_2\le1.91`$,

$$
 \|k\|_2^2\le 2a^2/(1-2s)-1+2\cdot2.38^2+2\cdot1.91\cdot2.38<5.18^2.
$$

The kernel $`W(x,y)`$ is positive for $`x+y<1`$ and negative for $`x+y>1`$. Thus the only negative contributions to $`L_W z(x)`$ arise on $`y<h`$ and $`y>x`$. From $`|W|\le1.3F(|x-y|)`$ and $`Z(x)<2.51`$,

$$
 -L_Wz(x)\le1.3(1.01\sqrt h\,\|Z\|_2+0.011\cdot2.51)<0.19.
$$

We have $`T(x)\le1.3 F(h)`$ and $`e(x)\le-0.49,\ e(h)\ge0.49 F(h)`$. In the last two estimates the favorable side of $`e/F`$ has magnitude at least $`x^2/2`$, and the opposite side is bounded by §3 of [the positive and negative integrals](../slope/README.en.md) by $`h`$.

Hence using $`I/A\ge0.27`$, the leading density term and part of the adjoint right side satisfy

$$
 \begin{aligned}
 &F(x)F(h)+\frac{2P(x)}m(T(x)+2e(x)-e(h)-(I/A)P(h))\\
 &\quad\le\frac{P(x)}m\left((m+1.62)F(h)-0.54 F(h)^2-1.96\right)
 \le\frac{1.01}m\left(\frac{(m+1.62)^2}{2.16}-1.96\right)<2.1 .
 \end{aligned}
$$

The final upper bound increases in $`1\le m\le1.92`$.

## 3. Cancellation between the three directional integrals and the negative endpoint term

Use $`\mathcal J(d,t),\ w=d+t,\ Y=2Z-RZ`$ as in §4 of the [direct variation formula](README.en.md). We have $`|R_0|\le\|Z\|_2^2<6.25`$ and $`Y(t)-Y(w)\le2Z(t)+Z(1-w)`$. Below the bounds include the outer factor $`F(x)`$.

* For $`d=x`$, $`t<h`$ and the factor $`Z(1-d)\le2.5/\sqrt h`$ occurs. By $`2t+d\le1.01`$ and $`F(w)\le1.01`$ the integral is bounded above by
$`1.01^3(0.243\cdot2.5+6.25\cdot0.011+0.255\cdot7.5)<2.7`$. The last step uses $`\|F\|_{L^2(0,h)}<0.255`$.
* For $`t=x`$ we have $`d<h`$ and $`Z(1-d), Z(t)\le2.51`$. Similarly $`1.01^2[2(2.51+6.25)0.011+h(2\cdot2.51\cdot0.011+0.255\cdot2.5)]<0.2`$.
* For $`w=x`$ separate the term multiplying the fixed $`Z(1-w)=Z(h)`$. Its coefficient is

$$
 F(x)\int_0^x d F(d)F(x-d)\,dd
 =\frac{x^2}2F(x)\int_0^1 F(xv)F(x(1-v))dv\le x^{2-3b} B\le B .
$$

Hence adding it to the term in the [density formula](../../ratio_crest/sensitivity/README.en.md) given by $`-2P(x)(I/A)Z(h)`$ produces a nonpositive sum.

Bound the remainder in the last direction. For $`t=x-d`$ we have $`Z(1-d)\le Z(t)`$, $`(2t+d)+2d\le3`$ and

$$
 \int_0^x P(d)P(x-d)\,dd\le
 2(x/2)^{-s}\int_0^{x/2} d^{-s}\,dd\le 2/a<1.93^2 .
$$

For the term $`-R_0(d,t)\le\int_t^{t+h} Z(y)^2dy`$, interchanging the integrals gives for each $`y`$ an interval of $`t`$ of length at most $`h`$. Thus the remainder in this direction satisfies

$$
 1.01\cdot1.93\left(3\cdot2.5+2\sqrt h\cdot6.25\right)<16 .
$$

Adding these estimates and using the [preceding row bound](../../ratio_crest/caprow/README.en.md) $`I/A\le0.605`$ gives

$$
 D_F(x)\le2\cdot1.01(5.18\cdot8.04+2\cdot0.19+0.605)+2.1+2.7+0.2+16<110 .
$$

By the [endpoint identity](../../ratio_wave/global.en.md) $`S_F(1-)=3H+2I/A-B`$ and (2),

$$
 S_F(x)>3H+867/3850-110/500=3H+2/385 .
$$

This proves (1). The [constant check](tail.py) uses only rational arithmetic from the Python standard library to recompute the [results](tail.txt).

~~~sh
python -B generalN/ratio_peak/stationary/tail.py
~~~
