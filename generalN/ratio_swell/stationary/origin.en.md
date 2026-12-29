# Bounding the maximum amplitude by sensitivity at the origin

**English** · [日本語](origin.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

From the [definition of the variation](../../ratio_wave/variation/README.en.md) use $`P=F^2,\ A=\int P,\ Lz=P-A,\ \int z=0`$, reflection $`R`$, adjoint solution $`\lambda`$ and $`I=\int T,\ B=\int F RF/2`$. Assume $`0<u\le1`$ with $`F=1`$ on $`[u,1]`$ and $`1<M=F(0+)\le11.5`$. To estimate at the upper exponent independently of $`b`$ set

$$
 \beta=0.23,\quad s=2\beta,\quad p=1-\beta,\quad r=1-s,\quad
 k=A-1,\quad C=\int(F-1),\quad J=\int xP(x)dx
$$

Use $`Q(z,h)=\int_{x<y}W(x,y)(z(x)-z(y))(h(x)-h(y))dxdy`$, $`\mathcal E=\langle z,Lz\rangle`$ and $`Z=z-z(1)`$.

## 1. Comparing amplitude distributions

For an amplitude cap $`m\ge M`$ set $`K_i(m)=i\beta(1-m^{i-1/\beta})/(1-i\beta)`$ for $`i=1,2`$. For the amplitude level variable $`l`$ and its distribution $`\sigma`$ we have

$$
 1<l<m^2,\qquad
 \sigma(l)=|\{x:P(x)>l\}|,\qquad
 0\le\sigma(l)\le u l^{-1/s},\qquad
 k=\int_1^{m^2}\sigma(l)dl\le u K_2(m).
$$

Since $`x^sP(x)`$ is nondecreasing, $`\sigma(l)l^{1/s}`$ is nonincreasing. Indeed for $`1<l<M^2`$ we have $`P(\sigma(l))=l`$, and for $`l\ge M^2`$ we have $`\sigma(l)=0`$. Thus the mean of a nonincreasing function under $`\sigma(l)dl/k`$ is at least its mean under $`l^{-1/s}dl/K_2(m)`$. This is the inequality for the mean of a product of functions monotone in the same direction. In particular,

$$
 C=\int_1^{m^2}\frac{\sigma(l)}{2\sqrt l}dl\ge k\frac{K_1(m)}{K_2(m)},\qquad
 q(l):=\int_l^{m^2}\sigma(t)dt\le
 \frac{k}{K_2(m)}\frac{s}{r}(l^{-r/s}-m^{-2r/s}).
 \tag{1}
$$

We also use this comparison at the [terminal end](terminal.en.md).

## 2. Identity for the density at the origin

Since $`F`$ is bounded it extends continuously to the origin. The row equations also give continuity of the primal and adjoint solutions. Bounded convergence applies to every term of [density formula (2)](../../ratio_crest/sensitivity/README.en.md). Setting $`z_0=z(0)`$ gives

$$
 Az_0=M^2-A+\mathcal E,\qquad
 A\lambda(0)=2MJ-I(1+2z_0)+2\langle T,Rz\rangle+H-Q(z,z).
$$

Indeed, $`W(0,y)=T(1-y),\ T(0)=0,\ e(0)=MJ,\ e(1)=-B`$. Moreover, substituting $`A z(1)=1-A+\langle RP,z\rangle`$ into $`\langle P,\lambda\rangle=\langle z,L\lambda\rangle`$ yields $`\langle P,\lambda\rangle=H-B-Q(z,z)-I(1-1/A)`$.

Of the three directions on the density triangle only $`t=0`$ contributes. We have $`R_0(d,0)=0`$ and the remaining weight is $`2MdP(d)(Z(1-d)+z_0-z(d))`$. Thus with $`V(x)=xP(x)`$,

$$
 \frac{D(0)}M=1+2J(z_0-z(1))+2\langle RV-V,z\rangle
 +\frac{2M}A\big[2MJ-2I z_0+2\langle T,Rz\rangle+H-Q(z,z)\big]. \tag{2}
$$

## 3. Upper bounds

The solution $`z`$ is nonincreasing with $`0\le -z(1)\le k`$ and $`Z\ge0`$. By the [known row and triple-product estimates](../../ratio_peak/stationary/tail.en.md) or direct integration,

$$
 C\le0.3u,\quad I\ge\tfrac12+1.5C,\quad B\le A/2,\quad
 J\le\tfrac12+\frac{\beta}{2-s}u^2<\tfrac12+0.15u^2,\qquad
 \langle RV-V,z\rangle=\langle RV-V,Z\rangle\le k .
$$

The last inequality follows from $`0\le V\le1`$. We also use $`G(d,1-d)\le 2J`$. Indeed by $`F(t)F(t+d)\le(P(t)+P(t+d))/2`$ we have

$$
 G(d,1-d)\le2J-\int_{1-d}^1(t+d/2)P(t)dt+\int_0^d(d/2-t)P(t)dt
 \le 2J-d+d^{1+r}/(2r).
$$

The function $`T`$ is nondecreasing by §3 of the [row estimate near the origin](../../ratio_peak/stationary/README.en.md), so $`\langle T,Z\rangle\le-Iz(1)`$. On the other hand $`T(1-x)\le2JF(x)`$ and $`e(x)\le JF(x)`$. To see $`-e(x)\le B`$, substitute $`t=xy`$ in the negative contribution and apply bounds such as $`F(xy)\le x^{-\beta}F(y)`$ to obtain $`x^{2-3\beta}B\le B`$. Thus

$$
 \begin{aligned}
 &2\langle T,Rz\rangle+\langle T,Z\rangle+\langle 2e-Re,z\rangle\\
 &\qquad\le6J\langle F,z\rangle+(6J(1+C)+B-I)(-z(1)).
 \end{aligned}
$$

Where $`Q`$ contributes negatively we have $`x+y>1`$ and $`x<y`$, with

$$
 -W(x,y)\le F(y-x)G(y-x,x)\le (y-x)^{-\beta}(xy)^p/p .
$$

The last bound uses the pure-power primitive. The row sum in $`y`$ is at most $`x^p\min(x,1-x)^p/p^2\le 1.18x`$. Thus

$$
 -Q(z,z)\le1.18\int xZ(x)^2dx\le0.59k^2
$$

by $`xZ(x)\le\int_0^x Z`$.

## 4. Real expressions checked

Apply (1) with $`m=M`$. Define

$$
 C_- = k K_1(M)/K_2(M),\quad I_-=\tfrac12+1.5C_-,\quad
 J_+=\tfrac12+0.15u^2,\quad B_+=A/2,\quad
 z_-=(M^2-A)/A,\quad a=2I_-/A-J_+/M .
$$

When $`a>0`$ we have $`L\ge1`$, so

$$
 6J\langle F,z\rangle-a\mathcal E
 \le \frac{9J_+^2}a (k-2C_--C_-^2)_+=:Y .
$$

This follows from $`\|z\|_2^2\le\mathcal E`$ and $`\operatorname{Var}(F)=k-2C-C^2`$. If $`M\ge M_c(u)`$ then $`z_->0`$. Substitute $`z_0=z_-+\mathcal E/A`$ and $`H=B+\langle T,Z\rangle+\langle 2e-Re,z\rangle-Q(z,z)`$ in (2) to get

$$
 \begin{aligned}
 D(0)/M
 &\le 1+2J_+(z_-+k)+2k\\
 &\quad+\frac{2M}A\left\{2MJ_+-2I_-z_-+B_+
 +[6J_+(1+0.3u)+B_+-I_-]k+Y+1.18k^2\right\}.
 \end{aligned}
$$

The [origin function of the check](check.cpp) verifies on $`u\in[0,1],\ M\in[M_c(u),11.5],\ k=uK_2(M)f,\ 0\le f\le1`$ that $`a>0`$ and that this right side is negative. Hence $`D(0)\ge0`$ implies $`M<M_c(u)`$.
