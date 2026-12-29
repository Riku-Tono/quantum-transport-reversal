# Rate of change as the exponent increases past 0.228

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Write $`F_b=\exp(b\ell)`$. Fix $`\ell`$ satisfying $`\ell(1)=0`$ and $`0\le\ell(x)-\ell(y)\le\log(y/x)`$ for $`0<x<y\le1`$. We use the lemma on [exponent differentiation](../../ratio_crest/sensitivity/lower.en.md) from the preceding chapter and sharpen estimates for the kernel, endpoint and reflection terms.

$$
 \boxed{\frac{d}{db}H[F_b]>-241.127
       \qquad(0.228\le b\le0.2281).}
$$

Consequently, if $`m_\infty(0.228)\ge h>0`$ then

$$
 m_\infty(b)\ge h-241.127(b-0.228),\qquad
 b_{\rm sup}=b_\infty>0.228+\min\{0.0001,h/242\}.
$$

The last conclusion follows from positivity of the minimum at the exponent on the right, [existence of the zero and continuity](../../ratio_wave/global.en.md) and [equality with the finite threshold](../../ratio_crest/upper/cutoff.en.md).

The [current positivity proof](../positive/README.en.md) allows $`h=1/1000`$. The checks below give the strict uniform bound $`L<241.127`$, hence

$$
 \boxed{b_{\rm sup}>0.228+\frac1{241127}
 =\frac{13744489}{60281750}>0.228004147192143559.}
$$

Even at this rational exponent the continuum minimum has positive lower bound $`1/1000-L/241127>0`$. The same bound holds at finite sizes by the theorem cited above. For amplitude ratio at most $`180`$ we have $`H_n>1/1000`$, and above it $`H_n>H[F]`$.

## 1. Derivatives and interval averages

Use the definitions of [the preceding §§1–2](../../ratio_crest/sensitivity/lower.en.md).

$$
 b_0=0.228,\quad b_1=0.2281,\quad s_0=2b_0,\quad s=2b_1,\quad
 a=1-s,\quad r=1-2s,\quad q=1-b_1,\quad t=s/a,\quad c=3.69.
$$

Let $`P=F_b^2,\ A=\int P,\ U=(2\ell-c)P`$ and denote the Laplacians with distance kernels $`P,U`$ by $`L,\mathcal K`$. Write $`d=|x-y|`$ and let $`R`$ denote reflection. On the mean-zero space take

$$
 Lz=P-A,\qquad Lu=U-\int U,\qquad Lw=\mathcal K z
$$

Then $`\dot z=u-w`$. Since $`b_1 c<1,\ t(a-s)<s`$ the proofs of differentiability, monotonicity and interval-average estimates from §§1–2 apply unchanged. Set $`D=2/(s_0(1-s_0))-c`$ to obtain

$$
 \begin{aligned}
 \|z\|_2^2\le\|z\|_L^2&\le Z^2=t^2 a(1/r+t/(r+a)),\qquad
 \|P-A\|_2/A\le k=s/\sqrt r,\\
 \langle z,Lu\rangle&\le M=t^2a\left[
  2/r^2+D/r+t(2/(r+a)^2+D/(r+a))\right].
 \end{aligned}
$$

Let $`Q(f,g)=\langle f,L_Wg\rangle`$ and let $`\dot Q`$ differentiate only the kernel. Postponing only the final triangle inequality of the earlier §1, combine $`T`$ and $`w(1)`$ to obtain

$$
 \begin{aligned}
 -\dot H \le{}&1.21 M+|\dot Q(z,z)|+2|Q(z,w)|\\
 &+\langle T-(I/A)RP+2e-Re,w\rangle-(I/A)(\mathcal K z)(1).
 \end{aligned}\tag{1}
$$

Indeed $`Aw(1)=(\mathcal K z)(1)+\langle RP,w\rangle`$. The factor $`1.21=2\cdot0.605`$ comes from applying to $`Q(z,u)`$ the [row suffix bound](../../ratio_crest/caprow/README.en.md).

## 2. Retaining the constant kernel before bounding

Let $`X=-\log d`$. Since $`U(d)`$ increases with $`\ell(d)`$, adding the constant $`c`$ gives

$$
 0\le U(d)+c\le \rho(d)
 =c+(2X-c)d^{-s_0}+2(s-s_0)X^2d^{-s}.
$$

Indeed, after increasing $`\ell`$ to $`X`$, use $`d^{-s_0}`$ when $`2X-c\le0`$ and $`d^{-s}`$ when positive. The difference between the powers is at most $`(s-s_0)X d^{-s}`$.

The function $`\rho`$ is nonnegative, nonincreasing and convex with $`\rho(1)=0`$. As a function of $`X`$ it is nondecreasing and convex by $`2-s_0c>0`$. Extend it by zero for $`d>1`$. The triangular kernel decomposition of [the earlier §3](../../ratio_crest/sensitivity/lower.en.md) makes the integral operator with kernel $`\rho(|x-y|)`$ positive semidefinite. Half the row sum is bounded by

$$
 R_0=\int_0^1\rho(d)\,dd
 =\frac{2}{(1-s_0)^2}-\frac{c}{1-s_0}+c+
 \frac{4(s-s_0)}{a^3}<c .
$$

Consequently, on the mean-zero space,

$$
 0\le\mathcal K+c\,\mathrm{Id}\le L_\rho\le2R_0\,\mathrm{Id},
 \qquad \|w\|_2\le\|w\|_L\le W_0=c Z .
$$

Here we subtract the contribution from the constant kernel $`c`$, namely $`c\,\mathrm{Id}`$, dispensing with the earlier condition $`2\int d^{-s}(2X-c)_+<c`$.

Monotonicity of $`Lz(1)=1-A`$ and $`z`$ gives $`z(1)\ge1-A`$. Also $`z-z(1)`$ integrates to $`-z(1)`$, so

$$
 z(1-d)-z(1)\le\frac{A-1}{1-d}\le \frac t{1-d}.
$$

The negative contribution to $`(\mathcal K z)(1)`$ comes only from $`U(d)>0`$ and is confined to $`d<d_0=\exp(-c/2)`$. To obtain $`I/A\le0.605`$, take the smallest starting point in the first row of the [row suffix bound](../../ratio_crest/caprow/README.en.md) and pass to the continuum limit. The first-row denominator tends to $`A`$ and numerator to $`\int F(d)G(d,1-d)\,dd=I`$. The triangular right endpoint sums are dominated by $`2d^{-b_1}t'^{-b_1}`$, where $`t'`$ is the integration variable of $`G`$. Hence

$$
 -(I/A)(\mathcal K z)(1)\le W_1=\frac{0.605\,Jt}{1-d_0},\qquad
 J=\int_0^1 d^{-s}(2X-c)_+\,dd=\frac2{a^2}e^{-ac/2}.
$$

## 3. Linear form and reflection

Let $`V=1/q-q/(1+q)`$ and use $`I\le I_0=V/q,\ \|T\|_2\le T_0=\sqrt{1/a-1/(a+1)}/q`$ from the earlier §4. Both $`T`$ and $`RP`$ are nondecreasing. For the former see §3 of the [short-distance proof](../stationary/README.en.md). Thus $`\langle T, RP\rangle\ge IA`$ and

$$
 \|T-(I/A)RP\|_2^2\le T_0^2+(k^2-1)I_0^2
$$

Here $`k>1`$.

For $`e(x)/F(x)`$ the positive contribution is bounded by $`\int_0^{1-x}d^q(x+d)^{-b_1}dd\le(1-x)^{1+a}/(1+a)`$ and the magnitude of the negative contribution by $`\int_0^x (x-y)^q y^{-b_1}dy\le Vx^{1+a}`$. Its square is bounded by the sum of the squared bounds, so using $`2(1+a)>3`$ gives

$$
 \begin{aligned}
 \|e\|_2^2 &\le E_0^2=
 \frac{6}{a(1+a)^3(2+a)(3+a)}
 +\frac{V^2}{3+2a-s},\\
 \|T-(I/A)RP+2e-Re\|_2 &\le F_0=
 \sqrt{T_0^2+(k^2-1)I_0^2}+3E_0 .
 \end{aligned}
$$

## 4. Mixed term of the quadratic form

When $`x<y`$, $`W/F(d)`$ equals $`G(d,1-y)-G(d,x)`$. Cancel the common part of the integrals, bound by the pure power and use its antiderivative and subadditivity for exponent $`q`$ to get

$$
 \frac{|W(x,y)|}{F(d)}
 \le\frac{|((1-x)(1-y))^q-(xy)^q|}q
 \le\frac{|1-x-y|^q}q .
$$

For $`K(x,y)=|1-x-y|^{2q}`$ each row integral is at most $`1/(1+2q)`$. For nonincreasing mean-zero $`z`$ we have $`Z_c(x)=\int_0^x z\ge0`$, vanishing at both ends, so

$$
 \int K(x,y)z(x)z(y)dx\,dy
 =2q(2q-1)\int |1-x-y|^{2q-2}Z_c(x)Z_c(y)dx\,dy\ge0.
$$

The two integrations by parts follow from integrability of the mixed derivative by $`2q>1`$. Thus

$$
 |Q(z,w)|\le
 \frac1q\left(\int_{x<y}K(x,y)(\Delta z)^2dx\,dy\right)^{1/2}\|w\|_L
 \le Q_z W_0,\qquad Q_z=\frac Z{q\sqrt{1+2q}} .
$$

Finally the nonincreasing weight bound from [the earlier §4](../../ratio_crest/sensitivity/lower.en.md) gives

$$
 |\dot Q(z,z)|\le Q_d=
 \frac{2Z^2}q\int_0^1 d^{q-1}(1-qd)
 \left[(1-d)(-\log d+1/q)+d\right]\,dd .
$$

The upper bound in (1) is

$$
 1.21 M+Q_d+(F_0+2Q_z)W_0+W_1<241.127 .
$$

The [check](check.py) uses rational arithmetic to round square roots upward and bounds negative exponentials above by reciprocals of degree-29 partial sums for positive exponents. Decimals in the [record](results.txt) are for display only.

~~~sh
python -B generalN/ratio_peak/slope/check.py
~~~
