# Bounding two residuals by one square

**English** · [日本語](method.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Verification overview](README.en.md) · [Interval check](cells.en.md)

## 1. Normalization and linear terms

Take $`\beta=b_*, u=u_*, F_*(x)=(u/\min(x,u))^\beta`$. The identity $`H[F_*]=S_*(u)=0`$ follows from the [single-breakpoint theorem](../../ratio_tide/upper/README.en.md). In the [continuum notation](../../ratio_wave/variation/README.en.md) put $`P=F_*^2`$ and denote reflection by $`\mathcal R`$. Let $`z,\lambda`$ be the mean-zero primal and adjoint solutions for this reference profile. Set $`A=\int P,\ C=I/A,\ U=U_W`$.

For $`0<m\le0.1,\ |h|\le1`$ set $`\widetilde F=F_*\sqrt{1+mh}`$, including endpoint $`x=1`$. Then $`\widetilde P=P(1+mh)`$ and $`\widetilde L=L+mL_h`$ are exactly linear in the parameter. Here $`L_h`$ is the Laplacian with kernel $`P(d)h(d)`$. The subscript $`h`$ denotes differentiation in the **relative change of squared amplitude**, corresponding to direction $`h/2`$ in log amplitude. A triple product acquires half the sum of its $`h`$ values.

$$
\begin{aligned}
D&=L_hz-Ph+A_h,\quad A_h=\int Ph,\quad
d=D(1)=\int Ph(1+z(1)-\mathcal R z)-h(1),\\
c&=(I_h-CA_h)/A,\quad a=A_h/A,\\
R&=L_h\lambda-T_h-2e_h+\mathcal R e_h+2U_h z+
       C\mathcal R(Ph)+c\mathcal R P,\qquad X=1.84D-R .
\end{aligned}
$$

Apply the [endpoint correction identity](../../ratio_surf/upper/derivation.en.md) to $`\widetilde F`$. Write $`w=\widetilde L^{-1}(mD)`$ and denote the trial value including the endpoint by $`H_{\widetilde F}[z]`$. Set

$$
\begin{aligned}
\widetilde R&=\widetilde L\lambda-\widetilde T-2\widetilde e+\mathcal R\widetilde e+
          2\widetilde U z+\widetilde C\mathcal R\widetilde P,\\
 H[\widetilde F]&=H_{\widetilde F}[z]+m\widetilde C d-
    m\langle \lambda,D\rangle+\langle\widetilde R,w\rangle-\langle w,\widetilde U w\rangle .
\end{aligned}\tag{1}
$$

The linear part outside the triple products is $`mCd-m\langle\lambda,D\rangle`$. Including the linear part of $`H_{\widetilde F}[z]`$ gives $`mJ(h)`$. This uses half the log-amplitude derivative of $`H`$ at the reference, so $`h=2\mathbf1_{r<x\le s}-1`$ gives $`J(h)=S_*(s)-S_*(r)`$. Take care with the endpoints $`r=0,s=1`$. Use $`S_*(0)=0`$ and for $`s=1`$ include the endpoint, setting $`S_*(1)=3H[F_*]=0`$. Distinguish this from the left limit $`S_*(1-)`$.

## 2. Higher-order terms from triple products and endpoints

If $`|a_i|\le1`$ then

$$
 \prod_{i=1}^3 \sqrt{1+ma_i}=1+\tfrac12m\sum_i a_i+m^2\kappa,
 \qquad -.65\le\kappa\le .39 .
$$

For the upper bound use the arithmetic-geometric mean inequality and for $`|x|\le .1`$ verify $`(1+x)^{3/2}\le1+1.5x+.39x^2`$ by squaring. For the lower bound separate concavity reduces the test to vertices. Equal signs follow by convexity. For mixed signs put $`x=\pm m`$ and use $`(1+x)^2(1-x)-(1+x/2-.65x^2)^2=x^2(.05-.35x-.4225x^2)>0`$.

The function $`Z=z-z(1)`$ is nonnegative and nonincreasing. Among the terms in $`H_{F_*}[z]=0`$, cancel the shared integration range of the two primitives in $`W`$. Only the quadratic term on $`x<y,\ x+y<1`$ contributes negatively. Since $`W(x,y)\le F_*(d)G(d,1-d)`$ its absolute integral is bounded by

$$
 \int_{x<y,\,x+y<1} W(\Delta z)^2\le I\int Z^2
 <.832(1.71^2+.554^2).
$$

Positive contributions total the same amount, so the terms of second and higher order in $`H_{\widetilde F}[z]`$ are at least $`-2.80m^2`$.

Writing $`\widetilde I=I+m I_h +m^2jA`$ gives $`|j|\le.65C<.346`$. Thus

$$
 \widetilde C-C=m\frac{c+mj}{1+ma},
 \qquad \frac{(\widetilde C-C)d}{m}
 \ge -\frac{(c-.1d)^2}{.4}
 -\frac m{1-m}\left(.346|d|+\frac{d^2+100c^2}{20}\right).
$$

The last step applies $`cd\ge-(c-.1d)^2/.4`$ then $`|cd|\le(d^2+100c^2)/20`$.

## 3. Choosing the residual ratio

The [reference norm estimates](../../ratio_swell/short/near.en.md) and [mixed term](../../ratio_swell/global/hessian.en.md) give

$$
\begin{gathered}
 \|P\|_2<2.92,\quad\|z\|_2<1.71,\quad |z(1)|<.554,\quad
 \|L\|\le2.2,\quad C<.532,\\
 \|T\|_2\le1.45,\quad\|e_{\rm abs}\|_2\le1.05,\quad
 \int_{x<y}|W|\,|\Delta z|\,|\Delta v|
 \le.82\|z\|_2\sqrt{2.2}\|v\|_2 .
\end{gathered}
$$

Split the coefficient of $`m^2`$, denoted by $`\kappa`$, into $`\kappa_0=-.13`$ and the remainder $`|\kappa-\kappa_0|\le.52`$. In $`\widetilde R-mR`$ divided by $`m^2`$ the constant contribution from $`T,e,U`$ equals $`-\kappa_0(L\lambda+C\mathcal RP)`$. Reserve $`-\kappa_0 C\mathcal RP`$ for a later term. The norm of the remainder is at most

$$
 .52(1.45+3\cdot1.05+2\cdot .82\cdot1.71\sqrt{2.2})+.13\cdot 2.2\cdot 1.96 <5.12
$$

We bounded the difference in $`W`$ after canceling the common part. Combining the reserved part with terms of second and higher order in $`\widetilde C\widetilde P`$ gives before reflection

$$
 P\frac{(j-\kappa_0 C)(1+mh)+(c+m\kappa_0C)(h-a)}{1+ma}
$$

Using $`|j-\kappa_0 C|\le.52 C`$ and $`.52\cdot.532\cdot1.1+2\cdot .1\cdot .13\cdot.532 <.3186`$ gives

$$
 \|\widetilde R-mR\|_2 \le m^2 B(c),\qquad
 B(c)=5.12+\frac{2.92}{.9}(.3186+2|c|).
$$

The [reference interval check](cells.en.md) verifies $`\sup_d G(d,1-d)/F_*(d)<.715`$. Thus

$$
 |\widetilde W(x,y)|\le\widetilde P(d)\cdot.715\frac{1+m}{\sqrt{1-m}}
 \le .84\widetilde P(d).
$$

This exploits the common $`w`$ in the two errors in (1). Since $`\widetilde L w=mD,\ \widetilde L\ge1-m`$,

$$
\begin{aligned}
 \langle\widetilde R,w\rangle-\langle w,\widetilde Uw\rangle
 &\ge\langle w,\widetilde Lw\rangle-\langle1.84mD-\widetilde R,w\rangle\\
 &\ge -m^2\frac{(\|X\|_2+mB(c))^2}{4(1-m)}.
\end{aligned}
$$

## 4. Averaging over two cut locations

Combining gives

$$
 H[\widetilde F]\ge mJ(h)-m^2\mathcal E_m(X,c,d),
$$

$$
 \mathcal E_m=2.80+\frac{(c-.1d)^2}{.4}+
 \frac{m}{1-m}\left(.346|d|+\frac{d^2+100c^2}{20}\right)+
 \frac{(\|X\|_2+m B(c))^2}{4(1-m)} .
$$

The loss coefficient $`\mathcal E_m`$ is convex in $`X,c,d`$ and nondecreasing in $`m`$. When $`h`$ is a probability average of interval directions $`2\mathbf1_{r<x\le s}-1`$, all of $`X,c,d`$ depend linearly on $`h`$, so we may use the mean of the individual interval losses. For bounded directions the absolute integral bounds above and $`L^2`$ boundedness justify the interchanges.
