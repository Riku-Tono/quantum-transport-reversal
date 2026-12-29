# Proving the error bound for the adjoint correction

**English** · [日本語](derivation.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Results and reproduction](README.en.md) · [Main quadrature](quad.py) · [Adjoint residual](adjoint.py) · [Ball-arithmetic tests](verify.py) · [Secant refinement](refine.py)

## 1. Endpoint correction and the first-order residual term

We use §2 of the [continuum functional and adjoint formula in the previous volume](../../ratio_wave/variation/README.en.md). In this chapter take

$$
 u=0.66619729175,\quad b_0=0.22963485289499074,\quad
 b_1=b_0+5\cdot10^{-11},\quad b_0\le b\le b_1.
$$

Set $`F(x)=\min(x,u)^{-b},\ s=2b,\ a=1-s,\ q=1-b,\ C=u^{-b},\ P=F^2,\ A=\int P,\ M_4=\int P^2`$. The integration domain is $`[0,1]`$. Define $`Rz(x)=z(1-x)`$, $`d=|x-y|`$, and $`Lz=\int P(d)(z(x)-z(y))\,dy`$. Let $`z`$ be the mean-zero solution of $`Lz=P-A`$, defining the endpoint value $`z(1)`$ by the equation at $`x=1`$. As in the previous volume, put

$$
\begin{aligned}
 G(d,p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\quad
 T(x)=F(1-x)G(1-x,x),\quad I=\int T,\\
 e(x)&=F(x)\int(y-x)F(d)F(y)\,dy,\\
 W(x,y)&=F(d)\{G(d,1-\max(x,y))-G(d,\min(x,y))\},\\
 Uv(x)&=\int W(x,y)(v(x)-v(y))\,dy,\\
 H[v]&=\frac C2\int F(x)F(1-x)\,dx+\int T(v-v(1))
       +\langle e,2v-Rv\rangle-\langle v,Uv\rangle .
\end{aligned}
$$

We seek the sign of $`H=H[z]`$. Inner products below are real $`L^2`$ inner products.

For a trial solution $`v`$ define the residual $`D=Lv-P+A`$. As in the [endpoint correction of the previous volume](../../ratio_wave/upper/README.en.md), keep the interior fixed and replace $`v(1)`$ by $`v(1)-D(1)/A`$. Denote the corrected solution by $`v_{\ast}`$, subtracting a further constant to set its mean to zero. These operations leave the interior residual unchanged, set the endpoint residual to zero, and give

$$
 H[v_{\ast}]=H[v]+\frac{I D(1)}{A}.
$$

Let $`w=v_{\ast}-z`$. Then $`Lw=D,\ w(1)=\langle RP,w\rangle/A`$. Since $`L\ge C^2`$ on the mean-zero subspace, $`\|w\|_2\le\|D\|_2/C^2`$.

For any trial adjoint function $`\lambda`$ put

$$
 \mathcal R=L\lambda-\{T+2e-Re-2Uv-(I/A)RP\}
$$

Expanding $`H[v_{\ast}-w]`$ and using self-adjointness of $`L`$ gives

$$
 H=H[v]+\frac{I D(1)}A-\langle\lambda,D\rangle
   +\langle \mathcal R,w\rangle-\langle w,Uw\rangle .
$$

This identity does not require $`\int\lambda=0`$. As in the previous volume, $`|W|\le(C/q)P(d)`$, and we also have $`\langle w,Lw\rangle\le\|D\|_2^2/C^2`$. Hence for $`\epsilon\ge\|D\|_2,\ \eta\ge\|\mathcal R\|_2`$,

$$
 \boxed{\left|H-\left(H[v]+\frac{I D(1)}A-\langle\lambda,D\rangle\right)\right|
 \le\frac{\epsilon}{C^2}\left(\eta+\frac Cq\epsilon\right)} .
 \tag{1}
$$

This lets us compute the first-order residual contribution including its sign. The remaining error is bounded by the product of the two residual norms and the square of the main residual norm with the indicated factors.

## 2. Trial functions and main quadrature

The three intervals have widths $`1-u,2u-1,1-u`$, each with local coordinate $`t\in[0,1]`$. Use the form in §2 of the [trial solution in the previous volume](../../ratio_wave/upper/README.en.md) and divide the [integer coefficients](trial.json) by $`10^{18}`$. Each row has absolute sum below 10. In $`v`$ adjust the powers and singular term to $`b`$ while keeping the integers fixed. The inner triangular partition, integration using the right half and reflection, and three formulas for the antiderivative $`G`$ are also unchanged from the previous volume.

Only for $`\lambda`$, fix all exponents in the following expression at $`b=b_0`$. With $`I_0=1.09895134,\ J_0=C^2((1-u^2)/2+u^2/(2-s))`$ put

$$
 \lambda(x)=p_i(t)+
  \sum_{\nu\in\Lambda}\left[t^\nu p_{i,\nu}(t)+(1-t)^\nu r_{i,\nu}(1-t)\right]
 +\begin{cases}
  2J_0x^{-b}/A-2I_0 x^{-s}/A^2,&i=0,\\
  0,&i=1,\\
  J_0(1-x)^{-b}/A-I_0(1-x)^{-s}/A^2,&i=2,
 \end{cases}
$$

$$
 \Lambda=(a,2a-1,3a-1,4a-1,1-b,1-3b,2-5b).
$$

Divide each row of [adjoint coefficients](adj.json) by $`10^{16}`$. In ascending powers, the first 13 entries are the coefficients of $`p_i`$, the next seven groups of six are those of $`p_{i,\nu}`$, and the final seven groups of six are those of $`r_{i,\nu}`$. Each row has absolute sum below 23. The rational number $`I_0`$ specifies the trial function. We explicitly bound its difference from the true $`I`$ below.

### 2.1. Error of the main quadrature

For the logistic transformation $`t=\sigma(z)=e^z/(1+e^z)`$ let $`M`$ bound the absolute integral on the boundary of the strip $`|\Im z|\le2.4`$. On the real axis assume that the absolute value before transformation is bounded by $`B\min(t,1-t)^{-\gamma}`$. For the same infinite trapezoidal rule as in [§2 of the previous volume](../../ratio_wave/upper/README.en.md), the error with spacing $`h`$ and indices $`-n,\ldots,n`$ is bounded by

$$
 \frac{2M}{\exp(4.8\pi/h)-1}
 +\frac{4B e^{-(1-\gamma)nh}}{1-\gamma}.
$$

Use the leading-term correction $`vU v-I x^{-2s}/A^2`$ and exact moment from the previous volume. For the quadrature at $`b_0`$ use $`(h,n)=(0.172,700)`$ inside and $`(0.140,1390)`$ outside. At $`b_1`$ use $`(0.200,540)`$ inside and $`(0.159,1050)`$ outside.

| Quantity | $`M`$ | $`B`$ | $`\gamma`$ | Error bound at $`b_0`$ | Error bound at $`b_1`$ |
|---|---:|---:|---:|---:|---:|
| Inner | $`3\cdot10^{12}`$ | 4000 | $`s`$ | $`1.8\cdot10^{-24}`$ | $`1.3\cdot10^{-20}`$ |
| Outer $`D^2`$ | $`2\cdot10^{21}`$ | $`5\cdot10^{19}`$ | 0 | $`6.7\cdot10^{-26}`$ | $`2.6\cdot10^{-20}`$ |
| Outer $`H[v]`$ | $`2\cdot10^{21}`$ | 20000 | $`3b`$ | $`1.7\cdot10^{-21}`$ | $`9\cdot10^{-18}`$ |
| Outer $`I`$ | $`2\cdot10^{21}`$ | 8 | $`b`$ | $`6.7\cdot10^{-26}`$ | $`2.6\cdot10^{-20}`$ |
| Outer $`\lambda D`$ | $`10^{20}`$ | 50000 | $`s`$ | $`4\cdot10^{-27}`$ | $`1.4\cdot10^{-21}`$ |

We derive the additional last row. Set $`\theta=\min(x,1-x)`$. In complex-strip estimates we write bounds using the real coordinate corresponding to the real part. The inequality $`|\lambda|\le1.3\cdot10^7\theta^{-s}`$ follows from $`23\cdot3^{12}+20<1.3\cdot10^7`$. By $`|D|\le7\cdot10^9`$ from the previous volume and $`\int\theta^{-s}<4`$, the bound $`M=10^{20}`$ suffices even with the factor 9 for the logistic derivative. On the real axis $`|\lambda|\le26\theta^{-s}`$. With $`m(x)=\int P(d)\,dy`$ we have $`m\le4`$ and on the first interval $`m-A=x^a/a-C^2x`$. On the other intervals $`x>0.33`$, so $`|mv-P|<50`$. From $`\left|\int P(d)v(y)dy\right|\le 2\cdot11\cdot19`$ we get $`|D|<750`$. Using $`\theta\ge0.33\min(t,1-t)`$ allows us to take $`B=50000`$.

Let $`\delta`$ be the inner error bound. The errors in $`\int P(d)v(y)\,dy`$ and $`Uv`$ are at most $`\delta x^{-s}`$, while the errors in $`e/F`$ and the endpoint $`D(1)`$ are at most $`\delta`$. For the outer quadrature sum $`S`$ with positive weights we have $`S[\theta^{-2s}]\le S[x^{-2s}]+S[(1-x)^{-2s}]<200`$. Thus the inner error in $`\lambda D`$ is at most $`26\cdot200\delta`$. For $`H[v]`$, as in the previous volume, add $`100(11+33C)\delta`$ and 113 times the error in $`I`$. Including the outer errors in the table, the total quadrature error in $`H[v]-\langle\lambda,D\rangle`$ is at most $`2.1\cdot10^{-20}`$ at $`b_0`$ and $`1.45\cdot10^{-16}`$ at $`b_1`$. Calculate the endpoint correction separately after adding the respective errors to the balls for $`I,D(1)`$. Let $`\widehat D`$ denote the residual with the inner integral approximated and $`E_D`$ the outer error for $`D^2`$. Then a valid bound is

$$
 \epsilon=\sqrt{(\sqrt{S[\widehat D^2]}+10\delta)^2+E_D}
$$

## 3. Integrating the adjoint residual

In this section $`b=b_0`$. To match the coefficients of the singular terms near $`x=0,1`$ we integrate

$$
 R_0=L\lambda-T-2e+Re+2Uv+\frac{I_0}A RP
       -\frac{2(I-I_0)}A x^{-s}
$$

Then it suffices to take

$$
 \eta=\|R_0\|_2+\frac{|I-I_0|}A
       \left(\sqrt{M_4}+\frac2{\sqrt{1-2s}}\right)
$$

In the [separate quadrature](adjoint.py) we calculate $`I`$ with a ball obtained by adding radius $`10^{-24}`$ to the outer sum of the main quadrature. We evaluate $`J=e/F`$ and $`Uv`$ as in the main quadrature, and compute $`\int P(d)\lambda(y)\,dy`$ in place of $`\int P(d)v(y)\,dy`$.

**Complex strip.** Use $`\int d^{-s}y^{-s}\,dy\le19`$ from the previous volume and its reflection, $`|P(d)|\le2d^{-s}`$, and the inner width factor 3. These bound $`K\lambda=\int P(d)\lambda(y)\,dy`$ by $`3\cdot2\cdot1.3\cdot10^7\cdot38<3\cdot10^9`$. Including the factor 9 for the logistic derivative, we may use $`M=3\cdot10^{12}`$ for the inner integral. When complexifying the outer variable we have $`|m|\le24,\ |Uv|\le2.8\cdot10^{11}x^{-s}`$. The other terms are smaller by estimates such as $`|T|\le80(1-x)^{-b},\ |e|\le100x^{-b}`$. Thus $`|R_0|\le10^{12}\theta^{-s}`$. For the boundary integral of the square we can use $`9\cdot10^{24}\int\theta^{-2s}<3\cdot10^{26}`$. The arguments for holomorphy and a dominating function inside the strip follow §3 of the [quadrature two volumes earlier](../../ratio_break/upper/README.en.md). For the right-end powers of $`\lambda(y)`$ reflect $`y`$ to $`1-y`$ in the estimates.

**Inner tails on the real axis.** Let $`\ell`$ be the width of integration over one of the six subintervals and $`\mu=\min(\xi,1-\xi)`$ the distance to the nearest endpoint in its local coordinate. Since $`d,y,1-y\ge\ell\mu`$, $`\max(d,y)\ge x/2`$, and $`\max(d,1-y)\ge(1-x)/2`$,

$$
 \ell d^{-s}\min(y,1-y)^{-s}
 \le 2^s\ell\theta^{-s}(d^{-s}+y^{-s}+(1-y)^{-s})
 \le6\theta^{-s}\mu^{-s}.
$$

For all inner integrals we can take $`B=20000`$ and $`\gamma=s`$. Multiply the error by $`\theta^{-s}`$ for $`K\lambda,Uv`$. The quantity $`J`$ itself requires no such multiplier.

**Outer tails on the real axis.** The definition of the trial function and $`|m-A|\le3\theta^a`$ give

$$
 \left|\lambda+\frac{I_0}{A^2}\big(2x^{-s}+(1-x)^{-s}\big)\right|
 \le35\theta^{-b},\qquad
 \left|L\lambda+\frac{I_0}A\big(2x^{-s}+(1-x)^{-s}\big)\right|
 \le2300\theta^{-b}.
$$

The second bound uses $`|K\lambda|\le 2\cdot26\cdot38`$, $`m\le4`$, and $`a>s`$. For $`w_0(x)=\int W(x,y)\,dy`$, combine the previous volume's estimates $`|w_0(x)-I|\le20x^q,\ |w_0|\le6,\ |\int W(x,y)v(y)\,dy|\le176`$ with $`|v-x^{-s}/A|\le12`$ to obtain

$$
 \left|Uv-\frac I A x^{-s}\right|\le260 .
$$

Use $`|T|\le2\theta^{-b},\ |e|,|Re|\le3\theta^{-b}`$ and $`|RP-(1-x)^{-s}|\le1`$. In $`R_0`$ the coefficients of $`x^{-s},(1-x)^{-s}`$ cancel, so $`|R_0|\le4000\theta^{-b}`$. For the outer integral of the square we may take $`B=10^8,\ \gamma=s`$.

With inner parameters $`(h,n)=(0.248,240)`$ we can take $`\delta_0=1.7\cdot10^{-9}`$. With outer parameters $`(0.163,635)`$ the integration error for the square is at most $`4.1\cdot10^{-14}`$. Using $`S[\theta^{-2s}]<200`$ and $`|F|\le C\theta^{-s}`$ gives the safe upper bound

$$
 \|R_0\|_2\le
 \sqrt{\left(\sqrt{S[\widehat R_0^2]}+15(1+3C+2)\delta_0\right)^2+
       4.1\cdot10^{-14}}.
$$

## 4. Moving to the second exponent

In the [second calculation](shifted.py) we move to $`b=b_1`$. Keep $`\lambda`$ fixed and update both the exponents of the trial solution $`v`$ and the coefficients of the continuum quantities. We therefore rerun the main quadrature and use the following perturbation estimate for the adjoint residual bound. Let $`v_0,v_1`$ denote the interiors of the trial solutions shifted to zero mean and $`\epsilon_0,\epsilon_1`$ the main residual bounds.

$$
 \boxed{\eta_1=\eta_0+20000(b_1-b_0)+16(\epsilon_0+\epsilon_1).}
 \tag{2}
$$

Below, primes denote differentiation in $`b`$ and operator norms are taken on $`L^2`$. Since $`h(x)=-\log\min(x,u)\le-\log x+1/2`$ we have $`F'=hF,\ P'=2hP`$. From $`0.54<a,\ 0.77<q,\ 0.08<1-2s`$ and $`\int_0^1x^{v-1}(-\log x)^j dx=j!/v^{j+1}`$,

$$
 \|F'\|_2<5,\quad\|P'\|_2<156,\quad
 |A'|\le2C^2(1/a^2+1/(2a))<11,\quad
 \|L'\|\le8C^2(1/a^2+1/(2a))<43.
$$

The last bound uses the fact that the norm of the difference operator is at most twice the maximum absolute row integral of the symmetric kernel. We have $`\|z\|_2\le\|P\|_2<4`$ and $`\|z'\|_2\le156+43\cdot4<330`$. Thus

$$
 \|v_1-v_0\|_2\le\epsilon_0+\epsilon_1+330(b_1-b_0).
$$

We have $`|G|\le C^2/q<2`$. Using $`2t+d\le2(t+d)`$ gives $`|G'|\le4C^2(1/q^2+1/(2q))<12`$, hence $`\|T'\|_2<27,\ |I'|<27`$. Moreover $`|I|\le\|T\|_2\le C^2\sqrt A/q<2.3`$. Here the actual value satisfies $`A=C^2(1-u+u/a)<1.91`$. Consequently

$$
 \|((I/A)RP)'\|_2\le4\left(\frac{27}{1.8}+\frac{2.3\cdot11}{1.8^2}\right)+\frac{2.3}{1.8}\,156<300 .
$$

For the norm of $`|U|`$ use $`\int d^{-b}dy\le2^b/q`$ to obtain $`2 C^3 2^b/q^2<8`$. For its derivative, $`|W'|\le2F'(d)+12F(d)`$ gives $`\|U'\|\le4(2\cdot5+12 C/q)<110`$. Also $`|J|\le C^2/q<2`$, and $`dF'(d)\le C`$ follows from $`d^q(-\log d+1/2)\le1`$. Hence $`|J'|\le C(5+C/q)<8,\ \|e'\|_2<22`$.

Since $`\|\lambda\|_2\le26\sqrt{2/(1-2s)}<130`$, the difference between the adjoint residuals is bounded by

$$
 (43\cdot130+27+3\cdot22+2\cdot110\cdot4+2\cdot8\cdot330+300)(b_1-b_0)
 +(2\cdot110(b_1-b_0))\epsilon_0+16(\epsilon_0+\epsilon_1)
$$

The second term is the extra contribution when the difference of the operators $`U`$ acts on $`v_0`$. Since $`\epsilon_0<1`$ this yields (2). Common integrable bounds involving powers and logarithms and boundedness of the inverse on the mean-zero subspace justify the differentiations.
