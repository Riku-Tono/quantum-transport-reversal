# Minimizing over one breakpoint and taking variations over general couplings

**English** · [日本語](README.md) · [Later results for general couplings](../../ratio_current/README.en.md) · [Appendix index](../../../APPENDICES.md)

This chapter records an earlier stage of the analysis. The numerical bounds, notation and open questions below refer to that stage.

$$
 F(x)=\min(x,u)^{-b},\qquad H(\beta(u),u)=0,\qquad
 u_0=0.6661973,\quad J=[0.666179,0.666216].
$$

Here $`\beta(u)`$ denotes the local branch of the [continuum zero established in the preceding chapter](../../ratio_break/variation/branch.en.md). A smaller critical exponent means a worse case for positivity. **At exactly $0.6661973$ there is still room to lower the critical exponent.** Moving the breakpoint slightly to the left lowers it even within the one-breakpoint family.

| Certified quantity | Rigorous bounds |
|---|---|
| Curvature on $J$ | $`0.0029<\beta''(u)<0.012`$ |
| Unique minimizer on $J$, denoted by $`u_*`$ | $`0.6661972915<u_*<0.666197292`$ |
| $`\beta(u_0)-\beta(u_*)`$ | $`(2.17\cdot10^{-19},2.44\cdot10^{-19})`$ |
| General-coupling threshold $`b_{\rm sup}`$ | $`b_{\rm sup}<0.229634852894990941689`$ |

See the [proof of convexity, root displacement and the finite-lattice result](convexity.en.md) and the [check of the constants](convexity.py). Write $`u_-=0.6661972915,\ u_+=0.666197292`$. For the counterexample that gives the upper bound, take $`b_*=0.229634852894990941689`$. Then

$$
 \boxed{m\ge2^{2048},\qquad f(j)=\min(j,u_+m)^{-b_*},\qquad c_{m+1}[f]<0 .}
$$

**Question left open at this stage.** Even among all one-breakpoint profiles, including those outside $J$, the argument here does not establish whether the optimized $`u_*`$ is worst. The same question remains for general couplings. The improvement with two breakpoints below uses $`u_0`$ as its reference.

## 1. A two-breakpoint profile can also lower the threshold relative to $`u_0`$

First fix $`b_c=\beta(u_0)`$. Set $C=F(1)$ and denote the first variation of $H/C^3$ with respect to the local decay exponent by $`S_F(r)`$. Section 2 gives the definition and derivation. The [derivative with respect to the breakpoint](../../ratio_break/variation/README.en.md) and the identity $`H(b_c,u_0)=0`$ imply

$$
 S_F(u_0)=\frac{3H+(u_0/b_c)H_u}{C^3}
         =\frac{u_0H_u(b_c,u_0)}{b_c C^3}>0.
 \tag{1}
$$

The strict sign follows from [§4 on the derivative at the center and its transfer to the zero](convexity.en.md). By continuity there is an $`\epsilon>0`$ such that throughout $`(u_0-\epsilon,u_0)`$ we have $`S_F>0`$. Define the local decay exponent and the corresponding profile by

$$
 \alpha_{b,t}(x)=
 \begin{cases}
 b&0<x<u_0-\epsilon,\\
 b-t&u_0-\epsilon<x<u_0,\\
 0&u_0<x
 \end{cases}
 \qquad
 F_{b,t}(x)=\exp\!\left(\int_x^1 \alpha_{b,t}(r)\frac{dr}{r}\right)
$$

At $t=0$ we have $`F_{b,0}(x)=\min(x,u_0)^{-b}/u_0^{-b}`$. This constant rescaling leaves $`S_F`$ unchanged. With $`b=b_c`$, the derivative at $t=0$ of $`H(F_{b_c,t})`$ is $`-\int_{u_0-\epsilon}^{u_0}S_F(r)\,dr/r<0`$. Hence for sufficiently small $t>0$ we have $H<0$. Now fix $t$ and decrease $b$ slightly. For $b<1/4$ the function $F^2$ is continuous in $L^2$ and the operator $L$ is continuous in operator norm. The endpoint and the integrals of triple products are also continuous. We therefore obtain some $`t<b<b_c`$ with $`H(F_{b,t})<0`$.

Since $`0\le\alpha_{b,t}\le b`$ and $`\alpha_{b,t}`$ is nonincreasing, the derivative $`(\log F_{b,t})'=-\alpha_{b,t}/x`$ is nondecreasing. Thus the samples $`f(j)=F_{b,t}(j/m)/F_{b,t}(1/m)`$ satisfy the local decay constraint and are positive, nonincreasing, log-convex and convex. We have $`1\le F_{b,t}\le x^{-b}`$, $`\int F_{b,t}^2\le1/(1-2b)<2`$, and $`x F_{b,t}`$ is nondecreasing. By the [transfer to the lattice, §3.3](../../ratio_threshold/upper/README.en.md), negative finite examples exist for sufficiently large $m$. This proves existence for the two-breakpoint construction. The explicit upper bound at the start uses the one-breakpoint counterexample.

## 2. Reducing general variations to a single adjoint equation

From here on let $`F(x)=\min(x,u)^{-b}`$ and $C=F(1)$. Write $`P=F^2,\ A=\int P,\ s=2b,\ a=1-s,\ q=1-b`$. The symbol $`\int`$ denotes integration over $(0,1)$, and $`\int_\triangle`$ denotes integration over $0<x<y<1$. Set $`d=|y-x|,\ \Delta z=z(x)-z(y),\ Rz(x)=z(1-x)`$. We use the [original definitions](../../general_coupling/extremal/README.en.md) in the following form.

$$
\begin{aligned}
 (Lz)(x)&=\int P(d)\Delta z\,dy=P(x)-A,\qquad \int z=0,\\
 A z_1&=P(1)-A+\int P(1-x)z(x)\,dx,\\
 G(d,p)&=\int_0^p(2t+d)F(t)F(t+d)\,dt,\qquad T(x)=F(1-x)G(1-x,x),\\
 I&=\int T,\quad B=\frac C2\int F(x)F(1-x)\,dx,\\
 E(x,y)&=d F(d)F(x)F(y),\quad W(x,y)=F(d)[G(d,1-y)-G(d,x)]\quad(x<y),\\
 H&=B+\int T(z-z_1)+\int_\triangle E\,\Delta(2z-Rz)-\int_\triangle W(\Delta z)^2 .
\end{aligned}
$$

Extend $W$ symmetrically. Let
$`e(x)=F(x)\int(y-x)F(d)F(y)\,dy`$ and
$`U_W(z)(x)=\int W(x,y)\Delta z\,dy`$.
The adjoint solution $`\lambda`$ satisfies

$$
 L\lambda=T+2e-Re-2U_W(z)-\frac IA RP,\qquad\int\lambda=0 .
$$

The right-hand side has mean zero. The functions $T,e,P$ belong to $L^2$. The estimate $`|W|\lesssim d^{-b}`$ gives uniformly bounded absolute row integrals, so $`U_W`$ is bounded on $L^2$. On the mean-zero subspace, $L$ is self-adjoint and $`L\ge 1`$. This determines $`\lambda`$ uniquely.

Denote the derivative along $`F\mapsto Fe^{th}`$ by $D H[h]$. Assume $h$ is bounded and specify $h(1)$ as well. Let $`H_{\rm dir}[h]`$ be the sum of terms obtained by holding $`z,z_1`$ fixed and differentiating only $B,T,E,W$. This amounts to multiplying each triple product by the sum of $h$ at its three arguments. Then

$$
\begin{aligned}
 DH[h]={}&H_{\rm dir}[h]+2\int Ph\lambda
 -2\int_\triangle P(d)h(d)\Delta z\,\Delta\lambda\\
 &-\frac{2I}A\left[P(1)h(1)+\int P(x)h(x)(z(1-x)-1-z_1)\,dx\right].
\end{aligned}
\tag{2}
$$

Indeed, differentiating the equation for $`z_1`$ gives the term containing the derivative of $z$ as $`A^{-1}\int (RP) Dz[h]`$. All remaining endpoint terms form the second line of (2). The coefficient of $Dz[h]$ is therefore $`L\lambda`$. Self-adjointness moves this contribution to $`\langle\lambda,L Dz[h]\rangle`$. Differentiating $Lz=P-A$ then gives the first line.

Use the normalized quantity $`\mathcal H=H/C^3`$. For $0<r<1$ we have

$$
 S_F(r)=\frac{DH[\mathbf 1_{x<r}]}{C^3}
       =\frac{3H-DH[\mathbf 1_{x>r}]}{C^3},\qquad
 \delta\mathcal H=\int_0^1 S_F(r)\,\delta\alpha(r)\,\frac{dr}{r}.
\tag{3}
$$

Here $`\log(F(x)/C)=\int_x^1\alpha(r)\,dr/r`$. The two expressions agree by homogeneity of degree three. Bounded variations supported away from zero suffice. Equation (2) justifies exchanging the order of integration and gives continuity of $`S_F`$. The [first-order necessary conditions](../../ratio_break/variation/README.en.md) require that where $`\alpha=b`$, we have $`S_F\le0`$, and where $`\alpha=0`$, we have $`S_F\ge0`$. In particular, a local minimizer with one breakpoint must satisfy $`S_F(u)=0`$.

## 3. Determining both endpoint signs analytically

Let $`u=u_0`$ and choose the exponent to be either $`\beta(u_0)`$ or the value $`b_0=0.229634852896`$ from the preceding chapter. Then

$$
 \boxed{\displaystyle
 S_F(r)\sim-\frac{4I}{A^2 C^3(1-2s)}r^{1-2s}\quad(r\downarrow0),\qquad
 S_F(1-)=\frac{3H-B+2IC^2/A}{C^3}>0.}
$$

**Left endpoint.** Set $`m(x)=\int P(d)\,dy`$. Since $`P\in L^2`$, both $`\int P(d)z(y)\,dy`$ and $`\int P(d)\lambda(y)\,dy`$ are uniformly bounded by Cauchy–Schwarz. Near zero we have $m(x)-A=x^a/a-C^2x$. Since $a>s$, this yields $z=x^{-s}/A+O(1)$. Away from zero, $z$ is bounded. The limit $`\int W(x,y)\,dy\to I`$ follows from $W(0,y)=T(1-y)$ and $`|W|\lesssim d^{-b}`$ because the row integral near the diagonal can be made uniformly small. The integral $`\int W(x,y)z(y)\,dy`$ is bounded. It follows that $`U_W(z)(x)\sim I x^{-s}/A`$. We also have $e(x)=O(x^{-b})$, while $Re,T,RP$ are bounded near zero. The adjoint equation therefore gives $`\lambda(x)\sim-2I x^{-s}/A^2`$.

In (2) take $`h=\mathbf1_{x<r}`$. The term $`2\int Ph\lambda`$ supplies the displayed leading term. All remaining terms are of lower order.

* The endpoint line contributes $O(r^{1-s})$. The term containing $`\Delta z\,\Delta\lambda`$ satisfies the same bound by fixing $d$ and applying Cauchy–Schwarz in $x$.
* The contribution of $B$ is $O(r^{1-b})$. Inside $G$, the contribution from $t<r$ or $t+d<r$ is, by $`(2t+d)F(t+d)\lesssim1`$, uniformly $O(r^{1-b})$. The corresponding terms from varying $W,T$ are therefore also $O(r^{1-b})$. Varying the outer factor restricts the integral to $d<r$. In $`\int_\triangle`$, for fixed $d$ we have $`\int(\Delta z)^2\,dx\le4\|z\|_2^2`$. In the term with $T$ we have $x>1-r$, where $z$ is bounded. Both give the same estimate.
* For $E$, the contribution from $x<r$ or $y<r$ is bounded using $`dF(d)\lesssim1`$ and $`F|2z-Rz|\in L^1`$, giving $O(r^{1-3b})$. The contribution from $d<r$ is $O(r^{2-b})$. Indeed, for $F(x)F(x+d)$ as a function of $x$, the $L^2$ norm is at most $`\|P\|_2`$.

**Right endpoint.** In (2) set $`h=\mathbf1_{x>r}`$ and let $`r\uparrow1`$. By dominated convergence the only surviving terms are those involving $h(1)$, namely $B$ and $-2IP(1)/A$. Equation (3) gives the displayed right-endpoint formula. To determine the sign, use $`B\le CA/2`$ and

$$
 I\ge\frac1q\int_0^1 d^{-b}(1-d)^q\,dd
 \ge\frac1q\left(\frac1{1+q}+\frac b{2+q}\right)>0.84
$$

The first inequality replaces all three factors $F$ by the smaller pure power $x^{-b}$. The next uses $`d^{-b}\ge1+b(1-d)`$. The bounds $1.09<C<1.1$ and $A=C^2(1-u+u/a)<1.9$, together with the [earlier estimate](../../ratio_break/narrow.en.md) giving $`|H|<10^{-9}`$, determine the sign.

## 4. Certifying the breakpoint derivative

We use the same differentiated equations, domain subdivision and residual estimates as in the [preceding interval proof, §§2–4](../../ratio_break/variation/certificate.en.md). Only on the right, where $x>u$, multiply $F$ by $e^t$. Dots denote derivatives with respect to $t$. Then $`H_u=-(b/u)\dot H`$. Let $v,w$ be trial functions for $`z,\dot z`$, respectively. Define

$$
 V=Lv-P+A,\qquad D=Lw+\dot L v-\dot P+\dot A,\qquad
 \rho=-\dot A/A .
$$

Use the three subintervals from §3 of the preceding proof. On each, the trial functions contain an ordinary polynomial of degree ten in the local variable and degree-four polynomials multiplying four fractional powers at each endpoint. Read the coefficients in increasing degree by dividing $`11+8\cdot5=51`$ integers by $10^{15}$. There are separate tables for $v$ and $w$. In each row the sum of absolute coefficient values is less than 11. Add the singular terms $`x^{-s}/A,\rho x^{-s}/A`$ separately on the first subinterval. The implementation covers the [kernel and trial functions](kernel.py), [quadrature on each triangle](shape.py) and [residual estimates and final checks](verify.py).

| Breakpoint | Integer table | Finite sums | Check including errors |
|---|---|---|---|
| $`u_0`$ | [Center](trial.json) | [Sums](sums.txt) | [Output](results.txt) |
| $`u_-`$ | [Left](left.json) | [Sums](left_sums.txt) | [Output](left_results.txt) |
| $`u_+`$ | [Right](right.json) | [Sums](right_sums.txt) | [Output](right_results.txt) |

### 4.1. Changes to the error constants

After the logistic transformations, the outer and inner infinite trapezoidal rules use $(n,h)=(840,0.145),(350,0.24)$, respectively. The indices run over $`-n,\ldots,n`$. As in §4 of the preceding proof, on the boundary lines $`|\Im z|=2.4`$ denote the integral of the absolute value by $M$ and use $`B_*,\gamma`$ for the real-axis tail parameters. The error bound is

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+\frac{4B_* e^{-(1-\gamma)nh}}{1-\gamma}.
$$

| Quantity | $M$ | $`B_*`$ | $`\gamma`$ | Error bound |
|---|---:|---:|---:|---:|
| Inner | $10^{12}$ | $10^4$ | $s$ | $`3\cdot10^{-15}`$ |
| Outer, $V^2,D^2$ | $10^{19}$ | $10^{18}$ | $0$ | $`2\cdot10^{-26}`$ |
| Outer, corrected trial value of $`\dot H`$ | $10^{19}$ | $10^5$ | $3b$ | $`5\cdot10^{-11}`$ |
| Outer, $`\dot I+2\rho I`$ | $10^{19}$ | $10^5$ | $b$ | $`2\cdot10^{-26}`$ |

For the inner rule, except for the earlier quantities $`J,\dot J`$, include an additional factor $x^{-s}$. **In the complex strip**, the change is that $`11\cdot3^{10}+2<650000`$ gives $`|v|,|w|\le650000x^{-s}`$. Before applying the factor of nine from the logistic derivative, the three lines from §4.1 of the preceding proof become

$$
\begin{aligned}
 3\cdot2\cdot3\cdot650000\cdot19 &<2.3\cdot10^8,\\
 3\cdot2\cdot3\cdot 2^2/q &<100,\\
 3\cdot500\cdot650000(4+8)x^{-s} &<1.2\cdot10^{10}x^{-s}.
\end{aligned}
$$

For $V,D$ on the first subinterval, cancel the singular terms using $`m-A=x^a/a-C^2x,\ \dot m-\dot A=-2C^2x`$. On the other subintervals use $x>0.33$. The estimates $`|m|\le24,\ |\dot m|\le3`$ give $`|V|,|D|\le4\cdot10^8`$. Thus the boundary integrals of the squares are at most $`9(4\cdot10^8)^2`$. The differentiated quadratic term is at most $`9\cdot3\cdot650000\cdot1.2\cdot10^{10}\cdot13`$. Each other term, including the correction, is at most $10^{14}$. We may use $M=10^{19}$.

**On the real axis**, the estimates are unchanged. We still have $`|v|,|w|\le12x^{-s}`$. Subtract the correction $`(\dot I+2\rho I)x^{-2s}/A^2`$ from the quadratic form as in §4.2 of the preceding proof and restore its integral using the exact moment $1/(1-2s)$. For the reference output of the undifferentiated $H$ use $I x^{-2s}/A^2$. The same upper bound suffices.

The weighted moment estimate $S[x^{-2s}]<100$ from §4.3 of the preceding proof also holds. Here $S$ denotes the outer quadrature sum. Set $`\delta=3\cdot10^{-15}`$ and use hats for the inner approximations. Then

$$
 \|V\|_2\le\sqrt{(\sqrt{S[\widehat V^2]}+10\delta)^2+2\cdot10^{-26}},
 \qquad |V(1)|\le|\widehat V(1)|+\delta
$$

The same estimates apply to $D$. The quadrature error for $`\dot H`$ is bounded by

$$
 100(36+1.1\cdot3\cdot36)\delta
 +113\cdot2\cdot10^{-26}+5\cdot10^{-11}<10^{-10}.
$$

Add the trial-solution error from equation (1) in §2 of the preceding proof before multiplying by $-b/u$. For the decision at $`u_0`$ we use only the earlier root enclosure. For the left and right points we combine the [root enclosure from this chapter](../upper/README.en.md) with the [convexity proof](convexity.en.md).

### 4.2. Reproduction

Run from the repository root using Python and `python-flint`. The first three commands recompute the combined errors from saved balls. Omit `--saved` on any of those lines to recompute the double integrals from the integer coefficients. The convexity check uses only the Python standard library.

~~~sh
python -B generalN/ratio_wave/variation/verify.py --saved
python -B generalN/ratio_wave/variation/verify.py --saved --left
python -B generalN/ratio_wave/variation/verify.py --saved --right
python -B generalN/ratio_wave/variation/convexity.py
~~~

The [reflection check](check.py) computes small quadrature sums directly in both orientations and compares them to verify the shortcut based on reflection. All 198 rows agreed at each of the three points. To run this check, replace `verify.py` by `check.py` and remove `--saved`. See the [comparison and replay output](checks.txt).

The [trial-function generator](trial.py) uses NumPy least squares and writes candidates to standard output. The proof fixes the integer tables, so it does not rely on the accuracy of the least-squares fit.

## 5. Numerical exploration of general variations

The [adjoint calculation](switch.py) is **exploratory**. With the earlier parameters $`b_0=0.229634852896,\ u=u_0`$ we evaluated $`S_F(r)`$ at 121 points. The [full table](survey.csv) and [run log](survey.txt) report results from both the coarse and fine meshes.

| $r$ | Approximate $`S_F(r)`$ on the fine mesh |
|---:|---:|
| 0.1 | $-4.0127$ |
| 0.5 | $-0.52567$ |
| 0.65 | $-0.03839$ |
| 0.66619 | $`-1.65\cdot10^{-5}`$ |
| 0.6661973 | $`+1.70\cdot10^{-8}`$ |
| 0.66620 | $`+5.80\cdot10^{-6}`$ |
| 0.68 | $+0.03109$ |
| 0.9 | $+0.37695$ |

At the 120 points away from the switch, no sign violated the necessary conditions. Very close to $`u_0`$, §1 gives a rigorous improvement. This scan cannot determine the sign for every $r$ after further optimization of the switch, or establish global optimality.

The implementation uses the [earlier trial solution](../../ratio_break/upper/trial0.json) and its trial value of $H$. To approximate the adjoint solution, set $`j_0=\int yP(y)\,dy`$. Add $`-2Ix^{-s}/A^2+2j_0x^{-b}/A`$ explicitly at the left endpoint and $`-I(1-x)^{-s}/A^2+j_0(1-x)^{-b}/A`$ at the right, and solve for the remainder by collocation. For $`h=\mathbf1_{x>r}`$ the variation of $G$ is

$$
 D_h G(d,p)=2G(d,p)-G(d,\min(p,r))-G(d,\min(p,(r-d)_+)).
$$

Split wherever an integration variable or a distance crosses $r,u$ or another relevant boundary. Apply Gauss–Legendre quadrature on each half-interval, concentrating nodes at the endpoints with a twelfth-power transformation outside and a seventh-power transformation inside. For the $x^{-2s}$ term in the double integral use the coefficient $`(-D I[h]+4I\int_r^1 P/A)/A^2`$ and the exact moment. The maximum difference between coarse and fine values is about $0.00289$. This difference provides no certified error bound.

~~~sh
python -B generalN/ratio_wave/variation/switch.py
~~~
