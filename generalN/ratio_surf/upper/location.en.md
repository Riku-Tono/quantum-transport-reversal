# Minimizing breakpoint location and comparison at the same finite size

**English** · [日本語](location.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

By the [convexity proof in the previous volume](../../ratio_wave/variation/convexity.en.md) the critical exponent $`\beta(u)`$ on $`J=[0.666179,0.666216]`$ satisfies $`0.0029<\beta''<0.012`$ and has exactly one minimizer. We combine the [reference point calculation](first.txt) with a smaller mixed derivative bound to narrow its location to

$$
 \boxed{0.666197291657<u_{\ast}<0.666197291856}
$$

[Rational checks](location.py) · [Log](location.txt)

## 1. Improving the mixed derivative bound

As in the [derivative proof two volumes earlier](../../ratio_break/variation/branch.en.md), take real $`b`$ in the range $`|b-0.229634852896|\le4\cdot10^{-5}`$ and $`u\in J`$. The parameter $`t`$ multiplies $`F`$ by $`e^t`$ only on $`x>u`$. A subscript $`t`$ denotes differentiation at $`t=0`$. Then

$$
 \boxed{|H_{bu}|<7800.}
$$

Indeed, $`c=1.09<C=u^{-b}<1.1`$, with the lower bound following from $`1.09^{50}<(3/2)^{11}`$. On the mean-zero subspace $`L\ge c^2`$. The nonnegative kernel of $`L_t`$ is $`2C^2\mathbf1_{d>u}`$, so its operator norm is at most twice the maximum row sum, $`4C^2(1-u)<1.62`$.

For derivative indices $`j=0,t,b,bt`$ take $`\|z_j\|_L\le E_j,\ \|z_j\|_2\le X_j=E_j/c,\ |z_j(1)|\le Y_j`$. The index $`j=0`$ denotes no differentiation. Follow the calculation for the table of $`P_j,L_j`$ in §1 two volumes earlier, using $`1/c`$ as the norm bound for the inverse from $`L^2`$ to the energy space on the mean-zero subspace. With $`V=3.2\ge\sqrt{M_4-A^2}`$ we may take

$$
 \begin{aligned}
 cE_0&=V,& cE_t&=1.4+1.62X_0,\\
 cE_b&=126+32X_0,&
 cE_{bt}&=1.2+2X_0+1.62X_b+32X_t
 \end{aligned}
$$

At the endpoint $`\int z_j=0`$ allows us to use $`|\langle RP,z_j\rangle|\le VX_j`$, giving

$$
 \begin{aligned}
 1.8Y_0&=1+VX_0,\\
 1.8Y_t&=2.42+0.81+VX_t+1.4X_0+0.81Y_0,\\
 1.8Y_b&=1+8+VX_b+126X_0+8Y_0,\\
 1.8Y_{bt}&=2+1+VX_{bt}+1.2X_0+Y_0+126X_t+8Y_t+1.4X_b+0.81Y_b .
 \end{aligned}
$$

For the constant term $`B`$, linear term $`\ell`$, and quadratic term $`Q`$, use the respective bounds obtained by taking absolute values of the triple products,

$$
 2,\qquad D_i=9X_i+1.5Y_i,\qquad Q_{ij}=1.43E_iE_j
$$

In §1 of the [adjoint correction proof](derivation.en.md) we have $`C/q<1.43`$ and $`\|T\|_2,\|e\|_2\le C^2\sqrt A/q<9/4`$. In bounding $`\|e\|_2`$ we can take absolute values inside the inner integral. We also use

$$
 I\le\frac{C^3}{q}\int_0^1 d^{-b}(1-d)^q\,dd
 \le\frac{C^3}{q}\left(\frac1q-\frac q{1+q}\right)<1.5
$$

The last estimate follows from $`(1-d)^q\le1-qd`$. For derivatives in $`b`$ use the bounds for weights at $`b+0.15`$ as in §2 two volumes earlier,

$$
 3,\qquad D_i^+=3(Y_i/0.62+4X_i/0.48),\qquad Q_{ij}^+=3E_iE_j
$$

In each triple product the three arguments can be written as $`x,y,x+y`$ with $`x+y\le1`$. Since $`u>1/2`$, at most two arguments exceed $`u`$. Thus a factor of 2 suffices for the $`t`$ derivative. Also let $`\Lambda`$ be the sum of the three terms $`-\log\min(x,u)`$. For the $`b`$ derivative the multiplier satisfies $`\Lambda\le e^{0.15\Lambda}/0.4`$, since $`0.15e>0.4`$. The product rule therefore gives

$$
 \begin{aligned}
 |H_t|&\le2(2+D_0+Q_{00})+D_t+2Q_{0t}<205,\\
 |H_{bt}|&\le[2(3+D_0^++Q^+_{00})+D^+_t+2Q^+_{0t}]/0.4\\
 &\qquad+2(D_b+2Q_{0b})+D_{bt}+2(Q_{0,bt}+Q_{b,t})<21600.
 \end{aligned}
$$

Differentiating $`H_u=-(b/u)H_t`$ yields the desired bound.

## 2. Endpoint derivatives and the minimizer

Set $`u_-=0.6661972915,\ u_+=0.666197292,\ u_0=0.6661973`$ and let the point used here be $`v=0.66619729175`$. At $`b_d=0.229634852894985`$ the derivative enclosures for the [three points of the previous volume](../../ratio_wave/variation/README.en.md) are

$$
 \begin{array}{c|c}
 u&10^9H_u(b_d,u)\\ \hline
 u_-&(-0.2924,-0.2002)\\
 u_+&(0.1876,0.2796)\\
 u_0&(7.865,7.9572)
 \end{array}
$$

From the [first enclosure in this volume](first.txt) and the earlier $`|v-u_{\ast}|<2.5\cdot10^{-10}`$ and $`\beta''<0.012`$,

$$
 0\le\beta(v)-\beta(u_{\ast})<0.006(2.5\cdot10^{-10})^2,\qquad
 b_d<\beta(u_{\ast})\le\beta(v)<b_d+5.733\cdot10^{-15}.
$$

Thus moving to either value $`b=\beta(u_{\ast}),\beta(v)`$ changes each derivative by less than $`4.48\cdot10^{-11}`$. In particular,

$$
 H_u(b,u_-)<-1.554\cdot10^{-10},\qquad
 H_u(b,u_+)>1.428\cdot10^{-10}.
$$

On $`[u_-,u_0]`$ we have $`|H_{uuu}|<220000`$ as in §4.1 of the previous volume. In fact, moving $`5\cdot10^{-6}`$ left or right from any point there stays within $`J`$. Using the mean value of the derivative given by the secant over $`[u_+,u_0]`$ and the interval length yields, throughout $`[u_-,u_0]`$,

$$
 H_{uu}(b,u)\le
 \frac{(7.9572-0.1876+0.0896)10^{-9}}{8\cdot10^{-9}}
  +220000\cdot8.5\cdot10^{-9}<0.985 .
$$

For $`b=\beta(u_{\ast})`$ we have $`H_u(b,u_{\ast})=0`$, so $`u_{\ast}-u_->1.57\cdot10^{-10}`$ and $`u_+-u_{\ast}>1.44\cdot10^{-10}`$. This gives the interval at the start of the chapter. Also $`|v-u_{\ast}|<1.06\cdot10^{-10}`$ gives

$$
 \boxed{0\le\beta(v)-\beta(u_{\ast})<0.006(1.06\cdot10^{-10})^2<6.75\cdot10^{-23}.}
$$

## 3. Comparing signs at the same exponent and finite size

Fix $`b=\beta(v)`$ and put $`h=2.5\cdot10^{-10}`$. Apply Taylor's theorem from $`u_\pm`$ to $`v`$, a distance $`h`$ away, to obtain

$$
 H(b,u_\pm)-H(b,v)>
 h\left(1.428\cdot10^{-10}-0.985h/2\right)>4.9\cdot10^{-21}.
$$

We have $`H(b,v)=0`$, and the [slope near the zero from the previous volume](../../ratio_wave/variation/convexity.en.md) satisfies $`125<-H_b<156`$. Thus with $`\widetilde b=\beta(v)+1.5\cdot10^{-23}`$,

$$
 H(\widetilde b,v)<-1.875\cdot10^{-21},\qquad
 H(\widetilde b,u_\pm)>2.5\cdot10^{-21}.
$$

The [finite transfer](../../ratio_break/upper/README.en.md) bounds the error on the grid with $`N=m+1,\ m\ge2^{2304}`$ by less than $`2.41\cdot10^{-23}`$. Taking $`f_{u,b}(j)=\min(j,um)^{-b}`$ gives

$$
 \boxed{c_{m+1}[f_{v,\widetilde b}]<0<c_{m+1}[f_{u_\pm,\widetilde b}]} .
$$

Here $`\widetilde b`$ is a real exponent defined using the zero. For the [upper bound on general couplings](README.en.md) we use a different exponent fixed as a terminating decimal.
