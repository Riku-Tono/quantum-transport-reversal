# Allowing free exponents on the first 0.002 when the middle region is close to the candidate

**English** · [日本語](prefix.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Main text](README.en.md) · [Variation formula for a pure-power interval](../stationary/prefix.en.md) · [Constant check](verify.py)

Let $`0<R\le0.002`$ and $`b=b_*,u=u_*`$. Take $`F`$ as in §1 of the [main text](README.en.md). Our only closeness condition is

$$
 d(R)=\int_R^{0.998}|\alpha-\alpha_*|\frac{dt}t\le0.01
$$

With $`F_\rho`$ denoting the profile obtained by replacing the exponent on $`(0,\rho)`$ alone by $`b`$, we have

$$
 \boxed{\displaystyle
 H[F]\ \ge\ H[F_R]+\int_0^R (b-\alpha)F^4\,dx .}\tag{1}
$$

Moreover, if $`F`$ is a first-order stationary point, its exponent on $`(0,R)`$ equals $`b`$ almost everywhere. We assume no sign for $`H`$.

## 1. Conditions controlling switches near the left endpoint

We have $`\tau=\log F(0.998)<0.0005`$. For $`F`$ and each $`F_\rho`$, when $`x\ge R`$ we have $`\log(F/F_*)\le d(R)+\tau`$. For $`x<R`$ the ratio is at most its value at $`R`$. Thus

$$
 A=\int F^2\le e^{0.021}\left(1+\frac{2bu}{1-2b}\right)<1.602,\qquad
 F(R)\ge e^{-0.01}(u/R)^b>3.75 .
$$

Assume $`b\in[0.2296,0.230]`$ and $`A\le1.602`$ and take $`0<r\le0.002`$. If $`(0,r)`$ is a pure-power interval and $`M=F(r)\ge3.75`$, we claim

$$
 \boxed{\displaystyle S_F(r)<-rM^4}\tag{2}
$$

To prove this, substitute the amplitude and squared-integral conditions above in the integral formulas of §§1–3 of [the pure-power interval at a nonconstant stationary point](../stationary/prefix.en.md). Formula (2) here requires neither stationarity nor the necessary moment conditions in §4 there.

## 2. Integral constants

In the [variation formula for a pure-power interval](../stationary/prefix.en.md) replace $`a`$ by $`r`$, and put

$$
 k=A-1,\quad p_j=\int_0^rF^j=\frac{rM^j}{1-jb},\quad
 g=r^{0.77},\quad D=1+k+0.065
$$

Then $`k\le0.602,\ p_1<0.011,\ p_2<0.065,\ p_3<0.471,\ g<0.0084`$. For the adjoint term of (3) there the bound $`139r^{3/2}M^4`$ still applies. In the quadratic term of (4) there, the loss in the row lower bound is $`4.4g+3.4r<0.044`$. Indeed the coefficients of the integrals of $`G`$ at the two endpoints and on the subtracted side sum to

$$
 2/0.77^2+(2r/0.54+1/1.54)/0.77<4.4 .
$$

For derivatives of the weights in the first line of (2) there use the following constants.

- From $`F(1-r)<1.001`$ we have $`\dot B\le1.001p_1`$. An upper bound for $`\langle\dot T,Z\rangle`$ is $`[1.3/(1-r)+1.3(1+r+2g)]kp_1\le2.63kp_1`$.
- In the derivative of $`E`$ the part with $`x<r`$ is at most $`2J(p_3-p_1)+kp_1`$. For $`y<r`$, the inequality $`2p_3+1.01kp_1<1`$ gives a bound of $`gp_1`$. For distances $`d<r`$ the bound is $`26.6rp_1`$.
- For the part of $`-\dot Q`$ with distance $`d<r`$ use $`2/(1-r)<2.01`$ to obtain the bound $`5.3rk^2p_1`$. For differentiation inside $`G`$ the bound $`(1+r+2g)6.25gp_1/0.77\le8.3gp_1`$ suffices.

Since $`2J\ge1`$ the sum in the first line is bounded by

$$
 2Jp_3+(0.001+3.63k+g+26.6r+5.3rk^2+8.3g)p_1
 \le 2Jp_3+2.35p_1 .
$$

## 3. Sign and replacement of the exponent

Set $`X=1/M,\ I_0=0.5+0.525k,\ \Gamma=1/0.0816-1/0.54`$. By (2)–(4) of the [same chapter](../stationary/prefix.en.md), using $`J\le0.65,\ B\le I`$,

$$
 \begin{aligned}
 \frac{S_F(r)}{rM^4}
 \le{}&-\frac{4(I_0-0.044)}{D^2}\Gamma
 +\frac{6\cdot0.65 X}{0.31}+\frac{2.35X^3}{0.77}\\
 &+\frac{X^2}{0.54}\{4I_0+4.72[0.065+k(1-1/D)]\}+139\sqrt r .
 \end{aligned}
$$

For $`I\ge I_0`$ let the cap tend to infinity in (1) of the [comparison of amplitude distributions](../stationary/origin.en.md). The coefficient of $`I`$ is negative since $`\Gamma>D^2X^2/0.54`$. The ratio $`(I_0-0.044)/D^2`$ decreases with $`k`$ since $`0.525\cdot1.065<2\cdot0.456`$. The other positive terms are nondecreasing. It therefore suffices to substitute $`k=0.602,\ X=1/3.75,\ r=0.002`$, giving [an upper bound](results.txt) below $`-1.31`$. This proves (2).

Apply (2) to each $`F_\rho`$ with $`r=\rho`$. By §1 of the [derivative of replacement from the origin](../../ratio_peak/stationary/README.en.md),

$$
 \frac{d}{d\rho}H[F_\rho]
 =\frac{b-\alpha(\rho)}{\rho}S_{F_\rho}(\rho)
 \le-(b-\alpha(\rho))F(\rho)^4
$$

holds almost everywhere. Integrate on a closed interval away from the origin and send its lower endpoint to zero, using continuity of $`H`$ under locally uniform convergence. This proves (1).

A first-order stationary point is nonconstant because $`F(R)>3.75`$. By the [theorem on bounded stationary points](../stationary/README.en.md), it is a pure power on an interval of positive length from the origin. If the maximal such length were $`r\le R`$ then (2) would give $`S_F(r)<0`$, so continuity and stationarity would extend the interval, a contradiction.
