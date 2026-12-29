# Terminal sensitivity bounds the oscillation relative to a single breakpoint

**English** · [日本語](depth.md) · [Appendix index](../../../APPENDICES.md)

[Prerequisites and notation](README.en.md) · [Checker](depth.cpp) · [Output](depth.txt)

Let $`b=b_*`$. Regardless of the sign of $H$, every nonconstant stationary point satisfies

$$
 \boxed{d:=\log F(v)<0.39}
$$

Here $`v=(\lim_{x\downarrow0}x^bF(x))^{1/b}`$. The oscillation of the log amplitude ratio relative to $`F_v(x)=\max(1,(v/x)^b)`$ equals $d$. Indeed, the logarithm of the ratio starts at zero and is nondecreasing up to $v$, then nonincreasing back to zero at the endpoint. The [oscillation minimized over the central region alone](../../ratio_reef/stationary/distance.en.md) therefore satisfies the same upper bound.

## 1. The distribution forced by a large height

Suppose for contradiction that $`d\ge0.39`$. As in §6 of the [preceding proof](README.en.md), use $`s=0.46,\ r=1-s,\ p=1-s/2,\ K=s/r,\ s_*=2b,\ K_*=s_* /(1-s_*),\ t=v/u,\ \kappa=k/u`$. Fix the constants

$$
 \theta=0.184,\quad J=5.44,\quad L=(189/128)^2,\quad K_-=45/53
$$

The positive exponential series through degree 16 and direct arithmetic verify $`e^{d/b}\ge e^{39/23}>J,\ e^{2d}\ge e^{0.78}>L,\ \theta J>1`$. By $`F(v)\le (u/v)^b`$ and the previous lower bound, $`1/8<t<\theta`$. Also $`F(a)\ge F(v)`$ implies $v=aF(a)^{1/b}>J/100$. Hence we may discard any interval for $u$ with right endpoint $U$ satisfying $`D=100\theta U<J`$.

Write $`X_+=D^s,\ \tau_l=l^{-r/s},\ \tau_+=X_+^{-r/s}`$. As before, $`\sigma(l)=|\{P>l\}|`$ satisfies

$$
 \sigma(l)/u=t l^{-1/s_*}+\eta(l),\qquad l^{1/s}\eta(l)\ \text{nonnegative and nonincreasing},\qquad
 \eta(l)=0\quad(l>X_+).
$$

For $`v\le x\le u`$ we have $`F(x)\ge e^d(v/x)^b`$, so $`\sigma(l)\ge vJ l^{-1/s_*}`$ whenever $1<l<L$. Therefore

$$
 \eta(l)\ge t(J-1)l^{-1/s_*}\mathbf1_{l<L},\qquad
 \kappa\ge t M_0,\qquad M_0=K_-+0.986(J-1)K(1-\tau_L).
$$

This uses $`K_*\ge K_-`$ and $`l^{1/s-1/s_*}>0.986`$ for $`1\le l\le36`$. In what follows take $`t_0=\min(\theta,\kappa/M_0)`$.

## 2. Three applications of the distribution comparison

First, for $`q(l)=\int_l^\infty\sigma`$,

$$
 q(l)\le q_+(l):=\min\left(k\tau_l,\ u\left[Kt_0\tau_l+
 (\kappa-t_0K_-)\frac{(\tau_l-\tau_+)_+}{1-\tau_+}\right]\right).
$$

Indeed, the total mass of $`\eta`$ is $`\kappa-tK_*`$. Its tail fraction on $`[1,X_+]`$ is at most that of $l^{-1/s}$. The expression in square brackets is nondecreasing in $`t_0`$, so we can replace $t$ by $`t_0`$. Set $`d_l=A-q_+(l)`$ in (9)–(10) of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md). For $`t_l`$ use §6 of the [earlier bound](README.en.md) with $`t_0`$ in place of $`\theta`$. At $`x=\sigma(l)`$ we have $`\int_0^x(P-1)=q(l)+x(l-1)`$, so we further improve the row-sum bound $`m_l`$ by taking its minimum with $`A+q_+(l)+t_l(l-1)`$.

Second, let $`C=\int(F-1)`$. From here on $C$ has the meaning used in the terminal-point proof. A similar comparison yields

$$
 C/u\ge X:=\max\left(\frac{\kappa}{K}\frac{1-p}{p},\,
 t_0\frac{45}{151}+(\kappa-t_0K)
 \frac{(1-p)(1-D^{-p})}{p K(1-\tau_+)}\right).
$$

To see this, multiply $`\sigma/u`$ by $`1/(2\sqrt l)`$ and integrate. For the pure power term use $`b/(1-b)\ge45/151`$. For the remainder use the average under the distribution truncated on the right at $`X_+`$. The truncated average is at least the untruncated average, so the second candidate is nonincreasing in $`t_0`$.

Third, for $`1<l\le\infty`$,

$$
 \int_1^l\sigma(y)^2dy\ \ge\,
 R_l\left(\int_1^l\sigma(y)dy\right)^2,\qquad
 R_l=\frac{s}{2-s}\frac{1-\tau_l^2/l}{K^2(1-\tau_l)^2}.
$$

Choose $c$ to match the two total masses. Then $`\sigma(y)-c y^{-1/s}`$ changes sign at most once, from positive to negative, while the sum of the two functions is nonincreasing. Integrating their difference of squares thus gives a nonnegative result. Since $`R_l`$ is the integral of the square of $w(y)=y^{-1/s}$ divided by the square of its integral, the sign of the derivative is determined by $`w(l)\int_1^l w-2\int_1^l w^2\le0`$. We use $`R_l`$ at each cell's right endpoint.

## 3. Lower bounds for the positive integrals

In $`\dot\Omega(x)`$ from (6) of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md), all three factors of $2E(z,y)$ contribute to the derivative for $z<x<y<u$. Improve the previous estimate $`F(y)F(y-z)\ge1`$ to $`F(y)F(y-z)\ge P(y)`$. Since both $F(z)$ and $y-z$ are nonincreasing in $z$, the additional contribution is bounded below by

$$
 3x\overline F_x\int_x^u(2y-x)(P(y)-1)dy
 =3x\overline F_x\int_1^l \sigma(w)(\sigma(w)-x)dw,\qquad x=\sigma(l).
$$

We can therefore add $`g_lY/m_l`$ to the linear expression $`G_l(Y)`$ in (9), with

$$
 M_l=(k-q_+(l))_+,\qquad g_l=3M_l(R_l M_l-t_l)_+ .
$$

Omit the extra term in the first cell adjacent to $l=1$. Add $`g_l/m_l`$ to the derivative with respect to $Y$ as well.

Also $`\dot T(x)\ge T(x)\ge x`$ for $`u\ge1/2`$. If $`x\le u`$, the integration variable in $G(1-x,x)$ is at most $u$. If $x>u$, then $1-x<u$. Taking $`D_*=1+2k`$, the inequality $`-dz\ge-dP/D_*`$ and Section 2 give

$$
 \frac1u\int \dot T Z\ge\frac{\int_1^\infty\sigma(l)^2dl}{2uD_*}
 \ge \frac{u(\kappa/K)^2s}{2(2-s)D_*}.
$$

Finally, let $g=F-1$ and let $`B_0`$ be a lower bound for $`\int_{1-u}^1g/u`$. Take $`B_0=0`$ for $u<1/2$. For $`u\ge1/2`$ set $y=(1-u)/u$ and take

$$
 B_0=\left(X+y-y^p/p+\mathbf1_{y\ge1/D}(1-\theta)(1-p)D^{-p}/p\right)_+
$$

Indeed, when bounding the integral of $g$ over $[0,1-u]$ from above by the pure power law, all contributions from levels $`l\ge X_+`$ are included if $`y\ge1/D`$. On this part $`\sigma(l)/u\le\theta l^{-1/s}`$, so we may subtract $u$ times the displayed correction from the pure power upper bound. The check evaluates $y-y^p/p$ at the upper endpoint of $y$ in each interval and adds the correction only when the lower endpoint of $y$ exceeds $1/D$.

In the three factors of $T$ keep terms through first order in $g$. The term from $F(z)$ has weight $(u-z)(1-u/2+3z/2)$. Its average on $[0,x]$ is at least $u/2$ for every $`x\le u`$. Indeed, the average is a concave quadratic in $x$ with endpoint values $u(1-u/2),u/2$. This term is therefore at least $uC/2$. The linear terms from the two remaining factors carry the following weight for $`y\in[1-u,1]`$.

$$
 1-y+\int_{1-u}^y(2y-z)dz\ \ge\ W_0:=1+(1-u)^2/2-(3-2u)^2/6
$$

Thus $`\int_0^u T\ge u^2/2+uC/2+uB_0(W_0)_+`$. In (8) of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md) set $`B_{\rm extra}=B_0`$ and replace $(1-u/2)uX$ in the numerator by $`uX+2B_0(W_0)_+`$.

## 4. Lower bounds on the level integral and interval verification

Use the partition and quantities $`w_i,y_i,H_0,N_{\mathrm{int}},N_{36}`$ defined in §6 of the [earlier terminal check](README.en.md). Include the improvements in Sections 2–3 when computing $`y_i`$. Evaluate $`q_+`$ at each cell's left endpoint and $`R_l`$ at its right endpoint. The earlier $`N_{36}`$ still bounds the negative term in magnitude above level $36$.

For the integral over high levels use the two bounds $`45/98\le s_*<79/172`$ as appropriate. For $`l\ge36`$ we have $`t_l\le0.001u,\ m_l\le A+0.01`$, so (9) gives

$$
 G_l(\sqrt l)\ge c_0\sqrt l,\qquad c_0=0.999(1+2u^2)/(A+0.01).
$$

The magnitude of the negative term in $`Y_l`$ is at most $`N_{\mathrm{int}}+(l-36)N_{36}`$. We thus obtain the following lower bound for $`\int_1^\infty l^{-1/s_*}Y_l\,dl`$.

$$
 \begin{aligned}
 T_*={}&\sum_i w_i\big(y_i-0.014(y_i)_+\big)
 +\frac{90}{61}36^{-61/90}c_0\\
 &-\frac{79}{93}36^{-93/79}N_{\mathrm{int}}
 -\left(\frac{79}{14}-\frac{79}{93}\right)36^{-14/79}N_{36}.
 \end{aligned}
$$

Let $`T_L`$ be the partial sum of the first term over cells with right endpoint at most $L$. Since $L$ is a cell endpoint, $`\int_1^L l^{-1/s_*}Y_l\,dl\ge T_L`$.

Set $`H_1=\min(0,\min_{l_i<X_+}y_i)`$. Each of the following expressions is a lower bound on $`\int_1^\infty (\sigma(l)/u)Y_l\,dl`$.

$$
 \begin{aligned}
 &\kappa H_0+t_0\min(0,T_*-K_- H_0),\\
 &\kappa H_1+t_0\min(0,T_*+(J-1)T_L-M_0 H_1).
 \end{aligned}
$$

The first expression uses the minimum of the prefix averages for $`\eta`$ as before. For the second, subtract the lower bound of Section 1 from $`\eta`$ and use the minimum over the cells together with the upper bound $`\kappa-tM_0`$ on the remaining mass. No monotonicity assumption on this remainder is needed. Use the larger of the two lower bounds.

The [checker](depth.cpp) divides the range of $u$ into 128 equal intervals and recursively bisects subject to

$$
  M_0/(8K)\le\kappa/K\le1-(1-\theta)\tau_+
$$

All 3,476 boxes give $S(u)/u>0.0000729$, contradicting stationarity. For unbounded profiles and $u=1$ use §6 of the [earlier terminal check](README.en.md). In particular, in the approximation that scales the terminal location by $`\xi`$, the location $v$ also scales by $`\xi`$, leaving $F(v)$ unchanged.

This excludes $`d\ge0.39`$. The calculation alone leaves open the possibility of other stationary points with $d<0.39$.

Run the check from the repository root under the [same arithmetic conditions](README.en.md).

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/far/depth.cpp /Fe:current-depth.exe
.\current-depth.exe
~~~
