# Nonconstant stationary profiles satisfy $a>1/100$ and $v/u>1/8$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md)

[Interval check](check.cpp) · [Output](check.txt) · [Earlier bounds](../../ratio_reef/stationary/far.en.md)

Let $`b=b_*`$ and $F(1)=1$. Define the first switch $a$, the end of the nonconstant region $u$ and the location $v$ determined by the leading coefficient at the origin by

$$
 a=\sup\{y:\alpha=b\ \text{a.e. on }(0,y)\},\quad
 u=\sup\{x:F(x)>1\},\quad
 v=\big(\lim_{x\downarrow0}x^bF(x)\big)^{1/b}
$$

Regardless of the sign of $H$, every nonconstant first-order stationary point satisfies

$$
 \boxed{a>1/100,\qquad v/u>1/8,\qquad
 \log F(v)\le b\log(u/v)<0.478}
$$

The last inequality uses $`b<0.229635,\ \log 8<2.08`$. Summing the exponential series through degree 10 verifies $`\exp(2.08)>8`$. Throughout we allow any number of switches. We use the earlier bounds $`a>1/1024,\ v/u>0.045`$.

The lower bound on the ratio also sharpens the [stationary moment estimates](../../ratio_swell/stationary/moments.en.md) to

$$
 k>0.106u,\qquad V_1>1.19u,\qquad V_4>0.93u
$$

Indeed, $`P(x)\ge(v/x)^{45/98}`$ for $`x\le v`$, so integration gives $k/u>45/424$ and $`V_j/u>(2025/1696)j^{-8/45}`$ for $j=1,4$. We used $4^8(0.78)^{45}<1$.

## 1. Monotonicity of the linear part of the adjoint equation

Use the [notation for variations](../../ratio_swell/global/hessian.en.md). Let $`P=F^2,\ A=\int P=1+k,\ C=I/A`$ and let $`\mathcal R`$ denote reflection. Write $`\beta=0.23,\ s=2\beta,\ p=1-\beta,\ r=1-s,\ h=1-2s`$. We claim that

$$
 f=T+2e-\mathcal Re-C\mathcal RP
$$

is nonincreasing for every admissible profile.

Set $d=1-x$ and $`H_1(d)=\int_0^1 yF(y)F(|y-d|)dy`$. Interchanging $`y\leftrightarrow d-y`$ for $y<d$ yields $`T-\mathcal Re=F(d)H_1(d)`$. Moreover,

$$
 H_1(d)\le \frac{d^{2p}}{2p^2}+\frac{x^p}p-\frac{x^{p+1}}{p+1}<1 .
$$

The first term follows from symmetry for $y<d$, the bound $`F(y)\le y^{-\beta}`$ and the inequality for the average of a product of oppositely ordered monotone functions. For $y=d+t$ we use $`yF(y)\le y^p\le 1-p(x-t)`$. The function `static_checks` verifies the last inequality by dividing the range of $x$ into 256 equal intervals.

The function $yF(y)$ is absolutely continuous and vanishes at the origin. Shifting the integration variable to $y-d$ and differentiating gives

$$
 \partial_x H_1(1-x)=F(x)-\int_0^1(1-\alpha(y))F(y)F(|y-d|)dy\le F(x)-1 .
$$

Likewise $`e\ge-x^{2-3\beta}/(2p^2)`$ and

$$
 e'(x)=-\alpha(x)e(x)/x-F(x)\int_0^1(1-\alpha(|y-x|))F(y)F(|y-x|)dy
 \le -0.575 F(x).
$$

Absolute continuity on compact subintervals of the interior and almost-everywhere derivative formulas suffice. Integrable products of terms of the form $`y^{-\beta}`$ and $`|y-d|^{-\beta}`$ control differentiation under the integral. The [distribution comparison](../../ratio_swell/stationary/origin.en.md) gives $`I\ge 0.5+0.525k`$, hence $`2C\ge1`$. The factor $`H_1(d)-2CF(d)`$ multiplying the derivative of $F(d)$ is nonpositive. Since $`1-1/F(x)\le1-x^\beta\le d\le1/F(d)`$,

$$
 f'\le -1.15 F(x)+F(d)(F(x)-1)\le -0.15 F(x).
$$

## 2. Means and variances on the initial interval

For now assume $`1/1024<a\le 1/100`$. Set $`M=F(a),\ X=M^2,\ j=P\mathbf1_{x<a},\ p_i=\int_0^a F^i=aM^i/(1-ib)`$. Let $L$ be the Laplacian with distance kernel $P$ and $`L_0`$ the Laplacian with kernel $`P(\max(x,y))`$. Take the mean-zero solutions of

$$
 Lz=P-A,\quad Lw=j-p_2,\qquad L_0z_0=P-A,\quad L_0w_0=j-p_2 .
$$

Write $`Z=z-z(1),\ W_0=w_0+p_2,\ Z_0=z_0+k`$. By Sections 1–2 of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md), the solutions are nonincreasing. For any nonincreasing test function, replacing $z,w$ by $`z_0,w_0`$ cannot decrease the inner products with that function. We can further reduce the kernel to 1. The endpoint bounds are $`-z(1)\le k,\ -w(1)\le p_2,\ z_0(1)=-k,\ w_0(1)=-p_2`$. Consequently,

$$
 \int_0^a Z^2\le \int_0^a Z_0^2,\qquad
 \int_0^a F Z\le \int_0^a F Z_0,\qquad
 \int_0^a Z_0\le p_2-a,\quad \int_0^a W_0\le p_2 .
$$

Use $`(Z+Z_0)\mathbf1_{x<a}`$ as the test function in the first inequality.

With $`\mathcal Jg=g-x^{-1}\int_0^x g,\ m_0=xP(x)+\int_x^1P`$ we have $`\mathcal J L_0g=m_0\mathcal Jg`$. On $(0,a)$, $`\int(\mathcal Jg)(\mathcal Ji)=\int gi-a^{-1}\int g\int i`$. Here $`m_0`$ is nonincreasing and $`m_0(a)\ge E:=\max(1,A-aXs/r)`$. On the initial interval $`\mathcal Jz_0=\mathcal Jw_0=\mathcal JP/m_0`$ and $`\mathcal JF\,\mathcal JP\ge0`$. Hence

$$
 \begin{aligned}
 D_3&=p_3/E+(1-1/E)p_1p_2/a,\\
 \int_0^a F Z &\le D_3-p_1,\quad \int_0^a F W_0\le D_3,\\
 \int_0^a Z^2&\le (p_2-a)^2/a+(p_4-p_2^2/a)/E^2=:D_4.
 \end{aligned}
$$

In particular, $`\int_0^a(F-M)W_0\le D_3-Mp_2`$ follows because the covariance is unchanged and the mean is $`p_1/a-M\ge0`$.

Set $`V_1=\int(P-1)^2,\ q(l)=\int(P-l)_+`$. Equation (4) of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md) and $`q(l)\le k l^{-r/s}`$ give

$$
 \|z\|_2^2\le\|z_0\|_2^2\le
 \min\left\{V_1-k^2,\ \frac{V_1}{A^2}
 +k^2\left(\frac{1.5(A^2+A+1)}{A^2}-1\right)\right\}=:N.
$$

Indeed, use $`1/(A-q)^3\le[1+(A^3-1)q/k]/A^3`$, $`\int_1^\infty q=V_1/2,\ \int_1^\infty q^2\le k^2s/(2r-s)<0.75k^2`$. Thus $`\|Z\|_2^2\le N+k^2=:N_+`$. For this and the preceding comparisons one may truncate $F$ from above and pass to the limit using $L^2$ convergence of $P$.

## 3. Upper bound on the sensitivity

Use (2) of the [initial-interval variation](../../ratio_swell/stationary/prefix.en.md), denoting its solution $v$ here by $w$. Let $U$ be the Laplacian with kernel $W$ and $`L_j`$ the Laplacian with distance kernel $j$. We have $`L\lambda=f-2Uz`$ and Section 1 shows that $L^{-1}f$ is nonincreasing. Hence $`\langle L^{-1}f,L_j z\rangle\ge0`$. Applying the bound $0.82$ from §3 of the [mixed-term estimate](../../ratio_swell/global/hessian.en.md) to the remaining term gives

$$
 -2\langle\lambda,L_jz\rangle
 \le 4(0.82)\sqrt N\,\|L_j z\|_2
 \le 4(0.82)(1.415)\,p_2\sqrt{ND_4}.
$$

The last step uses (3) of the [initial-interval variation](../../ratio_swell/stationary/prefix.en.md) with $`\|\Delta_dz\|_2^2\le D_4`$.

On the other hand the endpoint identity for $w$ gives

$$
 \begin{aligned}
 2\langle T,w-w(1)\rangle+2\langle2e-\mathcal Re,w\rangle
 &=2\langle f,w\rangle+2Cp_2\\
 &\le2\langle f+C,W_0\rangle
 \le 4J D_3+2(B+1.02p_1)p_2 .
 \end{aligned}
$$

Indeed, for $`x\le a`$ we have $`T(x)\le(1-a)^{-\beta}(1+a)p_1`$, $`e(x)\le JF(x),\ -e(1-x)\le B`$. Using $`f(x)\le f(a)`$ for $x>a$ gives $`f+C\le 2J[M+(F-M)_+]+B+1.02p_1`$ everywhere. We used the last mean comparison in Section 2 and $`\int W_0=p_2`$.

For derivatives of the weights alone, §3 of the [same proof](../../ratio_swell/stationary/prefix.en.md) gives

$$
 \begin{aligned}
 \dot B&\le1.01p_1,\\
 \langle\dot T,Z\rangle&\le [1.3/(1-a)+1.3(1+3a^p)]kp_1,\\
 \langle2\dot e-\mathcal R\dot e,z\rangle&\le 2J(D_3-p_1)+kp_1+
 a^p p_1(2p_3+1.01kp_1)+1.5a p_1\sqrt{N_+(V_1+2k+1)},\\
 -\dot Q(z,z)&\le [1.3(2k/(1-a))^2a+(1+3a^p)N_+a^p/p]p_1 .
 \end{aligned}
$$

Here we took $`F(1-a)\le1.01`$ and $`1+a+2a^p\le 1+3a^p`$. In the term of $`\dot e`$ for $y<a$ we use $`Z(1-y)\le k/(1-y)`$ and

$$
 \int_0^a\frac{F(y)}{1-y}dy
 \le p_1+\frac{1}{1-a}\int_0^a yF(y)\,dy
 \le p_1(1+a/(2(1-a)))\le1.01p_1
$$

The last short-distance term bounds $`3\|P\|_2\|Z\|_2\int_0^a dF(d)\,dd`$ from above, again using $`\int_0^a dF(d)\,dd\le ap_1/2`$.

## 4. Lower bound on the quadratic term

Set $`D=A+a(X/r-1),\ D_1=A+a(0.536X-0.1)`$. Since $`m_L(t)\le A+\int_0^t(P-1)`$, the row sum is bounded above by $D$ for $`t\le a`$ and by $`D_1`$ for $`t\le a/10`$. For $x<a<y<1-x$, the [decrement estimate](../../ratio_swell/stationary/terminal.en.md) (2) gives

$$
 (z(x)-z(y))(w(x)-w(y))\ge
 \frac{P(x)(P(x)-X)}{D^2}
 +(D_1^{-2}-D^{-2})(P(x)-10^{2b}X)_+^2 .
$$

Indeed, the respective bounds $`(P(x)-X)/D,\ P(x)/D`$ on the two differences each admit the same additional term $`(D_1^{-1}-D^{-1})(P(x)-10^{2b}X)_+`$. For $w$ we include the jump in $j$.

On this region $`W\ge0`$ and

$$
 \int_a^{1-x}W(x,y)dy\ge I-2Jp_1-4x-x^p .
$$

The full row integral of the first term $F(d)G(d,1-x-d)$ is at least $(1-x)^3I$. The part removed for $d<a-x$ is at most $`2Jp_1`$ by $`G\le2J`$. The part removed for $d>1-2x$ is at most $1.5x^{1+p}$ by $`F(d),F(t+d)\le1.01`$ and $`2t+d\le1+x`$. Since $3I<3.4$, the bound $4x$ covers both the loss from rescaling and the right endpoint loss. Even over a full row, the second term is at most $`x^p(2a/r+1/(1+r))/p\le x^p`$.

The integrals of the two weights $`P(P-X),\ (P-10^{2b}X)_+^2`$ are at least $aX^2$ times $L=1/0.0816-1/r$ and $7.8$, respectively. For the latter use $10^{-0.0816}(1/0.0816-2/r+1)>7.8$. For either weight, the weighted mean of $`x^\nu`$ divided by $`a^\nu`$ is bounded above by

$$
 \frac{1/(h+\nu)-1/(1-2\cdot0.2296+\nu)}
 {\min(L,1/0.0816-2/r+1)}
$$

For the second weight rescale to $a/10$ before applying $`(P-X)^2\le P(P-X)`$. For $`\nu=1,p`$ the displayed bound is less than $0.1,0.15$, respectively. For the negative contribution we use the [previous estimate](../../ratio_swell/stationary/prefix.en.md) (4) with row-sum bound $D$. Together these give

$$
 \begin{aligned}
 Q(z,w)\ge{}&aX^2(I-2Jp_1-0.4a-0.15a^p)
 \big[(L-7.8)/D^2+7.8/D_1^2\big]\\
 &-1.18p_2[p_2+k(1-1/D)] .
 \end{aligned}
$$

## 5. The first check

In the sensitivity formula use $`2C(L_jz)(1)\le0`$ and $`B\le A/2,\ J\le0.5+\min(0.15u^2,k/2),\ I\ge0.5+0.525k`$. We have $`a\le a_+=\min(0.01,M^{-100/23}),\ u\le u_+=\min(1,a_+M^{109/25}/0.045)`$ because $`v=aM^{1/b},\ 1/b<109/25`$. As in §1 of the [earlier envelope argument](../../ratio_reef/stationary/far.en.md), integrate the bounds $X(a/x)^s$ for $x<a$ and $`\min(X,(u/x)^s)`$ for $`a\le x\le u`$ to obtain

$$
 \begin{aligned}
 k&\le k_+=\min(s/r,(s/r)[u_+(1-M^{-54/23})+a_+X]),\\
 V_1&\le\min\{11.5k,\ u_+(1/h-2/r+1)
 -(u_+M^{-100/23}-a_+)[X^2(1/h-1)-2X(1/r-1)]\}.
 \end{aligned}
$$

These envelopes are nondecreasing in $a,u$. After dividing the upper estimates from Sections 3–4 by $aM^4$, we can increase $a$ to $`a_+`$ at fixed $M,k$. As $E$ decreases, $`D_3/a`$ and $`D_4/a`$ increase. We verify positivity of the row lower bound in the positive contribution to the quadratic term. We use $b=0.23$ in $`p_i/a`$, except for the subtracted $`p_1`$ in $`D_3-p_1`$, where we use $0.2296$. The variance term $M^4[(1-4b)^{-1}-(1-2b)^{-2}]$ in $`D_4/a`$ is also nondecreasing in $b$.

The `first` routine in the [checker](check.cpp) bisects $`1\le M\le5,\ 0\le k/k_+\le1`$ and gives $S(a)/(aM^4)<-0.01004$ on all 3,620 boxes. We have $M<(1024)^{0.23}<5$. With this sign, stationarity would extend the pure power law beyond $a$. Hence $a>1/100$.

## 6. Using the initial interval to bound the terminal sensitivity

Suppose $`t=v/u\le\theta=1/8`$. Write $`s_*=2b,\ K=s/r,\ K_*=s_* /(1-s_*),\ \kappa=k/u`$. Let $U$ be the right endpoint of each interval for $u$. The condition $`100\theta U<1`$ contradicts $`v\ge a`$. For the remaining intervals set

$$
 X_+=(100\theta U)^s,\qquad \tau_l=l^{-r/s},\qquad \tau_+=X_+^{-r/s}
$$

Then $`P(1/100)=(100v)^{s_*}\le X_+`$. The distribution $`\sigma(l)=|\{P>l\}|`$ therefore satisfies

$$
 \sigma(l)/u=t l^{-1/s_*}+\eta(l),\qquad
 \eta(l)\ge0,\quad l^{1/s}\eta(l)\ \text{is nonincreasing},\quad
 \eta(l)=0\quad(l>X_+).
$$

Indeed, $`l^{1/s_*}\sigma(l)/u`$ is nonincreasing and equals $t$ for $`l>X_+`$. After subtracting $t$, multiplication by $`l^{1/s-1/s_*}`$ preserves this monotonicity.

Use (8)–(11) of the [terminal-point proof](../../ratio_swell/stationary/terminal.en.md) with $`m=\infty`$. Write $`f_0=\kappa/K`$. Stopping just before substitution of the lower bound on the left in (11) gives

$$
 \frac{S(u)}u\ge P_0+u\kappa^2(c+R_0/L_g)-R_0(1-u)\kappa+
 \int_1^\infty \frac{\sigma(l)}u Y_l\,dl .
$$

We improve two estimates for $`Y_l`$ in this formula.

1. Reduce $`t_l`$ in (9) to $`u l^{-1/s}\min(1,f_0/(1-\tau_l))`$. For $`l>X_+`$ take the smaller of this value and $`\theta u l^{-1/s}`$. Monotonicity of $`l^{1/s}\sigma(l)`$ gives $`k\ge \sigma(l)l^{1/s}K(1-\tau_l)`$. To the left of the actual location $`\sigma(l)`$ we have $`P(y)\le l(\sigma(l)/y)^s`$, so the improved value also applies to the row-sum bound $`m_l=A+\min(k,t_l(l/r-1))`$. We keep the smaller, previous value of $`\rho_l`$. The check evaluates $`f_0/(1-\tau_l)`$ at each cell's left endpoint and omits this candidate when the denominator vanishes.
2. Raise $`d_l`$ in (10) to

$$
 d_l=A-\min\{k\tau_l,\ uK[\tau_l-(1-\theta)\min(\tau_l,\tau_+)]\}
$$

For $`\int_l^\infty \sigma`$ this combines the previous upper bound with one obtained by using $`\sigma/u\le l^{-1/s},\ \theta l^{-1/s}`$ to the left and right of $`X_+`$, respectively. At $l=1$ we also obtain $`f_0\le1-(1-\theta)\tau_+`$.

Let the cell endpoints be $`l_i=(1+i/128)^2,\ i=0,\ldots,640`$ and put $`w_i=\int_{l_i}^{l_{i+1}}l^{-1/s}dl`$. Compute a lower bound $`y_i`$ for $`Y_l`$ on each cell. For the integral of $G'$ use a lower bound through the preceding cell. For $`N_l`$ use an upper bound through the current cell. The key quantity is

$$
 H_0=\min\left(0,\ \min_{l_i<X_+}\frac{\sum_{j=0}^{i}w_jy_j}{\sum_{j=0}^{i}w_j}\right).
$$

This yields $`\int\eta Y\ge (\kappa-tK_*)H_0`$. To see this, decompose the nonnegative nonincreasing function $`l^{1/s}\eta(l)`$ into a superposition of indicators of initial intervals. With $`y_i`$ constant within each cell, an average ending partway through a cell lies between the averages at its endpoints. Including the right endpoint therefore still gives a lower bound even when $`X_+`$ lies inside the cell.

For the pure power contribution use the following bound $`T_*\le\int_1^\infty l^{-1/s_*}Y_l\,dl`$. Let $`N_{\mathrm{int}}`$ bound $`\int_1^{36}N_l\,dl`$ from above and let $`N_{36}`$ be the earlier formula's upper bound on $`N_l`$ for $`l\ge36`$.

$$
 T_*=\sum_i w_i(y_i-0.014(y_i)_+)
 -K\tau_{36}N_{\mathrm{int}}
 -N_{36}(s/h-K)36^{-h/s}.
$$

Since $`s_*\ge45/98`$, on $`1\le l\le36`$ we have $`0.986<36^{-4/1035}\le l^{1/s-1/s_*}\le1`$. The last two terms integrate $`Y_l\ge-N_{\mathrm{int}}-(l-36)N_{36}`$ over the tail $l>36$ with the power weight. Combining the bounds gives

$$
 \int_1^\infty (\sigma/u)Y_l\,dl
 \ge\kappa H_0+\theta\min(0,T_*-(45/53)H_0).
$$

Here we used $`K_*\ge45/53`$ and $`H_0\le0`$.

For unbounded profiles follow the [limiting argument for unbounded profiles](../../ratio_swell/stationary/moments.en.md). Specifically, truncate $F$ at height $n$, bound the integrals in (9) and (10) with the $`m=\infty`$ estimates and pass to the limit before decomposing the distribution. Dominated convergence applies since $`\sigma(l)\le u l^{-1/s}`$ and $`|Y_l|=O(l)`$. For $u=1$ use $`F(\min(x/\xi,1))`$ with $`\xi\uparrow1`$. Since $a>1/100$, the initial interval still contains $1/100$ for $`\xi`$ sufficiently close to 1, and the ratio $v/u$ is unchanged.

The `terminal` routine splits the range of $u$ into 128 equal intervals and further bisects in $`u,f_0`$. All 1,152 boxes give $S(u)/u>0.000270$, contradicting $`S(u)\le0`$ for a nonconstant stationary point. Use the left limit in this inequality when $u=1$. This proves $v/u>1/8$.

## 7. Replacing the first hundredth by a pure power law when $`H\le0`$, without stationarity

Let $`H[F]\le0`$ at $`b=b_*`$. First apply the [right endpoint lemma](../../ratio_peak/stationary/tail.en.md) to replace $F$ by the profile $G$ that is constant at 1 on $[0.998,1]$ and keeps the exponent unchanged to the left. For $`\tau=\log F(0.998)`$,

$$
 H[G]\le e^{-3\tau}H[F]-(1-e^{-3\tau})\,2/1155\le0 .
$$

Take $`\delta=1/1024,\ R=1/100`$. The [short-distance check](../short/README.en.md) gives $`Z_b(\delta)=\delta^{2b}G(\delta)^2>0.56`$. Distinguish $`Z_b`$ from the solution difference $Z$. Changing the larger test exponent $203/884$ to $b$ cannot decrease $`Z_b(\delta)`$.

Let $`G_y`$ be the profile obtained by replacing the exponent by $b$ only on $(0,y)$. For $`y\le\delta`$,

$$
 G_y(y)=G(y)\ge G(\delta)>\sqrt{0.56}\,1024^{0.2296}>1/0.299.
$$

The last row of the table in §3 of the [earlier short-distance estimate](../../ratio_swell/stationary/window.en.md) holds for $`0.2284\le b\le0.230`$ and requires only the amplitude condition. It gives $`S_{G_y}(y)<-0.28\,yG(y)^4`$.

For $`\delta\le y\le R`$, monotonicity of $`Z_b(y)=y^{2b}G(y)^2`$ gives

$$
 v_y=yG(y)^{1/b}=Z_b(y)^{1/(2b)} >0.56^{625/287}>0.282 .
$$

One can verify the two decimal comparisons by checking $`0.56^{625}\cdot1024^{287}\cdot0.299^{1250}>1`$ and $0.56^{625}>0.282^{287}$. Since $`u_y=\sup\{x:G_y(x)>1\}\le1`$, we have $`v_y/u_y>0.045`$. Sections 1–5 used stationarity only to obtain the known lower bounds on the initial interval length and the ratio, and again after establishing the sensitivity sign. For $`G_y`$ we may read $a$ as $y$ and directly use $`M=G(y)\le1024^{0.23}<5`$ and the ratio above. The point $y$ need not be the first switch. Thus $`S_{G_y}(y)<-0.01\,yG(y)^4`$.

Integrating the [derivative for replacement of the initial segment](../../ratio_peak/stationary/README.en.md) gives

$$
 \boxed{H[G_R]\le H[G]-0.01\int_0^R(b-\alpha_G(y))G(y)^4\,dy\le0.}
$$

If $H[F]<0$ initially, or if the exponent changes on a set of positive measure at either end, then $`H[G_R]<0`$. Thus to prove nonnegativity for all profiles it suffices to consider those with a pure power law on the first $1/100$ and a constant value on the last $1/500$. The replacement preserves $`Z_b(R)>0.56`$.

The same replacements work for $`H[F]\le10^{-4}`$ and preserve $`H[G_R]\le10^{-4}`$. The right endpoint inequality gives $`H[G]\le10^{-4}`$, satisfying the hypothesis of the [short-distance check](../short/README.en.md). In particular, after replacement $`Z_b(R)=Z_b(\delta)>0.561`$. If this value is at most $0.66$, we also have $`Z_b(1/4)-Z_b(R)<0.114`$.

## Verification

Run these commands from the repository root with MSVC. Use the same interval arithmetic and rounding conditions as in the [earlier checks](../../ratio_swell/stationary/README.en.md). The checker verifies upper bounds on square roots by squaring them. An earlier version of `main` with its final lines omitted triggers warning C4715. The program never calls that function.

~~~powershell
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/far/check.cpp /Fe:current-far.exe
.\current-far.exe
~~~

These exclusions alone leave open the possibility of stationary profiles other than the single-breakpoint candidate in the region $a>1/100$, $v/u>1/8$.
