# Sensitivity margins and interval averages from a moving center

**English** · [日本語](density.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

[Main text](README.en.md) · [Second variation](hessian.en.md) · [Check](verify.py)

## 1. Density and normalization of the reference profile

Let $`P=F^2,\ A=\int P,\ C=I/A,\ z_1=z(1)`$. Set $`S_F(r)=DH_F[\mathbf1_{x<r}]`$ and $`D_F=S_F'`$. Here $`C`$ denotes a coefficient. Write $`w=d+t,\ \Delta_d v(x)=v(x)-v(x+d),\ Y(x)=2z(x)-z(1-x)`$. The [sensitivity formula](../../ratio_crest/sensitivity/README.en.md) (2) reads

$$
 \begin{aligned}
 R(d,t)&=\int_0^{1-w}(\Delta_d z)^2dx-\int_t^{1-d}(\Delta_d z)^2dx,\\
 J(d,t)&=F(d)F(t)F(w)\big[(2t+d)\{z(1-d)-z_1-R(d,t)\}+d\{Y(t)-Y(w)\}\big],\\
 D_F(r)&=F(1)F(r)F(1-r)+2P(r)\left[\lambda(r)-C(z(1-r)-1-z_1)
       -\int_0^{1-r}\Delta_rz\,\Delta_r\lambda\,dx\right]\\
 &\quad+\int_0^{1-r}\{J(r,t)+J(t,r)\}dt+\int_0^r J(d,r-d)dd .
 \end{aligned}\tag{1}
$$

We call the last three integrals the integrals with $`d,t,w`$ held fixed, respectively.

Take $`b=b_*,u=u_*`$ and $`C_0=u^{-b}`$. The [existing table of lower bounds](../../ratio_crest/sensitivity/density.csv) applies to the trial density $`D_0`$ at $`C_0F_*=\min(x,u)^{-b}`$. The true density is $`C_0^3 D_{F_*}`$. To obtain the trial density from (1), replace only $`z,z_1,\lambda`$ by $`v,v(1),l`$. The mean has yet to be subtracted from $`v`$, while $`l`$ has mean zero. By §§1–2 of the [error estimates](../../ratio_crest/sensitivity/constants.en.md), on every interval $`E`$ we have

$$
 \left|\int_E (D_0-C_0^3D_{F_*})\right|<0.00003,\qquad C_0^3<1.324 .
$$

Set $`N=8192`$ and let $`a_j`$ denote the integer in the lower column of cell $`j`$ in the table. Then $`a_j/2^{18}`$ bounds $`D_0`$ from below throughout that cell. Cell 5457 contains $`u`$ and satisfies $`a_j>0`$. Also, $`S_{F_*}(u)=0`$. Omit that cell and integrate the lower bounds successively to the left from 5456 and to the right from 5458. Divide each cumulative sum by $`2^{18}N`$, subtract the error above and divide by 1.324 to obtain a positive lower bound. Inside a cell use linear interpolation of the lower bounds at its endpoints. This yields the margin $`m`$ for each row of §3 of the [main text](README.en.md) for $`r\ge2/N`$.

## 2. The first two cells on the left

For $`0<r\le2/N`$, reevaluating the [cell trial solutions](../../ratio_crest/sensitivity/mesh.en.md) with the same coefficients gives

$$
 \begin{gathered}
 \|v\|_2<1.75,\qquad \|l\|_2<2.15,\qquad -1<v(1)<0,\\
 |v(1-r)|\le4,\qquad |v(r)|\le4+0.6r^{-2b_0},\qquad
 l(r)\le6+r^{-b_0}-0.6r^{-2b_0},\qquad b_0=0.22963485289499074
 \end{gathered}
$$

These bounds suffice. In (1), $`C<0.6`$ and $`6+3+4\cdot1.75\cdot2.15<25`$ bound the bracket above by $`25+r^{-b_0}-0.6r^{-2b_0}`$. Factor the fixed $`F(r)=r^{-b}`$ out of the triple product and estimate the remaining factors. In this section only we use $`F=C_0F_*`$.

- The integral of the weight containing $`2t+d`$ with $`d`$ fixed is bounded by $`1.21/0.77<1.58`$. Indeed, use $`F(x)\le C_0x^{-b}`$ and $`((t(t+d))^{1-b})'=(1-b)(2t+d)(t(t+d))^{-b}`$. With $`t`$ fixed add at most $`rA\le2r`$ to this bound. With $`w`$ fixed the bound is $`2rA\le4r`$. The total is less than $`3.2`$. We have $`|R|\le4\|v\|_2^2`$.
- For $`v(1-d)`$ with $`d`$ fixed the absolute value is at most 4. When the argument varies, the product of the two remaining $`F`$ factors has $`L^2`$ norm bounded by $`\|P\|_2<4`$ by Hölder's inequality. Including the coefficients, the sum of the weight norms for the two integrals is bounded by $`4(1+r)+8r<4.1`$.
- In $`Y=2v-v(1-\cdot)`$ the weights of the four terms with varying arguments are similarly bounded by $`8r+4+4r<4.1`$ in total. The two integrals multiplying the fixed $`Y(r)`$ have opposite signs and each has magnitude at most $`A\le2`$. Thus we can bound the combined contribution by $`2(12+1.2r^{-2b_0})`$.

Including $`1.21`$ from the first term of (1), the constant multiplying $`r^{-b}`$ satisfies

$$
 3.2(4\cdot1.75^2+1)+1.58\cdot4+4.1\cdot1.75+4.1\cdot3\cdot1.75+2\cdot12+1.21<120 .
$$

Hence

$$
 D_0(r)\le-1.2r^{-0.918}+5r^{-0.69}+50r^{-0.46}+120r^{-0.23}.
$$

Multiplication of the right side by $`r^{0.918}`$ gives an increasing function. Thus the primitive of the right side starting at 0 attains its maximum over $`[2^{-16},2/N]`$ at an endpoint. Both endpoint values are below $`-4.87`$, giving $`S_{F_*}<-3.60`$ even with the error of §1.

## 3. Integration from a moving center in the middle region

On $`0.54\le r\le0.70`$ we first show $`D_{F_*}(r)>1.15`$. Before normalization, $`P(r)<1.34,\ F(r)<1.16`$. Within this range take an interval with one endpoint at $`r`$ and length $`j=2\cdot10^{-10}`$. As in §2 of the [interval error estimate for the trial density](../../ratio_crest/sensitivity/constants.en.md), use primal, endpoint and adjoint errors $`\epsilon=2\cdot10^{-9},\epsilon_1=10^{-8},\eta=4\cdot10^{-7}`$, respectively. The integral error is bounded by

$$
 \begin{aligned}
 \sqrt j\big[&
 2\cdot1.34\{\eta+0.6(\epsilon+\epsilon_1\sqrt j)+4(2.1\eta+3\epsilon)\sqrt j\}\\
 &+3\cdot1.16\{2(4\epsilon+2\epsilon_1+68\epsilon)+24\epsilon\}\big]
 \end{aligned}
$$

To see that the rate bound also applies, use the log-odds transformation of §3 of the [same proof](../../ratio_crest/sensitivity/constants.en.md). At fixed arguments $`r^{-0.46},(1-r)^{-0.46}<2`$ and their sum is below 4. Even after increasing $`1.3`$ to $`1.34`$ in the final density estimate, the contributions are $`2\cdot1.34\cdot8\cdot10^6`$ from the product of differences, $`2\cdot1.34(4\cdot10^5+4000)`$ from fixed arguments, $`9\cdot10^6`$ from the three integrals and $`10^5`$ from the remainder. Thus the rate bound $`10^8`$ remains valid. The log-odds derivative is at most 5, so the true density varies by at most $`10^8\cdot5j=0.1`$ within the interval. From the minimum of the tabulated lower bounds subtract the integral error divided by $`j`$ and subtract 0.1. Dividing by 1.324 gives the required lower bound.

Next, for $`0.663\le c\le0.670`$ we have

$$
 \boxed{\displaystyle
 \frac{S_{F_*}(r)-S_{F_*}(c)}{r-c}>1.13
 \qquad(0.54\le r\le0.81,\ r\ne c).}\tag{2}
$$

Indeed, for $`r>0.70`$ put $`k=\lceil0.670N\rceil,\ j=\lfloor rN\rfloor`$. From $`c`$ to $`k/N`$ use the pointwise lower bound already established. On the rest, since $`a_j>0`$, we may drop the contribution of the trial density in the current cell and still obtain

$$
 \left\{\frac{\sum_{i=k}^{j-1}a_i}{2^{18}N}-0.00003\right\}/1.324
 \gt 1.13(j+1-k)/N
$$

as [checked for every cell](verify.py). This method retains the average from the center even when the density decreases on the right.

## 4. Change in density under variations of the middle region

From now on $`F(1)=1`$. Outside $`I_0=[a,c_1]=[0.54,0.81]`$ fix the local exponent at $`\alpha_*`$ and take $`\delta\le0.001`$. Consider $`r,s\in I_0`$ and the direction of differentiation $`h=h_s=\mathbf1_{x<s}-1/2`$. Use the bottom row of the table in §2 and the estimates of §5 of the [second variation](hessian.en.md). To shorten the notation, use the following numerical bounds for the constants.

$$
 \begin{gathered}
 A_-=1.55,\quad A_+=1.58,\quad q=0.77,\quad C_+=0.55,\\
 X=1.73,\quad Y_0=2.05,\quad D_z=3.70,\quad D_\lambda=26.6
 \end{gathered}
$$

Use $`X,Y_0`$ for the primal and adjoint solutions and $`D_z,D_\lambda`$ for their first responses, all in the $`L^2`$ norm. The last bound follows from $`20.15+1.72D_z<26.6`$. For $`x=r,1-r`$ we have

$$
 \begin{gathered}
 |z_1|\le w_0=0.57,\quad \|z-z_1\|_2\le Z_0=1.83,\quad |z(x)|\le v_0=0.60,\\
 P(r)\le P_0=1.11,\quad F(r)\le F_0=1.06,\quad F(1-r)\le F_1=1.35.
 \end{gathered}
$$

At the endpoint add $`0.001(2+2.5\cdot5.05/A_-)`$ to the reference value. Since $`z`$ is nonincreasing, its lower bound is $`z_1`$. For the upper bound use cells wholly contained in $`[0.16,0.19]`$, with total length exceeding $`0.029`$, on which the primal trial solution after mean subtraction is below $`0.47`$. Since $`x\ge0.19`$ this gives $`z(x)\le0.47+(2\cdot10^{-9}+0.001\cdot5.05)/\sqrt{0.029}`$. The last three upper bounds follow from $`F\le e^{0.001}F_*`$.

**Row weights.** For $`P(|x-y|)`$ as a function of $`y`$ the $`L^1,L^2`$ norms are bounded respectively by $`m=2.55,\ K=4.18`$. The first follows from $`2^{0.46}/0.54`$, the second from $`\sqrt2\cdot2.95`$. For $`W(x,y)`$ cancel the common range of integration to obtain

$$
 |W|\le F(|x-y|)|1-x-y|^q/q .
$$

Thus for the $`L^1,L^2`$ norms, respectively, we may use

$$
 \sqrt{m(c_1^{2.54}+(1-c_1)^{2.54})/2.54}/q< M=1.02,\quad
 \sqrt m\,c_1^q/q<U=1.79
$$

as bounds. Also, even taking absolute values inside the integrals, $`|T(r)|+2|e(r)|+|e(1-r)|`$ is at most $`T_0=2(F_0+F_1)/q`$. For $`T(r)`$ use the integral formula from §2 and for $`e(r)`$ use $`dF(d)\le1,\ \int F\le1/q`$.

**Solutions and derivatives in each row.** The diagonal coefficient of each row is at least $`A_-`$. The adjoint equation gives $`|\lambda(r)|\le\ell`$. For the bounds $`|z_h(x)|\le d_z,\ |(z_1)_h|\le d_1,\ |\lambda_h(r)|\le d_\lambda`$ we may use the constants

$$
 \begin{aligned}
 \ell&=(T_0+C_+F_1^2+2(Mv_0+UX)+K Y_0)/A_-,\\
 d_z&=(2P_0[1+w_0+2v_0(c_1-a)]+K D_z)/A_-,\\
 d_1&=2+2.5D_z/A_-,\\
 d_\lambda&=\{1.5T_0+3.5C_+F_1^2+
 2[1.5(Mv_0+UX)+Md_z+UD_z]+m\ell+K(Y_0+D_\lambda)\}/A_- .
 \end{aligned}
$$

Indeed, for the primal derivative alone we may subtract a constant and use $`-\mathbf1_{x>s}`$. We have $`|P_h(x)-A_h|\le 2P_0`$. The region $`|x-y|>s`$ has length at most $`c_1-a`$. Since $`z-z_1\ge0,\ \int(z-z_1)\le w_0,\ z(x)-z_1\le2v_0`$, the integral there of $`|\Delta z|`$ is at most $`w_0+2v_0(c_1-a)`$. For the remaining endpoint and adjoint terms keep the centered direction and apply the [derivative formulas](hessian.en.md) of §1 row by row. The bound for $`W_h`$ is 1.5 times the weight remaining after cancellation of the common range.

Since $`r>1/2`$, the intervals $`[0,1-r]`$ and $`[r,1]`$ are disjoint, giving $`\|\Delta_r z\|_2\le\sqrt2 X`$ and analogous estimates for the other differences. Hence the absolute derivative of the terms of (1) outside the three integrals is bounded by

$$
 L_0=1.5 F_0 F_1+2P_0\{\ell+d_\lambda+
 C_+[3.5(1+v_0+w_0)+d_z+d_1]+2(XY_0+D_zY_0+X D_\lambda)\}
$$

The first term includes the derivative of the endpoint factor $`F(1)`$.

## 5. Derivatives of the three integrals

Factor out the fixed $`F(r)`$. For the integral of the weight containing $`2t+d`$ use the following bounds with $`d,t,w`$ held fixed, respectively.

$$
 G_1=(1-a)^q/q,\quad
 G_2=(1+c_1F_0)G_1,\quad
 G_3=1.5c_1\{A_+-(1-c_1)\}.
$$

As in §2 use the primitive for the first two bounds. With $`t`$ fixed the excess is at most $`r\int_0^{1-r}F(d)F(d+r)\,dd`$. For the last bound use symmetry in $`d,t`$ to replace the coefficient by $`1.5r`$ and bound the integral of the product by $`\int_0^r P`$. When $`z(1-d)`$ varies, bound the sum of the $`L^2`$ norms of the weights by

$$
 T_2=(1+c_1)F_0\sqrt{A_+}+2c_1\sqrt{2^{0.92}/0.54}
$$

Indeed, splitting $`\int_0^r P(d)P(r-d)\,dd`$ into two halves gives the upper bound $`2(r/2)^{1-0.92}/0.54`$.

For $`Y(t)-Y(w)`$ the sum of integrals of the weights of the terms with fixed argument and the sum of the $`L^2`$ norms of the weights of the terms with variable argument are bounded respectively by

$$
 \begin{aligned}
 E_0&=F_0(1-a)^{1+q}/(1+q)+c_1 A_+/2,\\
 E_1&=2c_1F_0\sqrt{A_+}
     +F_0(1-a)^{q+1/2}/\sqrt{1+2q}+c_1^q\sqrt{A_+}
 \end{aligned}
$$

With $`d`$ fixed both arguments vary. With $`t`$ fixed use $`dF(d)\le d^q`$. With $`w`$ fixed use symmetry and $`dF(d)\le c_1^q`$.

After cancellation of the common range, $`R`$ is a difference of integrals over disjoint intervals. From $`0\le \Delta_d z(x)\le z(x)-z_1`$ we get $`|R|\le Z_0^2,\ |R_h|\le4Z_0D_z`$. Hence the sum of the derivatives of the three integrals has absolute value at most

$$
 \begin{aligned}
 L_1=F_0\big[&
 (G_1+G_2+G_3)\{1.5(w_0+Z_0^2)+d_1+4Z_0D_z\}\\
 &+(G_1+3E_0)(1.5v_0+d_z)+(T_2+3E_1)(1.5X+D_z)\big]
 \end{aligned}
$$

The [constant check](verify.py) gives $`L_0+L_1<960`$.

It suffices to take these derivatives in $`L^2`$ for the solutions and in the sense of interval integrals for the density. The row formulas hold almost everywhere. The bounds on absolute integrals above allow us to substitute the bounded velocity along the interpolation of exponents as an integral of $`h_s`$. After the normalization of §2 of the [main text](README.en.md), $`\widehat S(r)-\widehat S(c)`$ equals $`e^{-3n/2}\int_c^rD_F`$. Integrating along the interpolation from the reference profile and applying (2) gives

$$
 \frac{\widehat S(r)-\widehat S(c)}{r-c}
 \ge 1.13-960 e^{0.0015}\delta .
$$

This estimate holds however close $`r,c`$ are.
