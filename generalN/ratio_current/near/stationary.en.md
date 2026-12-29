# Local exclusion of first-order stationary points with positive values

**English** · [日本語](stationary.md) · [Appendix index](../../../APPENDICES.md)

[Notation and comparison theorem](README.en.md) · [Interval checks](verify.py) · [Verification record](results.txt)

The [earlier local theorem](../../ratio_swell/global/README.en.md) covers $`s\le.0015`$. Here we assume $`.0015\le s\le.007`$. By the [main comparison](README.en.md), a stationary point needs no endpoint replacements and satisfies $`H[\widetilde F]>0`$. Holding $`\mu,h`$ fixed, define $`f(v)=H[F_*\sqrt{1+v h}]`$. For $`0\le v\le s`$, the profile normalized at the endpoint is admissible. The [first-order condition for interpolation of squared amplitudes](../../ratio_reef/comparison/stationary.en.md) gives

$$
 0\ge f'(s)-\frac{3h(1)}{2(1+s h(1))}f(s)
 \ge f'(s)-\theta f(s),\qquad \theta=\frac{1.5}{1+s}.
$$

The last inequality follows from $f(s)>0$ and $`h(1)\le1`$. Hence

$$
 0\ge \frac{f'(s)-\theta f(s)}{s(1-\theta s)}
 =\frac Js+\rho\, q(s)+\frac{s(1+s)}{1-.5s}\,q'(s),\qquad
 \rho=2+\frac{1.5s}{1-.5s}.
 \tag{1}
$$

## 1. Retaining a favorable part of the three-factor term

Using the notation of the main comparison, put $`\mu_f=\mu(r\notin[.63,.70])`$. Consider $`\kappa_0`$, obtained by setting $`h_3`$ in the three-factor term. The region of $H$ where $-W$ is negative makes a favorable contribution. Consider the subregion

$$
 0<x<h_0=1/128,\quad d,v\le.63,\quad .70\le d+v\le.98
$$

Writing $y=x+d$ gives $x<v<1-y$, so this region belongs to the integral remaining after we cancel the common part of the antiderivatives for $W$. Since $`d,v\ge.07`$, we have $`y>h_0`$. Set $`P_*=F_*^2`$ and $`p=P_*(h_0)`$. The [decrease of the principal solution](../../ratio_reef/comparison/prefix.en.md) gives

$$
 \Delta z\ge\frac{P_*(x)-p}{A+h_0p/(1-2\beta)}.
$$

For this inequality we need only the upper bound on the row sum from $x$ to $`h_0`$ and monotone decrease in the weak sense from there to $y$. We have $`F_*(d)F_*(v)\ge F_*(.49)^2>1.1`$, and the average of $2v+d$ on the symmetric domain is at least $1.05$. The magnitude of the negative mass is therefore bounded below by

$$
 1.1\cdot1.05\cdot\frac{.56^2-.28^2}{2}
 \frac{h_0 p^2(1/(1-4\beta)-2/(1-2\beta)+1)}
 {(A+h_0p/(1-2\beta))^2}>.19 .
$$

The two largest arguments straddle every step in $[.63,.70]$, so $`h_1-h_2`$ differs from $`2\ell-1`$ by at most $`\mu_f`$. Its square is at least $`(2\ell-1)^2-2\mu_f`$. Since $`-\kappa_0\ge(h_1-h_2)^2/(8\cdot1.07)`$, we may add the following correction to the loss in equation (3) of the main comparison.

$$
 -.022\sigma_i\sigma_j+.044\mathbf1_{i\notin[.63,.70]}.
$$

If the lower bound for the square is negative, the averaged correction only increases the loss and remains valid.

## 2. Upper bound for $q'(s)$

Let $V=sM$. Use a bar to denote the expectation of each coefficient in the main comparison, for example $`\bar B=\mathbb E B_i,\ \bar d=\mathbb E |d_i|,\ \bar c=\mathbb E |c_i|,\ \bar\kappa=\mathbb E\kappa_i`$. Taking the third derivative of the product of the three factors gives

$$
 |\kappa'|\le \frac{4.125(1.07)^{3/2}}{6(.93)^3}<1.1,\qquad |j'|<.586 .
$$

When $`h_3=0`$, differentiating the denominator in the main comparison gives $`|\kappa_0'|\le .16M^2`$. Indeed, $`(1+1.07/.93)/(16\cdot.93^2)<.16`$. To restore the smallest argument, put $`g(s)=\sqrt{(1+s h_1)(1+s h_2)/(1+s h_3)}`$. Then $`\partial_{h_3}\kappa=(g(s)-1)/(2s)`$, so $`\left|\partial_s\partial_{h_3}\kappa\right|\le\sup |g''|/4`$. Since $`|g''|\le2.75\cdot1.07/.93^{5/2}`$, this is at most $1.3$. Consequently,

$$
 |q_{\rm dir}'|\le5.38\left(.16 M^2+1.3\delta\right).
$$

Differentiate the expression for $`R_2`$ in the main comparison. Using $`|h-a_h|\le1,\ |\kappa|\le.635`$ yields

$$
 \|R_2'\|_*\le B'=7.41\cdot1.1+
 2.92\left(\frac{1.07\cdot.586+.532\cdot.635}{.93}
 +\frac{.532\cdot.635\cdot1.07+\bar c}{.93^2}\right).
$$

Set $`N_0=\bar m+\bar e`$, so that $`\|w\|_{\mathcal L}\le N_0`$. The identity $`w'=-(\mathcal L+s\mathcal L_h)^{-1}\mathcal L_h w`$ gives $`\|w'\|_{\mathcal L}\le MN_0/(1-V)`$. Since $`s\le.007`$, we obtain $`\|\widetilde U'\|_{\mathcal L\to *}\le .715\cdot1.007^{3/2}(1.5/.993)M\le1.25 M`$. The coefficient multiplying $w'$ satisfies

$$
 \|R+sR_2-2\widetilde U w\|_*\le
 \bar r+s\bar B+2.24 V\bar m+1.6\bar e=:T_0.
$$

Differentiating the quotient and remainder terms in equation (1) of the main comparison now gives

$$
\begin{aligned}
 |q'|\le{}&
 5.38(.16M^2+1.3\delta)+
 \bar d\left(\frac{.532\bar\kappa+.586s}{1-V}
 +\frac{M(\bar c+.532s\bar\kappa)}{(1-V)^2}\right)\\
 &+(\bar B+s B')N_0+1.25 M N_0^2+\frac{T_0 M N_0}{1-V}.
\end{aligned}
$$

The inequality $`1+s h\ge.993`$ and the absolute integral and operator norm bounds in the main comparison justify differentiation under the integral and through the operators.

## 3. Testing the stationary condition

The upper bound is a sum of products of expectations, so we can use the same average over two coordinates as in (3) of the main comparison. For $`s\in[h,S]`$, multiply the corrected expression in (3) by the interval $[2,2+1.5S/(1-.5S)]$ and add the derivative bound above multiplied by $S(1+S)/(1-.5S)$. Symmetrize the result and allocate the sensitivity as in §4 of the main comparison, this time using a cap of $2.5$ on each side. The [verification record](results.txt) shows that the right-hand side of (1) exceeds $.003$ on every interval, contradicting the necessary condition for stationarity.
