# Row bounds on the quadratic form after reflection

**English** · [日本語](row.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Follow the notation of [§§1–4 of the earlier adjacent-ratio proof](../../general_coupling/ratio/README.en.md). Write $`n=N-1`$, $`a_j=f_j/f_n`$, $`k_j=a_j^2`$, $`s=2b`$ and $`t=1-b`$. Assume

$$
(j/(j+1))^b\le a_{j+1}/a_j\le1
$$

Then $`z_j=(j/n)^b a_j`$ is nondecreasing and $`0<z_j\le1`$.

## Row lemma

Take $`n\ge128`$, $`1\le p<n`$ and $`m=n-p+1`$. For every nonnegative nondecreasing sequence $`X_d`$,

$$
 \sum_{d=1}^{m-1} W_{p,p+d}X_d^2
 \le c\sum_{d=1}^{m-1} k_d X_d^2 .
 \tag{R}
$$

| Cap on $`b`$ | $`c`$ for $`n\ge128`$ | $`c`$ for $`n\ge8192`$ |
|---|---|---|
| $`11/50`$ | $`61/100`$ | $`607/1000`$ |
| $`9/40`$ | $`123/200`$ | $`61/100`$ |
| $`23/100`$ | $`31/50`$ | $`613/1000`$ |

Take $`b`$ equal to the cap in each row. For $`m\ge60`$ in the second column or $`m\ge2048`$ in the third, the right-hand side can also be multiplied by $`(m/n)^{2-b}`$. In particular, set $`X_d=F_p-F_{p+d}`$ and sum all rows to get $`Q(F,F)\le c\langle F,LF\rangle`$.

## Proof

Since $`X_d^2`$ is nondecreasing, it suffices to compare sums of weights on every suffix $`D\le d<m`$. Set $`x=d/m,\ y=j/m`$. Dropping the nonnegative term subtracted from $`W`$ and using $`z_{j+d}\le1`$ gives

$$
 \sum_{d=D}^{m-1} W_{p,p+d}
 \le (m/n)^{2-3b}
 \sum_{d=D}^{m-1}\frac1m\sum_{j=1}^{m-1-d}
 \frac{(2y+x)z_d z_j}{[xy(x+y)]^b}.
$$

If $`j<D`$, then $`z_j\le z_d`$ allows replacement of $`z_dz_j`$ by $`z_d^2`$. The triangle with $`j,d\ge D`$ is invariant under exchange, so pair $`j<d`$ with $`d<j`$ and apply

$$
 3(x+y)z_dz_j
 \le (2y+x)z_d^2+(2x+y)z_j^2+
 \frac{(x-y)^2}{4(2x+y)}z_d^2
$$

The difference between the two sides is $`[2(2x+y)z_j-3(x+y)z_d]^2/[4(2x+y)]`$. For $`j=d`$ no correction is needed. The coefficient of $`x^{-2b}z_d^2`$ in the uncorrected sum is

$$
 \frac{x^b}{m}\sum_{j=1}^{m-1-d}(2y+x)[y(x+y)]^{-b}
 \le x^b(1-x)^t/t .
$$

As in [equation (2) of the earlier proof](../../general_coupling/ratio/README.en.md), the summand changes direction only once, from decreasing to increasing. Use the integral of width $`1/m`$ to the left on the decreasing side and to the right on the increasing side, integrating from $`0`$ to $`1-x`$.

For the correction use $`2x+y\ge2x,\ x+y\ge x`$ and lower the starting index $`j`$ to $`1`$. Since $`(x-y)^2y^{-b}`$ is nonincreasing for $`0<y\le x`$, the additional contribution to this coefficient is at most

$$
 \frac1{8x}\int_0^{\min(x,1-x)}(x-y)^2 y^{-b}\,dy
 =x^{2-b} C(r),\qquad
 r=\min(1,(1-x)/x),\qquad
 C(r)=\frac{r^t}{8}\left(\frac1t-\frac{2r}{1+t}+\frac{r^2}{2+t}\right)
$$

Set $`T(x)=x^b(1-x)^t/t+x^{2-b}C(r)`$. Take $`m_0`$ equal to $`60`$ in the second column and $`2048`$ in the third. Since $`k_d=(m/n)^{-2b}x^{-2b}z_d^2`$, for $`m\ge m_0`$ it suffices to show

$$
 \sum_{d=E}^{m-1}P(d/m)<0,\qquad
 P(x)=x^{-2b}(T(x)-c),\qquad 1\le E<m \tag{S}
$$

Indeed, since $`z_d^2`$ is nondecreasing, a second partial summation in (S) also makes the sum weighted by $`z_d^2`$ starting at $`E=D`$ negative. For $`m<m_0`$ the previous equation (2) directly gives $`W_{p,p+d}\le a_d(m/n)^{2t}/t\le k_d(m_0-1)/(nt)< c k_d`$.

## Integer verification of (S)

Run [row.py](row.py) from the repository root.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
~~~

Set $`K=16384,\ D_0=10^9`$. On $`((i-1)/K,i/K]`$ construct the upper bound $`U_i/D_0`$ on $`P`$. Bound $`x^b,x^{2-b}`$ from above at the right endpoint and $`(1-x)^t`$ at the left. Since $`C`$ is nondecreasing, round the left-endpoint value of $`r`$ up again in increments of $`1/K`$. Select the endpoint for $`x^{-2b}`$ according to the sign of the upper bound on $`T-c`$. The bound in the first cell is negative, so the divergence at $`x=0`$ is never used. Integer comparisons establish all floors of rational powers.

In the second column, check every suffix for $`60\le m<512`$. We now handle $`m\ge m_1=512`$ in the second column and $`m\ge m_1=2048`$ in the third. Only for the first $`K/64`$ cells raise $`U_i`$ to $`\max(U_i,0)`$. All cells in the last $`1/4`$ are negative, leaving only $`E/m\le3/4`$. Denote the integer values of this step function by $`U(x)`$ and set $`V_+=\sum_{i=1}^{K-1}[U_{i+1}-U_i]_+`$.

Over $`[(E-1)/m,1]`$ the excess of the right-endpoint sum over the integral is at most the upward variation divided by the grid size, $`V_+/m`$. Removing the last term $`d=m`$ gives

$$
 \frac1m\sum_{d=E}^{m-1}P(d/m)
 \le \frac{1}{D_0}\left[
 \max_{0\le l\le 3K/4}\frac1K\sum_{i=l+1}^{K}U_i
 +\frac{V_+-U_K}{m_1}\right].
$$

The integral is piecewise linear in its lower endpoint, so grid points suffice for maximization. In table order, the upper bounds on this right-hand side are $`-2902,\ -6307,\ -9612`$ in column two and $`-705,\ -1257,\ -1712`$ in column three, each multiplied by $`10^{-6}`$. This proves (S).
