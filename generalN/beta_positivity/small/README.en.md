# Finite-size proof for $`2\le n=N-1\le1024`$

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html)

Starting from §1 of the [original formula](../../claude_beta_star/report.en.md),
we show $`c_N(\infty,\beta)/n^{1+\beta}>1/32`$ throughout $`0\le s=2\beta\le46/100`$.
The integer checks are in [check_small.py](check_small.py).
With Python 3, NumPy and python-flint installed, run
`python check_small.py` in this directory.
Without arguments the script checks every case in $`n=2,\ldots,1024`$.

## 1. Normalization

Reorder by distance $`p=N-i`$ from the exit and set $`1\le p\le n`$.
In what follows $`t`$ is dimensionless.

$$
t_d=(n/d)^\beta,\quad k_d=t_d^2,\quad \rho=n^{-1}\sum_{d=1}^n k_d,\qquad
(A f)_p=n^{-1}\sum_{q\ne p} k_{|q-p|}(f_p-f_q).
$$

Reverse the order of $`u,v`$ in the original formula as well and
set $`F=-\rho n^{1-s}v,\ H=\rho n^{1-s}(nu-v)`$.
Then

$$
A F=k-\rho\mathbf 1,\qquad A H=\rho(n e_n-\mathbf 1).
$$

For $`p<q`$ set $`d=q-p`$, $`X_{pq}=F_p-F_q`$ and $`Y_{pq}=H_q-H_p`$.
For $`h=1/n,\ z=d/n`$,

$$
G_d(m)=h\sum_{j=1}^m (2jh+z)[jh(jh+z)]^{-\beta},\qquad
\omega_{pq}=t_d[G_d(p-1)-G_d(n-q)],\qquad D_{pq}=z t_d t_p t_q .
$$

Substituting the sums of §2 of the original formula and collecting powers of $`n`$ gives

$$
\frac{\rho^2 c_N}{2n^{\beta-1}}
=\sum_{p<q}\left(\omega_{pq}X_{pq}(X_{pq}+Y_{pq})+D_{pq}(2X_{pq}+Y_{pq})\right).
\tag{1}
$$

## 2. Comparing adjacent differences

Let $`f_i=F_i-F_{i+1},\ g_i=H_{i+1}-H_i`$.
Setting $`K_i=\sum_{d=1}^i k_d`$ and subtracting successive rows yields the following system for $`1\le i<n`$.

$$
\begin{aligned}
(M x)_i&=(K_i+K_{n-i})x_i
-\sum_{r<i}(k_{i-r}-k_i)x_r-\sum_{r>i}(k_{r-i}-k_{n-i})x_r,\\
(M f)_i&=n(k_i-k_{i+1}),\qquad (M g)_i=n^2\rho\,\mathbf1_{\{i=n-1\}} .
\end{aligned}
$$

The off-diagonal entries are nonpositive and the row sum is $`ik_i+(n-i)k_{n-i}>0`$.
For a vector $`x`$ with a negative minimum component the corresponding row gives $`(Mx)_i<0`$.
Hence $`Mx\ge0`$ implies $`x\ge0`$ and in particular $`f,g\ge0`$.

On the interval $`a/100\le s\le b/100`$, the diagonal entries, the absolute off-diagonal entries and both right-hand sides
are nondecreasing in $`s`$. Indeed for $`u<v`$,
we have $`k_u-k_v=(n/v)^s[(v/u)^s-1]`$.
Thus for a nonnegative upper candidate $`x`$, use left-endpoint lower bounds on the diagonal and right-endpoint upper bounds
on the absolute off-diagonal entries and right-hand side. Verifying $`Mx\ge\mathrm{RHS}`$ then
proves that $`x`$ bounds the true solution from above for every $`s`$ in the interval. Reverse the bounds for a lower candidate.
Floating point is used only to generate candidates. Summing the verified
bounds on $`f,g`$ over $`i=p,\ldots,q-1`$ gives bounds on $`X_{pq},Y_{pq}`$.

## 3. Negative part of the interior term

The derivative of $`\psi(u)=(2u+z)[u(u+z)]^{-\beta}`$
has the sign of $`2(1-2\beta)u(u+z)-\beta z^2`$.
Assign $`[u-h,u]`$ to each node $`u=jh`$ on the decreasing side and
$`[u,u+h]`$ on the increasing side. The integral on each assigned interval
is at least $`h\psi(u)`$. Either choice at the minimum gives disjoint interiors.
For $`\beta=0`$ use the increasing side throughout. Thus

$$
G_d(n-q)\le\int_0^{(n+1-q)/n}\psi(u)\,du
=\frac{[(n+1-p)(n+1-q)/n^2]^{1-\beta}}{1-\beta}.
$$

Writing $`w_p=((n+1-p)/n)^{1-\beta}`$,
we obtain $`-\omega_{pq}\le t_d w_p w_q/(1-\beta)`$.
Both the right-hand side and $`D_{pq}`$ are nondecreasing in $`s`$.
Consequently for $`L`$ below use right-endpoint weights and upper bounds on adjacent differences throughout.
For $`J`$ use left-endpoint weights and lower bounds on adjacent differences. Proving $`L<J`$ then gives positivity of (1).

$$
L=\sum_{p<q}\frac{t_d w_p w_q}{1-\beta}X_{pq}(X_{pq}+Y_{pq}),\qquad
J=\sum_{p<q}D_{pq}(2X_{pq}+Y_{pq}).
$$

## 4. Auditing the integer computation

Use a fixed scale factor $`Q=2^{40}`$. For each endpoint $`\beta=r/m`$,
choose the integer $`u=\lfloor Qj^\beta\rfloor`$
by $`u^m\le Q^m j^r<(u+1)^m`$.
Round $`u_n Q/(u_j+1)`$ and $`(u_n+1)Q/u_j`$ outward to enclose $`Qt_j`$,
then enclose $`Qk_j`$ by squaring and integer division. For $`\beta=0`$ set both endpoints to $`Q`$.
To evaluate $`k_d-k_i`$ in the upper check subtract a lower bound on $`k_i`$ from an upper bound on $`k_d`$.
Reverse this for the lower check. Use integers scaled by $`Q`$ for the candidate differences too.
For row comparisons multiply the right-hand side by $`Q`$ so both sides have scale $`Q^2`$.

For efficiency, multiply a vector by the matrix with zero diagonal and entries $`T_{ij}=c_{i-j}`$
using integer polynomial multiplication. For matrix size $`m`$ convolve the coefficient list
$`(c_{1-m},\dots,c_{-1},0,c_1,\dots,c_{m-1})`$ with the vector.
The coefficients of degrees $`m-1`$ through $`2m-2`$ give the matrix product. For the adjacent-difference check
add the left and right partial sums to this product.

To compute $`L`$ denote cumulative upper bounds on adjacent differences by $`P,B`$. Thus
$`X_{pq}\le P_q-P_p,\ Y_{pq}\le B_q-B_p`$ and we set $`P_1=B_1=0`$.
Take $`y_i=w_i(P_i+B_i)`$ and let $`T`$ be the symmetric matrix with zero diagonal and off-diagonal entries $`t_{|i-j|}`$.
Expanding the product gives

$$
(1-\beta)L=\sum_i P_i[y_i(Tw)_i-w_i(Ty)_i].
$$

Similarly denote the cumulative lower bounds by $`P',B'`$. With zero diagonal and $`S_{ij}=(i-j)t_{|i-j|}`$
we have $`nJ=\sum_i t_i(2P'_i+B'_i)(St)_i`$.
The script's integers loss and gain correspond respectively to
$`n^2 Q^5(1-b/200)L,\ n Q^4 J`$.
First check $`D=(200-b)nQ\,\mathrm{gain}-200\,\mathrm{loss}>0`$.
Let $`R_+`$ be the sum of integer upper bounds on $`Qk_j`$ at the right endpoint of the interval. Then
$`nQ\rho\le R_+`$. Check the last inequality below, derived from (1), in rational arithmetic.

$$
\frac{c_N}{n^{1+\beta}}\ \ge\ \frac{2(J-L)}{n^2\rho^2}
\ \ge\ \frac{2D}{(200-b)n^2Q^3R_+^2}\ >\ \frac1{32}.
$$

The results follow. Round the maximum of $`L/J`$ upward and
the minimum lower bound for the normalized coefficient downward.

|Range of $`s`$|Upper bound on $`L/J`$|Lower bound on $`c_N/n^{1+\beta}`$|$`n`$ giving the smallest lower bound|
|---|---:|---:|---:|
|$`[0,0.25]`$|0.631618|0.155976|1024|
|$`[0.25,0.35]`$|0.547620|0.314513|2|
|$`[0.35,0.40]`$|0.498429|0.347010|2|
|$`[0.40,0.46]`$|0.913573|0.077049|1024|
