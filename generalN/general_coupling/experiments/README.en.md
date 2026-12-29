# Counterexamples, signs for short chains and admissible intervals at the next distance

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`n=N-1`$ and $`f_j=f(j)>0,\ f_1=1`$. The entrance has index 1 and the exit $`N`$. Start with the [finite sum](../../beta_positivity/proof.md) in §2. The interior Laplacian uses weights $`f_{|i-j|}^2`$. Each triangle weight includes the product of three amplitudes.

## 1. A cubic in the last amplitude (proved)

Fix any positive finite sequence $`f_1,\ldots,f_{n-1}`$. The sign test is exactly cubic in the next value $`z=f_n`$. Put $`b_i=f_{n+1-i}`$, $`R=\sum b_i^2=R_0+z^2`$ and $`g=(0,b_2^2,\ldots,b_n^2)^T`$. The interior Laplacian $`L`$ is independent of $`z`$. Up to constants,

$$
Lu=e_1-b^2/R,\qquad Lv=\mathbf 1-n b^2/R
$$

the solutions satisfy $`Ru=U,\ Rv=V_0+z^2V_2`$. Here $`b^2`$ denotes componentwise squaring. Multiplying out the right-hand sides gives

$$
 LU=R_0e_1-g,\quad LV_0=R_0\mathbf1-ng,\quad LV_2=\mathbf1-ne_1.
$$

Write $`\Delta_{ij}X=X_i-X_j`$. The interior contribution to $`R^2c_N/2`$ is
$`\sum_{i<j}W_{ij}\Delta_{ij}U\,\Delta_{ij}(V_0+z^2V_2)`$.
The exit contribution is
$`\sum_{i<j}(j-i) f_{j-i} b_i b_j \Delta_{ij}(V_0+nU+z^2V_2)`$.
Therefore

$$
 P(z)=R^2c_N/2=P_0+P_1z+P_2z^2+P_3z^3,
 \qquad
 P_3=\sum_{j=2}^{n}(j-1)f_{j-1} b_j\Delta_{1j}V_2<0.
$$

Indeed, $`LV_2`$ is nonpositive at a minimum, so only site 1 can minimize $`V_2`$. This proves $`P_3<0`$.

**Monotone sequences.** If $`1=f_1\ge\cdots\ge f_{n-1}>0`$, then $`P_1>0`$.
The sequence $`L(V_0+nU)=R_0(\mathbf1+ne_1)-2ng`$ is nonincreasing with positive first difference in the stated convention.
More generally, for nonincreasing weights $`k_j=f_j^2`$ set $`X_i-X_{i+1}=d_i`$. Then

$$
 (LX)_i-(LX)_{i+1}=
 (K_i+K_{n-i})d_i
 -\sum_{r<i}(k_{i-r}-k_i)d_r
 -\sum_{r>i}(k_{r-i}-k_{n-i})d_r,
 \qquad K_i=\sum_{j\le i} k_j .
$$

This identity expands the difference of adjacent rows. Off-diagonal entries are nonpositive and the row sum is $`ik_i+(n-i)k_{n-i}>0`$, so a negative minimum component would give a negative row value. Thus nonincreasing $`LX`$ implies $`d_i\ge0`$ and positivity of the first row gives $`d_1>0`$. Applying this to $`X=V_0+nU`$ yields

$$
 P_1=\sum_{j=2}^n (j-1)f_{j-1} b_j\Delta_{1j}(V_0+nU)>0.
$$

The quadratic $`P'`$ has positive constant term and negative leading coefficient, hence exactly one positive zero. On the positive half-line $`P`$ switches from increasing to decreasing exactly once. The set defined by $`P(z)>0`$ is empty or a single open interval. For $`P(0)\ge0`$ the left endpoint is zero. For $`P(0)<0`$ only a positive maximum allows values between the two roots. A maximum of zero gives the empty set. Intersect the interval with any monotonicity or ratio constraints.

**Interpretation and scope.** For a given infinite sequence, satisfaction of the cubic inequality at each step is necessary and sufficient for positivity at all $`N`$. Passing finitely many steps does not guarantee an admissible continuation. The cubic applies to any positive sequence, but the sign of $`P_1`$ is then uncertain. In the last column of the [rational examples](polynomials.txt) all cubic coefficients are negative, so no next amplitude is possible.

For example, by the theorem below the monotone prefix $`(1,1/12,1/36,1/108)`$ passes the checks for $`N=3,4,5`$. At $`N=6`$ the coefficient is negative for $`z=1/324`$ and positive for $`z=1/108`$. Both extend to infinite nonincreasing sequences by holding the former constant at $`f_j=3^{1-j}/4`$ ($`j\ge2`$) and the latter at $`j\ge4`$. Only the smaller next amplitude loses positivity at this step.

## 2. The smallest counterexample for positive nonincreasing sequences has N = 6 (computer-assisted proof)

For $`N=3`$,

$$
 c_3=\frac{2f_2(3-f_2^2)}{(1+f_2^2)^2}.
$$

Hence $`f_2<\sqrt3`$ is necessary for positivity at every size for any positive sequence. For $`N=4`$ put $`x=f_2,y=f_3`$ to get

$$
\begin{aligned}
 c_4&=\frac{2x\,B(x,y)}{(1+2x^2)(1+x^2+y^2)^2},\\
 B(x,y)&=-(x^2+8)y^3-(5x^2+4)y^2
 +(5x^4+9x^2+22)y-2x^4+9x^2+2 .
\end{aligned}
$$

In general let $`M`$ denote the matrix obtained by deleting the last row and column of $`L`$. We have $`D=\det M>0`$. Choosing $`u_n=v_n=0`$, obtain the solution scaled by $`RD`$ as the adjugate of $`M`$ times a polynomial right-hand side. Substitution in the finite sum makes $`c_N=2P/(R^2D^2)`$ and $`P`$ integer polynomials. Here $`P`$ is $`P(z)`$ of §1 multiplied by $`D^2`$.
Let $`d`$ be the total degree of $`P`$ and set

$$
 h_j=(f_{j-1}-f_j)/f_n,\qquad S_i=1+\sum_{j=i+1}^n h_j,\qquad
 Q=S_1^d P(S_2/S_1,\ldots,S_n/S_1).
$$

For monotone sequences $`h_j\ge0`$ and $`f_i=S_i/S_1`$. Integer polynomial addition and multiplication alone give the table. [Code](symbolic.py) · [Coefficient counts](symbolic_counts.csv) · [Small cases](polynomials.txt)

| $`N`$ | $`d`$ | Nonzero terms of $`Q`$ | Smallest nonzero coefficient | Constant term |
|---:|---:|---:|---:|---:|
| 3 | 3 | 3 | 2 | 2 |
| 4 | 8 | 44 | 2 | 81 |
| 5 | 15 | 815 | 1 | 6144 |
| 6 | 19 | 8849 | −2591 | 781250 |

The first three rows prove $`Q>0`$. A negative coefficient in the last row alone does not give a counterexample. The exact negative value at $`N=6`$ in the next section establishes minimality.

## 3. Rational counterexamples

The [first negative values verified with rationals](first_negative.csv) list the minimum $`N`$ and exact fraction for each function. The values below are rounded. Every function is defined on $`j=1,2,\ldots`$.

| $`f_j`$ | First negative $`N`$ | $`c_N`$ |
|---|---:|---:|
| $`j^{-4}`$ | 6 | −0.00143159 |
| $`(2/(j+1))^8`$ | 6 | −0.000409934 |
| $`(1+999(2/(j+1))^8)/1000`$ | 6 | −0.000475223 |
| $`5^{1-j}`$ | 7 | −0.269432 |
| $`f_1=1,\ f_{j\ge2}=1/100`$ | 9 | −0.0190313 |
| $`1/j`$ | 14 | −4.89600 |

The third row is regularly varying with index zero, strictly decreasing, strictly convex, strictly log-convex and completely monotone. This follows directly from $`x^{-p}=\int_0^\infty t^{p-1}e^{-xt}dt/\Gamma(p)`$ ($`x,p>0`$). A positive sum of a shifted power function and a constant also has this nonnegative measure representation. Taking $`k`$ discrete differences and multiplying by $`(-1)^k`$ introduces the nonnegative factor $`(1-e^{-t})^k`$. Strict log convexity follows from Cauchy–Schwarz since the support is not a singleton.
Moreover for any fixed $`0\le\alpha<8`$ take

$$
 f_j=(1-\varepsilon)(2/(j+1))^8+\varepsilon j^{-\alpha}
$$

The function $`c_6`$ is continuous in finitely many positive arguments and negative at $`\varepsilon=0`$, so it stays negative for sufficiently small $`\varepsilon>0`$. This counterexample has regular variation index $`-\alpha`$ and tends to zero when $`\alpha>0`$. These examples permit rapid decay over finite distances and are consistent with the local ratio hypothesis for small $`b`$.

The [690-case scan](families.csv) checked every $`3\le N\le25`$ for 30 families. Exactly 437 cases were strictly negative, and 27 families had a negative case. The scan leaves the all-$`N`$ sign of the other three families unresolved. The CSV family and parameter conventions follow.

| family | $`f_j`$ |
|---|---|
| power | $`j^{-b}`$ |
| geometric | $`q^{j-1}`$ |
| mixture | $`(j^{-h}+j^{-h-2})/2`$ |
| piecewise | $`\min(j,k)^{-1}(k/\max(k,j))^3`$ |
| step | $`f_1=1`$, then $`1/q`$ |
| rational | $`(2/(j+1))^p`$ |
| positive_limit | Third row above |
| geometric_mix | $`f_1=1`$, then $`3^{1-j}/4`$ |
| alternating | $`f_1=1`$, with adjacent ratio $`(j/(j+1))^s`$ for odd $`j`$ and 1 for even $`j`$ |

## 4. Constrained search (numerical observations)

For $`N=5,9,14,33,65,129,257,513`$ and $`b=0.1,0.2,0.225,0.2298032773285294,0.23`$ set

$$
 f_{j+1}=f_j(j/(j+1))^{x_j},\qquad 0\le x_j\le b
$$

We searched for a sign change using projected gradient descent with ten starts per pair and 400 runs overall. The objective $`Y=f_n c_N/n`$ is invariant under common amplitude rescaling. Starts included constant, power-law, alternating, piecewise, mixed, shifted and random profiles. Each iteration used projection and backtracking. The seed was 322324. Two adjoint equations gave the gradient. For $`g_k=\partial c_N/\partial f_k`$, homogeneity of degree $`-1`$ gives

$$
 \frac{\partial Y}{\partial x_j}=\frac{f_n}{n}\log(1+1/j)
 \sum_{k=1}^j f_k g_k .
$$

Among [all starts and results](bounded.csv), 346 runs improved by more than $`10^{-8}`$. At each $`(N,b)`$ the smallest value found agreed within rounding with $`(n-1)/n`$ for the constant sequence. All were positive. The search does not prove global minimality. The earlier power-law critical point gives $`Y\to0`$, ruling out the conjecture that the constant sequence minimizes at every size.

The [additional rational check](feasible.csv) covered 50 examples for $`N=65`$, allowing duplicates. Set $`b=p/q`$, approximate by $`f_j=m_j/10^8`$, and at each step
check $`(j+1)^p m_{j+1}^q\ge j^p m_j^q`$ and $`0<m_{j+1}\le m_j`$ using integers. For near-critical candidates use a slightly smaller $`b=0.2298`$. The CSV column floor_1e8_c_N gives the floor of $`10^8c_N`$. All values were positive. This is exact for the rounded functions. Constant continuation preserves the same ratio constraints indefinitely.

## 5. Reproduction

The runs used Python 3, NumPy, SymPy 1.14.0 and python-flint 0.9.0. The code also searches .codex_math_dependencies at the repository root.

~~~sh
python -B generalN/general_coupling/experiments/symbolic.py
python -B generalN/general_coupling/experiments/search.py
~~~

In the [calculations and checks](couplings.py) the search uses matrix products and exact verification sums triangles directly. Multiply amplitudes by the least common multiple $`a`$ of their denominators, then restore $`c_N[af]=c_N[f]/a`$ at the end. Clear solution denominators too and evaluate the finite sum with integers. All checks passed, including 24 comparisons of numerical and rational solutions, 24 comparisons of gradients and directional differences, all tests in the [search code](search.py) and all symbolic checks. Final digits and iteration counts can vary with the environment.
