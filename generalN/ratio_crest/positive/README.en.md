# Positivity at all sizes using row position and tangents to a quadratic

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Suppose the positive amplitude sequence satisfies $`1\ge f(j+1)/f(j)\ge(j/(j+1))^b`$. Let $`n=N-1\ge2`$ and set

$$
 h=1/n,\quad a_j=f(j)/f(n),\quad k_j=a_j^2,\quad
 \rho=h\sum_{j=1}^n k_j,\qquad H_n=\frac{\rho^2 f(n)c_N[f]}{2n}.
$$

**Theorem.** At $`b=227/1000`$ and $`b=47/207`$, for every $`n\ge2`$ and every admissible sequence, $`H_n>1/1000`$ holds. By inclusion this extends to the entire range $`0\le b\le47/207`$.

The [earlier finite-size proof](../../ratio_break/finite/README.en.md) covers $`b\le23/100,\ 2\le n\le2^{24}`$ and passed [reverification](finite.txt). Henceforth take $`n\ge2^{24}`$. We retain a quadratic remainder in each row, bound it by a tangent in the solution difference and combine it with the original positive cut terms. Any estimate of the solution difference gives a valid tangent bound, so the slope needs no prior accuracy guarantee.

[Main check](verify.py) · [Row remainder and tangents](tangent.py) · [Short-distance correction](refine.py) · [Suffix sums](../row/README.en.md)

## 1. Inequalities and constants from the preceding chapter

Use the [previous notation](../../ratio_surf/positive/README.en.md). Set $`s=2b,\ \alpha=1-s,\ r=1-2s,\ h_0=2^{-24},\ L=1024,\ \delta=1/L,\ X=5/32,\ Y=17/32`$. Let $`a`$ denote log–log linear interpolation, with $`k=a^2,\ Z(x)=x^s k(x)`$ and $`k_h(x)=k_{\lceil nx\rceil}`$. Specify boxes by

$$
 \ell\le Z(\delta)\le u_1,\qquad \ell_2\le Z(Y)\le u
$$

Let $`f'`$ be the step function underlying the coarse-cell amplitude bounds. For $`x\in((i-1)/L,i/L]`$ round the next expression down to units of $`1/1280`$ to obtain $`f'_i`$.

$$
 f'(x)\ \text{before rounding}=
 \sqrt{\max(1,\ell\max(x_i,\delta)^{-s},\ell_2\max(x_i,Y)^{-s})},
 \qquad x_i=i/L.
$$

Then $`a_{\lceil nx\rceil}\ge(1-1/30000)f'(x)`$. As before round $`w=\max(1,0.9999(f')^2)`$ and then its integral $`A`$ down to units of $`10^{-5}`$.

Let $`L_h`$ be the graph Laplacian with weights $`hk_{|p-q|}`$ and $`F`$ the mean-zero solution of $`L_hF=k-\rho`$. Set $`\nu_i=F_i-F_{i+1}\ge0`$. The [cut-sum decomposition](../../ratio_break/large/README.en.md) (2) with row coefficient $`c_{\ast}`$ gives

$$
 \begin{aligned}
 H_n&\ge\lambda B-e_0-\frac{c_{\ast}}{\rho}\operatorname{Var}(k)
   +\sum_{i<n}\nu_i(2J_i+\lambda J_i^r+\lambda T_i-c_{\ast} A_i)+\mathcal D,\\
 \mathcal D&=c_{\ast}\langle F,L_hF\rangle-Q(F,F)
   =h^2\sum_{p<q}(c_{\ast} k_{q-p}-W_{pq})(F_p-F_q)^2 .
 \end{aligned}
 \tag{1}
$$

Here $`B=\frac h2\sum_{p<n}a_p a_{n-p}`$ and $`\lambda=\rho/(\rho+h(k_1-1))`$. The identity immediately before subtracting the quadratic form allows us to retain $`\mathcal D`$. Bound $`c_{\ast}`$ from above by $`c`$. For the term involving $`A_i`$ multiply its nonnegative cut upper bound by $`c`$.

As before $`e_0=1/900`$. For each exponent the `prepare` function of the [main verifier](verify.py) compares integer powers to check $`h_0^\alpha<1/8300`$, $`h_0^\alpha+2/30000<0.0002`$, $`6h_0^\alpha+(2h_0^\alpha+2h_0)/(1-b)^2<e_0`$ and the other interpolation and [moving-average](../../ratio_wave/positive/shift.en.md) conditions. For $`D_i`$ of the previous §2 use $`2(1/2)^\alpha/\alpha<63/25`$, changing the factor $`2/5`$ in §6 to $`25/63`$. Keep the earlier short-distance $`D(e)`$.

**Row coefficient.** Take the [reference table](rowref.py) value as $`c`$. The [new triangle lemma](../row/README.en.md) uses
with $`\phi(x)=0.7(x-X)_+\mathbf1_{x<Y}`$ and $`\gamma=8/25`$. From the smallest eligible $`C`$ in the table set $`\bar c=\lceil1000(C+10^{-6})\rceil/1000`$. When $`\bar c<c,\ \gamma A\le\bar c`$ use

$$
 \begin{aligned}
 \Psi_h&=\int_X^Y\phi(x)\big[u(h\lceil x/h\rceil)^{-s}-k_h(x)\big]_+\,dx,\quad
 d_h=\int_Y^1(k_h-w),\\
 c_{\ast}&=\min(c,\bar c+\gamma d_h-\Psi_h),\qquad
 c_0=\bar c-0.091(u-\ell)
 \end{aligned}
$$

Otherwise set $`c_0=c_{\ast}=\bar c=c,\ d_h=\Psi_h=0`$. If the tabulated upper endpoint differs from the actual one, use the smaller $`u`$ to construct $`\Psi_h`$. The error in the previous §3 satisfies $`2\gamma h_0+0.7(Y-X)h_0 X^{-s}<10^{-6}`$. Also
$`\Psi_h\le(u-\ell)\int_X^Y\phi(x)x^{-s}dx\le0.091(u-\ell)`$
Hence $`c_0\le c_{\ast}\le c`$. Check $`0.5\le c_0\le0.61`$ upon use. With these constant changes we can apply the previous variance estimate (3), first coarse-cell additions (4)–(5) and cut-kernel additions (6)–(7).

## 2. Retaining the quadratic remainder beyond the first coarse cell

Set $`d=q-p,\ m=n-p+1,\ \theta=m/n`$ and write

$$
 G_d(j)=h^2\sum_{v=1}^j(2v+d)a_v a_{v+d},\quad
 W_{pq}=a_dG_d(m-1-d)-a_dG_d(p-1)
$$

Let $`W^+_{p,d}=a_dG_d(m-1-d)`$. By the [row-position factor](../row/README.en.md), §1.1, each suffix sum of $`W^+_{p,d}`$ is bounded by the corresponding suffix sum of $`k_d`$ times

$$
 \theta^{2-3b}(c_{\ast}+0.00015)\quad(\theta\ge1/16),
 \qquad 0.020\quad(\theta<1/16)
$$

Here $`c_{\ast}`$ rounds the tabulated lemma's coefficient upwards for the lattice. The weight $`(F_p-F_{p+d})^2`$ is nonnegative and nondecreasing in $`d`$, so the suffix comparisons also hold for weighted sums. Furthermore,

$$
 a_d G_d(p-1)\ge h^2(p-1)q\, a_pa_qa_d ,
$$

because within the sum $`a_v\ge a_p,\ a_{v+d}\ge a_q`$.

For $`0\le z\le(p-1)h`$ set

$$
 R(z)=\min(0.96,\ z+z(1-z)(0.31+0.10z)).
$$

We have $`2-3b\ge1.31`$, and the second-order Taylor expansion gives $`(1-z)^{0.31}\le1-0.31z-0.10z^2`$. Thus $`1-\theta^{2-3b}\ge R(z)`$. Even for $`\theta<1/16`$ we have $`0.04c_{\ast}\ge0.020`$. Consequently in the sum at fixed $`p`$, the coefficient in $`\mathcal D`$ of (1), namely $`c_{\ast}k_d-W_{pq}`$, can be lowered to

$$
 [c_0R(z)-0.00015]\, k_d + h^2(p-1)q\,a_pa_qa_d
 \tag{2}
$$

This comparison holds after summing each row. No pointwise lower bound by (2) on the original coefficients is assumed.

Represent sequences as cellwise functions and set $`p=\lceil nx\rceil,\ q=\lceil ny\rceil`$. For $`x\le\delta`$ retain only the previous short-distance remainder. For $`x>\delta`$ apply (2). When a lattice row straddles the boundary its assigned proportion is independent of $`q`$, avoiding double counting.

## 3. Adding tangents to the positive cut sums

Group coarse cells into intervals. Give endpoints as integers in units of $`1/L`$. Use steps of one from $`0`$ through $`16`$, two through $`64`$, four through $`128`$ and eight through $`1024`$. Denote the endpoints of interval $`i`$ by $`l_i,r_i`$ and its actual width by $`w_i=(r_i-l_i)/L`$. Use only pairs satisfying $`i<j,\ l_i\ge1`$. For $`x,y`$ in intervals $`i,j`$ respectively,

$$
 z_i=l_i/L-h_0\le(p-1)h,\qquad qh\ge l_j/L,\qquad dh\le(r_j-l_i)/L+h_0 .
$$

Thus with $`A_v^-=(1-1/30000)f'_v`$, lower bounds for $`a_p,a_q,a_d`$ are respectively $`A_{r_i}^-,A_{r_j}^-,A_{r_j-l_i}^-`$. For $`a_d`$ the same bound holds even when $`dh`$ just exceeds a coarse node, since $`bLh_0\le1/30000`$. Check that $`c_0R(z_i)-0.00015`$ remains nonnegative after rounding. Thus a lower bound for (2) is

$$
 \omega_{ij}\le [c_0R(z_i)-0.00015] (A_{r_j-l_i}^-)^2
       +z_i(l_j/L)A_{r_i}^- A_{r_j}^- A_{r_j-l_i}^- ,
 \quad\omega_{ij}\ge0
$$

For $`x>\delta`$ pairs in a single interval may be discarded since (2) has a nonnegative lower bound there. Near boundaries where $`p=q`$ the squared difference is zero.

For any nonnegative $`t_{ij}`$,

$$
 \omega_{ij}(F_p-F_q)^2\ge2\omega_{ij}t_{ij}(F_p-F_q)-\omega_{ij}t_{ij}^2 .
$$

Integrate the right side over the interval pair and use $`F_p-F_q=\sum_{p\le k<q}\nu_k`$. At node $`v`$ define the cut lower bound

$$
 R_{\rm add}(v/L)=
 \sum_{r_i\le v,\ l_j\ge v}2\omega_{ij}t_{ij}w_iw_j,
 \qquad B_{\rm loss}=\sum_{i<j}\omega_{ij}t_{ij}^2w_iw_j
$$

Sum only over retained pairs. When the cut falls inside an interval, only one interval is partial, so linear interpolation between nodes gives the exact area. Thus the extra contribution from $`\mathcal D`$ is

$$
 \sum_{k<n}\nu_k R_{\rm add}(kh)-B_{\rm loss}.
$$

Add $`R_{\rm add}`$ to the original cut lower bound and subtract $`B_{\rm loss}`$ from the constant term before the dual check. Only squares with nonnegative coefficients were replaced by linear expressions. Discrepancies between the solution difference and the tangency point therefore leave the proof valid.

The [integer calculation](tangent.py) rounds amplitude lower bounds, $`R(z_i)`$ and $`z_i l_j/L`$ down to units of $`10^{-6}`$. Round each positive multiplication down as well, using units of $`10^{-5}`$ for $`\omega`$. Choose $`t`$ guided by $`0.7((A_{r_i}^-)^2-(A_{r_j}^-)^2)+(l_j-l_i)/(4L)`$ in units of $`10^{-3}`$. For the linear term accumulate outflow minus inflow at nodes and round down to $`10^{-9}`$ at each coarse node. Round the constant deduction up to $`10^{-8}/L^2`$ per pair.

## 4. Recovering the reflected-product remainder at long distances

For $`Y\le x\le1-h`$ set $`p=\lceil nx\rceil`$. We have $`a_p\ge (1-1/30000) f'(x)+(a_p-f'(x))_+`$. After constructing the original lower bound on $`\lambda B`$ we can extract from one ordering of the product

$$
 \frac\lambda2(1-1/30000) f'(1-x)(a_p-f'(x))_+
$$

The opposite ordering gives the same amount by setting $`y=1-h-x`$, since almost everywhere $`\lceil ny\rceil=n-p`$ and $`f'(y)\ge f'(1-x),\ f'(1-y)\le f'(x)`$. The integration ranges are disjoint because $`Y>1/2`$. The near-zero term in the previous §4 uses the remainder of the other factor in the reversed product, and the product of the two remainders is nonnegative.

On this range $`a_p,f'(x)\le Y^{-b}<1.2`$ and $`\lambda\ge1-h_0^\alpha`$, so from the two orderings together we can add

$$
 \int_Y^1 P(x)(k_h(x)-M(x))\,dx
$$

Here $`P(x)`$ rounds $`0.4 f'(1-x)`$ down, while $`M(x)`$ rounds $`f'(x)^2`$ up, in units of $`10^{-5}`$. On cells with negative contributions it suffices that the omitted remainder is nonnegative. For $`x>1-h`$, $`k_h=1`$ and the addition is nonpositive. Thus augment $`V`$ by $`P`$ and subtract $`\int_Y^1 PM`$ from the constant. We do this after computing the conditional bound $`D`$ used in the previous (3).

## 5. Integer checks covering the entire domain

After these changes follow the [previous §§7–8](../../ratio_surf/positive/README.en.md). Assume $`H_n\le1/1000`$. In every box dual inequalities and one-dimensional integration give a contradictory lower bound. Include shared boundaries on both sides of every split. We also checked full coverage of all 500,500 unit boxes consistent with the ordering of the two values of $`Z`$.

|Exponent|Boxes|Empty|Minimum conditional lower bound rounded down|Certificate|Log|
|---|---:|---:|---:|---|---|
|$`227/1000`$|1265|8|$`0.00100166`$|[Weights](witness227.csv)|[Verification and cross-check](results.txt)|
|$`47/207`$|1745|10|$`0.00100873`$|[Weights](witness_plus.csv)|[Verification and cross-check](results_plus.txt)|

The [cross-check](crosscheck.py) rearranges row remainders into a square matrix and reconstructs cumulative amounts and deductions at each cut. It recomputes dual products with Python integers and one-dimensional integrals with a common denominator. Separate calculations check [short distances](check_bonus.py) and [sample tangents](check_pairs.py). Some routines are shared with the main check.

**Integer ranges.** The new tangents cover 13,861 pairs. In integer units $`\omega\le145\cdot10^5,\ t\le20000`$ and width products are at most $`64`$. The sum of flows from $`2\omega t`$ times integer width products is at most $`5.15\cdot10^{17}`$. Each deduction before upward rounding is at most $`3.712\cdot10^{17}`$. After dividing by 1000 and rounding up, their sum is at most $`5.15\cdot10^{18}`$. During interpolation check that 80 times the maximum cumulative value stays below $`2^{63}`$. For the change to $`25/63`$ in the previous §6 first round the sum down at scale $`10^5`$, then multiply by 25. The correction with factor $`0.7`$ is at most $`8\cdot0.7\cdot3/8=2.1`$. The new reflected-product weight is at most $`2`$. Thus $`2105`$ still bounds absolute weights in the previous final integral, and the integer product and block-sum checks apply.

**Reproduction.** Run the [row check](../row/README.en.md) and the following four commands both without options and with `--plus`. The main verification can run without the floating-point linear solver used to generate certificates. The `--generate` option regenerates and overwrites weights.

~~~sh
python -B generalN/ratio_crest/positive/rowref.py
python -B generalN/ratio_crest/positive/verify.py
python -B generalN/ratio_crest/positive/crosscheck.py
python -B generalN/ratio_crest/positive/check_bonus.py
~~~

[Finite-size commands and logs](finite.txt) · [Reference constants](rows.txt) · [Additional exponent](rows_plus.txt) · [Tangent comparison](pairs.txt)

## 6. Restoring the lattice error allowance to the continuum minimum

Let $`b_0=47/207`$. The deduction $`e_0=1/900`$ in §1 (1) bounds the [two shift terms](../../ratio_break/large/README.en.md), §1. Instead of fixing it at $`h_0`$, for the actual $`h=1/n`$ it suffices to take

$$
 e(h)=6h^{1-2b_0}+\frac{2h^{1-2b_0}+2h}{(1-b_0)^2}\le e_0
$$

Keep all other interpolation, factors, coefficients and dual weights. With $`\widehat H_n=H_n+e(h)-e_0`$ as the target, replace the left side of (1) by $`\widehat H_n`$ while keeping the right side. In the contradiction argument, $`\widehat H_n\le1/1000`$ yields the [variance lower bound](../../ratio_surf/positive/README.en.md), §3, with exactly the same $`D`$. No other step uses an upper bound on $`H_n`$. Thus the checks of §5 also establish

$$
 H_n>1/1000+1/900-e(h)\qquad(n\ge2^{24})
$$

Sampling any admissible continuum profile and [taking the limit](../../ratio_wave/global.en.md) yields

$$
 \boxed{m_\infty(47/207)\ge 19/9000.}
$$

This margin allows a [small increase in the exponent](../sensitivity/lower.en.md).
