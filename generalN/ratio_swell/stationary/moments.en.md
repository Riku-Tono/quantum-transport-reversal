# Two necessary amplitude moments, including for unbounded stationary points

**English** · [日本語](moments.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

The [terminal estimate](terminal.en.md) also works without specifying an amplitude cap. For $`0<b\le0.23`$ and every nonconstant stationary point define

$$
 u=\sup\{x:F(x)>1\},\quad k=\int_0^1(F^2-1),\qquad
 V_h=\int_0^1(F^2-h)_+^2\,dx
$$

Then

$$
 \boxed{k>0.09u,\qquad V_1>\max(u,2.4k),\qquad V_4>0.35u.}
$$

The sign of $`H`$ is unrestricted. Here $`V_4`$ is the integral of the squared excess restricted to the interval where $`F>2`$.

## Changes to the check

In the terminal proof take $`m=\infty`$ and $`K_1=\beta/p,\ K_2=s/r`$. We may first use these bounds for bounded admissible profiles. The assumption on $`M_c`$ entered the calculation only for rows in §3 where the distance $`d`$ lies in the first cell. Here maximize $`g_+X-c_1 X^2`$ over the real line to get $`g_+^2/(4c_1)`$. The [check](check.cpp) also uses this upper bound in the bounded case.

The sequence $`N_l`$ is nonincreasing since $`d_l=A-k l^{-r/s}`$ is nondecreasing. For $`h=1,4`$ we have

$$
 \widetilde N_l=(N_l-N_{36}\mathbf1_{l\ge h})_+,\qquad
 \int_1^\infty q(l)N_l\,dl
 \le \int_1^\infty q(l)\widetilde N_l\,dl+\tfrac12 N_{36}V_h
$$

This follows from $`2\int_h^\infty q(l)dl=V_h`$. Let $`B_h`$ denote the right side of (11) with only $`N`$ replaced by $`\widetilde N`$. Then

$$
 \frac{S(u)}u+\frac{N_{36}}2\frac{V_h}u\ge B_h .
$$

In [modes 1 and 4 of the check](check.cpp) use cells with $`l=(1+j/128)^2,\ 0\le j\le640`$. The point $`h`$ is a partition point and for $`l\ge36`$ we have $`\widetilde N_l=0`$. Thus on the final infinite interval drop the positive term of $`Y_l`$ and multiply the smaller of $`-\int_1^{36}\widetilde N_l\,dl`$ and the preceding lower bound by $`\int_{36}^\infty l^{-1/s}dl`$. For $`\kappa=k/u`$ the check gives throughout the domain

$$
 \begin{aligned}
 2B_1/N_{36}&>\max(1,\ 2.4\kappa,\ \min(11.5\kappa,1.035)),\\
 2B_4/N_{36}&>0.35.
 \end{aligned}
$$

There are finitely many verification intervals, with a common positive margin in each inequality.

## Limits and stationarity

For an unbounded profile truncate to $`\min(F,n)`$ and then pass to the limit using dominated convergence for $`P\in L^2`$ and [continuity of the sensitivity at interior points](../../ratio_surf/local/README.en.md). For $`u=1`$ put $`F_v(x)=F(\min(x/v,1))`$ and take $`v\uparrow1`$. We have $`P_v\to P`$ in $`L^2`$, and the primal and adjoint solutions also converge in $`L^2`$. The direction $`\mathbf1_{x<v}`$ retains endpoint value zero and converges to 1 in the interior. Passing to the limit in the integrals of [variation formula (2)](../../ratio_wave/variation/README.en.md) gives $`S_{F_v}(v)\to S_F(1-)`$. Indeed $`P_v`$ multiplied by the direction converges in $`L^2`$. The derivatives of $`T,e`$ are bounded by three times the absolute integrals for the pure power, and the derivative of $`W`$ by $`3.9|x-y|^{-\beta}`$. Use dominated convergence for the terms with fixed primal solution, and $`L^2`$ convergence and the kernel row sums for the terms due to differences in primal solutions. The quantity $`N_{36}`$ is continuous and positive in $`u,k`$. Thus the strict lower bounds above for $`2S(u)/(u N_{36})+V_h/u`$ persist for unbounded profiles and at $`u=1`$.

At a stationary point $`S(u)\le0`$, using the left limit at $`u=1`$. On the other hand, (1) of the [distribution comparison](origin.en.md) gives $`V_1\le2k\int_1^\infty l^{-r/s}dl=11.5k`$, a contradiction if $`\kappa\le0.09`$. This proves the three inequalities.
