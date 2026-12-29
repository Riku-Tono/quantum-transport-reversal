# Refining the upper bound with the adjoint equation

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Let $`H(b,u)`$ denote the [continuum functional from the previous volume](../../ratio_wave/variation/README.en.md) for $`F(x)=\min(x,u)^{-b}`$. We use the nearby branch $`\beta`$ solving $`H(\beta(u),u)=0`$. Below, $`v=0.66619729175`$ denotes the breakpoint location. The [trial functions and error proof](derivation.en.md) use $`u`$ for the breakpoint and $`v`$ for the trial solution.

## 1. Main quadrature and adjoint correction

The key step is to calculate the first-order effect of the error in the trial solution of the integral equation on $`H`$ as the inner product of the trial adjoint solution with the residual of the main equation. With the main trial solution alone, adding the absolute values of the small equation errors to $`H`$ obscures the sign.

The [first quadrature](first.txt) at $`b_0=0.22963485289499074`$ gives the values below. The first three rows are rounded for display.

| Term | Value |
|---|---:|
| Direct substitution of the trial solution | $`+1.4400422853\cdot10^{-12}`$ |
| Endpoint correction | $`-1.4413196822\cdot10^{-12}`$ |
| Adjoint correction | $`+1.4733083253\cdot10^{-16}`$ |
| Remaining variation error | $`<6.29\cdot10^{-20}`$ |
| Combined quadrature error of the main integral and adjoint inner product | $`\le2.1\cdot10^{-20}`$ |

We enclosed the endpoint integral separately by ball arithmetic. Thus

$$
 -1.13015\cdot10^{-15}<H(b_0,v)<-1.12998\cdot10^{-15}.
$$

Widening the [exponent slope bounds in the previous volume](../../ratio_wave/upper/README.en.md) by $`24000|v-0.6661973|`$ gives $`141.198<-H_b(b,v)<143.074`$ for $`0.229634852894\le b\le0.229634852896`$. This interval contains the zero. Indeed, the lower bound together with the sign and magnitude of $`H(b_0,v)`$ gives opposite signs at the two endpoints. Thus

$$
 0.22963485289499073199599<\beta(v)<0.22963485289499073210212.
$$

The [breakpoint reassessment](location.en.md) uses this intermediate enclosure and the derivative calculations from the previous volume. For the unique point $`u_{\ast}`$ minimizing $`\beta`$ on $`J=[0.666179,0.666216]`$,

$$
 \boxed{0.666197291657<u_{\ast}<0.666197291856},\qquad
 0\le\beta(v)-\beta(u_{\ast})<6.75\cdot10^{-23}.
$$

This $`v`$ gives a more stringent test than the earlier endpoints $`0.6661972915,0.666197292`$. In fact, at a common exponent and grid size we can make the sign negative only at $`v`$ among these three points.

## 2. Refinement via a secant in the exponent

Next we run a [second quadrature](shifted.py) at $`b_1=b_0+5\cdot10^{-11}`$. Keeping the same trial adjoint function, we use §4 of the [perturbation estimate](derivation.en.md) and a direct evaluation of the main residual. The [derivative bound from two volumes earlier](../../ratio_break/variation/branch.en.md), $`|H_{bb}|<1.4\cdot10^6`$, gives for $`0.229634852894\le b\le0.229634852896`$

$$
 -H_b(b,v)\in D_b=
 \frac{H(b_0,v)-H(b_1,v)}{5\cdot10^{-11}}
 +[-1,1]\cdot1.4\cdot10^6\cdot5.2\cdot10^{-11}.
$$

We evaluate $`D_b`$ by interval arithmetic. The mean value theorem gives $`\beta(v)\in b_0+H(b_0,v)/D_b`$.

The [refinement check](refine.py) and its [output](results.txt) yield

$$
 \begin{aligned}
  -7.106750\cdot10^{-9}&<H(b_1,v)<-7.106747\cdot10^{-9},\\
 142.13485&<-H_b(b,v)<142.13504.
 \end{aligned}
$$

Using the balls before rounding for display, set $`b_- = 0.22963485289499073204868,\ b_+ = 0.22963485289499073204994`$. Then

$$
 \boxed{b_-<\beta(u_{\ast})\le\beta(v)<b_+,\qquad b_{\rm sup}<b_+.}
$$

The width is $`1.26\cdot10^{-21}`$. The quantity $`b_-`$ is a lower bound on the local minimum of the nearby branch. It gives no lower bound on $`b_{\rm sup}`$ for general couplings.

## 3. Finite counterexamples and reproduction

Let $`f_{v,b}(j)=\min(j,vm)^{-b}`$ with $`vm`$ left unrounded. This sequence is positive, nonincreasing, and log-convex, with $`j^b f_{v,b}(j)`$ nondecreasing. Put $`N=m+1`$, $`A_m=m^{-1}\sum_{j=1}^m F(j/m)^2`$, and

$$
 H_m=\frac{A_m^2 c_{m+1}[f_{v,b}]}{2mF(1/m)}
$$

Then the [finite transfer from two volumes earlier](../../ratio_break/upper/README.en.md) gives $`|H_m-H|\le427704\,m^{-(1/2-2b)}`$.

The [verification](refine.py) adds the transfer error to $`H(b_0,v)+(b_0-b)D_b`$ and tests each of the following three inequalities.

| Exponent | Size condition | Certified bound on $`H_m`$ |
|---|---|---|
| $`b_-`$ | $`m\ge2^{2304}`$ | $`>9\cdot10^{-21}`$ |
| $`b_+`$ | $`m\ge2^{2304}`$ | $`<-3.8\cdot10^{-23}`$ |
| $`0.22963485289499073205018`$ | $`m\ge2^{2048}`$ | $`<-8\cdot10^{-22}`$ |

Consequently, at $`b_+`$ we have $`c_{m+1}[f_{v,b_+}]<0`$. By continuity at fixed $`m`$, negativity persists at a slightly smaller exponent. The supremum $`b_{\rm sup}`$ is therefore strictly less than $`b_+`$. The value of $`m`$ is one example of a sufficient size. We define $`f_{v,b}`$ anew for each size.

**Verification.** Use Python with python-flint 0.9.0. The following commands recompute error bounds and tests from the saved balls for [main integral 0](part0.json), [main integral 1](part1.json), the [adjoint residual](residual.txt), [second integral 0](offset0.json), and [second integral 1](offset1.json). The tests use 210-bit Arb ball arithmetic and integer and rational comparisons.

~~~sh
python -B generalN/ratio_surf/upper/verify.py
python -B generalN/ratio_surf/upper/location.py
python -B generalN/ratio_surf/upper/refine.py
python -B generalN/ratio_surf/upper/check.py
~~~

An [independent check](check.py) uses interval differences of antiderivatives and direct polynomial sums. We compared 198 small inner integrals, 33 values of the trial adjoint function, and 33 values of reflected $`J`$. We checked the sums for $`B,T,I,X2`$ at the 8343 outer nodes of the main quadrature. See the [check log](check.txt).

To reproduce the double integrals as well, run the following commands before those above. With `--save` they overwrite the accompanying data. Omit the flag for display only. The two parts split the outer index $`k`$ according to $`|k|\bmod2`$.

~~~sh
python -B generalN/ratio_surf/upper/quad.py 0 --save
python -B generalN/ratio_surf/upper/quad.py 1 --save
python -B generalN/ratio_surf/upper/adjoint.py --save
python -B generalN/ratio_surf/upper/shifted.py 0 --save
python -B generalN/ratio_surf/upper/shifted.py 1 --save
~~~

[Candidate generation](proposal.py) uses NumPy least squares. For the adjoint solution we use a candidate from another nearby point in the previous volume and adapt the singular coefficients and related terms to the present settings. The proof uses the rounded integer tables and actual residuals, so it is independent of the least-squares error.
