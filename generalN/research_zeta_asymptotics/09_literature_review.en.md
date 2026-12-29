# 09. Prior work on zeta corrections and criticality

**English** · [日本語](09_literature_review.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

## 1. Conclusions of the comparison

**The appearance of the zeta function in corrections to power sums is known.** What requires a separate proof here is which singular terms survive, and with what coefficients, after combining the solutions of two equations, endpoint values, an interior quadratic form and the exit term. The finite-system quantity $`c_N`$ is prescribed. Computing a continuum solution by high-accuracy quadrature and determining the systematic discrepancy on the original lattice with $`n=N-1`$ sites are distinct tasks.

The discussion below identifies the scope of the public references consulted in this study and distinguishes their results from additional proofs in this repository.

## 2. Zeta functions and endpoint power sums

Substituting $`a=1,m=n`$ into the finite-shift formula of NIST [DLMF §25.11(i), especially Eq. 25.11.4](https://dlmf.nist.gov/25.11#E4) gives, for $`u\ne1`$,

$$
 H_n^{(u)}=\sum_{j=1}^{n} j^{-u}
 =\zeta(u)-\zeta(u,n+1).
$$

At $`u=1`$ the two poles cancel because both have residue 1. Numerically subtracting two separately divergent quantities is invalid.
[DLMF §25.11(xii), Eq. 25.11.43](https://dlmf.nist.gov/25.11#E43) gives the large-argument expansion of the Hurwitz zeta function. For fixed $`0<u<1`$, applying it to $`H_n^{(u)}=\zeta(u)-\zeta(u,n)+n^{-u}`$ gives

$$
 \frac1{1-u}-n^{u-1}H_n^{(u)}
 =-\zeta(u)n^{u-1}-\frac1{2n}+\frac{u}{12n^2}+O_u(n^{-4}).
$$

Thus $`Z(u)`$, defined as a positive-term series in the [earlier positivity proof, §8](../beta_positivity/proof.md), equals $`-\zeta(u)`$. This identification directly applies a known formula. For $`0<u<1`$ the defining series $`\sum j^{-u}`$ diverges, and $`\zeta(u)`$ here denotes the analytically continued value. At $`u=0`$ the first two terms above cancel. A fixed-parameter expansion alone gives no uniform treatment near $`u=1`$.

G. Nemes's [Error bounds for the asymptotic expansion of the Hurwitz zeta function](https://arxiv.org/abs/1702.05316) analyzes remainders in the expansion of this special function. Uniform use requires checking the hypotheses on parameters and truncation order. The transport coefficient as a whole has a separate remainder.

## 3. Generalized Euler–Maclaurin formulas and long-range kernels

A. Sidi's [Euler–Maclaurin expansions for integrals with endpoint singularities, Numerische Mathematik 98 (2004), 371–387](https://asidi.cswp.cs.technion.ac.il/wp-content/uploads/sites/142/2023/03/P084_Numer.Math_.E-M.pdf) systematically treats trapezoidal expansions for functions with algebraic and logarithmic endpoint singularities on finite intervals. Endpoint expansions help predict fractional powers and logarithms. When the discrete solution itself varies with $`n`$, one needs both the expansion for a fixed integrand and the error from replacing the discrete solution by the continuum solution.

A. A. Buchheit and T. Keßler's [Singular Euler–Maclaurin expansion](https://arxiv.org/abs/2003.12422) analyzes sums of products of singular and smooth factors in long-range interactions. Separating a known singular factor is useful here too. In this problem, endpoint singularities from the right-hand side and solution overlap with the diagonal singularity of the distance kernel. Transferring higher convergence rates requires proving smoothness of the remaining factors.

## 4. Weakly singular Fredholm equations, Nyström discretization and singular quadrature

Sidi and Israeli's [Quadrature methods for periodic singular and weakly singular Fredholm integral equations, Journal of Scientific Computing 3 (1988), 201–231](https://cris.biu.ac.il/en/publications/quadrature-methods-for-periodic-singular-and-weakly-singular-fred/) transfers quadrature for periodic singular functions to the solution of singular and weakly singular Fredholm equations. We share this step from quadrature to solution. Here the interval endpoints are separate. Periodic extension would alter the jump at the entrance and the singularity near the exit.

B. Wu and P.-G. Martinsson's [Zeta Correction](https://arxiv.org/abs/2007.13898) connects the punctured trapezoidal rule to the Riemann zeta function and constructs high-order corrections for boundary integral equations on smooth closed curves. A [comparison of Nyström discretizations for weakly singular kernels on smooth planar curves](https://users.oden.utexas.edu/~pgm/Pubs/2011_hao_nystrom.pdf) also treats several ways of correcting coefficients near the diagonal. Applying high-order corrections to the original finite lattice would change the very finite-size effect under study. They can be used to evaluate the continuum coefficient, but certifying $`c_N`$ for the uncorrected lattice requires restoring the difference from the original weights.

I. G. Graham's [Singularity expansions for the solutions of second kind Fredholm integral equations with weakly singular convolution kernels, Journal of Integral Equations 4 (1982), 1–30](https://researchportal.bath.ac.uk/en/publications/singularity-expansions-for-the-solutions-of-second-kind-fredholm-/) treats singular terms in solutions of second-kind equations with weakly singular convolution kernels. In our equations,
$`L=M_m-T_s`$ and $`T_sg=\int |x-y|^{-s}g(y)\,dy`$, the multiplication operator $`M_m`$ is nonconstant. Multiplying by $`m^{-1}`$ destroys the dependence of the kernel on $`x-y`$ alone. Applying solution regularity results directly would require further argument.

## 5. Spectral approximation of operators

J. E. Osborn's [Spectral Approximation for Compact Operators, Mathematics of Computation 29 (1975)](https://www.jstor.org/stable/2005282) treats approximation of eigenvalues and generalized eigenvectors of compact operators. Here, for $`s=2\beta<1/2`$, the operator $`T_s`$ is compact because its kernel is square integrable. But $`L`$ has a nonzero multiplication part, so compactness cannot be assumed for all of $`L`$. We need coercivity on the mean-zero subspace, errors in the right-hand side and kernel, and error propagation to the solution and endpoint values. The exponent $`\beta_*`$ is a zero of the scalar $`K`$, independent of the condition that an eigenvalue of $`L`$ vanishes. The constant mode is a zero mode for every $`\beta`$.

## 6. Finite-size scaling

M. E. Fisher and M. N. Barber's [Scaling Theory for Finite-Size Effects in the Critical Region, Physical Review Letters 28 (1972), 1516](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.28.1516) distinguishes finite-size critical shifts from rounding. Here too the shift of $`\beta_c(N)`$ and the limit of $`\beta=\beta_*+x n^{-p_*}`$ require separate checks.

Suppose $`C_n(b)=K(b)+A(b)n^{-p(b)}+o(n^{-p(b)})`$ holds with a uniform remainder, $`K`$ has a simple zero, $`A`$ is continuous, $`p`$ is locally Lipschitz and $`p_*=p(\beta_*)>0`$. Then, setting $`b=\beta_*+x n^{-p_*}`$,
we obtain $`n^{p_*}C_n(b)\to K'(\beta_*)x+A(\beta_*)`$ uniformly for bounded $`x`$.
Indeed, $`|p(b)-p_*|\log n=O(n^{-p_*}\log n)`$.
This follows by Taylor expansion. Establishing that the zero is the first requires sign control outside the region. Local uniqueness needs additional information such as control of derivatives. The specific exponent and amplitude depend on computation of this coefficient.

## 7. Status of the results

|Status|Content|
|---|---|
|Known formulas and methods|Hurwitz zeta finite shift, power-sum expansions, singular quadrature and approximation theory for compact operators|
|Direct applications|Positive-term series $`Z(u)=-\zeta(u)`$ and first-order scaling assuming a uniform correction formula and simple zero|
|Previously obtained within this project|Lattice error (13) in the [earlier proof](../beta_positivity/proof.md), positive critical coefficient and divergence law for the first negative size|
|Problem-specific derivation required|How $`u=4\beta`$ arises from products of solutions, whether the candidate $`u=3\beta`$ propagates from the exit term to the final coefficient, and the location and uniqueness of the first finite-system loss of positivity|
|Novelty unconfirmed|Priority for the critical exponent, amplitude and signs at all sizes under identical entrance and exit conditions and normalization|

The public searches for this review also combined the fields above with power-law chain, dephasing, transport, interference, sign reversal and digits of the candidate zero. No work consulted gave the same sign theorem for the finite sum. Searches focused on public English-language material, and for some papers only bibliographic details or abstracts were checked. This comparison makes no priority claim. The validity of each order rests on the derivations and remainder estimates in this study.
