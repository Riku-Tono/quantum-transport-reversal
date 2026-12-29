# Independent verification of uphill and downhill quantum transport

This audit covers Theorems 1 and 2 of the supplied manuscript and the computational existence proof over a finite range. See quantum_audit.pdf for details. Sites are numbered 0,...,N−1. The Hamiltonian has positive off-diagonal entries J/|i−j|. The diagonal is +di uphill and −di downhill. Reinjection runs from N−1 to 0. The jump rate Γ is per site. In the uniform case the off-diagonal entries decay at rate Γ.

## Reproduction

Tested with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Linux x86-64 and C++17. Extract quantum_audit_code.zip into a fresh directory and run the commands there. All computation is local. The archive contains no binaries. Some steps take several minutes.

### 1. Compare the original code and an independent proof at all 126 chain lengths

    python verify_crossings.py > fresh.csv
    python dual_check.py crossings.csv fresh.csv > fresh_dual.csv
    python compare.py

- verify_crossings.py and crossings.csv are the unchanged supplied files. rerun.csv records a rerun of that program.
- dual_check.py is independent of the original functions. It solves the adjoint equation by complex Schur decomposition and a Sylvester equation. It fixes each computed candidate as a rational with denominator 2^64, then evaluates residuals, encloses times and ratios, determines signs and compares with reference tables using integers and rationals. It accepts any number of reference tables in the original format and stops if it cannot certify an interval.
- dual.csv contains the independent results. lo_min and lo_max give outward-rounded lower and upper bounds on the flux ratio at Γ=1/(10N). hi_min and hi_max do the same at Γ=1/N. max_dual_error_upper is the upward-rounded maximum of four adjoint residual norm bounds in that row.
- compare.py reads the bundled crossings.csv, rerun.csv and dual.csv as exact decimals. It checks that both reference tables enclose all 252 intervals even at the displayed precision. The new fresh.csv and fresh_dual.csv leave these records unchanged. The last digits of approximate solutions and the certified widths can depend on the environment.

### 2. Check the triangle identity, the zero-dephasing formula and a nonuniform counterexample

    python symbolic_audit.py > fresh_symbolic.txt

symbolic.txt records the output. identities.py evaluates the coefficient in Eq. (3) of the manuscript and A and B in Eq. (4) using rationals. symbolic_audit.py directly assembles the real linear system for reinjection including normalization and checks Eq. (4) in 108 cases. For three sites the script writes d for a=d/J. Here g=Γ/J, k=κ/J and r is the relative exit dephasing rate. To check coefficients of degrees 0 through 5 of P, it substitutes r=5/2+t. See page 7 of the audit for p6 and the boundary in r.

The nonuniform counterexample is outside the original theorem. An additional example checks positive roots up to g=10/3 for J normalized to 1, d=10/3 and k=100. In the original units this means J=0.1, d=1/3 and κ=10. It shows that the finite-range interval cannot be transferred to a different κ. The existence conclusion of Theorem 1 does not require the crossing to lie in that interval.

### 3. Count positive roots exactly at the original parameters for N=3,...,16

    c++ -O3 -std=c++17 -shared -fPIC pencil.cpp -o pencil.so
    python count.py 16 > fresh_roots.csv

roots.csv records the output. Set the last argument to 5 for a trial with three through five sites. The calculation uses d=10/N and g=Γ/J in units with J=κ=1. The final two columns give an open interval converted back to Γ in the original units with J=0.1. The script limits n to 16. Building and loading the shared library may require adjustments on other operating systems.

After computing all coefficients, the script counts sign changes in the nonzero coefficients of the cross-product polynomial and checks the signs at both interval endpoints using integers. Each of the 14 cases has one sign change. identities.py independently checks both directions at Γ=0 and the leading coefficient of the time difference under strong dephasing. For the three smallest cases all determinants are also checked by direct SymPy computation.

Working modulo one prime at a time, pencil.cpp eliminates the constant matrix at g=1 and constructs an upper Hessenberg matrix M. Put t=g−1 and let c_j be the leading principal minor of order j of I+tM, with c_0=1. With one-based indices, expansion along the last column gives

    c_j = c_(j-1) + sum_{i=1..j} (-1)^(j-i) t^(j-i+1) M_ij
                         * product_{k=i..j-1} M_(k+1,k) * c_(i-1).

Invalid primes are discarded. Multiply-adds remain below the signed 64-bit limit because primes are at most 1.1×10^9 and each multiply-add is reduced modulo the prime. count.py bounds the coefficients using the product of row sums of absolute coefficients and reconstructs them uniquely by the Chinese remainder theorem. Python integers have arbitrary precision. This computational proof covers a finite set of parameters. Uniqueness for arbitrary N remains outside its scope.

## Reproducibility and sources

- Lawrence, Wang, Segal, [Design Principles for Enhanced Quantum Transport with Site-Dependent Noise, arXiv:2604.23005v1](https://arxiv.org/html/2604.23005v1#S2.SS1). Comparing the two ramp directions is an additional problem.
- Proof manuscript SHA-256 `15823ffcfc5ecc4669a74d5ce68d703c5f2484b5c7b45b3bf991ff8dfcf72397`
- Supplied Python file SHA-256 `c43049e1cce62cc045a3a20043bcf078428dced24e906b9e095efc8af9107a54`
- Supplied CSV SHA-256 `f1754c161fcf28fda6213a628d34a6cd2e0fef453afbf666be5e45d719d6a87d`
- This audit provides neither peer review nor formal verification. It did not assess existence for N>128 at the original parameters, uniqueness for N>16, optimal constants or priority in the literature.
