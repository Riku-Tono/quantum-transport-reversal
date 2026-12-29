# Technical appendices in English and Japanese

[Project overview](README.md) · [日本語](ja/README.md) · [Reproduction guide](START_HERE.md) · [Research index](generalN/README.md)

Start with the [global minimum theorem](generalN/ratio_current/README.en.md) for the sharp threshold. The earlier volumes preserve the bounds and questions known at each stage. For the power-law case, use the [corrected chapter 05](generalN/ratio_threshold/review/05_revised.en.md) for the finite-size scaling proof.

Each row links to the full text in both languages. To read offline, extract a [release ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/v1.1.0) and open the HTML file in the corresponding folder. The equations use MathML and the figures are embedded. Keep the directory structure for links to other volumes, programs and data.

## Contents

1. [The unique global minimizer at the critical exponent](#volume-1) (10)
2. [Numerical estimates for the first negative chain length](#volume-2) (2)
3. [Power-law positivity at all finite sizes](#volume-3) (5)
4. [Review of the all-size positivity proof](#volume-4) (1)
5. [Zeta corrections and finite-size scaling](#volume-5) (12)
6. [General couplings and finite counterexamples](#volume-6) (11)
7. [Refined bounds and the corrected scaling argument](#volume-7) (8)
8. [Finite-size and continuum estimates](#volume-8) (6)
9. [Single-breakpoint profiles and critical exponents](#volume-9) (8)
10. [Variations and the continuum minimum](#volume-10) (9)
11. [Local optimality and searches for competitors](#volume-11) (10)
12. [From finite chains to the continuum threshold](#volume-12) (16)
13. [Positivity through 0.228 and stationary profiles](#volume-13) (14)
14. [Branch estimates and exclusion by distance](#volume-14) (14)
15. [Bounds for nonconstant stationary profiles](#volume-15) (20)
16. [Comparison with the single-breakpoint branch](#volume-16) (15)

The [guide to earlier bounds](generalN/COUPLING_PROOFS.md) connects three steps in the threshold argument. For the separate finite-dephasing results, see the [proof collection](generalN/README.md), [independent audit](verification/quantum_audit.pdf) and [audit reproduction instructions](verification/quantum_audit.en.md) ([code ZIP](verification/quantum_audit_code.zip)).

<a id="volume-1"></a>

## 1. The unique global minimizer at the critical exponent

[Offline HTML](generalN/ratio_current/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [The critical exponent and global minimizer for general couplings](generalN/ratio_current/README.en.md) | [日本語](generalN/ratio_current/README.md) |
| 2 | [A two-point test at short distances for the candidate critical exponent](generalN/ratio_current/short/README.en.md) | [日本語](generalN/ratio_current/short/README.md) |
| 3 | [Nonconstant stationary profiles satisfy a>1/100 and v/u>1/8](generalN/ratio_current/far/README.en.md) | [日本語](generalN/ratio_current/far/README.md) |
| 4 | [Arbitrary changes in the interior at the critical exponent](generalN/ratio_current/central/README.en.md) | [日本語](generalN/ratio_current/central/README.md) |
| 5 | [Reference profiles and trial residuals at the candidate critical exponent](generalN/ratio_current/central/trial.en.md) | [日本語](generalN/ratio_current/central/trial.md) |
| 6 | [Signed comparison of squared amplitudes matched at the origin](generalN/ratio_current/near/README.en.md) | [日本語](generalN/ratio_current/near/README.md) |
| 7 | [Interval checks for cross terms and residuals](generalN/ratio_current/near/cells.en.md) | [日本語](generalN/ratio_current/near/cells.md) |
| 8 | [Local exclusion of first-order stationary points with positive values](generalN/ratio_current/near/stationary.en.md) | [日本語](generalN/ratio_current/near/stationary.md) |
| 9 | [Distance from a nonconstant stationary profile to any one-breakpoint profile](generalN/ratio_current/near/distance.en.md) | [日本語](generalN/ratio_current/near/distance.md) |
| 10 | [Terminal sensitivity bounds the oscillation relative to a single breakpoint](generalN/ratio_current/far/depth.en.md) | [日本語](generalN/ratio_current/far/depth.md) |

<a id="volume-2"></a>

## 2. Numerical estimates for the first negative chain length

[Offline HTML](generalN/claude_beta_star/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Where does N\_c(β) diverge? Identifying the critical exponent β\* = 0.2298](generalN/claude_beta_star/report.en.md) | [日本語](ja/generalN/claude_beta_star/report.md) |
| 2 | [Numerical tables for the first negative chain length](generalN/claude_beta_star/results/tables.en.md) | [日本語](generalN/claude_beta_star/results/tables.md) |

<a id="volume-3"></a>

## 3. Power-law positivity at all finite sizes

[Offline HTML](generalN/beta_positivity/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Lemma A. Positivity at every size including the critical exponent](generalN/beta_positivity/README.en.md) | [日本語](generalN/beta_positivity/README.md) |
| 2 | [Extending Lemma A to all finite chains, including the critical exponent](generalN/beta_positivity/proof.md) | [日本語](ja/generalN/beta_positivity/proof.md) |
| 3 | [Finite-size proof for 2 ≤  n=N-1 ≤ 1024](generalN/beta_positivity/small/README.en.md) | [日本語](generalN/beta_positivity/small/README.md) |
| 4 | [A lemma for verifying intermediate sizes in blocks](generalN/beta_positivity/blocks/README.en.md) | [日本語](generalN/beta_positivity/blocks/README.md) |
| 5 | [A computer-assisted enclosure of the first zero of the continuum coefficient K](generalN/beta_positivity/root/README.en.md) | [日本語](generalN/beta_positivity/root/README.md) |

<a id="volume-4"></a>

## 4. Review of the all-size positivity proof

[Offline HTML](generalN/claude_beta_positivity_review/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Review of extended Lemma A (positivity at all sizes including β\*)](generalN/claude_beta_positivity_review/report.en.md) | [日本語](ja/generalN/claude_beta_positivity_review/report.md) |

<a id="volume-5"></a>

## 5. Zeta corrections and finite-size scaling

[Offline HTML](generalN/research_zeta_asymptotics/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Conclusions. The zeta correction that survives at criticality](generalN/research_zeta_asymptotics/FINAL_REPORT.en.md) | [日本語](generalN/research_zeta_asymptotics/FINAL_REPORT.md) |
| 2 | [00. Starting point and audit](generalN/research_zeta_asymptotics/00_definition_audit.en.md) | [日本語](generalN/research_zeta_asymptotics/00_definition_audit.md) |
| 3 | [01. Finite sums and zeta functions](generalN/research_zeta_asymptotics/01_exact_representation.en.md) | [日本語](generalN/research_zeta_asymptotics/01_exact_representation.md) |
| 4 | [02. Three zeta corrections to the coefficient](generalN/research_zeta_asymptotics/02_asymptotic_expansion.en.md) | [日本語](generalN/research_zeta_asymptotics/02_asymptotic_expansion.md) |
| 5 | [03. Propagation of the correction through the integral equation](generalN/research_zeta_asymptotics/03_operator_correction.en.md) | [日本語](generalN/research_zeta_asymptotics/03_operator_correction.md) |
| 6 | [04. Zeros, the pole and the sign at criticality throughout the convergence interval](generalN/research_zeta_asymptotics/04_critical_sign.en.md) | [日本語](generalN/research_zeta_asymptotics/04_critical_sign.md) |
| 7 | [05. First loss of positivity at each size (superseded)](generalN/research_zeta_asymptotics/05_finite_size_scaling.en.md) | [日本語](generalN/research_zeta_asymptotics/05_finite_size_scaling.md) |
| 8 | [06. Double scaling and the sign](generalN/research_zeta_asymptotics/06_double_scaling.en.md) | [日本語](generalN/research_zeta_asymptotics/06_double_scaling.md) |
| 9 | [07. Explicit remainder bound through the second correction](generalN/research_zeta_asymptotics/07_remainder_bounds.en.md) | [日本語](generalN/research_zeta_asymptotics/07_remainder_bounds.md) |
| 10 | [08. Independent computation of finite sums and zeta corrections](generalN/research_zeta_asymptotics/08_numerical_verification.en.md) | [日本語](generalN/research_zeta_asymptotics/08_numerical_verification.md) |
| 11 | [09. Prior work on zeta corrections and criticality](generalN/research_zeta_asymptotics/09_literature_review.en.md) | [日本語](generalN/research_zeta_asymptotics/09_literature_review.md) |
| 12 | [Open problems in order of priority](generalN/research_zeta_asymptotics/OPEN_PROBLEMS.en.md) | [日本語](generalN/research_zeta_asymptotics/OPEN_PROBLEMS.md) |

<a id="volume-6"></a>

## 6. General couplings and finite counterexamples

[Offline HTML](generalN/general_coupling/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [How far can adjacent ratios guarantee positivity?](generalN/general_coupling/README.en.md) | [日本語](generalN/general_coupling/README.md) |
| 2 | [Checking the transport coefficient and deriving it for general couplings](generalN/general_coupling/audit/README.en.md) | [日本語](generalN/general_coupling/audit/README.md) |
| 3 | [Positivity at every size from adjacent ratios alone](generalN/general_coupling/ratio/README.en.md) | [日本語](generalN/general_coupling/ratio/README.md) |
| 4 | [Supplement. Extending the adjacent-ratio exponent cap to 0.2005](generalN/general_coupling/ratio/sharpen.en.md) | [日本語](generalN/general_coupling/ratio/sharpen.md) |
| 5 | [A counterexample under a local decay cap of 0.2297](generalN/general_coupling/extremal/README.en.md) | [日本語](generalN/general_coupling/extremal/README.md) |
| 6 | [Proving negativity at a specific finite size](generalN/general_coupling/finite_negative.en.md) | [日本語](generalN/general_coupling/finite_negative.md) |
| 7 | [Limit and further sign changes for a fixed regularly varying sequence](generalN/general_coupling/regular.en.md) | [日本語](generalN/general_coupling/regular.md) |
| 8 | [Arbitrarily many sign changes with one decaying sequence](generalN/general_coupling/oscillation.en.md) | [日本語](generalN/general_coupling/oscillation.md) |
| 9 | [Counterexamples, signs for short chains and admissible intervals at the next distance](generalN/general_coupling/experiments/README.en.md) | [日本語](generalN/general_coupling/experiments/README.md) |
| 10 | [Counterexamples to necessity. Two families positive at every size](generalN/general_coupling/audit/necessity.en.md) | [日本語](generalN/general_coupling/audit/necessity.md) |
| 11 | [Prior work on general couplings and its scope](generalN/general_coupling/literature.en.md) | [日本語](generalN/general_coupling/literature.md) |

<a id="volume-7"></a>

## 7. Refined bounds and the corrected scaling argument

[Offline HTML](generalN/ratio_threshold/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Critical exponent for general couplings and response to the review](generalN/ratio_threshold/README.en.md) | [日本語](generalN/ratio_threshold/README.md) |
| 2 | [Row bounds on the quadratic form after reflection](generalN/ratio_threshold/finite/row.en.md) | [日本語](generalN/ratio_threshold/finite/row.md) |
| 3 | [Uniform finite-size positivity under the adjacent-ratio constraint](generalN/ratio_threshold/finite/README.en.md) | [日本語](generalN/ratio_threshold/finite/README.md) |
| 4 | [Two cut-sum estimates](generalN/ratio_threshold/alternative/README.en.md) | [日本語](generalN/ratio_threshold/alternative/README.md) |
| 5 | [Cut sums and a dual inequality covering every sequence at large sizes](generalN/ratio_threshold/large/README.en.md) | [日本語](generalN/ratio_threshold/large/README.md) |
| 6 | [A counterexample lowering the upper bound on the critical exponent for all coupling sequences](generalN/ratio_threshold/upper/README.en.md) | [日本語](generalN/ratio_threshold/upper/README.md) |
| 7 | [Independent check of the review calculations for volume 1](generalN/ratio_threshold/review/README.en.md) | [日本語](generalN/ratio_threshold/review/README.md) |
| 8 | [05. First loss of positivity at each size, revised after review](generalN/ratio_threshold/review/05_revised.en.md) | [日本語](generalN/ratio_threshold/review/05_revised.md) |

<a id="volume-8"></a>

## 8. Finite-size and continuum estimates

[Offline HTML](generalN/ratio_next/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Positivity for all chain lengths and finite counterexamples for general couplings](generalN/ratio_next/README.en.md) | [日本語](generalN/ratio_next/README.md) |
| 2 | [Extending the finite range with a single central cut](generalN/ratio_next/finite/README.en.md) | [日本語](generalN/ratio_next/finite/README.md) |
| 3 | [Adjusting the weights of paired triangle sums](generalN/ratio_next/row/README.en.md) | [日本語](generalN/ratio_next/row/README.md) |
| 4 | [Positivity for every large size](generalN/ratio_next/large/README.en.md) | [日本語](generalN/ratio_next/large/README.md) |
| 5 | [A one-breakpoint counterexample at b=0.229635](generalN/ratio_next/upper/README.en.md) | [日本語](generalN/ratio_next/upper/README.md) |
| 6 | [Lowering the counterexample exponent again](generalN/ratio_next/upper/extra.en.md) | [日本語](generalN/ratio_next/upper/extra.md) |

<a id="volume-9"></a>

## 9. Single-breakpoint profiles and critical exponents

[Offline HTML](generalN/ratio_break/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Positivity at every size and the location of the breakpoint](generalN/ratio_break/README.en.md) | [日本語](generalN/ratio_break/README.md) |
| 2 | [Finite-size positivity at b=0.230 for n ≤ 2²⁴](generalN/ratio_break/finite/README.en.md) | [日本語](generalN/ratio_break/finite/README.md) |
| 3 | [Large chains, cuts near zero and monotonicity across distances](generalN/ratio_break/large/README.en.md) | [日本語](generalN/ratio_break/large/README.md) |
| 4 | [A stronger counterexample by moving the breakpoint away from 2/3](generalN/ratio_break/upper/README.en.md) | [日本語](generalN/ratio_break/upper/README.md) |
| 5 | [Why is the breakpoint close to 2/3?](generalN/ratio_break/variation/README.en.md) | [日本語](generalN/ratio_break/variation/README.md) |
| 6 | [Interval proof for the first derivative with respect to the breakpoint](generalN/ratio_break/variation/certificate.en.md) | [日本語](generalN/ratio_break/variation/certificate.md) |
| 7 | [Derivative bounds for the continuum root branch](generalN/ratio_break/variation/branch.en.md) | [日本語](generalN/ratio_break/variation/branch.md) |
| 8 | [Bracketing the zero at each breakpoint to lower the upper bound](generalN/ratio_break/narrow.en.md) | [日本語](generalN/ratio_break/narrow.md) |

<a id="volume-10"></a>

## 10. Variations and the continuum minimum

[Offline HTML](generalN/ratio_wave/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Positivity for every size and the worst-case profile for general couplings](generalN/ratio_wave/README.en.md) | [日本語](generalN/ratio_wave/README.md) |
| 2 | [Proving positivity at every size for two exponents](generalN/ratio_wave/positive/README.en.md) | [日本語](generalN/ratio_wave/positive/README.md) |
| 3 | [Bounding the cut loss by a moving average](generalN/ratio_wave/positive/shift.en.md) | [日本語](generalN/ratio_wave/positive/shift.md) |
| 4 | [A row bound using all three amplitudes together](generalN/ratio_wave/positive/triangle.en.md) | [日本語](generalN/ratio_wave/positive/triangle.md) |
| 5 | [Positivity for every size even at b=0.230 with amplitude ratio at most 50](generalN/ratio_wave/cap/README.en.md) | [日本語](generalN/ratio_wave/cap/README.md) |
| 6 | [Correcting the endpoint residual to enclose the zero at breakpoint 0.6661973](generalN/ratio_wave/upper/README.en.md) | [日本語](generalN/ratio_wave/upper/README.md) |
| 7 | [Minimizing over one breakpoint and taking variations over general couplings](generalN/ratio_wave/variation/README.en.md) | [日本語](generalN/ratio_wave/variation/README.md) |
| 8 | [Strict convexity in the breakpoint and the minimizing critical exponent](generalN/ratio_wave/variation/convexity.en.md) | [日本語](generalN/ratio_wave/variation/convexity.md) |
| 9 | [Necessary conditions for a worst-case profile in the continuum limit](generalN/ratio_wave/global.en.md) | [日本語](generalN/ratio_wave/global.md) |

<a id="volume-11"></a>

## 11. Local optimality and searches for competitors

[Offline HTML](generalN/ratio_surf/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Results on all-size positivity and local optimality of one breakpoint](generalN/ratio_surf/README.en.md) | [日本語](generalN/ratio_surf/README.md) |
| 2 | [Positivity at all sizes using short-distance differences and intermediate-distance amplitudes](generalN/ratio_surf/positive/README.en.md) | [日本語](generalN/ratio_surf/positive/README.md) |
| 3 | [Incorporating the effect of reduced intermediate-distance amplitude into row tail sums](generalN/ratio_surf/positive/triangle.en.md) | [日本語](generalN/ratio_surf/positive/triangle.md) |
| 4 | [Local comparison with arbitrarily many switches and necessary conditions for a counterexample](generalN/ratio_surf/local/README.en.md) | [日本語](generalN/ratio_surf/local/README.md) |
| 5 | [Enclosing the second variation in height with three trial solutions](generalN/ratio_surf/local/certificate.en.md) | [日本語](generalN/ratio_surf/local/certificate.md) |
| 6 | [Comparing multiple breakpoints with a single breakpoint in the interior](generalN/ratio_surf/middle/README.en.md) | [日本語](generalN/ratio_surf/middle/README.md) |
| 7 | [The critical supremum for general couplings and the rate of approximation by finitely many breakpoints](generalN/ratio_surf/middle/approx.en.md) | [日本語](generalN/ratio_surf/middle/approx.md) |
| 8 | [Refining the upper bound with the adjoint equation](generalN/ratio_surf/upper/README.en.md) | [日本語](generalN/ratio_surf/upper/README.md) |
| 9 | [Proving the error bound for the adjoint correction](generalN/ratio_surf/upper/derivation.en.md) | [日本語](generalN/ratio_surf/upper/derivation.md) |
| 10 | [Minimizing breakpoint location and comparison at the same finite size](generalN/ratio_surf/upper/location.en.md) | [日本語](generalN/ratio_surf/upper/location.md) |

<a id="volume-12"></a>

## 12. From finite chains to the continuum threshold

[Offline HTML](generalN/ratio_crest/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [The continuum limit determines the threshold for positivity at every finite size](generalN/ratio_crest/README.en.md) | [日本語](generalN/ratio_crest/README.md) |
| 2 | [Positivity at all sizes using row position and tangents to a quadratic](generalN/ratio_crest/positive/README.en.md) | [日本語](generalN/ratio_crest/positive/README.md) |
| 3 | [Row suffix sums using intermediate-distance monotonicity and long-distance mass](generalN/ratio_crest/row/README.en.md) | [日本語](generalN/ratio_crest/row/README.md) |
| 4 | [Positivity at every size even at exponent 0.230 for amplitude ratios up to 180](generalN/ratio_crest/cap/README.en.md) | [日本語](generalN/ratio_crest/cap/README.md) |
| 5 | [Suffix sums at exponent 0.230 and improvements from row position](generalN/ratio_crest/caprow/README.en.md) | [日本語](generalN/ratio_crest/caprow/README.md) |
| 6 | [Determining the sign of one-breakpoint sensitivity throughout the interior and at both ends](generalN/ratio_crest/sensitivity/README.en.md) | [日本語](generalN/ratio_crest/sensitivity/README.md) |
| 7 | [Enclosing the sensitivity density on 8192 cells](generalN/ratio_crest/sensitivity/mesh.en.md) | [日本語](generalN/ratio_crest/sensitivity/mesh.md) |
| 8 | [Density error for the true solution and continuity close to the breakpoint](generalN/ratio_crest/sensitivity/constants.en.md) | [日本語](generalN/ratio_crest/sensitivity/constants.md) |
| 9 | [An explicit local comparison radius for arbitrary configurations](generalN/ratio_crest/sensitivity/radius.en.md) | [日本語](generalN/ratio_crest/sensitivity/radius.md) |
| 10 | [Necessary conditions for another profile to outperform one breakpoint](generalN/ratio_crest/global.en.md) | [日本語](generalN/ratio_crest/global.md) |
| 11 | [A sharper one-breakpoint upper bound and the sizes admitting counterexamples](generalN/ratio_crest/upper/README.en.md) | [日本語](generalN/ratio_crest/upper/README.md) |
| 12 | [The leading finite-lattice correction is always nonnegative](generalN/ratio_crest/upper/transfer.en.md) | [日本語](generalN/ratio_crest/upper/transfer.md) |
| 13 | [Finite-size critical exponents for general couplings approach the limit from above](generalN/ratio_crest/upper/critical.en.md) | [日本語](generalN/ratio_crest/upper/critical.md) |
| 14 | [Positivity at large amplitude ratios and equality of the critical exponents](generalN/ratio_crest/upper/cutoff.en.md) | [日本語](generalN/ratio_crest/upper/cutoff.md) |
| 15 | [A positive lower bound of the same order at every size even at the threshold](generalN/ratio_crest/sensitivity/rate.en.md) | [日本語](generalN/ratio_crest/sensitivity/rate.md) |
| 16 | [Differentiating the exponent to improve the general-coupling lower bound](generalN/ratio_crest/sensitivity/lower.en.md) | [日本語](generalN/ratio_crest/sensitivity/lower.md) |

<a id="volume-13"></a>

## 13. Positivity through 0.228 and stationary profiles

[Offline HTML](generalN/ratio_peak/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Positivity at exponent 0.228 for every chain length and the global question](generalN/ratio_peak/README.en.md) | [日本語](generalN/ratio_peak/README.md) |
| 2 | [Positivity at exponent 0.228 for all sizes](generalN/ratio_peak/positive/README.en.md) | [日本語](generalN/ratio_peak/positive/README.md) |
| 3 | [Amplitude at distance 1/4 and the cut error](generalN/ratio_peak/positive/inner.en.md) | [日本語](generalN/ratio_peak/positive/inner.md) |
| 4 | [Short-distance margin under four amplitude constraints](generalN/ratio_peak/positive/short.en.md) | [日本語](generalN/ratio_peak/positive/short.md) |
| 5 | [Rate of change as the exponent increases past 0.228](generalN/ratio_peak/slope/README.en.md) | [日本語](generalN/ratio_peak/slope/README.md) |
| 6 | [The single-breakpoint critical exponent and the general-coupling upper bound](generalN/ratio_peak/upper/README.en.md) | [日本語](generalN/ratio_peak/upper/README.md) |
| 7 | [Single-breakpoint derivatives and values from adjoint residuals](generalN/ratio_peak/upper/derivation.en.md) | [日本語](generalN/ratio_peak/upper/derivation.md) |
| 8 | [Interval excluding other single-breakpoint stationary points](generalN/ratio_peak/upper/curve.en.md) | [日本語](generalN/ratio_peak/upper/curve.md) |
| 9 | [Length of the initial power law required of a competitor to the single-breakpoint candidate](generalN/ratio_peak/stationary/README.en.md) | [日本語](generalN/ratio_peak/stationary/README.md) |
| 10 | [A constant interval of length at least 0.002 at the right endpoint](generalN/ratio_peak/stationary/tail.en.md) | [日本語](generalN/ratio_peak/stationary/tail.md) |
| 11 | [Extending the initial power law farther from the origin](generalN/ratio_peak/stationary/extend.en.md) | [日本語](generalN/ratio_peak/stationary/extend.md) |
| 12 | [How close can a nonconstant stationary point be to the constant profile?](generalN/ratio_peak/stationary/isolation.en.md) | [日本語](generalN/ratio_peak/stationary/isolation.md) |
| 13 | [Two amplitude values exclude stationary profiles other than the single-breakpoint candidate](generalN/ratio_peak/global/README.en.md) | [日本語](generalN/ratio_peak/global/README.md) |
| 14 | [Amplitude bound for bounded stationary points and a three-point test](generalN/ratio_peak/global/amplitude.en.md) | [日本語](generalN/ratio_peak/global/amplitude.md) |

<a id="volume-14"></a>

## 14. Branch estimates and exclusion by distance

[Offline HTML](generalN/ratio_tide/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [The threshold for one breakpoint and bounds for general couplings](generalN/ratio_tide/README.en.md) | [日本語](generalN/ratio_tide/README.md) |
| 2 | [Raising the all-size lower bound for general couplings](generalN/ratio_tide/lower/README.en.md) | [日本語](generalN/ratio_tide/lower/README.md) |
| 3 | [Continuous triangular integrals and suffix-sum margins](generalN/ratio_tide/lower/rows.en.md) | [日本語](generalN/ratio_tide/lower/rows.md) |
| 4 | [How far can finite-size counterexamples be excluded at exponent 0.229?](generalN/ratio_tide/cap/README.en.md) | [日本語](generalN/ratio_tide/cap/README.md) |
| 5 | [Continuous triangular integrals and suffix-sum margins](generalN/ratio_tide/positive/rows.en.md) | [日本語](generalN/ratio_tide/positive/rows.md) |
| 6 | [A short-distance condition that removes the amplitude-ratio restriction at exponent 0.229](generalN/ratio_tide/moment/README.en.md) | [日本語](generalN/ratio_tide/moment/README.md) |
| 7 | [Comparing breakpoint positions on the full interval at the candidate critical exponent](generalN/ratio_tide/global/README.en.md) | [日本語](generalN/ratio_tide/global/README.md) |
| 8 | [Residuals and quadrature errors for 94 breakpoint positions](generalN/ratio_tide/global/quadrature.en.md) | [日本語](generalN/ratio_tide/global/quadrature.md) |
| 9 | [Determining the critical exponent for one breakpoint over all positions and exponents](generalN/ratio_tide/branch/README.en.md) | [日本語](generalN/ratio_tide/branch/README.md) |
| 10 | [How far can competitors distant from the one-breakpoint profile be excluded?](generalN/ratio_tide/global/exclusion.en.md) | [日本語](generalN/ratio_tide/global/exclusion.md) |
| 11 | [Simultaneous coverage of neighborhoods of all breakpoints at exponent 0.229](generalN/ratio_tide/branch/distance.en.md) | [日本語](generalN/ratio_tide/branch/distance.md) |
| 12 | [The single-breakpoint upper bound and finite-size counterexamples](generalN/ratio_tide/upper/README.en.md) | [日本語](generalN/ratio_tide/upper/README.md) |
| 13 | [Combining errors by differentiating the adjoint equation](generalN/ratio_tide/upper/errors.en.md) | [日本語](generalN/ratio_tide/upper/errors.md) |
| 14 | [Exclusion of stationary points as a single breakpoint moves](generalN/ratio_tide/upper/wide.en.md) | [日本語](generalN/ratio_tide/upper/wide.md) |

<a id="volume-15"></a>

## 15. Bounds for nonconstant stationary profiles

[Offline HTML](generalN/ratio_swell/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [The critical exponent for general couplings and the exclusion of bounded nonconstant stationary points](generalN/ratio_swell/README.en.md) | [日本語](generalN/ratio_swell/README.md) |
| 2 | [Positivity at all sizes for general couplings](generalN/ratio_swell/lower/README.en.md) | [日本語](generalN/ratio_swell/lower/README.md) |
| 3 | [Improving the lower bound for general couplings by further subdivision](generalN/ratio_swell/lower/extension.en.md) | [日本語](generalN/ratio_swell/lower/extension.md) |
| 4 | [Two comparisons on the first cell](generalN/ratio_swell/lower/first.en.md) | [日本語](generalN/ratio_swell/lower/first.md) |
| 5 | [Row comparison and lower bounds on tail sums](generalN/ratio_swell/lower/rows.en.md) | [日本語](generalN/ratio_swell/lower/rows.md) |
| 6 | [Results at exponent 0.229 without an amplitude-ratio restriction](generalN/ratio_swell/short/README.en.md) | [日本語](generalN/ratio_swell/short/README.md) |
| 7 | [Positivity near a single breakpoint using the exponent gap](generalN/ratio_swell/short/near.en.md) | [日本語](generalN/ratio_swell/short/near.md) |
| 8 | [Testing exponent deviations separately on either side of the breakpoint](generalN/ratio_swell/short/sides.en.md) | [日本語](generalN/ratio_swell/short/sides.md) |
| 9 | [Excluding all bounded nonconstant stationary points](generalN/ratio_swell/stationary/README.en.md) | [日本語](generalN/ratio_swell/stationary/README.md) |
| 10 | [Two necessary amplitude moments, including for unbounded stationary points](generalN/ratio_swell/stationary/moments.en.md) | [日本語](generalN/ratio_swell/stationary/moments.md) |
| 11 | [Bounding the maximum amplitude by sensitivity at the origin](generalN/ratio_swell/stationary/origin.en.md) | [日本語](generalN/ratio_swell/stationary/origin.md) |
| 12 | [A pure power from the origin to at least 2⁻¹² at every nonconstant stationary point](generalN/ratio_swell/stationary/prefix.en.md) | [日本語](generalN/ratio_swell/stationary/prefix.md) |
| 13 | [Lower bound on sensitivity at the start of a constant tail](generalN/ratio_swell/stationary/terminal.en.md) | [日本語](generalN/ratio_swell/stationary/terminal.md) |
| 14 | [Extension across the range containing the critical exponent and restrictions on counterexamples at 0.229](generalN/ratio_swell/stationary/window.en.md) | [日本語](generalN/ratio_swell/stationary/window.md) |
| 15 | [Restoring the exponent from the outside and reducing arbitrary central switches to one breakpoint](generalN/ratio_swell/global/README.en.md) | [日本語](generalN/ratio_swell/global/README.md) |
| 16 | [Sensitivity margins and interval averages from a moving center](generalN/ratio_swell/global/density.en.md) | [日本語](generalN/ratio_swell/global/density.md) |
| 17 | [Extracting a margin at exponent 0.229 by integration at the left endpoint](generalN/ratio_swell/global/gap.en.md) | [日本語](generalN/ratio_swell/global/gap.md) |
| 18 | [Bounding the second variation using only the first responses in both directions](generalN/ratio_swell/global/hessian.en.md) | [日本語](generalN/ratio_swell/global/hessian.md) |
| 19 | [Allowing free exponents on the first 0.002 when the middle region is close to the candidate](generalN/ratio_swell/global/prefix.en.md) | [日本語](generalN/ratio_swell/global/prefix.md) |
| 20 | [Excluding other stationary points under breakpoint variation on an interval of width 0.079](generalN/ratio_swell/branch/README.en.md) | [日本語](generalN/ratio_swell/branch/README.md) |

<a id="volume-16"></a>

## 16. Comparison with the single-breakpoint branch

[Offline HTML](generalN/ratio_reef/report.en.html) · [Contents](#contents)

| Section | English | 日本語 |
|---:|---|---|
| 1 | [Positivity at exponent 0.229 without an amplitude-ratio cap and bounds on unbounded stationary points](generalN/ratio_reef/README.en.md) | [日本語](generalN/ratio_reef/README.md) |
| 2 | [Covering arbitrary central variations by superposing intervals](generalN/ratio_reef/central/README.en.md) | [日本語](generalN/ratio_reef/central/README.md) |
| 3 | [Interval endpoints, singular terms and arithmetic errors](generalN/ratio_reef/central/interval.en.md) | [日本語](generalN/ratio_reef/central/interval.md) |
| 4 | [The 46 reference profiles at exponent 0.229 and their adjoint residuals](generalN/ratio_reef/lower/README.en.md) | [日本語](generalN/ratio_reef/lower/README.md) |
| 5 | [First-order stationarity at all single-breakpoint locations](generalN/ratio_reef/stationary/README.en.md) | [日本語](generalN/ratio_reef/stationary/README.md) |
| 6 | [Enclosing breakpoint sensitivity with the primal and response residuals](generalN/ratio_reef/stationary/bounds.en.md) | [日本語](generalN/ratio_reef/stationary/bounds.md) |
| 7 | [Verifying residuals and derivative signs over full position intervals](generalN/ratio_reef/stationary/interpolation.en.md) | [日本語](generalN/ratio_reef/stationary/interpolation.md) |
| 8 | [Excluding general stationary profiles near any single breakpoint](generalN/ratio_reef/stationary/distance.en.md) | [日本語](generalN/ratio_reef/stationary/distance.md) |
| 9 | [Excluding distant stationary points by the ratio of the initial scale to the terminal location](generalN/ratio_reef/stationary/far.en.md) | [日本語](generalN/ratio_reef/stationary/far.md) |
| 10 | [Comparing deviations from the single-breakpoint profile by averaging intervals](generalN/ratio_reef/comparison/README.en.md) | [日本語](generalN/ratio_reef/comparison/README.md) |
| 11 | [Bounding two residuals by one square](generalN/ratio_reef/comparison/method.en.md) | [日本語](generalN/ratio_reef/comparison/method.md) |
| 12 | [Interval enclosures for the residuals](generalN/ratio_reef/comparison/cells.en.md) | [日本語](generalN/ratio_reef/comparison/cells.md) |
| 13 | [Using the decrease beyond the cut in the origin comparison](generalN/ratio_reef/comparison/prefix.en.md) | [日本語](generalN/ratio_reef/comparison/prefix.md) |
| 14 | [Measuring changes on both sides at the candidate critical exponent](generalN/ratio_reef/comparison/balanced.en.md) | [日本語](generalN/ratio_reef/comparison/balanced.md) |
| 15 | [Necessary sensitivity integral bounds including stationary points of positive value](generalN/ratio_reef/comparison/stationary.en.md) | [日本語](generalN/ratio_reef/comparison/stationary.md) |

## Rebuild the HTML reports

Run `python generalN/build_appendices.py` from the repository root with Pandoc installed. The builder checks the equation counts and local links in each volume. The Japanese reports use their original build scripts.
