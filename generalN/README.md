# Quantum transport reversal for arbitrary chain lengths

**English** · [日本語](../ja/generalN/README.md)

[Project overview](../README.md) · [All technical appendices](../APPENDICES.md) · [Proof for the full range](theta_proof/report.md) · [Claude’s review](claude_theta_review/report.md)

## Coupling and the strong-dephasing coefficient

[Overview and sign convention](../README.md#how-the-coupling-changes-the-sign) · [Run the coupling checks](../README.md#check-the-coupling-results-from-a-clone)

| Question | Where to start |
|---|---|
| Why does the sign change at 14 sites? | [Exact decomposition](general_coupling/audit/README.en.md) and [table of rational values](general_coupling/audit/results.csv) |
| How does the first negative size diverge? | [Initial numerical study](claude_beta_star/README.md), [all-sizes positivity proof](beta_positivity/proof.md), [checks](beta_positivity/README.en.md) and [review](claude_beta_positivity_review/README.md) |
| What remains when the leading term vanishes? | [Zeta corrections](research_zeta_asymptotics/FINAL_REPORT.en.md), [revised chapter 05](ratio_threshold/review/05_revised.en.md) and [finite-size data](research_zeta_asymptotics/results/comparison.csv) |
| What if the coupling is not a power law? | [First counterexamples](general_coupling/README.en.md), [refined estimates](ratio_threshold/README.en.md), [repeated sign changes as size varies](ratio_next/upper/extra.en.md) and [the breakpoint family](ratio_break/README.en.md) |
| Can adding breakpoints lower the threshold? | [Continuum minimizers](ratio_wave/global.en.md), [local comparison](ratio_surf/local/README.en.md) and [numerical searches](ratio_surf/middle/README.en.md) |
| Can a finite chain reach zero first? | [Equality of the thresholds](ratio_crest/upper/cutoff.en.md) and [finite-size corrections](ratio_crest/upper/critical.en.md) |
| What bounds hold for all admissible couplings? | [Positivity through 0.228](ratio_peak/README.en.md), [positivity at 0.228](ratio_peak/positive/README.en.md), [lower bound](ratio_peak/slope/README.en.md), [upper bound](ratio_peak/upper/README.en.md) and [verification records](ratio_peak/verification.txt) |
| Which profile actually minimizes the continuum functional? | [Global minimum](ratio_current/README.en.md) · [English report](ratio_current/report.en.html) · [Certificate record](ratio_current/replay.txt) |

### From finite chains to a unique continuum minimizer

The [latest proof](ratio_current/README.en.md) determines the sharp cap on the local decay exponent. The coefficient is strictly positive at this cap for every finite chain. Only the continuum minimum reaches zero.

$$
\begin{aligned}
b_{\mathrm{sup}} &= b_\infty = b_{\ast},\\
0.229634852894990732049344004111 &< b_{\ast}\\
&< 0.229634852894990732049344004181 .
\end{aligned}
$$

| Read in order | Result |
|---|---|
| [Derivation of the coefficient](general_coupling/audit/README.en.md) · [Continuum functional](ratio_wave/variation/README.en.md) | The ordered strong-dephasing and large-exit limits give a coefficient whose sign can be studied separately from flux crossings. |
| [Continuum minimizers](ratio_wave/global.en.md) · [Transfer theorem](ratio_crest/upper/cutoff.en.md) | Interpolation and a strict finite-size correction reduce the threshold problem to the continuum. |
| [Earlier proof guide](COUPLING_PROOFS.md) · [Positivity through 0.228](ratio_peak/README.en.md) | Uniform bounds for arbitrary coupling sequences give a lower bound on the critical exponent. |
| [A single breakpoint](ratio_tide/README.en.md) · [Enclosure](ratio_tide/upper/README.en.md) | Optimize over all breakpoint positions and enclose the critical exponent and location. |
| [Bounded stationary profiles](ratio_swell/README.en.md) · [Unbounded profiles](ratio_reef/README.en.md) | Raise the all-sizes positivity bound first to 0.2284 and then to 0.229. |
| [Final comparison](ratio_current/README.en.md) · [Replay instructions](../START_HERE.md) | Overlapping estimates cover all admissible profiles. At the critical exponent the normalized minimizer is unique. |

The final chapter has ten parts in English and Japanese. The [bilingual appendix index](../APPENDICES.md) lists the full technical documentation and offline reports. Earlier reports describe the questions open at the time. For pure power laws, the early numerical estimate 0.2298033 exceeds the certified root. The revised chapter 05 corrects the exit-term estimate used for convergence of the finite-size zeros.

### Which limit sets the threshold?

The continuum minimum first reaches zero at the exponent of the single-breakpoint profile. At this exponent, every other nonconstant first-order stationary profile would have to satisfy $H>6\cdot10^{-6}$. Whether such profiles exist remains open.

## How to read the proof

The coupling exponent is $\beta=1$. We write $N$ for the total number of sites, $n=N-1$ for the number excluding the exit, and $a=d/J>0$ for the gradient. For each fixed $N$ of 14 or more sites, the result for **all gradients** rules out a finite cutoff for reversals at any positive gradient and reinjection rate.

1. Start with the [criterion and joint limit](codex_proof/F_criterion.md) to see why $F(-a)>F(a)$ guarantees a point where downhill transport wins. The [strong-dephasing result](beta1_threshold_proof.html) supplies a point where uphill transport wins.
2. Use the first table in the [proof for the full range](theta_proof/report.md) to find the estimate for a given chain length and gradient. The key step for the last range is §4 of the [calculation combining the two ends](theta_proof/finish.md).
3. Sections 6 and 7 of the [review](claude_theta_review/report.md) distinguish the arguments checked there from assumptions carried over from earlier work. The [scripts and results](claude_theta_review/README.md) accompany the review.

## Research history

Each report retains its conclusions at the time of writing. An open range in an earlier report records the state of the proof at that stage.

| Report | Result at that stage |
|---|---|
| [Initial partial proof](codex_proof/overview.md) | All gradients for 14–33 sites. Intermediate gradients remained open for 34 or more sites. |
| [Leading term and residual](claude_final_proof/report.md) | Separate certificates cover every size from 14 to 221 sites. The [saved results](claude_final_proof/results) include individual calculations for 257, 385 and 513 sites. |
| [Commutator of Toeplitz matrices](toeplitz_proof/report.md) | The range $a\ge0.10$ for every chain with at least 14 sites, with no upper size limit. |
| [Uniform residual bounds](residual_proof/report.md) | All gradients through 3,516 sites, with estimates for the joint limit of large size and small gradient. |
| [Finite-size corrections](claude_residual_proof/report.md) | The small-gradient range extended to $an\le2.37$, closing the gaps through 3,704 sites. Upper bounds on two sequences remained open. |
| [Column sums of the exact solution and small gradients](delta_proof/report.md) | A bound on the decay of column sums. A separate extension to $an\le6.75$ [closed the gaps through 14,034 sites](delta_proof/coverage.md). |
| [End contributions and diagonal corrections](theta_proof/report.md) | Cancellation of mixed terms in the last range gave $\Delta F/a\ge0.01$ for every $N\ge14$ and $a>0$. |
| [Claude’s review](claude_theta_review/report.md) | The final inequality and verification code were checked. Some earlier analytical lemmas were outside the scope of the review. |

### Checking the certificates

Follow the [instructions for running the checks](../README.md#run-the-proof-checks) from the repository root. See also the [initial checks](codex_proof/README.md), [certificates by chain length](claude_final_proof/README.md), [residual checks](residual_proof/README.md), and [final bounds](theta_proof/finish.txt).

## Early report and examples

1. The [initial report](report.md) ([HTML](report.html)) gives its conclusions in §0 and a table assessing the hypotheses in §10.
2. The [zero curves](fig_zero_curves_en.svg) illustrate the difference between three and four sites.
3. The [results directory](results) contains the outputs of the scripts below.

### Reproducing the early calculations

Run these commands in `generalN/` with Python 3.13, NumPy 2.5, SymPy 1.14 and mpmath 1.3. SciPy and Matplotlib are unnecessary.

```sh
python verify_structure.py       # Numerical checks of Theorem 1, Lemma 2 and Theorem 3 (about 1 min)
python verify_three_site.py      # Independent symbolic derivation of three-site results A–E (about 2 min)
python exact_strong_noise.py 1 3 13   # Exact F_N and threshold polynomial (about 1 min). The default goes to N=30.
python scan_beta_N.py quick      # Table of x_c(N,β) and two closed forms. Omit quick for larger N.
python finite_gamma.py a         # Exact counterexample in rational arithmetic (a few seconds)
python finite_gamma.py           # All finite-Γ calculations (20–40 min)
python make_figure.py            # Regenerate the three- and four-site zero curves
python compare_13_14.py          # Compare flux differences for 13 and 14 sites. Add --svg to regenerate the plots.
```

`exact_strong_noise.py` **overwrites** `results/exact_strong_noise_beta1.json` with results for the requested range. To check 13 and 14 sites while preserving the saved results, use the [example commands](../README.md#try-the-examples).

Single-threaded BLAS is generally faster for these many small systems. The script `finite_gamma.py` sets this automatically. Set `OPENBLAS_NUM_THREADS=1` when running other scripts in parallel.

## Files

| File | Purpose |
|---|---|
| `qtransport.py` | Core solver for the full Lindblad equation, reduced equations, real linear systems with generic numeric types, the triangle sum and cancellation-resistant differences |
| `verify_structure.py` | Numerical checks of the structural theorems |
| `verify_three_site.py` | Independent derivation of the three-site results |
| `exact_strong_noise.py` | Exact strong-dephasing coefficient and Sturm sequences |
| `scan_beta_N.py` | Scans over the coupling exponent β and chain length N |
| `finite_gamma.py` | Finite-Γ structure, counterexamples, coalescence points, divergence law and weak-dephasing limit |
| `make_figure.py` | Zero curves for three and four sites |
| `report.md` / `report.html` | Research report. Build with `python build_reports.py generalN`. |

Run `python build_reports.py` in this directory with Pandoc 3.9 to rebuild the ten original English HTML reports. To build the 16 coupling volumes, run `python build_appendices.py`. The [builder](build_reports.py) converts GitHub’s inline math notation before calling Pandoc. It leaves the standalone HTML notes and the Japanese editions unchanged.
