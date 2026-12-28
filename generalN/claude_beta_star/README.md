# Where does N_c(β) diverge? (28 December 2026)

**English** · [日本語](../../ja/generalN/claude_beta_star/README.md) · [Project overview](../../README.md)

> **Later result.** The [certified zero](../beta_positivity/README.md) lies between 0.2298032773285294 and 0.2298032773285295. The decimal 0.2298033 below is a rounded numerical estimate. [Finite-size corrections](../research_zeta_asymptotics/FINAL_REPORT.md)

This directory answers the open question of [report.md](../report.md) §5.3 and §12: with couplings J/|i−j|^β, does the first chain length with a negative strong-dephasing coefficient,

    N_c(β) = min{ N ≥ 3 : c_N(∞, β) < 0 },

diverge at a positive exponent or only as β → 0?

**Result.** It diverges at a positive exponent, **β\* = 0.2298033** (numerical, uncertainty about 1e-8). The full report is in Japanese: [report.md](../../ja/generalN/claude_beta_star/report.md) ([HTML](../../ja/generalN/claude_beta_star/report.html)). Existing files were left unchanged.

| Statement | Status |
|---|---|
| For 0 ≤ β < 1/4, c_N(∞, β) ≃ K(β) n^(1+β) with n = N − 1. K is given by the solution of an integral equation on [0, 1]. K(0) = 1 and K′(0) = 2. K has a pole −a(β)/(1 − 4β) at β = 1/4 | Formal asymptotics, checked against the lattice to 5–6 digits up to N = 1e40 |
| K has a single zero, β\* = 0.2298033. N_c is finite for β > β\* and no sign change was found for β ≤ β\* | Numerical |
| N_c(β) ≃ [K_5(β)/(−K(β))]^(1/(1−4β)) for β\* < β < 1/4, with K_5 = −a ζ(4β). In the limit β ↓ β\* this becomes [A/(β − β\*)]^γ with γ = 1/(1 − 4β\*) = 12.378 and A = 0.0251; the pure power law is reached only for β − β\* ≲ 1e-5 | Formal asymptotics. With the next correction it reproduces the lattice values to 0.1 % for β = 0.24–0.23; the local exponent measured from the lattice rises from 4.2 to 12.3 |
| N_c = 246, 5195, 66299 at β = 0.40, 0.30, 0.27 (19 exponents in all) | Direct evaluation on the lattice; integers determined |
| N_c ≈ 3.3e6 at β = 0.25, 1.0e30 at β = 0.2299 and about 8e33 at β = 0.22985 (14 exponents) | Coarse-grained lattice. Uncertainty below 0.3 % for β ≥ 0.23 and about 5 % for the last two |
| \|c_N\| grows like N^p with p = 1+β on [0, 1/4] and 5β on [1/4, 1/2], amplitude −a(β)ζ(4β) in the second range | Asymptotics, checked numerically up to N = 1e40 |
| Beyond β = 1/2: p = 4−3β, 1+β, 7−3β, 1 on [1/2, 3/4], [3/4, 3/2], [3/2, 2], [2, ∞) | Scaling estimate; partial numerical support only |

None of this is a proof for all N. N_c refers to the sign of the coefficient c_N(∞, β), which is the limit of infinite exit-noise ratio of the strong-dephasing expansion. It does not by itself decide the sign of the flux difference at finite dephasing.

## Files

| File | Purpose | Output |
|---|---|---|
| [cinf.py](cinf.py) | c_N(∞, β) on the exact lattice: rational arithmetic (integer β), dense float64, and an FFT + conjugate-gradient version with O(n) memory and O(n²) time. Also the triangle sum of Theorem 3 in mpmath as an independent reference | — |
| [check_formula.py](check_formula.py) | Checks of the limit formula and of the evaluators | results/check_formula.txt |
| [big.py](big.py) | The pair sum split over processes for N ≥ 30000 | — |
| [scan_Nc.py](scan_Nc.py), [exact_points.py](exact_points.py) | N_c(β) by direct evaluation | results/scan_Nc.jsonl, scan_Nc_log.txt, exact_points.txt |
| [continuum.py](continuum.py) | Continuum limit: Galerkin solution of the integral equation and K(β) | — |
| [beta_star.py](beta_star.py) | Table of K(β) and its zero | results/beta_star_quick.txt, K_table_quick.json |
| [cgl.py](cgl.py) | Block-coarse-grained lattice: sites next to both ends are kept, the interior is grouped into blocks; all block sums are lattice sums. Valid for β ≤ 0.6 and N up to about 1e60 | — |
| [check_cgl.py](check_cgl.py) | Accuracy of the coarse-grained lattice against the direct evaluation | results/check_cgl.txt |
| [scan_cgl.py](scan_cgl.py) | N_c(β) and tables of c_N/n^(1+β) with the coarse-grained lattice | results/scan_cgl_nc.jsonl, scan_cgl_table.jsonl and logs |
| [positivity.py](positivity.py) | Sign of c_N for every N ≤ 3000 at and below β\* | results/positivity.txt |
| [exponents.py](exponents.py) | Growth exponent of \|c_N\| | results/exponents.txt |
| [tables.py](tables.py) | Markdown tables of the report from the result files | results/tables.md |
| [figures.py](figures.py) | The four SVG figures | fig_Nc.svg, fig_K.svg, fig_approach.svg, fig_exponent.svg |
| [build_report.py](build_report.py) | HTML of the Japanese report (Pandoc) | ../../ja/generalN/claude_beta_star/report.html |

`results/discarded/` keeps the output of a first run of the coarse-grained scans. It was wrong for N ≥ 2^53 (a block sum lost one site in floating point) and is kept only as a record; see the Japanese report §6.2.

All scripts need only NumPy and mpmath. Run them from this directory.
