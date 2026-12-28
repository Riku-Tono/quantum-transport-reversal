# Review of theta_proof (28 December 2026)

**English** · [日本語](../../ja/generalN/claude_theta_review/README.md) · [Project overview](../../README.md)

This directory records the review of [../theta_proof](../theta_proof/report.md), which proves ΔF/a ≥ 0.01 for β = 1, N ≥ 14 and every positive gradient.
See §0 of [report.md](report.md) for the conclusions ([HTML version](report.html)). The review left existing files unchanged.

All scripts are floating-point experiments. They compare the proposed bounds with values from the matrices themselves and cannot serve as proofs.

| File | Purpose | Output |
|---|---|---|
| [width.py](width.py) | Measure the tabulated quantities in theta.md, alt.md, weighted_v.md, correction.md and finish.md (2) from the exact solution at width m. Use `--lev` to compute odd-sign functions with the Levinson algorithm and `--sym` to compare with Toeplitz matrices of the limiting symbols | results/width_6652.txt, width_6652_sym.txt, width_8192_sym.txt |
| [chain_check.py](chain_check.py) | Construct full-chain residuals and projections. Check the decomposition after removing two directions, edge.md (1), finish.md (3) and §4 | results/chain_check.txt |
| [symbols.py](symbols.py) | Independently integrate the limiting symbols q, β, D_s, Y_s and Q_0 and compare with the table in joint.md §1 | results/symbols.txt, slopes.txt |
| [assemble.py](assemble.py) | Reimplement the combined estimate from finish.py in mpmath. Check the lower bound as width increases, sensitivity to each input, and M(n) > 2.219 | results/assemble.txt, assemble_measured.txt |
| [small_check.py](small_check.py) | Test the formulas in delta_proof/small675.md on full-chain matrices | results/small_check.txt |

The files results/aux_lemmas.txt and results/formula7.txt record numerical checks of earlier auxiliary lemmas. The file results/direct_band.txt gives
direct evaluations of ΔF/a inside the band using [../claude_residual_proof/direct.py](../claude_residual_proof/direct.py).

Both `width.py` and `chain_check.py` import [../claude_residual_proof/common.py](../claude_residual_proof/common.py).
