# Additional checks for β = 1

**English** · [日本語](../../ja/generalN/codex_proof/README.md) · [Project overview](../../README.md)

This directory contains the initial partial proof. See also the later [proof for the full range](../theta_proof/report.md) and [review](../claude_theta_review/report.md).

[Results and proofs](report.html) · [Overview in Markdown](overview.md) · [Earlier report](../beta1_threshold_proof.html)

## Reproduction

Run these commands in this directory. We used Python 3.13, NumPy 2.5.5 and python-flint 0.9.0. Leave Python optimization disabled because the integer and rational checks rely on assertions. To install missing packages, run

```powershell
python -m pip install -r requirements.txt
```

Each program below can run independently. Both `exact_F.py` and `strong_r.py` import functions from `weak_bernstein.py` in the same directory. For longer calculations, you can specify one chain length at a time.

| Purpose | Command | Recorded output |
|---|---|---|
| Both coefficients for 25–30 sites | `python weak_bernstein.py 25 30 AB` | [A](exact_A.txt) · [B](exact_B.txt) |
| Integer proof of the new sufficient condition | `python exact_F.py 31 33` | [31–33](exact_F.txt) |
| Cross-check by another method | `python exact_F.py 25 25` | [25](exact_F_25.txt) |
| Strong dephasing at all exit noise ratios | `python strong_r.py 25 33` | [25–32](strong_r.txt) · [33](strong_r_33.txt) |
| Computational part of the general strong-dephasing result | `python strong_limit_original.py` | [Rerun of the original code](strong_limit.txt) |
| Downhill upper bound for 0.3–0.9 | `python upper_dual.py` | [Upper bound](upper_dual.txt) |
| Uphill lower bound for 0.3–0.9 | `python mode_lower.py` | [Lower bound](mode_lower.txt) |
| Comparison for 0.9–2 | `python certify_modes.py` | [Interval checks](bounds_log.txt) |
| Constants in the small-gradient proof | `python check_small_gradient.py` | [Constants](small_log.txt) |
| Numerical check of the new limit | `python verify_F.py` | [Examples](check_F.txt) |

The polynomial output lists the number of sites, target quantity, degree, pair (number of intervals, maximum depth) and elapsed seconds. Timings depend on the system. Decimals in the output are for display. The interval check stops if a floating-point candidate is unsuitable. The numerical cross-check `verify_F.py` plays no role in certifying the proof.

## Proof files

- [Small-gradient analysis](small_gradient.md)
- [Downhill bound for 0.3–0.9](commutator_dual.md) · [Uphill bound](mode_lower.md)
- [Comparison for 0.9–2](modes_proof.md)
- [Joint limit of internal and exit noise](F_criterion.md)
- [Integer proof for finite sizes](finite_proof.md)

The file `strong_limit_original.py` is identical to `strong_limit.py` in the preceding supplementary report. The [original report](../report.md) describes the model, and the [preceding supplement](../beta1_threshold_proof.html) gives the formulas for strong dephasing and the absorbing system.
