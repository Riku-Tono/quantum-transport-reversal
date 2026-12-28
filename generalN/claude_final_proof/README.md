# Investigating β = 1, N ≥ 34 and 1/[20(N−1)³] < d/J < 0.3 (Claude)

**English** · [日本語](../../ja/generalN/claude_final_proof/README.md) · [Project overview](../../README.md)

[HTML report](report.html) · [Markdown report for checking the proof](report.md) · Earlier work by [Claude](../report.md), [ChatGPT](../beta1_threshold_proof.html) and [Codex](../codex_proof/report.html)

## Conclusions at this stage

See also the subsequent [proof for all gradients](../theta_proof/report.md) and [review](../claude_theta_review/report.md). The saved logs cover 14–221 sites consecutively. A [separate record for 513 sites](results/cert03_spot512.txt) was added after the table in §5 was prepared.

- This stage did not establish the full result for every N ≥ 14. No counterexample was found.
- A computer-assisted proof using integer and rational arithmetic covered a bounded range of chain lengths in the remaining region. Run `python summarize_certs.py` to tabulate coverage from the logs in `results/`.
- The proof writes F(−a)−F(a) = m₁(n)·a + residual. The leading coefficient m₁ has a closed form. Each choice of flows (antisymmetric matrices) gives a Frobenius-norm bound on the residual (§§3 and 4).

## Reproduction

Only Python 3.13 and NumPy 2.5 are required. SciPy, Matplotlib and python-flint are optional. Run the commands in this directory.

```powershell
python certify_F.py 13 152 1 2
```

```powershell
python certify_F.py 153 220 1 3/10
```

```powershell
python summarize_certs.py
```

For each n, `certify_F.py n_min n_max [step] [a_hi]` checks F(−a)−F(a) > 0 throughout a ∈ [1/(20n³), a_hi] and prints one line. NumPy supplies only the candidate flows. All decisions use Python integers and `Fraction`. Do not pass `-O` because it disables `assert`. Save output as `results/cert*.txt` so that `summarize_certs.py` will pick it up.

Single-process runtimes are 0.2 seconds for n=33, 5 seconds for n=100 and 20 seconds for n=150. Runtime grows roughly as n^3.3. When running several processes at once use `OPENBLAS_NUM_THREADS=1`, the script default.

Run these commands for numerical checks and the figure.

```powershell
python check_lindblad.py
```

```powershell
python audit_strong.py
```

```powershell
python audit_weak.py
```

```powershell
python scan_numeric.py
```

```powershell
python make_figure.py
```

Rebuild the HTML report with Pandoc 3.9 as follows.

```powershell
python summarize_certs.py --write
```

```powershell
pandoc report.md -s --mathml --embed-resources -o report.html
```

## Files

| File | Purpose | Type |
|---|---|---|
| `report.md` / `report.html` | Research report | — |
| `report_template.md` | Draft before inserting the certificate table. Run `summarize_certs.py --write` to generate `report.md` | — |
| `certify_F.py` | Certificates for Theorem 5 | Exact |
| `summarize_certs.py` | Build the table for Theorem 5 from the logs | — |
| `selftest_certify.py` | Sanity checks on the certificate program. Removing the leading term or setting the flows to zero should cause failure | Test |
| `core.py` | Floating-point calculations of G_g, ΔF_g and m₁ | Numerical |
| `check_lindblad.py` | Check Theorem 1 and Codex's F limit against the original equations | Numerical |
| `audit_strong.py`, `audit_weak.py` | Check intermediate inequalities in earlier proofs | Numerical |
| `scan_numeric.py`, `zeno.py`, `ansatz_test.py`, `make_figure.py` | Tables and figure in the report | Numerical |
| `explore1.py` through `explore4.py`, `proto_flow.py`, `proto_flow2.py` | Exploratory scripts | Numerical |
| `results/` | Run logs, with certificate output in `cert*.txt` | — |

## Status of the claims

- **Analytical proofs** cover Theorem 1, Proposition 2 and Theorems 3 and 4.
- **Computer-assisted proof** establishes Theorem 5 (`certify_F.py`).
- **Synthesis using earlier results** gives Theorem 6. This uses ChatGPT's strong-dephasing argument and a ≥ 2 case, and Codex's results for a ≤ 1/(20n³) and 0.3 ≤ a < 2.
- **Numerical observations** appear in §§2.3, 7 and 8.3 and the checks of earlier proofs in §1.
- **Still open at this stage** was the range 1/[20(N−1)³] < d/J < 0.3 beyond the covered values of N. Section 8 gives the required lemma.
