# Quantum transport reversal and exit-site noise

**English** · [日本語](ja/README.md)

**Can extra noise at the exit of a quantum chain prevent uphill transport from overtaking downhill transport?**

We compare the steady-state flux through a quantum chain before and after reversing its energy gradient. The entrance and exit stay fixed. The coupling between two sites is inversely proportional to their distance.

For **three sites**, reversals disappear when the dephasing rate at the exit reaches about **2.915 times** the rate at the other sites. For **14 or more sites**, the analysis finds **no finite cutoff** for any positive gradient. At every sufficiently large but finite ratio, varying the overall noise strength reverses which direction carries more flux.

**28 December 2026** · The computer-assisted proof now covers the intermediate gradients left open for 34 or more sites. It relies on earlier analytical lemmas. The work has not undergone external peer review or formal verification.

[Proof overview](generalN/theta_proof/report.md) · [Final inequality](generalN/theta_proof/finish.md) · [Review and limitations](generalN/claude_theta_review/report.md) · [Research history](generalN/README.md)

[Download the reproduction ZIPs](#reproducing-the-results) · [Browse the reports](#research-materials)

## What changes between 13 and 14 sites?

Keep the exit dephasing rate at 100 times the rate at the other sites and increase both rates together. In the 14-site chain, the uphill flux overtakes the downhill flux at $\Gamma/J\approx20.88488$. In the 13-site chain, the downhill flux is larger at every sampled point in the plot.

![At an exit noise ratio of 100, the solid 14-site curve crosses zero near 20.885. The dashed 13-site curve stays below zero over the plotted range.](generalN/fig_13_14_en.svg)

The horizontal axis shows the dimensionless dephasing rate $g=\Gamma/J$. The flux difference $\Delta\Phi$ is uphill minus downhill. To make the small differences at strong dephasing visible, the plot multiplies $\Delta\Phi/J$ by $10^4g^3$. This positive factor preserves the sign and the location of every crossing. [Plotting code](generalN/compare_13_14.py)

The distinction also appears in the limit $\Gamma\to\infty$. For 13 sites, the leading coefficient that determines the sign of the flux difference changes sign at an exit noise ratio of $r\approx56.92345$. For 14 sites, it has no positive root. [Exact root counts](generalN/results/exact_beta1_log.txt)

## Model and definition of a reversal

The excitation enters at site $1$ and exits at site $N$. In the uphill chain, the site energy increases by $d$ at each step toward the exit. In the downhill chain, it decreases by the same amount.

| Symbol | Meaning |
|---|---|
| $N$ | Total number of sites, including the entrance and exit |
| $J,\ \beta$ | The coupling between distinct sites $i$ and $j$ is $J/\lvert i-j\rvert^\beta$. We use $\beta=1$. |
| $a=d/J$ | Gradient magnitude in units of the coupling strength |
| $\Gamma,\ r$ | Pure dephasing rate $\Gamma$ at every site except the exit, where the rate is $r\Gamma$ |
| $\kappa$ | Reinjection rate from the exit to the entrance |
| $\Phi_\pm=\kappa\rho^{\mathrm{ss}}_{NN,\pm}$ | Steady-state flux, with $+$ for uphill and $-$ for downhill |

Take $J,d,\kappa>0$. Fix the exit noise ratio $r\ge0$ and vary $\Gamma>0$. A **reversal** occurs if the flux difference $\Delta\Phi=\Phi_+-\Phi_-$ takes both positive and negative values. Touching zero without changing sign does not count.

There is **no finite cutoff** if the set of ratios $r$ that allow a reversal is unbounded above. A reversal at *every* finite ratio would be a stronger result.

## Main result

Fix $\beta=1$, any $N\ge14$, and any positive $J,d,\kappa$. Combining the [latest proof](generalN/theta_proof/report.md) with the earlier results gives a finite $r_0$ such that, for every finite $r>r_0$,

$$
\exists\,0<\Gamma_1<\Gamma_2<\infty,\qquad
\Delta\Phi(\Gamma_1,r)<0<\Delta\Phi(\Gamma_2,r).
$$

The threshold $r_0$ may depend on $N,d/J,\kappa/J$. The result guarantees at least one crossing. It does not establish uniqueness.

Earlier proofs guarantee a reversal for **every finite ratio** $r\ge0$ in two cases. The first covers [14–24 sites](generalN/beta1_threshold_proof.html) at any positive gradient. The second covers [25–30 sites](generalN/codex_proof/finite_proof.md) when $0<a<2$.

### Why the sign changes

The [strong-dephasing analysis](generalN/codex_proof/overview.md) already established a point where uphill transport wins for sufficiently large $r$. The missing step was to find a point at **the same ratio** where downhill transport wins, for every chain length and gradient in the theorem.

The proof uses a [function of the internal Hamiltonian](generalN/codex_proof/F_criterion.md) denoted by $F$. The key bound is

$$
\boxed{\displaystyle \frac{\Delta F}{a}=\frac{F(-a)-F(a)}{a}\ge0.01
\qquad (N\ge14,\ a=d/J>0)}
$$

For sufficiently large $r$, this positive bound guarantees that downhill transport wins at $\Gamma_1/J=r^{-1/4}$. Increasing $\Gamma$ far enough while keeping $r$ fixed makes uphill transport win. The steady-state flux varies continuously, so the difference must change sign in between.

### How the proof covers all gradients

Let $n=N-1$ count the sites other than the exit. The four cases below include the range $N\ge34$ and $1/(20n^3)<a<0.3$ left open by the [earlier partial proof](generalN/codex_proof/overview.md). The last row starts at **14,035 total sites**.

| Sites excluding the exit | Gradient range | Bound on $\Delta F/a$ | Argument |
|---|---|---|---|
| $13\le n\le14033$ | $a>0$ | $\ge0.01$ | [Combining finite-size and small-gradient estimates](generalN/delta_proof/coverage.md) |
| $n\ge14034$ | $0<an\le6.75$ | $>0.024$ | [Small-gradient estimate](generalN/delta_proof/small675.md) |
| $n\ge14034$ | $a\ge0.000481$ | $\ge0.01$ | [Residual bounds](generalN/residual_proof/report.md) and [interval coverage](generalN/delta_proof/coverage.md) |
| $n\ge14034$ | $an>6.75$ and $0<a<0.000481$ | $>0.333$ | [Combining contributions from both ends](generalN/theta_proof/finish.md) |

In the last case, some mixed terms cancel exactly when the proof combines the errors from the two ends of the chain. That cancellation gives the required lower bound without having to prove two previously proposed inequalities for every index.

### What the review checked

[Claude's review](generalN/claude_theta_review/report.md) found no counterexample or error that invalidated the argument within the scope examined. Rerunning the [six new checks](generalN/theta_proof/checks.txt) and [eleven earlier checks](generalN/theta_proof/previous.txt) reproduced the saved outputs. [Direct calculations at four points](generalN/claude_theta_review/results/direct_band.txt) in the last range gave $\Delta F/a$ between about 2.48 and 2.50. These are floating-point checks.

The review focused on $\Delta F>0$. It did not rederive all the earlier analytical lemmas or revisit the step connecting the criterion to the physical flux. For widths $m\ge6652$, the text argues that the upper bounds do not increase with $m$. The code evaluates them at the endpoint. Sections 6 and 7 of the review detail these limitations.

## Why the three-site threshold does not generalize

**Three sites.** The exact cutoff is $r_c=(9+2\sqrt{133})/11\approx2.91501138$. There is exactly one reversal for $0\le r<r_c$. For $r\ge r_c$, downhill transport wins at every finite $\Gamma>0$. [Uniqueness proof](generalN/reversal_addendum.html) · [Symbolic check](verification/verify_rc.py)

**Four sites.** Reversals can persist above the positive root $x_c\approx3.23747$ of the strong-dephasing coefficient. For $d/J=3$, $\kappa/J=1/20$, and $r=3.3$, exact rational arithmetic gives the following signs.

| $\Gamma/J$ | $0.01$ | $7.5$ | $10^4$ |
|---|---:|---:|---:|
| Sign of $\Delta\Phi$ | Negative | Positive | Negative |
| Larger flux | Downhill | Uphill | Downhill |

Continuity guarantees at least two reversals. Looking only at the sign in the strong-dephasing limit would miss them. [Calculation log](generalN/results/finite_gamma_log.txt) · [Zero curves for three and four sites](generalN/fig_zero_curves_en.svg)

## Reproducing the results

### Download and run

Both ZIPs contain the source at commit `0439fbd`. The [release notes](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/repro-0439fbd) include SHA-256 checksums.

- [Portable ZIP (1.34 MB)](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-0439fbd/quantum-transport-reversal-0439fbd-portable.zip) downloads the required packages at runtime.
- [Windows x64 offline ZIP (30.43 MB)](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-0439fbd/quantum-transport-reversal-0439fbd-win64-offline.zip) includes all four dependencies for standard 64-bit CPython 3.13 on Windows.

Install CPython 3.13 with pip and venv, extract the ZIP, then run this command in the folder containing `START_HERE.md`.

```sh
python -X utf8 -B reproduce.py --setup
```

The script runs four examples, compares both figures and checks 17 saved results in a temporary environment. A successful run ends with `PASS`.

### Run the proof checks

Run the commands from the repository root with Python 3.13. Leave assertions enabled because the checks use `assert`. Do not pass `-O` to Python.

```sh
python -m pip install -r generalN/codex_proof/requirements.txt
python -X utf8 -B generalN/theta_proof/check.py
python -X utf8 -B generalN/theta_proof/previous.py
```

- `check.py` runs five verification scripts and a numerical check on small matrices. Expect six lines containing `matched PASS`.
- `previous.py` reruns eleven earlier checks, compares their output with the saved records, and prints `PASS` at the end. This step takes longer.

The recorded runs used NumPy 2.5.5 and python-flint 0.9.0. See the [verification notes](generalN/residual_proof/README.md) for details.

### Try the examples

```sh
python -m pip install numpy sympy mpmath
python generalN/compare_13_14.py
python generalN/finite_gamma.py a
python generalN/codex_proof/check_small_gradient.py
```

| Script | Expected result |
|---|---|
| `compare_13_14.py` | The 14-site crossing at `Gamma/J = 20.88488`. Add `--svg` to regenerate the English and Japanese plots. |
| `finite_gamma.py a` | The four-site counterexample with `signs (-,+,-)` |
| `check_small_gradient.py` | A minimum of `8142` among the 65 coefficients in the [small-gradient proof](generalN/codex_proof/small_gradient.md) |

To count the positive roots of the strong-dephasing coefficient exactly, run the following command. It should report one root for 13 sites and zero for 14 sites.

```sh
python -c "from generalN.exact_strong_noise import analyse_fast; analyse_fast(13); analyse_fast(14)"
```

## Research materials

| Topic | Files |
|---|---|
| Sufficient conditions for reversal under uniform dephasing | [Proof](quantum-reversal/proof.md) · [Flux ratios for 3–128 sites](quantum-reversal/crossings.csv) · [Independent check (PDF)](verification/quantum_audit.pdf) |
| General chain lengths and counterexamples | [Report](generalN/report.md) · [Solver](generalN/qtransport.py) · [Reproduction guide](generalN/README.md) |
| Counting crossings for three and four sites | [Addendum](generalN/reversal_addendum.html) · [Threshold formula and prior work](verification/transport_prior_art.html) |
| Progress on chains of 14 or more sites | [Initial partial proof](generalN/codex_proof/overview.md) · [Reports and checks by stage](generalN/README.md) |
| Proof for all positive gradients | [Combined report (HTML)](generalN/theta_proof/report.html) · [Final bound](generalN/theta_proof/finish.md) · [Review and numerical checks](generalN/claude_theta_review/README.md) |

Download the HTML reports and open them in a browser to view the equations. The [independent verification archive](verification/quantum_audit_code.zip) includes its own README with environment and build instructions.

Earlier reports retain the conjectures and numerical observations from each stage. See the [main result](#main-result) for the current scope of the proof.

The model builds on [*Design Principles for Enhanced Quantum Transport with Site-Dependent Noise*](https://arxiv.org/abs/2604.23005) by Lawrence, Wang, and Segal. This repository asks what happens when the energy gradient is reversed and whether extra noise at the exit can eliminate flux reversals.

These research notes were developed and checked with Claude, ChatGPT, and Codex. They have not undergone independent academic peer review or verification in a proof assistant.
