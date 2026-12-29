# Quantum transport reversal and exit-site noise

[![DOI · all versions](https://zenodo.org/badge/DOI/10.5281/zenodo.25769169.svg)](https://doi.org/10.5281/zenodo.25769169)

**English** · [日本語](ja/README.md) · [Version 1.1.0](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/v1.1.0) · [All technical appendices](APPENDICES.md) · [Run the checks](START_HERE.md) · [Cite this work](#citation-and-licenses)

**Can extra noise at the exit of a quantum chain prevent uphill transport from overtaking downhill transport?**

We compare the steady-state flux through a quantum chain before and after reversing its energy gradient. The entrance and exit stay fixed. The coupling between two sites is inversely proportional to their distance.

For **three sites**, reversals disappear when the dephasing rate at the exit reaches about **2.915 times** the rate at the other sites. For **14 or more sites**, the analysis finds **no finite cutoff** for any positive gradient. At every sufficiently large but finite ratio, varying the overall noise strength reverses which direction carries more flux.

**30 December 2026** · [What if the coupling can decay at different rates?](#allowing-the-decay-rate-to-vary) The sharp bound on the local decay exponent is approximately **0.229634853**. At the threshold, the unique normalized continuum minimizer is a power law that becomes constant about two thirds of the way along the chain. The coefficient stays strictly positive in every finite chain.

[Read the proof in English](generalN/ratio_current/README.en.md) · [Download the illustrated proof as HTML](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/v1.1.0/global-minimum.en.html) · [Verification record](generalN/ratio_current/replay.txt)

[Reversal proof](#main-result) · [Coupling bounds](#allowing-the-decay-rate-to-vary) · [Reproduction ZIPs](#reproducing-the-results) · [Research materials](#research-materials)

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
| $J,\ \beta$ | The coupling between distinct sites $i$ and $j$ is $J/\lvert i-j\rvert^\beta$. The reversal theorem uses $\beta=1$. |
| $a=d/J$ | Gradient magnitude in units of the coupling strength |
| $\Gamma,\ r$ | Pure dephasing rate $\Gamma$ at every site except the exit, where the rate is $r\Gamma$ |
| $\kappa$ | Reinjection rate from the exit to the entrance |
| $\Phi_\pm=\kappa\rho^{\mathrm{ss}}_{NN,\pm}$ | Steady-state flux, with $+$ for uphill and $-$ for downhill |

Take $J,d,\kappa>0$. Fix the exit noise ratio $r\ge0$ and vary $\Gamma>0$. A **reversal** occurs if the flux difference $\Delta\Phi=\Phi_+-\Phi_-$ takes both positive and negative values. Touching zero without changing sign does not count.

There is **no finite cutoff** if the set of ratios $r$ that allow a reversal is unbounded above. A reversal at *every* finite ratio would be a stronger result.

## Main result

Fix $\beta=1$, any $N\ge14$, and any positive $J,d,\kappa$. Combining the [proof for all gradients](generalN/theta_proof/report.md) with the earlier results gives a finite $r_0$ such that, for every finite $r>r_0$,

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

## How the coupling changes the sign

Why does the 14-site chain behave differently? For inverse-distance coupling, the strong-dephasing coefficient at large exit noise is about **+1.211 for 13 sites** and **−4.896 for 14**. At 14 sites the contribution from triangles inside the chain (−78.268) outweighs the contribution from triangles touching the exit (+73.372). [Exact calculations](generalN/general_coupling/audit/results.csv) · [Decomposition](generalN/claude_beta_star/results/check_formula.txt)

To vary the distance dependence, write the coupling at distance $j$ as $J f(j)$ with $f(j)>0$. For $N\ge3$ and $n=N-1$, [the coefficient](generalN/general_coupling/audit/README.en.md) is

$$
c_N[f]=\lim_{r\to\infty}\lim_{\Gamma\to\infty}
\frac{J\Gamma}{d}\left(\frac{1}{\Phi_+}-\frac{1}{\Phi_-}\right).
$$

Take the strong-dephasing limit **first**, with $r$ fixed. For each sufficiently large finite $r$ and then sufficiently large $\Gamma$, a positive coefficient favors downhill transport and a negative one favors uphill transport. A reversal requires both signs of the flux difference at the same $r$. This coefficient alone cannot establish one.

### Power-law coupling

For $f(j)=j^{-\beta}$ with $0\le\beta<1/4$, the normalized coefficient $c_N[f]/n^{1+\beta}$ tends to a function $K(\beta)$. Its unique zero in this range lies in the interval

$$
0.2298032773285294 < \beta_{\ast} < 0.2298032773285295 .
$$

- **At and below the critical exponent**, $0\le\beta\le\beta_{\ast}$, every finite chain satisfies $c_N[f]>n^{5\beta}/32$. At the zero, a positive finite-size correction survives even though $K$ vanishes.
- **Just above it**, $\beta_{\ast}<\beta<1/4$, the coefficient is negative for every sufficiently large chain. The first size with a negative coefficient grows as a power of $1/(\beta-\beta_{\ast})$ with exponent $1/(1-4\beta_{\ast})\approx12.37825$ as $\beta$ approaches the threshold from above.

Rounding matters. Entering **0.2298033** puts the exponent above the threshold. The [all-sizes proof, §8](generalN/beta_positivity/proof.md) gives a negative example at $N=2^{400}+1$. [Finite-size corrections](generalN/research_zeta_asymptotics/FINAL_REPORT.en.md) · [Revised argument for the finite-size zero](generalN/ratio_threshold/review/05_revised.en.md) · [Review](generalN/claude_beta_positivity_review/README.md)

### Allowing the decay rate to vary

Suppose that each pair of consecutive amplitudes satisfies

$$
\left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1 \qquad (j\ge1).
$$

Let $b_{\mathrm{sup}}$ be the largest cap for which every admissible sequence has $c_N[f]>0$ for every $N\ge3$. In the continuum problem, minimize the [normalized functional](generalN/ratio_wave/variation/README.en.md) $H$ at each cap. Let $b_\infty$ be the first cap where this minimum is zero. The [computer-assisted proof](generalN/ratio_current/README.en.md) identifies both thresholds with the critical exponent $b_{\ast}$ of a profile with one breakpoint.

$$
\begin{aligned}
b_{\mathrm{sup}} &= b_\infty = b_{\ast},\\
0.229634852894990732049344004111 &< b_{\ast}\\
&< 0.229634852894990732049344004181 .
\end{aligned}
$$

**What attains the bound?** Allow any measurable local exponent between zero and $b_{\ast}$, with no bound on the amplitude ratio or on the number of switches. Among continuum profiles normalized by $F(1)=1$, exactly one gives $H[F]=0$.

$$
F_{\ast}(x)=\left(\frac{u_{\ast}}{\min(x,u_{\ast})}\right)^{b_{\ast}},
\qquad 0.66619729175654992 < u_{\ast} < 0.66619729175655111 .
$$

The profile follows a power law up to $u_{\ast}$, then stays flat. It may diverge at the origin. Without normalization, positive multiples give the same equality. The displayed decimal intervals matter when reproducing the calculation. Rounding $b_{\ast}$ to 0.229634853 puts the input **above** the threshold.

**How the proof covers all profiles.** If a profile has $H\le0$, the [endpoint estimates](generalN/ratio_current/far/README.en.md) and [short-distance test](generalN/ratio_current/short/README.en.md) let us fix its behavior at both ends. The remaining distance $\Delta$ measures how far its local exponent is from that of the candidate. A [local comparison](generalN/ratio_current/near/README.en.md) covers $\Delta\le0.0319$. The [central estimate](generalN/ratio_current/central/README.en.md) gives strict positivity for $\Delta\ge0.029$. These ranges overlap, leaving only the stated equality case.

![The local and central estimates overlap. A separate test confines any other nonconstant stationary profile to an open interval in oscillation.](generalN/ratio_current/bounds.en.svg)

**Finite chains.** The [transfer argument](generalN/ratio_crest/upper/cutoff.en.md) gives strict positivity at every finite $N\ge3$ even at the threshold. For $b>b_{\ast}$ there is a finite counterexample. At $0\le b\le0.228$, the earlier [uniform estimate](generalN/COUPLING_PROOFS.md) gives $c_N[f]>0.000591872\cdot n/f(n)$. The variable-decay threshold is strictly below the pure power-law threshold $\beta_{\ast}$.

**What remains open?** Any other nonconstant first-order stationary profile at the critical cap must have $H>6\cdot10^{-6}$. The [stationarity analysis](generalN/ratio_current/README.en.md) leaves the existence of such profiles open. The coefficient describes an ordered limit. Determining a flux reversal still requires both signs at the same exit-noise ratio.

## Reproducing the results

### Download and run

Both editions use the same source snapshot. Find the [source revision and SHA-256 checksums](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/v1.1.0). Use standard CPython 3.13 with pip and venv.

- [Portable ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/v1.1.0/quantum-transport-reversal-v1.1.0-portable.zip) downloads four pinned packages at setup. Compatible wheels must be available for your platform.
- [Windows x64 offline ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/v1.1.0/quantum-transport-reversal-v1.1.0-win64-offline.zip) includes the four wheels for 64-bit CPython 3.13 on Windows.

Extract all files. In the directory containing `START_HERE.md`, run

```sh
python -X utf8 -B reproduce.py --setup
```

The runner verifies the file hashes, creates a temporary environment and runs **4 examples, 50 coupling checks and 17 reversal checks**. It compares both plots with the saved SVGs. The Zenodo source and the GitHub source archives also contain the runner. The offline ZIP adds the four Windows wheels.

**Run the global minimum checks separately.** In an x64 Native Tools Command Prompt for Visual Studio 2022 with the C++ tools installed, run

~~~sh
python -X utf8 -B reproduce.py --setup --current
~~~

This compiles three C++ programs and replays the latest chapter, including 31 position intervals and 36 peak checks. It uses saved quadrature sums, trial densities and local row tables, and relies on earlier analytical lemmas. [Reproduction guide](START_HERE.md) · [Optional recomputations](generalN/ratio_current/README.en.md#4-replaying-the-checks)

Allow several minutes for each command. Both end with `PASS` on success.

### Check the coupling results from a clone

```sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 mpmath==1.3.0
python -X utf8 -B verification/check_couplings.py
```

The [runner](verification/check_couplings.py) covers the power-law threshold, finite-size corrections, exact coefficient table and bounds for variable decay. Expect `PASS 50 coupling checks`. Append `--group peak` for the 33 checks supporting the earlier bounds through 0.228 or `--jobs 1` to run sequentially.

The [positivity check](generalN/ratio_peak/positive/README.en.md) replays 21 certificates covering 19,887 regions. The [sensitivity check](generalN/ratio_peak/global/recompute.py) recomputes all 8,187 rows. The intermediate-size proof assumes IEEE 754 binary64 arithmetic. The upper-bound and derivative checks reuse saved quadrature sums. To regenerate them, see the [quadrature instructions](generalN/ratio_peak/upper/README.en.md), [earlier sums](generalN/ratio_crest/upper/README.en.md) and [breakpoint derivatives](generalN/ratio_wave/variation/README.en.md). The analytical arguments require separate review.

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
| Power laws and the critical exponent | [Numerical study](generalN/claude_beta_star/README.md) · [All-sizes proof](generalN/beta_positivity/proof.md) · [Asymptotic expansion](generalN/research_zeta_asymptotics/FINAL_REPORT.en.md) |
| General couplings | [Definition and sign](generalN/general_coupling/audit/README.en.md) · [Multiple breakpoints](generalN/ratio_surf/README.en.md) · [Continuum threshold](generalN/ratio_crest/README.en.md) · [Global minimum](generalN/ratio_current/README.en.md) |

Download the HTML reports and open them in a browser to view the equations. The [independent verification archive](verification/quantum_audit_code.zip) includes [environment and build instructions in English](verification/quantum_audit.en.md) and Japanese.

The [research index](generalN/README.md) distinguishes early numerical observations from later proofs and links to corrections. All ten sections of the final proof are available in English and Japanese. The [bilingual index](APPENDICES.md) links the earlier proofs, reviews, tables and corrections in both languages.

The model builds on [*Design Principles for Enhanced Quantum Transport with Site-Dependent Noise*](https://arxiv.org/abs/2604.23005) by Lawrence, Wang, and Segal. This repository asks what happens when the energy gradient is reversed and whether extra noise at the exit can eliminate flux reversals.

These research notes were developed and checked with Claude, ChatGPT, and Codex. They have not undergone independent academic peer review or verification in a proof assistant.

## Citation and licenses

Riku Tono (2026). *Quantum transport reversal and exit-site noise* (version 1.1.0) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.25770245](https://doi.org/10.5281/zenodo.25770245) · [GitHub release](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/v1.1.0) · [CITATION.cff](CITATION.cff)

- **Original source code** is available under the [MIT License](LICENSE).
- **Original documentation, figures, tables and data** are available under [CC BY 4.0](LICENSES/CC-BY-4.0.txt) where applicable. Credit Riku Tono, link to the [source release](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/v1.1.0) and the [license](https://creativecommons.org/licenses/by/4.0/), and indicate changes.

Third-party materials, including the wheels in the offline ZIP, retain their own licenses.
