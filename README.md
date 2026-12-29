# Quantum transport reversal and exit-site noise

**English** · [日本語](ja/README.md)

**Can extra noise at the exit of a quantum chain prevent uphill transport from overtaking downhill transport?**

We compare the steady-state flux through a quantum chain before and after reversing its energy gradient. The entrance and exit stay fixed. The coupling between two sites is inversely proportional to their distance.

For **three sites**, reversals disappear when the dephasing rate at the exit reaches about **2.915 times** the rate at the other sites. For **14 or more sites**, the analysis finds **no finite cutoff** for any positive gradient. At every sufficiently large but finite ratio, varying the overall noise strength reverses which direction carries more flux.

**29 December 2026** · [How fast can the coupling decay?](#allowing-the-decay-rate-to-vary) For a decay exponent capped at **0.228**, every finite chain with at least three sites has a positive strong-dephasing coefficient. The continuum limit sets the threshold, and the coefficient stays positive in every finite chain even at that threshold.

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

To vary the distance dependence, write the coupling at distance $j$ as $J f(j)$ with $f(j)>0$. For $N\ge3$ and $n=N-1$, [the coefficient](generalN/general_coupling/audit/README.md) is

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

Rounding matters. Entering **0.2298033** puts the exponent above the threshold. The [all-sizes proof, §8](ja/generalN/beta_positivity/proof.md) gives a negative example at $N=2^{400}+1$. [Finite-size corrections](generalN/research_zeta_asymptotics/FINAL_REPORT.md) · [Revised argument for the finite-size zero](generalN/ratio_threshold/review/05_revised.md) · [Review](generalN/claude_beta_positivity_review/README.md)

### Allowing the decay rate to vary

Suppose that each pair of consecutive amplitudes satisfies

$$
\left(\frac{j}{j+1}\right)^b\le\frac{f(j+1)}{f(j)}\le1 \qquad (j\ge1).
$$

Let $b_{\mathrm{sup}}$ be the largest cap for which **every** admissible sequence has $c_N[f]>0$ for every $N\ge3$. In the continuum limit, minimize the normalized coefficient over all admissible profiles at each $b$. Call the first zero of this minimum $b_\infty$. The [computer-assisted bounds](generalN/ratio_peak/README.md) give

$$
\begin{aligned}
0.228004147192143559 &< b_{\mathrm{sup}}=b_\infty \\
&\le b_{\ast}<0.22963485289499073204934400884 .
\end{aligned}
$$

**Why the continuum limit decides the threshold.** A finite chain cannot reach zero first. If $f(1)/f(n)\le180$, a [direct estimate](generalN/ratio_crest/cap/README.md) guarantees positivity up to $b=0.230$. Above that amplitude ratio, the [comparison with an interpolated profile](generalN/ratio_crest/upper/cutoff.md) gives a strictly positive finite-size correction near the threshold. At $b=b_{\mathrm{sup}}$, **the coefficient is still positive for every finite chain**.

For $0\le b\le0.228$, the [uniform estimate](generalN/ratio_peak/positive/README.md) is $c_N[f]>0.000591872\cdot n/f(n)$. A [derivative bound](generalN/ratio_peak/slope/README.md) extends positivity to slightly larger exponents. Allowing the decay rate to vary lowers the threshold below the pure power-law value $\beta_{\ast}$.

**Can one breakpoint explain the entire gap?** For $f(j)=\min(j,u\cdot n)^{-b}$, the coupling stops decaying at $u\cdot n$. Within $[0.666179,0.666216]$, the continuum critical exponent has a unique minimum $b_{\ast}=\beta(u_{\ast})$ at

$$
0.666197291756451 < u_{\ast} < 0.666197291756648 .
$$

At the slightly higher exponent $b=0.2296348528949907320493440089$, [two nearby breakpoints give opposite signs](generalN/ratio_peak/upper/README.md) for every integer $n\ge2^{1150}$. The coefficient is positive at $u=0.66619729175$ and negative at $u=0.66619729175655$. The breakpoint is unrounded. This size is sufficient, and the first negative size is unknown.

At $b=b_{\ast}$, the [sensitivity changes sign only at the breakpoint](generalN/ratio_crest/sensitivity/README.md) for this candidate. A [local comparison](generalN/ratio_peak/global/amplitude.md) rules out ties or improvements if the change in the local decay exponent, integrated in absolute value against $dr/r$ over $[2^{-16},0.998]$, is at most $6\cdot10^{-6}$. A competitor farther away would require at least two additional nonconstant stationary profiles. **Whether $b_{\mathrm{sup}}=b_{\ast}$ and whether the minimizing profile is unique remain open.**

## Reproducing the results

### Download and run

Both editions use the same source snapshot. Find the [source revision and SHA-256 checksums](https://github.com/Riku-Tono/quantum-transport-reversal/releases/tag/repro-couplings-20261229). Use standard CPython 3.13 with pip and venv.

- [Portable ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-couplings-20261229/quantum-transport-reversal-couplings-20261229-portable.zip) downloads four pinned packages at setup. Compatible wheels must be available for your platform.
- [Windows x64 offline ZIP](https://github.com/Riku-Tono/quantum-transport-reversal/releases/download/repro-couplings-20261229/quantum-transport-reversal-couplings-20261229-win64-offline.zip) includes the four wheels for 64-bit CPython 3.13 on Windows.

Extract all files. In the directory containing `START_HERE.md`, run

```sh
python -X utf8 -B reproduce.py --setup
```

The runner verifies file hashes, creates a temporary environment and runs **4 examples, 50 coupling checks and 17 reversal checks**. It compares both plots with the saved SVGs. Allow several minutes or longer. Success ends with `PASS`. Use `--examples`, `--couplings` or `--proofs` to select one group. Choose a named ZIP above. GitHub's automatic source archives omit `reproduce.py`.

### Check the coupling results from a clone

```sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 mpmath==1.3.0
python -X utf8 -B verification/check_couplings.py
```

The [runner](verification/check_couplings.py) covers the power-law threshold, finite-size corrections, exact coefficient table and bounds for variable decay. Expect `PASS 50 coupling checks`. Append `--group peak` for the 33 checks supporting the latest bounds or `--jobs 1` to run sequentially.

The [positivity check](generalN/ratio_peak/positive/README.md) replays 21 certificates covering 19,887 regions. The [sensitivity check](generalN/ratio_peak/global/recompute.py) recomputes all 8,187 rows. The intermediate-size proof assumes IEEE 754 binary64 arithmetic. The upper-bound and derivative checks reuse saved quadrature sums. To regenerate them, see the [latest quadrature instructions](generalN/ratio_peak/upper/README.md), [earlier sums](generalN/ratio_crest/upper/README.md) and [breakpoint derivatives](generalN/ratio_wave/variation/README.md). The analytical arguments require separate review.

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
| Power laws and the critical exponent | [Numerical study](generalN/claude_beta_star/README.md) · [Certificates](generalN/beta_positivity/README.md) · [Asymptotic expansion](generalN/research_zeta_asymptotics/FINAL_REPORT.md) |
| General couplings | [Definition and sign](generalN/general_coupling/audit/README.md) · [Multiple breakpoints](generalN/ratio_surf/README.md) · [Continuum threshold](generalN/ratio_crest/README.md) · [Latest bounds and open questions](generalN/ratio_peak/README.md) |

Download the HTML reports and open them in a browser to view the equations. The [independent verification archive](verification/quantum_audit_code.zip) includes its own README with environment and build instructions.

The [research index](generalN/README.md) distinguishes early numerical observations from later proofs and links to corrections. Most of the new technical reports are in Japanese.

The model builds on [*Design Principles for Enhanced Quantum Transport with Site-Dependent Noise*](https://arxiv.org/abs/2604.23005) by Lawrence, Wang, and Segal. This repository asks what happens when the energy gradient is reversed and whether extra noise at the exit can eliminate flux reversals.

These research notes were developed and checked with Claude, ChatGPT, and Codex. They have not undergone independent academic peer review or verification in a proof assistant.
