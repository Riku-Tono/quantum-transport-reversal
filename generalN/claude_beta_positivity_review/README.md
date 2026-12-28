# Review of the extended Lemma A: positivity for every chain length up to β\* (28 December 2026)

**English** · [日本語](../../ja/generalN/claude_beta_positivity_review/README.md) · [Project overview](../../README.md)

This directory is an adversarial review of [the proof](../../ja/generalN/beta_positivity/proof.md) (Codex) of

    0 ≤ β ≤ β*,  N ≥ 3   ⟹   c_N(∞, β) > (N − 1)^(5β) / 32 > 0,      0.2298032773285294 < β* < 0.2298032773285295,

where β\* is the first zero of the continuum coefficient K and c_N(∞, β) is the finite sum of [the earlier report](../../ja/generalN/claude_beta_star/report.md) §1. The proof has three parts ([n ≤ 1024](../beta_positivity/small/README.md), [2^10 ≤ n ≤ 2^34](../beta_positivity/blocks/README.md), n ≥ 2^34 in the main text) and a certificate for K ([root](../beta_positivity/root/README.md)).

**Result. No refutation.** Within the scope examined I found no error, gap or counterexample that invalidates the argument. The full report is in Japanese: [report.md](../../ja/generalN/claude_beta_positivity_review/report.md) ([HTML](../../ja/generalN/claude_beta_positivity_review/report.html)). Existing files were left unchanged.

| Part | What was done | Outcome |
|---|---|---|
| Rewriting of the starting sum (main text (2), small (1), blocks §3) | Exact rational arithmetic at integer β (48 cases) and float64 at seven non-integer β (63 cases) | Equal as rationals; float64 relative difference ≤ 4e-15 |
| n ≥ 2^34 (main text §§3–7) | Every estimate re-derived and the constants recomputed; lattice inequalities measured for n ≤ 4096; the boxed estimate (13) measured for n ≤ 32768 | All constants within those of the proof; (13) holds with a factor ≥ 350 to spare |
| 2^10 ≤ n ≤ 2^34 (blocks) | Text matched to code line by line; barriers and the five functional bounds compared with dense lattice solutions (48 cases, n ≤ 5000), with the lattice at n = 2^18 for the hardest slab, barriers alone up to n = 2^22 (80 cases) | No violation |
| n ≤ 1024 (small) | Text matched to code; integer certificates compared with the lattice (108 cases) | No violation |
| Continuum coefficient K (root) | Error functional and the bound \|K\| < 1200 on complex discs re-derived; closed form of the kernel integrals, the residual of the trial function and K itself recomputed independently; balls from three trial spaces checked for overlap | Consistent |
| Critical constants and corollaries | C\*, γ recomputed; coarse-grained lattice up to n = 1e40 at β = β\* | Consistent |
| Verification suite | `verify.py` rerun | Output identical to the saved record (97 s) |

Comparisons with the lattice are float64 computations. They can expose a logical error (a wrong formula, an index shift, a bound in the wrong direction) but do not certify rounding.

Remarks (none changes the conclusion; details in §8 of the report):

1. The mid-range part does not use an interval library. Every float64 result is widened by a relative 2^-50. All operations carry the widening, the one-sided power function is correct on 14,592 exact rational tests, and the checks still pass when the widening is multiplied by 2^16. The reliance on IEEE 754 arithmetic remains and could be removed by redoing the 17 slab checks in Arb.
2. The constants 6500 and 100 of estimate (13) are more than 350 times the measured values. The threshold 2^34 comes from these constants and is not a mathematical boundary.
3. `certify.py` stops with an exception at rational β for which two exponents of the trial functions differ by an integer (β = 1/5 at level 3, β = 1/10 at level 4). It never returns a wrong value and the nodes of the proof avoid these points.
4. The main theorem uses the certificate for K only through "K > 0.54 on [0, 0.21]" and "K(0.23) < 0". The 16-digit bracket and the critical constants are not needed for positivity.
5. For the rounded input 0.2298033 the two-term law changes sign near n ≈ 6.5e74 ≈ 2^248.5. The counterexample N = 2^400 + 1 of the proof lies beyond that and is correct.

Not checked: formal verification in a proof assistant; the correctness of Arb and NumPy; direct lattice comparisons for 2^22 < n ≤ 2^34; digits 11–16 of β\* by an independent method; the relation between the starting sum and the physical quantity.

## Files

Run each script from this directory with `python -B <name>`. Python 3.13, NumPy, mpmath and python-flint (in `.codex_math_dependencies` at the repository root) are required.

| File | Purpose | Output in results/ |
|---|---|---|
| [identity_exact.py](identity_exact.py) | The three rewritings of the starting sum in exact rational arithmetic | identity_exact.txt |
| [identity_float.py](identity_float.py) | The same at non-integer β in float64 | identity_float.txt |
| [constants_check.py](constants_check.py) | Constants of the main text §§3–7 recomputed from the individual estimates | constants.txt |
| [attack_tail.py](attack_tail.py) | Lattice inequalities of the tail estimate (`lattice`) and the boxed estimate (13) against direct values (`boxed`) | attack_tail_lattice.txt, attack_tail_boxed.txt |
| [attack_blocks.py](attack_blocks.py) | Every bound of a mid-range slab against dense lattice solutions, n ≤ 5000 | attack_blocks.txt |
| [attack_blocks_big.py](attack_blocks_big.py) | The five functional bounds of the hardest slab at n = 2^18 (pair sums over four processes) | attack_blocks_big.txt |
| [attack_blocks_cg.py](attack_blocks_cg.py) | Barriers against matrix-free lattice solutions up to n = 2^22 | attack_blocks_cg.txt |
| [attack_small.py](attack_small.py) | Integer certificates of the small-n part against the lattice | attack_small.txt |
| [attack_root.py](attack_root.py) | Continuum coefficient: K against an independent Galerkin code, kernel integrals and residual against mpmath quadrature, interpolation between nodes | attack_root.txt |
| [sensitivity.py](sensitivity.py) | Exact test of the one-sided power function, dependence on the widening, overlap of balls from different trial spaces | sensitivity.txt |
| [theorem_scan.py](theorem_scan.py) | The statement itself on a grid, the critical constants, the coarse-grained lattice at β = β\* | theorem_scan.txt |
| [build_report.py](build_report.py) | HTML of the Japanese report | — |
