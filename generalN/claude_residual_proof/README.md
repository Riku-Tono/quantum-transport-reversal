# Investigating the last two inequalities (Claude, 28 December 2026)

**English** · [日本語](../../ja/generalN/claude_residual_proof/README.md) · [Project overview](../../README.md)

The subsequent [proof for all gradients](../theta_proof/report.md) reaches its conclusion without needing to prove both inequalities for all indices.

The [report](report.md) examines Condition I ($P_n\le2.58$, $n\ge3516$) and Condition II ($Q_m\le2.18$, $m\ge5000$) in [../residual_proof/reduction.md](../residual_proof/reduction.md).

**The proof for all indices remains incomplete.** This directory contains a small rigorous extension using only existing constants, inequalities and identities that weaken the sufficient conditions, floating-point experiments and a list of open steps.

## Files

| File | Type | Purpose |
|---|---|---|
| [report.md](report.md) | Report | Conclusions, numerical tables, lemmas and open steps |
| [corollary.py](corollary.py) | Rational check | Corollary C. For $n\ge3516,\ 0<an\le2.37$ we have $\Delta F/a>0.0103$ |
| [targets.py](targets.py) | Rational check | Sufficient targets if uniform estimates can be proved (§5.1) |
| [check_framework.py](check_framework.py) | Floating point | Compare $\Delta F$ from its definition with the residual representation |
| [identities.py](identities.py) | Floating point | Check identities including Lemma B |
| [explore_P.py](explore_P.py), [explore_Q.py](explore_Q.py) | Floating point | Reproduce $P_n$ and $Q_m$ |
| [edge_sharp.py](edge_sharp.py) | Floating point | Values and margins in edge.md (2) and (4) |
| [leak.py](leak.py), [delta_part.py](delta_part.py), [diag_corr.py](diag_corr.py) | Floating point | Decompose finite-size corrections |
| [direct.py](direct.py) | Floating point | Evaluate $\Delta F/a$ from the definition |
| [common.py](common.py) | Shared routines | Generate exact solutions, edge kernels and candidates |
| [results/](results/) | Records | Output from the scripts above |

The floating-point experiments do not control rounding and cannot prove inequalities.

## Running the checks

The recorded runs used Python 3.13 and NumPy 2.5. Rational checks require only the standard library.

~~~text
python -X utf8 -B corollary.py
python -X utf8 -B targets.py
python -X utf8 -B check_framework.py
python -X utf8 -B identities.py 50 200 800
python -X utf8 -B explore_P.py 128 256 512 1024 2048 3516 6000 8192
python -X utf8 -B explore_Q.py 128 256 512 1024 2048 4096 5000 8192
python -X utf8 -B edge_sharp.py 5000
python -X utf8 -B leak.py 256 1024 2048 4096
python -X utf8 -B delta_part.py 256 1024 2048 4096
python -X utf8 -B diag_corr.py 256 1024 2048
python -X utf8 -B direct.py 8192 2.3 3.4 4.5 6.4 12.8
~~~

Each calculation at index 8192 takes a few minutes and uses about 10 GB of memory. This investigation left the files in existing directories unchanged.
