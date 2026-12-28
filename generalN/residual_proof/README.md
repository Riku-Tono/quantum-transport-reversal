# Reproducing the checks

**English** · [日本語](../../ja/generalN/residual_proof/README.md) · [Project overview](../../README.md)

See the [combined report](report.html) and the [summary and definition of the criterion](report.md). The calculations use $\beta=1$, with $n=N-1$ internal sites and dimensionless gradient $a=d/J$. The scripts verify finitely many inequalities and check that the intervals meet. The conclusion also relies on the analytical arguments.

## Environment

We used Python 3.13.17, NumPy 2.5.5 and python-flint 0.9.0. The interval calculations use Arb via python-flint. These scripts load dependencies from `.codex_math_dependencies` in the parent directory if present. A standard Python installation of the packages also works. Omit `-O` and leave `PYTHONOPTIMIZE` unset. Keep [finite.py](../toeplitz_proof/finite.py) from the previous report in the adjacent directory.

## Rerunning all calculations

Run the command below from this directory. [reproduce.py](reproduce.py) checks each command’s exit code and output, then saves fresh records in `rerun`, leaving the original records intact.

~~~text
python -X utf8 -B reproduce.py
~~~

| Check | Script and arguments | Saved results |
|---|---|---|
| Intermediate-gradient inequalities from the previous report | [../toeplitz_proof/finite.py](../toeplitz_proof/finite.py) | [previous.txt](previous.txt) |
| Diagonal entries in the eigenbasis | [diagonal.py](diagonal.py) | [diagonal.txt](diagonal.txt) |
| Even flow matrix | [Z_bounds.py](Z_bounds.py) | [Z_bounds.txt](Z_bounds.txt) |
| Limiting integrals of squares and inner products | [limit.py](limit.py) | [limit.txt](limit.txt) |
| 528 internal chain lengths, $0<an\le32$ | [sizes.py](sizes.py) `13 540 32` | [sizes32.txt](sizes32.txt) |
| Intermediate and large gradients and edge corrections | [verify.py](verify.py), [edge.py](edge.py) | [verify.txt](verify.txt) |
| Small-gradient constants and interval coverage | [check.py](check.py) | [checks.txt](checks.txt) |

To run a script individually, prepend `python -X utf8 -B` to its name. Without arguments, `check.py` reads the saved `sizes32.txt` and `verify.txt`. If given a directory, it reads the files of those names there. The script only cross-checks the two outputs. Use the command above for a full rerun.

NumPy also generates candidate skew-symmetric matrices. After rounding the candidates, we bound errors using integer and rational arithmetic. Different numerical libraries may produce different candidates, affecting the last digits of the lower bounds. See the appendices on [finite sizes](finite_sizes.md) and [edge corrections](edge.md) for the estimation methods.

## Rebuilding the report

We used Pandoc 3.9.0.2. [build.py](build.py) combines the Markdown files, rewrites links to headings and converts formulas to MathML. It uses the [CSS from an earlier report](../codex_proof/style.html). The formulas display offline.

~~~text
python -X utf8 -B build.py
~~~
