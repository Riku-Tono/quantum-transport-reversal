# Lemma A. Positivity at every size including the critical exponent

**English** · [日本語](README.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

[Complete proof and appendices in HTML](report.en.html) · [Markdown proof](proof.md) · [Verification record](verification.txt)

For the [previous finite sum](../claude_beta_star/report.en.md), put $`n=N-1`$. Then

$$
 0\le\beta\le\beta_*,\quad n\ge2
 \quad\Longrightarrow\quad c_N(\infty,\beta)>n^{5\beta}/32.
$$

Here $`\beta_*`$ is the first zero of the continuum coefficient $`K`$, with
$`0.2298032773285294<\beta_*<0.2298032773285295`$.
The rounded value $`0.2298033`$ lies outside the theorem and gives a negative value at $`N=2^{400}+1`$.

## Reproducing the checks

Run from the repository root. The tested environment used Python 3.13.17, NumPy 2.5.5 and python-flint 0.9.0.
Install the packages if needed.

~~~sh
python -m pip install numpy==2.5.5 python-flint==0.9.0
~~~

Use the following verification command. The module search path includes .codex_math_dependencies at the repository root.

~~~sh
python -B -u generalN/beta_positivity/verify.py
~~~

The last line should read “PASS all checks” and the exit status should be 0.
The table lists the checks in order.

|Check|Guarantee|Method|
|---|---|---|
|[Small chains](small/README.en.md)|$`2\le n\le1024`$|Integer upper and lower solutions for adjacent differences and integer polynomial multiplication|
|[Intermediate chains](blocks/README.en.md)|$`2^{10}\le n\le2^{34}`$|Step-function barriers in 17 regions with outward rounding|
|[Continuum equation](root/README.en.md)|Existence and uniqueness of a zero of $`K`$ and sign at the rounded input|Arb real balls, residual estimates and interpolation remainders|
|[Critical constants](root/critical.py)|Leading coefficient at the endpoint, slope and divergence exponent|Real balls and bounds on series tails|
|[Large chains](proof.md)|$`n\ge2^{34}`$|Analytical inequalities with rational checks of constants in [verify.py](verify.py)|

The first two checks both verify $`c_N/n^{1+\beta}>1/32`$ throughout $`0\le\beta\le0.23`$.
Intermediate sizes require standard IEEE 754 binary64 operations and nonnegative sums. Verification establishes that the approximate candidates are upper and lower solutions. The main proof and appendices derive the formulas. There is no proof-assistant formalization.

## Rebuilding the HTML

The proof can be read offline. After editing the Japanese sources, rebuild the corresponding report with Pandoc and the shared repository style.

~~~sh
python -B generalN/beta_positivity/build.py
~~~

This command also checks formula counts and link targets in the proof and three appendices.
