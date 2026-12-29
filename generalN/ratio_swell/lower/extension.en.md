# Improving the lower bound for general couplings by further subdivision

**English** · [日本語](extension.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Combining the weights in the [main proof](README.en.md) with the [additional weights](supplement.csv.gz) gives, for every admissible continuous profile at $`b_0=37/162`$,

$$
 H[F]>\frac{103}{81000}
$$

Applying the exponent derivative and transfer to finite sizes then yields

$$
 \boxed{b_{\rm sup}=b_\infty>
 \frac{37}{162}+\frac{103/81000}{245.507}
 =\frac{9083965}{39772134}>0.22840024123422695}.
$$

Also, for $`0\le b\le0.2284`$ and $`n=N-1\ge2`$ every positive sequence satisfying the adjacent-ratio constraints of the main proof satisfies

$$
 H_n>0.00005922,\qquad c_N[f]>0.00003495\,n/f(n)
$$

There are no restrictions on the amplitude cap or the number or positions of switches. The conclusion does not extend to general couplings at $`b=0.229`$.

## 1. Further subdivision

Write $`S_{\rm box}`$ for the conditional lower bound computed with $`h_0=1/1000`$ in the main proof. Of the 18,951 leaves accepted by the [main check](verify.py), retain the 31 empty leaves and 17,873 leaves with $`\lfloor10^8 S_{\rm box}\rfloor\ge150000`$. Subdivide the remaining 1,047 leaves in the [supplementary check](extend.py). Use the same subdivision rule as in the main proof. Keep the fourth point if already chosen and otherwise select it when needed. Include each split point on both sides.

The supplementary check reads in sequence only the children of the relevant parents, verifying the coordinates, dual weights and downward-rounded estimates in a [file of the same format](supplement.csv.gz). None of the 2,095 additional leaves are empty. The smallest floor after multiplying the conditional lower bound by $`10^8`$ is 151,086. Including leaves retained from the main proof, every nonempty leaf among the final 19,999 satisfies

$$
 S_{\rm box}\ge h_1,\qquad h_1=0.0015
$$

The computation itself still uses $`h_0=1/1000`$ as in the main proof.

## 2. Using the conditional margin

Assume $`H\le h_0+\varepsilon`$. The only change in the use of $`h_0`$ occurs in the variance and row correction in [§5 of the main proof](README.en.md). On each leaf set

$$
 P=\frac{\operatorname{Var}(k)}{\rho},\quad
 D_1\le B_0+\int Vk-h_0,\quad P_0=\frac{\max(0,D_1)}c
$$

Since we already have $`H\ge B_0+\int Vk-cP`$, we obtain $`P_0\le P+\varepsilon/c`$. Also $`A_0\ge1,\ \bar c\le c,\ \Psi\ge0,\ \rho-A_0\ge d_0`$, and when using the row table we have $`\gamma A_0\le\bar c`$. Without the table set $`d_0=\Psi=0`$. Thus define

$$
 K=\frac{\bar c}{A_0}(\rho-A_0-d_0)+\Psi\ge0
$$

Then $`c_*\le\bar c+\gamma d_0-\Psi`$ and $`\int(k-A_0)^2\ge \rho P`$ imply

$$
 \begin{aligned}
 c_*P
 &\le \frac{\bar c}{A_0}\int(k-A_0)^2-KP\\
 &\le \frac{\bar c}{A_0}\int(k-A_0)^2
     -g(\rho-A_0-d_0)-P_0\Psi+\frac Kc\varepsilon .
 \end{aligned}
$$

The last step used $`0\le g\le\bar c P_0/A_0`$. From $`c\ge0.52`$ and the weight $`0\le\phi\le0.7\cdot12/32<c`$ in the [row correction](rows.en.md),

$$
 \frac{\Psi}{c}
 \le\int_0^1(x^{-s}-k(x))\,dx=\frac1a-\rho,\qquad
 \frac Kc\le \rho-1+\frac1a-\rho=\frac1a-1 .
$$

Hence, keeping the original integrals and all weights unchanged,

$$
 H\ge S_{\rm box}-(1/a-1)\varepsilon .
$$

If $`0\le\varepsilon<a(h_1-h_0)`$ the right side strictly exceeds $`h_0+\varepsilon`$. For equality use the check in the next section.

## 3. Strictness at the boundary

The [check of the merged regions](check_extension.py) replaces the relevant leaves from all 21 parts by the additional children and checks complete coverage and the floors. The smallest additional floor is 151,086. Among the 17,873 retained leaves no row has floor 150,000 and the minimum is 150,065. Thus even at $`\varepsilon=a(h_1-h_0)`$ we obtain $`H>h_0+\varepsilon`$, contradicting the assumption.

Even without this check, $`H\ge h_0+a(h_1-h_0)=103/81000`$ alone suffices for the strict conclusions below on the critical exponent and all sizes. The integer comparisons in the supplementary check also verify $`H>1/800`$ using the slightly weaker coefficient bound $`K/c<1`$.

## 4. Transfer in the exponent direction

Repeat the estimates in [§7 of the main proof](README.en.md) for $`b_0\le b\le0.22840025`$. The --extend option of the [rational check](slope.py) verifies $`L'<245.507`$ and the computation of $`h_0+a(h_1-h_0)`$ above. Thus for a fixed admissible log profile,

$$
 H[\exp(b\ell)]\ge
 \frac{103}{81000}-L'(b-b_0) .
$$

At $`b=b_0+(103/81000)/245.507`$ the right side is strictly positive. By [continuity of the continuous minimum](../../ratio_wave/global.en.md) and [agreement with the finite-size threshold](../../ratio_crest/upper/cutoff.en.md) we obtain the opening inequality for the critical exponent.

At $`b=0.2284`$ we have $`b-b_0=1/202500`$. On grids with amplitude ratio at least 180 we have $`H_n>H[F]`$. For ratios at most 180 use the [all-size lower bound](../../ratio_crest/cap/README.en.md) $`H_n>1/1000`$. Thus for every grid,

$$
 H_n>\frac{103}{81000}-\frac{245.507}{202500}>0.00005922 .
$$

The first right-hand side and $`\rho_n\le1/(1-2b)`$ give the claim for $`c_N[f]`$. Use inclusion for smaller exponents.

## 5. Reproduction

First follow the [reproduction steps for the main proof](README.en.md). Then run the following.

~~~sh
python -B generalN/ratio_swell/lower/extend.py
python -B generalN/ratio_swell/lower/check_extension.py
python -B generalN/ratio_swell/lower/slope.py --extend
~~~

[Log of the subdivision and exponent checks](extension.txt)
