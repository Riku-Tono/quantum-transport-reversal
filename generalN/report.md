---
title: "Dephasing-induced reversals in quantum transport for arbitrary chain lengths and counterexamples to proposed generalizations"
subtitle: "Independent derivation, critical review and counterexample search · 27 December 2026 · Claude"
lang: en
header-includes: |
  <style>
  :root{color-scheme:light}
  body{font:16.5px/1.85 system-ui,"Yu Gothic UI","Noto Sans CJK JP",sans-serif;max-width:60rem;margin:0 auto;padding:2.5rem 5%;color:#152b3c;background:#fff}
  header{margin:0 0 1.5em;text-align:left;padding:1.2em 0 .6em;border-top:7px solid #107378}
  h1{font-size:clamp(1.5rem,3.6vw,2.1rem);margin:0}
  h2{font-size:1.4em;border-top:1px solid #b7cbd1;padding-top:.9em;color:#134765;margin:2em 0 .6em}
  h3{font-size:1.12em;color:#21686c;margin-top:1.6em}
  .subtitle{color:#537181;font-size:.95em}
  a{color:#035b85}
  table{border-collapse:collapse;display:block;overflow-x:auto;margin:1em 0;font-variant-numeric:tabular-nums;font-size:.93em}
  th,td{padding:.3em .7em;border-bottom:1px solid #d5dfe3;vertical-align:top}
  thead th{border-bottom:2px solid #7f9aa5;text-align:left;white-space:nowrap}
  math[display=block]{display:block;overflow-x:auto;margin:1.2em 0;padding:.2em 0}
  figure{margin:1.5em 0}figure img{max-width:100%;height:auto}figcaption{color:#537181;font-size:.92em}
  code{color:#005955;font-size:.9em}
  hr{border:none;border-top:1px solid #b7cbd1;margin:2em 0}
  @media print{body{font-size:10.5pt;padding:0}h2,h3{break-after:avoid}table,figure{break-inside:avoid}}
  </style>
---

**English** · [日本語](../ja/generalN/report.md) · [Project overview](../README.md) · [HTML](report.html)

## 0 Summary

I tested the hypotheses in the research brief (log14) by deriving the results independently. The three-site results A–E are all correct. **Only some generalizations to arbitrary chain lengths survive. Exact counterexamples disprove the rest.**

**Results established by proof**

1. **The dependence on x = r + κ/Γ is exact for every N** (Theorem 1). Regardless of the number of sites, couplings or energy profile, we can write $`1/\Phi_s = N/\kappa + T_s(\Gamma,x)`$. The sign of $`\Delta\Phi`$ equals the sign of a function with no explicit dependence on $`\kappa`$, namely $`T_-(\Gamma,x)-T_+(\Gamma,x)`$. This confirms the proposed transformation $`X_s=\rho_s/\Phi_s-I/\kappa`$.
2. **The strong-dephasing limit $`F_N(r,\beta)`$ exists for every N, is finite and is independent of $`J,d,\kappa`$** (Theorem 3). The general formula uses a sum over closed triangular paths and the inverse of a grounded graph Laplacian.
3. **The critical divergence law $`\Gamma_*\sim\kappa/(x_c-r)`$ holds whenever the strong-dephasing root $`x_c`$ is simple** (Theorem 4). The exponent is one and the prefactor is $`\kappa`$, independent of N and the couplings.

**Claims disproved by exact counterexamples**

4. **A cutoff need not exist for every N.** For $`\beta=1`$, the strong-dephasing root appears only for $`N=3,\dots,13`$. For $`N\ge14`$ the results indicate $`F_N(r)>0`$ for all $`r\ge0`$, so increasing the exit noise cannot eliminate reversals under the weak-noise condition in §8. The evidence consists of exact Sturm counts through $`N\le18`$ and numerical tests through $`N\le640`$.
5. **The strong-dephasing root need not be the true cutoff for $`N\ge4`$.** An exact counterexample has $N=4$, $d=3J$, $`\kappa=J/20`$ and $`r=33/10>x_c(4)=3.2374\ldots`$. Rational arithmetic gives the signs of $`\Delta\Phi`$ at $`\Gamma/J=1/100,\ 15/2,\ 10^4`$ as $(-,+,-)$. Two reversals occur above the proposed cutoff.
6. **Independence of the cutoff from $`J,d,\kappa`$ fails for $`N\ge4`$.** The true cutoff is $`r_{\mathrm{true}}(d/J,\kappa/J)=\sup_\Gamma[h(\Gamma)-\kappa/\Gamma]\ge x_c`$. In the example above, $`r_{\mathrm{true}}=3.32213`$.
7. **Both uniqueness of the crossing and the inequality $`\Gamma_*>\kappa/(r_c-r)`$ fail for $`N\ge4`$.** Examples have three crossings just below $`x_c`$ and two just above it.
8. **Reversals can disappear in more than one way.** In the three-site model a crossing escapes to infinity. A second mechanism, **coalescence and disappearance of two crossings at finite $`\Gamma`$**, satisfies the tangency conditions in §5 of the brief and occurs for $`N\ge4`$.

**What makes three sites special?** The zero curve approaches $`x_c`$ from below for $N=3$ at every $d/J$. For $N=4$ this happens only when $`d/J<0.9248`$, and for $`N=5,\dots,9`$ it never happens.

Sections 1–8 give the derivations and evidence. Section 9 reviews the three-site results, §10 evaluates each hypothesis, §11 discusses prior work, §12 lists open problems and §13 explains reproduction. I distinguish **[Proof]**, **[Exact computation]** and **[Numerical]** throughout.

---

## 1 Setup and notation

As in the brief, take $`N\ge3`$ and $`\hbar=1`$, with

$$
H_s=\sum_{i=1}^{N}s(i-1)d\,|i\rangle\langle i|+\sum_{i<j}\frac{J}{|i-j|^{\beta}}\bigl(|i\rangle\langle j|+|j\rangle\langle i|\bigr),\qquad s=\pm1,
$$

$$
\dot\rho=-i[H_s,\rho]+\sum_i\Gamma_i\mathcal D[|i\rangle\langle i|]\rho+\kappa\,\mathcal D[|1\rangle\langle N|]\rho,\qquad \Gamma_i=\Gamma\ (i<N),\ \ \Gamma_N=r\Gamma,
$$

We use $`\Phi_s=\kappa\rho^{\mathrm{ss}}_{NN}`$ and $`\Delta\Phi_N=\Phi_+-\Phi_-`$. The dimensionless parameters are $a=d/J$, $`g=\Gamma/J`$ and $`k=\kappa/J`$.

The decay rate of the coherence $`\rho_{ij}`$ for $`i\ne j`$ is

$$
\gamma_{ij}=\frac{\Gamma_i+\Gamma_j}{2}+\frac{\kappa}{2}\bigl(\delta_{iN}+\delta_{jN}\bigr)
=\begin{cases}\Gamma & (i,j<N)\\[2pt] \dfrac{\Gamma}{2}(1+x) & (i\ \text{or}\ j=N)\end{cases},
\qquad \boxed{x=r+\frac{\kappa}{\Gamma}}
$$

Define $`\mathcal G[X]`$ as the linear map multiplying each off-diagonal entry by $`\gamma_{ij}`$ and setting the diagonal to zero.

---

## 2 Theorem 1. Exact reduction to a residence-time equation (question 4)

**Theorem 1 [Proof].** Suppose $`\Gamma>0`$, $`\kappa>0`$ and the coupling graph is connected. The matrix $H$ can be any Hermitian matrix, and arbitrary $`\Gamma_i\ge0`$ are allowed provided every $`\gamma_{ij}>0`$. Then the steady state is unique, $`\Phi>0`$, and

$$
X:=\frac{\rho^{\mathrm{ss}}}{\Phi}-\frac{I}{\kappa}
$$

is the unique Hermitian solution of

$$
-i[H,X]-\mathcal G[X]+|1\rangle\langle1|-|N\rangle\langle N|=0,\qquad X_{NN}=0. \tag{R}
$$

Moreover, the inverse flux satisfies

$$
\boxed{\ \frac1{\Phi}=\frac N\kappa+\operatorname{Tr}X\ }
$$

for the unique solution above.

**Proof.** The pure dephasing term is $`-\sum_{i\ne j}\frac{\Gamma_i+\Gamma_j}{2}\rho_{ij}|i\rangle\langle j|`$ and the reinjection term is $`\kappa\rho_{NN}(|1\rangle\langle1|-|N\rangle\langle N|)-\frac\kappa2\sum_{i\ne N}(\rho_{iN}|i\rangle\langle N|+{\mathrm{h.c.}})`$. Thus the steady-state equation is

$$
-i[H,\rho]-\mathcal G[\rho]+\kappa\rho_{NN}\bigl(|1\rangle\langle1|-|N\rangle\langle N|\bigr)=0 .
$$

If $`\rho_{NN}=0`$, then $`-i[H,\rho]-\mathcal G[\rho]=0`$. Taking the real part of the inner product with $`\rho`$ gives $`\sum_{i\neq j}\gamma_{ij}|\rho_{ij}|^2=0`$, so $`\rho`$ is diagonal. Then $`[H,\rho]=0`$ and connectivity imply $`\rho=I/N`$, contradicting $`\rho_{NN}=0`$. Thus $`\Phi=\kappa\rho_{NN}>0`$. Dividing through by $`\Phi`$ and using $`[H,I]=0`$ and $`\mathcal G[I]=0`$ shows that $X$ satisfies (R), with $`X_{NN}=\rho_{NN}/\Phi-1/\kappa=0`$. Taking the trace gives $`\operatorname{Tr}X=1/\Phi-N/\kappa`$. For uniqueness, the difference $Z$ of any two solutions of (R) satisfies $`-i[H,Z]-\mathcal G[Z]=0`$. The same argument as above gives $Z=cI$, and $`Z_{NN}=0`$ forces $Z=0$. ∎

**Corollary 1 (scaling).** In this model the only parameters entering (R) are $`(J,d,\beta,N,\Gamma,x)`$. Writing $`T_s(\Gamma,x):=\operatorname{Tr}X_s`$ gives

$$
\Delta\Phi_N=\Phi_+\Phi_-\,\mathcal D_N(\Gamma,x),\qquad \mathcal D_N(\Gamma,x):=T_-(\Gamma,x)-T_+(\Gamma,x),\qquad
\operatorname{sign}\Delta\Phi_N=\operatorname{sign}\mathcal D_N\Bigl(\Gamma,\ r+\frac\kappa\Gamma\Bigr).
$$

The parameters $`\kappa`$ and $r$ affect the sign only through $x$. The three-dimensional problem in $`(\Gamma,r,\kappa)`$ reduces to a single sign map in the $`(\Gamma,x)`$ plane and the hyperbola $`x=r+\kappa/\Gamma`$ on it, called the physical path below.

**Interpretation.** The matrix $`X+I/\kappa=\int_0^\infty\rho_{\mathrm{abs}}(t)\,dt`$ is the residence-time operator for a system with absorption at site $N$ at rate $`\kappa`$ and no reinjection. The quantity $`1/\Phi`$ is the mean trapping time. Thus $`T_s`$ measures transport time after removing the exit waiting time $`N/\kappa`$. Exit absorption acts only as additional dephasing of strength $`\kappa`$ at the exit, effectively $`\Gamma_N\to r\Gamma+\kappa`$.

**Check [Numerical].** Random complex Hermitian matrices and random $`\Gamma_i`$ ($`N=2\sim8`$, 300 cases) gave $`|1/\Phi-N/\kappa-\operatorname{Tr}X|\cdot\Phi\le1.9\times10^{-14}`$. For three choices with the same $x$ and distinct pairs $`(r,\kappa)`$ in this model, $`1/\Phi-N/\kappa`$ agreed to relative precision $`2.5\times10^{-13}`$ (`verify_structure.py`).

---

## 3 Lemma 2. Symmetry and parity (part of question 6)

**Lemma 2 [Proof]**

(a) $T(J,d)=T(-J,-d)$. Transpose (R). Because $H$ is real symmetric, $`X^{\mathsf T}`$ solves the equation with $`H\to-H`$ and the trace is unchanged.

(b) A bipartite coupling graph implies $`T_+=T_-`$. Thus for all $`\Gamma,r,\kappa`$ we have $`\Delta\Phi\equiv0`$. The diagonal unitary $U$ assigning opposite signs to the two sublattices gives $UH(J,d)U=H(-J,d)$. Covariance of (R) under diagonal unitaries implies $T(J,d)=T(-J,d)$. Combining this with (a) gives $T(J,d)=T(J,-d)$. This includes chains with only nearest-neighbor couplings ($`\beta\to\infty`$).

(c) The function $`\mathcal D_N`$ is odd in $d$ and odd in $J$. The function $T$ is rational in $`(J,d,\Gamma)`$ and homogeneous of degree $-1$. Hence for fixed $x$, as $`\Gamma\to\infty`$ the expansion takes the form

$$
\Gamma\,\mathcal D_N(\Gamma,x)=-\frac dJ\Bigl[c_N(x)+\frac{c^{(2)}_N(x;a)\,J^2}{\Gamma^2}+O(\Gamma^{-4})\Bigr],\qquad c^{(2)}_N(x;a)=c_{20}(x)+c_{02}(x)\,a^2,
$$

with **no odd powers of $`1/\Gamma`$** by invariance under $`(J,d)\to(-J,-d)`$.

Numerical check of (c). The residual ratio $`R(\Gamma)/R(2\Gamma)`$ for $N=3,4,6,9$ was $`3.95\sim4.01`$ (predicted value 4).

---

## 4 Theorem 3. General strong-dephasing expansion (question 2)

Set $`v_{ij}=|i-j|^{-\beta}`$, $q=(1+x)/2$ and $`\hat\gamma_{ij}=1`$ for $`i,j<N`$, using $q$ instead for a pair containing the exit. Put $`\hat\omega_{ij}=i-j`$.

- Classical transition rates are $`\hat k_{ij}=2v_{ij}^2/\hat\gamma_{ij}`$.
- Ground site $N$ to obtain the $`(N-1)\times(N-1)`$ Laplacian $`\hat L`$ with $`\hat L_{ii}=\sum_{k\ne i}\hat k_{ik}`$ and $`\hat L_{ij}=-\hat k_{ij}`$. Connectivity makes it positive definite.
- Write $`u=\hat L^{-1}e_1`$ for the populations under unit current and $`\tau=\hat L^{-1}\mathbf 1`$ for mean first-passage times to the exit from each site. Set $`u_N=\tau_N=0`$.

**Theorem 3 [Proof].** With $x$ fixed and $`\Gamma\to\infty`$,

$$
T_s=\frac{\Gamma}{J^2}\,t_0(x)+O(\Gamma^{-1}),\qquad T_+-T_-=\frac{d}{J\,\Gamma}\,c_N(x)+O(\Gamma^{-3}),
$$

$$
t_0(x)=\sum_i u_i=\tau_1,\qquad
c_N(x)=4\sum_{i}\tau_i\!\!\sum_{\substack{j,k\\ i,j,k\ \text{distinct}}}\!\! v_{ij}v_{jk}v_{ki}
\left[\frac{(u_k-u_j)\bigl(\frac{\hat\omega_{ij}}{\hat\gamma_{ij}}+\frac{\hat\omega_{kj}}{\hat\gamma_{kj}}\bigr)}{\hat\gamma_{ij}\hat\gamma_{kj}}
+\frac{(u_k-u_i)\bigl(\frac{\hat\omega_{ij}}{\hat\gamma_{ij}}+\frac{\hat\omega_{ik}}{\hat\gamma_{ik}}\bigr)}{\hat\gamma_{ij}\hat\gamma_{ik}}\right].
$$

Thus for fixed $`J,d,\kappa>0`$, the limit

$$
\boxed{\ F_N(r,\beta)=\lim_{\Gamma\to\infty}\frac{\Gamma^3\Delta\Phi_N}{dJ^3}=-\frac{c_N(r)}{t_0(r)^2}\ }
$$

exists and is finite. It depends only on $`r,\beta,N`$ and is rational in the noise ratio for fixed chain length and coupling exponent. Integer $`\beta`$ gives rational coefficients.

**Proof sketch.** Split (R) into populations $`p_i=X_{ii}`$ for $`i<N`$ and coherences $`\xi=(X_{ij})_{i\ne j}`$. This gives

$$
(G_s+iK)\xi=-iBp,\qquad iC\xi=-e_1,\qquad G_s=\operatorname{diag}(\gamma_{ij}+is\,\omega_{ij}),
$$

Here $K,B,C$ are real matrices determined solely by the couplings $`J v_{ij}`$. Eliminating $`\xi`$ gives $`M_sp=-e_1`$, $`M_s=C(G_s+iK)^{-1}B`$ and $`T_s=-\mathbf 1^{\mathsf T}M_s^{-1}e_1`$. For sufficiently large $`\Gamma`$ the series $`(G_s+iK)^{-1}=G_s^{-1}-iG_s^{-1}KG_s^{-1}+\cdots`$ converges, yielding

$$
M_s=\frac{J^2}{\Gamma}\Bigl[-\hat L+s\,\frac{Jd}{\Gamma^2}\hat M_3+(\text{terms even in $s$ of order } O(\Gamma^{-2}))+O(\Gamma^{-4})\Bigr].
$$

The first term gives the second-order transition rates. The matrix $`\hat M_3`$ comes from expanding the third-order term (triangles $`v_{ij}v_{jk}v_{ki}`$) to first order in the gradient. At $d=0$ it vanishes because $`M_s`$ is real. Expanding $`M_s^{-1}`$ to first order gives $`T_+-T_-=\frac{d}{J\Gamma}\cdot2\,\tau^{\mathsf T}\hat M_3u+O(\Gamma^{-3})`$. Using $`\Phi_\pm=1/(N/\kappa+T_\pm)\simeq J^2/(\Gamma t_0)`$ and $`x\to r`$ yields $`F_N`$. ∎

The term $`\hat M_3`$ generalizes the third-order rates in Wu & Cao (2013), equation (36), from three sites with uniform noise to arbitrary N and pair-dependent damping. We sum over triangles and linearize in the gradient.

**Checks.** For $N=3$ the result agrees exactly with the known formula. For $`N=3\sim8`$ and $`\beta=0.5,1,2`$, the discrepancy from the exact solution decays as $`\Gamma^{-2}`$. Evaluating $`\Gamma^3\Delta\Phi/(dJ^3)`$ from the original Lindblad equation at $N=3,4,6,10,14$ gives convergence to $`F_N(r)`$. With $`\kappa`$ fixed, $`x\to r`$ limits the convergence rate to $`O(1/\Gamma)`$.

---

## 5 Strong-dephasing threshold $`x_c(N,\beta)`$ (questions 1, 5 and 6)

The candidate threshold at strong dephasing is a positive root of $`c_N(x)=0`$. Every case examined satisfied $`c_N(0)<0`$ (at $r=0$ uphill transport wins for strong dephasing).

### 5.1 Exact results for β = 1 [Exact computation]

The numerator of $`F_N`$ for $`N\ge4`$ is an integer polynomial of degree $2N-3$. Only $N=3$ shows cancellation, reducing the degree to two.

$$
F_3(r)=-\frac{11r^2-18r-41}{(r+1)^3(r+2)},
$$

$$
F_4(r)=-\frac{8\,(4935r^5+13600r^4-30456r^3-148618r^2-181071r-71830)}{9\,(r+1)^3(3r+7)^2(6r+7)^2},
$$

$$
F_5(r)=-\frac{468666825r^7+2309265533r^6-377906289r^5-24463493678r^4-65705321997r^3-79103663551r^2-46492076683r-10848969360}{12\,(r+1)^3(1710r^3+8267r^2+12137r+5616)^2}.
$$

The degree-nine numerator for $N=6$ is
$`81349470264240560r^9+566897771481930243r^8+653778826309962970r^7-5601508416876483666r^6-26313788925409247982r^5-54187519295912062620r^4-63620621350687080434r^3-44067671692809920094r^2-16837088827439096746r-2746569284639926455`$.

| $N$ | Numerator degree | Positive roots | $`x_c(N)`$ | $`c_N(\infty)`$ |
|---:|---:|---:|---|---:|
| 3 | 2 | 1 | 2.91501138084923561625 | +1.760 |
| 4 | 5 | 1 | 3.23746776078408847162 | +4.111 |
| 5 | 7 | 1 | 3.58734637467338379486 | +6.590 |
| 6 | 9 | 1 | 3.98939157183318100530 | +8.856 |
| 7 | 11 | 1 | 4.47482654418683694794 | +10.639 |
| 8 | 13 | 1 | 5.09200991100328565871 | +11.724 |
| 9 | 15 | 1 | 5.92836682815762171573 | +11.929 |
| 10 | 17 | 1 | 7.16899446544108141380 | +11.103 |
| 11 | 19 | 1 | 9.30421403967691177784 | +9.115 |
| 12 | 21 | 1 | 14.30340784654717818022 | +5.851 |
| 13 | 23 | 1 | 56.92344791060960963748 | +1.211 |
| 14 | 25 | **0** | None | −4.896 |
| 15–18 | 27–33 | **0** | None | −12.5 to −45.5 |

- Sturm sequences give exact counts of positive roots ($`N\le18`$). Every positive root for $`N\le13`$ is simple.
- The quintic for $N=4$ is irreducible over $`\mathbb Q`$ and its Galois group is $`S_5`$, a nonsolvable group of order 120. **There is no expression for $`x_c(4)`$ in radicals.** Thus the threshold can be represented as the root of a finite-degree polynomial (degree $2N-3$), as asked in the brief. For $`N\ge4`$ one generally should not expect a formula in radicals.
- The threshold $`x_c(N)`$ increases monotonically with $N$, with no apparent parity effect. As $`N=13\to14`$, the sign of $`c_N(\infty)`$ changes and the root escapes to infinity.
- For $`N\ge14`$ the results indicate $`c_N(x)<0`$ throughout $`x\ge0`$. Numerically, up to $N=640$ we found $`c_N(0)<0`$ and $`c_N(\infty)<0`$. For $`N\le100`$ a scan of $`x\in[0,10^6]`$ found no root [Numerical].

**Consequence.** For $`\beta=1`$ and $`N\ge14`$ the results indicate that uphill transport wins at strong dephasing for any $r$. Provided downhill transport wins at weak dephasing (§8), **reversals occur for every $`r\ge0`$ and there is no cutoff**. This suggests an answer to question 5. As $`N\to\infty`$, the cutoff $`r_c`$ has already diverged at finite $N$ and no cutoff remains beyond that point. This fits none of the forms $`r_c\sim aN^b`$, $`a\log N+b`$ or $`r_\infty+aN^{-b}`$.

### 5.2 Closed forms in two limits [Exact computation for N = 3–40 in rational arithmetic. No general proof given here.]

**All-to-all coupling (β = 0)**

$$
F_N(r,0)=-\frac{16(N-1)(N-2)\,\bigl[r^2-(2N-3)r-2(N+2)\bigr]}{(1+r)^3\,\bigl[(N-1)r+N+1\bigr]},\qquad
x_c(N,0)=\frac{2N-3+\sqrt{4N^2-4N+25}}{2}.
$$

There is a threshold for each $N$, growing linearly as $`x_c\simeq2N-2`$ (at $N=3$ we have $`x_c=5`$).

**Short-range limit (β → ∞).** Set $`\eta=2^{-\beta}`$. Then

$$
\lim_{\beta\to\infty}2^{\beta}F_N(r,\beta)=\frac{32\,\bigl[(N-6)r^2+(4N-11)r+7(N-1)\bigr]}{(N-1)^2(1+r)^2(r+N-1)^2}.
$$

- For $N=3,4,5$ the positive root is $`x_c=\dfrac{4N-11+\sqrt{(4N-11)^2+28(N-1)(6-N)}}{2(6-N)}`$, giving $7/3$, $`4.7231\ldots`$ and $`11.4462\ldots`$ respectively.
- For $`N\ge6`$ all numerator coefficients are positive, so no threshold exists.

**Restoration of symmetry (question 6).** As $`\beta\to\infty`$, the bipartite symmetry in Lemma 2(b) restores uphill–downhill symmetry. This occurs **through the vanishing amplitude $`F_N\propto2^{-\beta}\to0`$**. The threshold $`x_c(N,\beta)`$ itself tends to a finite nonzero value for $`N\le5`$. Only triangles with two nearest-neighbor edges and one next-nearest-neighbor edge contribute to the lowest-order asymmetry.

### 5.3 Dependence on β [Numerical]

The table gives $`x_c(N,\beta)`$. A dash indicates no positive root.

| $`\beta`$ ＼ $N$ | 3 | 4 | 5 | 6 | 7 | 8 | 10 | 13 | 16 | 20 | 30 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5 | 6.772 | 8.623 | 10.52 | 12.45 | 14.39 | 18.31 | 24.24 | 30.19 | 38.15 | 58.1 | 78.08 |
| 0.25 | 4.089 | 5.062 | 6.055 | 7.058 | 8.068 | 9.081 | 11.11 | 14.17 | 17.23 | 21.32 | 31.56 | 41.85 |
| 0.5 | 3.530 | 4.120 | 4.714 | 5.316 | 5.927 | 6.550 | 7.839 | 9.902 | 12.15 | 15.52 | 26.47 | 43.58 |
| 0.75 | 3.164 | 3.564 | 3.977 | 4.413 | 4.884 | 5.401 | 6.635 | 9.350 | 14.52 | 43.8 | − | − |
| 1 | 2.915 | 3.237 | 3.587 | 3.989 | 4.475 | 5.092 | 7.169 | 56.92 | − | − | − | − |
| 1.25 | 2.743 | 3.062 | 3.432 | 3.902 | 4.565 | 5.644 | 44.36 | − | − | − | − | − |
| 1.5 | 2.622 | 2.995 | 3.460 | 4.133 | 5.336 | 9.088 | − | − | − | − | − | − |
| 2 | 2.478 | 3.084 | 4.024 | 6.114 | 57.56 | − | − | − | − | − | − | − |
| 3 | 2.369 | 3.701 | 6.983 | 50.31 | − | − | − | − | − | − | − | − |
| 5 | 2.336 | 4.557 | 10.97 | − | − | − | − | − | − | − | − | − |
| 12 | 2.333 | 4.723 | 11.45 | − | − | − | − | − | − | − | − | − |

- Every pair $`(N,\beta)`$ examined had **either one positive root or none**. A root existed exactly when $`c_N(\infty)>0`$.
- The next table gives the largest chain length with a threshold, $`N_{\max}(\beta)`$.

| $`\beta`$ | 0.45 | 0.5 | 0.6 | 0.75 | 0.9 | 1 | 1.25 | 1.5 | 2 | 3 | $`\ge4`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $`N_{\max}`$ | 123 | 75 | 39 | 22 | 15 | 13 | 10 | 8 | 7 | 6 | 5 |

- For $`\beta=0.4`$, $`N_{\max}`$ is between 160 and 320. For $`\beta\le0.25`$ the threshold persists through $N=640$. At $`\beta=0`$ the maximum size is infinite. The existence of a finite critical exponent $`\beta^*>0`$ remains open (§12).
- At fixed $N$ the threshold $`x_c`$ need not vary monotonically with $`\beta`$. For $N=4$ the value at $`\beta=0`$ is 6.77, the minimum at $`\beta\simeq1.5`$ is 2.995 and the limit as $`\beta\to\infty`$ is 4.72.

---

## 6 Theorem 4. Universality of the critical divergence law (questions 3 and 4)

**Theorem 4 [Proof].** Let $`x_c>0`$ be a simple root of $`c_N`$ and fix $`J,d,\kappa>0`$. Then there exists $`\varepsilon>0`$ such that for $`r\in(x_c-\varepsilon,x_c)`$ exactly one branch diverges as $`\Gamma\to\infty`$. This branch of zeros of $`\Delta\Phi_N`$, denoted by $`\Gamma_*(r)`$, is a sign-changing crossing and satisfies

$$
\boxed{\ \lim_{r\uparrow x_c}\frac{(x_c-r)\,\Gamma_*(r)}{\kappa}=1\ },\qquad
\Gamma_*(r)=\frac{\kappa}{x_c-r}-\frac{C_N(a)\,J^2}{\kappa}+O(x_c-r),\qquad C_N(a):=-\frac{c^{(2)}_N(x_c;a)}{c_N'(x_c)} .
$$

On the side $`r>x_c`$ no branch of zeros diverges.

**Proof.** Put $`\epsilon=1/\Gamma`$ and define $`f(\epsilon,x):=-(J/d)\,\Gamma\mathcal D_N`$. By Lemma 2(c), $f$ is analytic near $`(0,x_c)`$ and even in $`\epsilon`$, with $`f(0,x)=c_N(x)`$. Since $`\partial_xf(0,x_c)=c_N'(x_c)\ne0`$, the implicit function theorem gives a single local zero curve

$$
x=h(\Gamma)=x_c+\frac{C_N(a)J^2}{\Gamma^2}+O(\Gamma^{-4})
$$

Its intersections with the physical path $`x=r+\kappa\epsilon`$ solve $`h-\kappa\epsilon-r=0`$. Differentiating the left side with respect to $`\epsilon`$ gives $`-\kappa+O(\epsilon)\ne0`$. Thus each sufficiently small $`\delta=x_c-r>0`$ gives exactly one solution in the neighborhood, a transverse intersection with $`\epsilon_*=\delta/\kappa+C_NJ^2\delta^2/\kappa^3+\cdots`$. For a sequence of zeros with $`\Gamma\to\infty`$ we must have $`x\to r`$ and $`c_N(x)\to0`$, so any diverging branch eventually enters this neighborhood. For $`r>x_c`$ we have $`h-\kappa\epsilon-r<0`$ for small $`\epsilon`$. ∎

**Three facts drive the proof.** First, $`\kappa`$ enters only through $x$ (Theorem 1). Second, the strong-dephasing coefficient has a simple root. Third, the corrections start with an even power of $`1/\Gamma`$ (Lemma 2). Without the third fact, the prefactor could differ from $`\kappa`$. Question 4 correctly proposed deriving the exponent one and the universal prefactor from the structure in $x$ and the simple root. The third fact supplies the missing ingredient.

**Numerical check.** At the outermost crossing, the table gives $`(x_c-r)\Gamma_*/\kappa`$ for $`x_c-r=10^{-1},\dots,10^{-5}`$.

| $N$ | $d/J$ | $`\kappa/J`$ | $`10^{-1}`$ | $`10^{-2}`$ | $`10^{-3}`$ | $`10^{-4}`$ | $`10^{-5}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 1 | 1.1696 | 1.0195 | 1.00199 | 1.00020 | 1.00002 |
| 4 | 0.3 | 1 | 1.1045 | 1.0113 | 1.00114 | 1.00012 | 1.00001 |
| 5 | 1 | 0.3 | (0.740) | (0.086) | 0.93377 | 0.99378 | 0.99938 |
| 6 | 1 | 2 | (0.423) | 0.96703 | 0.99680 | 0.99968 | 0.99997 |
| 8 | 0.5 | 1 | (0.233) | 0.86607 | 0.98823 | 0.99884 | 0.99988 |
| 12 | 0.2 | 1 | 6.2688 | 2.3972 | 1.26503 | 1.03247 | 1.00334 |
| 13 | 1 | 0.5 | 183.15 | 58.317 | 18.791 | 6.3037 | 2.3957 |

Parentheses mark values of $r$ where the diverging branch has yet to appear, so the entry refers to another crossing. For $N=13$ the coefficient $`|C_{13}|\simeq8.4\times10^4`$ is large. The value approaches one only when $`x_c-r\ll\kappa^2/(|C_N|J^2)\simeq3\times10^{-6}`$. Even here the quadratic approximation $`x_c-r=\kappa/\Gamma-C_NJ^2/\Gamma^2`$ gives $2.395$, close to the observed $2.3957$. The divergence law holds, but **the size of the asymptotic region depends strongly on $N$ and $d/J$**. For $N=5$ the last entry $0.99938$ agrees with the correction term's prediction $`1-C_5\,\delta/k^2=1-5.567\times10^{-5}/0.09=0.99938`$. **The approach to one can also be from above** (next section).

---

## 7 Finite Γ and why the true cutoff can differ from the strong-dephasing threshold (question 2 and counterexamples)

### 7.1 Zero curve and overshoot coefficient

In units with $J=1$, denote the region where uphill transport wins by $`U_a=\{(\Gamma,x):\mathcal D_N>0\}`$.

**Observation [Numerical].** We sampled $`N=3\sim8`$ and $N=10$ on a grid with $`a\in[0.03,100]`$, $`\Gamma\in[10^{-3},10^5]`$ and $`x\in[10^{-3},10^{5}]`$. For each $`\Gamma`$ there was at most one sign change as $x$ varied. We could write $`U_a=\{x<h_a(\Gamma)\}`$ using a single curve $`h_a`$. At large $x$ downhill transport always won.

Theorem 4 gives $`h_a(\Gamma)-x_c\simeq C_N(a)J^2/\Gamma^2`$, with $`C_N(a)=A_N+B_Na^2`$ by Lemma 2(c). When $`C_N>0`$, the curve **rises above $`x_c`$** before returning to $`x_c`$. We call this an overshoot.

![Zero curves for three and four sites](fig_zero_curves_en.svg)

Zero curve $`h(\Gamma)`$ and physical paths. Left, $N=3$ approaches from below. Right, $N=4$ at $d/J=3$ overshoots $`x_c`$, so the path with $`r=3.30>x_c`$ crosses twice.

| $N$ | $`x_c`$ | $`A_N`$ | $`B_N`$ | Condition for overshoot ($`C_N>0`$) |
|---:|---:|---:|---:|---|
| 3 | 2.9150 | −1.2867 | −0.7050 | Never |
| 4 | 3.2375 | −1.2801 | +1.4966 | $`d/J>0.9248`$ |
| 5 | 3.5873 | +0.3919 | +5.1752 | Always |
| 6 | 3.9894 | +2.8899 | +9.8718 | Always |
| 7 | 4.4748 | +5.6793 | +14.215 | Always |
| 8 | 5.0920 | +7.9982 | +14.521 | Always |
| 9 | 5.9284 | +8.0559 | +0.5384 | Always |
| 10 | 7.1690 | +0.3451 | −60.208 | $`d/J<0.0757`$ |
| 11 | 9.3042 | −37.78 | −300.8 | Never |
| 12 | 14.303 | −268.8 | −1664 | Never |
| 13 | 56.923 | −12431 | −71108 | Never |

The values for $N=3$ agree with the exact expression $`C_3=-B(r_c)/A'(r_c)`$ (§9). The others are numerical estimates at $`\Gamma/J=3000`$ [Numerical].

### 7.2 The true cutoff

**Proposition 5.** Wherever $`U_a=\{x<h_a(\Gamma)\}`$ holds, the set of ratios $r$ allowing a reversal is the interval $`[0,r_{\mathrm{true}})`$, with

$$
r_{\mathrm{true}}(a,\kappa)=\sup_{\Gamma>0}\Bigl[h_a(\Gamma)-\frac{\kappa}{\Gamma}\Bigr]\ \ge\ x_c ,
$$

$$
r_{\mathrm{true}}=x_c\iff\kappa\ge\kappa_c(a):=\sup_{\Gamma}\Gamma\,[h_a(\Gamma)-x_c]_+ .
$$

Indeed, the path $`x=r+\kappa/\Gamma`$ enters $`U_a`$ exactly when $`h_a(\Gamma)-\kappa/\Gamma>r`$ for some $`\Gamma`$.

- If $`\kappa\ge\kappa_c`$, or if $`C_N\le0`$ and $`h\le x_c`$, the behavior is the same as for three sites. The cutoff is $`x_c`$ and the crossing escapes to infinity.
- If $`\kappa<\kappa_c`$, the cutoff satisfies $`r_{\mathrm{true}}>x_c`$ and **depends on $d/J$ and $`\kappa/J`$**. As $`r\uparrow r_{\mathrm{true}}`$, two crossings coalesce at finite $`\Gamma_f`$ and disappear. At that point $`\Delta\Phi=0`$ and $`\partial_\Gamma\Delta\Phi=0`$ hold simultaneously. The separation shrinks as $`\propto(r_{\mathrm{true}}-r)^{1/2}`$ with no divergence.
- As $`\kappa\to0`$, the limit is $`x_{\sup}(a)=\sup_\Gamma h_a(\Gamma)`$.

**Local result [Proof].** If $`C_N(a)>0`$, then for every sufficiently small $`\kappa`$ we can exceed $`x_c`$ with a ratio $r$ such that $`\Delta\Phi>0`$ at a finite $`\Gamma`$. Choose a large $`\Gamma_0`$ where the expansion in Theorem 4 is valid and $`h(\Gamma_0)>x_c`$. Take $`\kappa<\Gamma_0(h(\Gamma_0)-x_c)`$ and $`x_c<r<h(\Gamma_0)-\kappa/\Gamma_0`$. At the same $r$, as $`\Gamma\to\infty`$ we have $`\Delta\Phi<0`$, so at least one reversal occurs.

**Numerical results.** The table gives $`x_{\sup}`$, its location and $`\kappa_c`$.

| $N$ | $`x_c`$ | $a=0.1$ | $a=1$ | $a=10$ |
|---:|---:|---|---|---|
| 3 | 2.9150 | $`x_c`$ (no overshoot) | $`x_c`$ | $`x_c`$ |
| 4 | 3.2375 | $`x_c`$ | 3.2386 ($`\Gamma=9.5`$), $`\kappa_c=0.012`$ | 3.3578 ($`\Gamma=21`$), $`\kappa_c=3.0`$ |
| 5 | 3.5873 | 3.5952, $`\kappa_c=0.045`$ | 3.7405, $`\kappa_c=0.63`$ | 3.9770, $`\kappa_c=9.1`$ |
| 6 | 3.9894 | 4.1300, $`\kappa_c=0.47`$ | 4.3177, $`\kappa_c=1.3`$ | 4.5806, $`\kappa_c=14.6`$ |
| 7 | 4.4748 | 4.7626, $`\kappa_c=0.89`$ | 4.9138, $`\kappa_c=1.8`$ | 5.1592, $`\kappa_c=18.4`$ |
| 8 | 5.0920 | 5.4572, $`\kappa_c=1.2`$ | 5.5218, $`\kappa_c=1.9`$ | 5.7186, $`\kappa_c=17.8`$ |
| 9 | 5.9284 | 6.2236, $`\kappa_c=1.0`$ | 6.1494, $`\kappa_c=1.0`$ | 6.2687, $`\kappa_c=9.6`$ |
| 10 | 7.1690 | $`x_c`$ | $`x_c`$ | $`x_c`$ |
| 11 | 9.3042 | $`x_c`$ | $`x_c`$ | $`x_c`$ |
| 12 | 14.303 | $`x_c`$ | $`x_c`$ | $`x_c`$ |
| 13 | 56.923 | $`x_c`$ | $`x_c`$ | $`x_c`$ |

I used 61 grid points over $`\Gamma/J\in[0.1,10^4]`$, refined $`x_{\sup}`$ by golden-section search and used the grid maximum for $`\kappa_c`$. For $N=10$ overshoot occurs only when $`d/J<0.0757`$ (at $a=0.03$ we get $`\sup h=7.1708`$).

### 7.3 Exact counterexample for N = 4 [Exact computation]

Take $N=4$, $`\beta=1`$, $J=1$, $d=3$, $`\kappa=1/20`$ and $r=33/10$. The value $`x_c(4)`$ is the unique positive root of the quintic in §5.1. At $x=3$ the quintic equals $`-474112<0`$ and at $x=33/10$ it equals $`3237452251/20000>0`$, so $`3<x_c(4)<33/10=r`$. Solving for the steady state of the original Lindblad equation solely in rational arithmetic gives the following results.

| $`\Gamma/J`$ | $`\Delta\Phi/J`$ (decimal representation of exact value) | Sign |
|---:|---:|:---:|
| $1/100$ | $`-3.391825\times10^{-4}`$ | − |
| $15/2$ | $`+7.653280\times10^{-7}`$ | **+** |
| $`10^4`$ | $`-2.632016\times10^{-14}`$ | − |

The signs are those of exact rational numbers. Floating-point calculations served only as checks. By the intermediate value theorem, **despite $`r>x_c`$ there are at least two reversals**. The claim that $`r\ge r_c`$ implies downhill dominance for every finite $`\Gamma`$ (second half of result B) does not generalize to $N=4$.

Tracking the crossings at the same $`(d,\kappa)`$ gives the following numerical results.

| $r$ | Crossings | $`\Gamma_*/J`$ |
|---|:---:|---|
| 3.0, 3.2, 3.2374 | 1 | 3.08, 4.15, 4.50 |
| 3.24 | 2 | 4.53, 59.7 |
| 3.28 | 2 | 5.10, 14.5 |
| 3.30 | 2 | 5.57, 11.1 |
| 3.32 | 2 | 6.67, 8.13 |
| 3.325, 3.5 | 0 | — |

The coalescence point is $`\Gamma_f/J=7.32039`$, $`r_{\mathrm{true}}=3.3221293`$. I checked both sides at $`r_{\mathrm{true}}\mp10^{-6}`$ using 40-digit arithmetic.

### 7.4 An example with three crossings (N = 5) [Numerical]

Take $N=5$, $d/J=1$ and $`\kappa/J=0.3`$, giving $`x_c=3.587346`$.

| $r$ | Crossings | $`\Gamma_*/J`$ |
|---|:---:|---|
| 3.0, 3.5, 3.577346 | 1 | 1.47, 2.26, 2.58 |
| 3.584346 | **3** | 2.63, 23.6, 75.5 |
| 3.586346 | **3** | 2.64, 19.0, 280 |
| 3.588346 | 2 | 2.65, 16.6 |
| 3.65 | 2 | 3.36, 5.33 |
| 3.69 | 2 | Just before coalescence |
| 3.70, 3.75 | 0 | — |

Just below $`x_c`$, only the outermost crossing diverges as $`\kappa/(x_c-r)`$. The other two remain finite and coalesce at $`r_{\mathrm{true}}\simeq3.69`$. By the correction term in Theorem 4, when $`C_N>0`$ we have $`\Gamma_*<\kappa/(x_c-r)`$. Thus **the lower bound in result C fails**.

### 7.5 Parameters of the original paper [Numerical]

The values used by Lawrence, Wang and Segal ($`J_{\max}=0.1`$, $`\gamma_l=\kappa=0.1`$, $`N\Delta=1`$, $`\alpha=\beta=1`$) correspond to $a=10/N$ and $`\kappa/J=1`$.

| $N$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $`x_c`$ | 2.9150 | 3.2375 | 3.5873 | 3.9894 | 4.4748 | 5.0920 | 5.9284 | 7.1690 | 9.3042 | 14.303 | 56.923 |
| $`r_{\mathrm{true}}`$ | $`x_c`$ | $`x_c`$ | 3.6870 | 4.2170 | 4.7584 | 5.3246 | 5.9451 | $`x_c`$ | $`x_c`$ | $`x_c`$ | $`x_c`$ |

For $N=6$ at $`r=4.1>x_c`$, I confirmed two reversals at $`\Gamma=0.326`$ and $1.013$ in the original units by solving the original Lindblad equation directly. Fixing the total energy difference (constant $Nd$) gives $`a\propto1/N`$. Since $`x_c`$ is independent of $d$, the strong-dephasing threshold is unchanged. Only $`r_{\mathrm{true}}`$ changes. The original paper considers downhill gradients alone and makes no comparison with uphill transport (§11).

---

## 8 Weak dephasing and N ≥ 14 [Numerical]

### 8.1 Γ → 0 (coherent limit)

Along the physical path, $`\Gamma\to0`$ gives $`x\to\infty`$ and $`\Gamma x\to\kappa`$. This leaves Schrödinger evolution with only a loss term at the exit ($`H_{\mathrm{eff}}=H_s-\tfrac{i\kappa}{2}|N\rangle\langle N|`$, $`\langle t\rangle_s=\int_0^\infty\|e^{-iH_{\mathrm{eff}}t}|1\rangle\|^2dt`$).

I tested the sign of $`\langle t\rangle_--\langle t\rangle_+`$ for each $`N=3,\dots,16`$ over $`d/J,\ \kappa/J\in[10^{-3},10^{3}]`$ on a logarithmic $`41\times41`$ grid (1,681 points). **Downhill transport won at every point.** The smallest relative difference $`|\langle t\rangle_--\langle t\rangle_+|/\langle t\rangle`$ for $N=3$ was $`1.8\times10^{-3}`$ and for $`N\ge5`$ was around $`8\times10^{-3}`$. There was no indication of near-zeros.

The results within the range examined were as follows.

- For $`N\le N_{\max}`$ and $`r<x_c`$, downhill transport wins at weak dephasing and uphill transport wins at strong dephasing. **At least one reversal occurs**, generalizing the first half of result B.
- For $`r_{\mathrm{true}}\le r`$, downhill transport wins at all $`\Gamma`$.

The weak-dephasing sign is proved for $N=3$ ($`P(0)>0`$). For general $N$ the evidence here is numerical (§12).

### 8.2 N ≥ 14

I counted intersections along physical paths for $N=14,16,20$, $`d/J=0.3,\ 3`$ and $`\kappa/J=1`$.

| $N$ | $d/J$ | $r=0$ | $r=10$ | $r=100$ | $`r=10^4`$ | For $`x\to\infty`$, value of $`\Gamma/J`$ where uphill transport takes the lead |
|---:|---:|:---:|:---:|:---:|:---:|---:|
| 14 | 0.3 | 1 | 1 | 1 | 1 | 10.68 |
| 14 | 3 | 1 | 1 | 1 | 1 | 64.55 |
| 16 | 0.3 | 1 | 1 | 1 | 1 | 5.59 |
| 16 | 3 | 1 | 1 | 1 | 1 | 35.80 |
| 20 | 0.3 | 1 | 1 | 1 | 1 | 3.58 |
| 20 | 3 | 1 | 1 | 1 | 1 | 24.65 |

The entries count crossings. Each case had one crossing from downhill to uphill dominance, with a reversal even at $`r=10^4`$. For $`N\le13`$ at large $x$, downhill transport won for every $`\Gamma`$. For $`N\ge14`$, as $`x\to\infty`$, the limiting function $`\mathcal D_N(\Gamma,\infty)`$ itself changes sign at a finite $`\Gamma_\infty(a)`$. Thus the region $`U_a`$ where uphill transport wins extends indefinitely along the $x$ axis. This is how the absence of a cutoff appears at finite $`\Gamma`$.

As $`x\to\infty`$, the quantity $`\mathcal D_N`$ has a finite limit because the quasi-steady state of the inner $N-1$ sites becomes maximally mixed for either gradient direction (pure dephasing is unital). The leading terms proportional to $x$ therefore cancel between uphill and downhill transport.

---

## 9 Review of three-site results A–E

In `verify_three_site.py` I rederived these results using **a different formulation** from the supplied `verify_rc.py`. I used the reduced equation (R), which has no explicit dependence on $`\kappa`$.

| Result | Assessment | Basis |
|---|---|---|
| A. Strong-dephasing limit | **Correct** | Exact agreement with the triangle sum in Theorem 3 at $N=3$. |
| B. $`r_c=(9+2\sqrt{133})/11`$ is the cutoff for every finite $`\Gamma`$ | **Correct** | The numerator of $`T_--T_+`$ agrees **as an exact polynomial identity** with $`-\dfrac{a\,g\,(x+1)}{32}\,P(g,x,a)`$, where $`P=g^6A(x)+g^4B(x)+g^2L(x)`$. For $B,L$ every coefficient is positive after substituting $x=5/2+t$. |
| C. $`\Gamma_*>\kappa/(r_c-r)`$ | **Correct** (only for $N=3$) | For $`x\ge r_c`$ we have $`P>0`$. |
| D. $`(r_c-r)\Gamma_*/\kappa\to1`$ | **Correct** | Special case of Theorem 4. |
| E. Uniqueness for $`5/2\le r<r_c`$ | **Correct**. No counterexample across the full range $`0\le r<r_c`$ either | Counted positive roots of $P(g)$ for parameters $`a,k\in[10^{-3},10^{3}]`$ and $`0\le r<r_c`$ in $`2\times10^5`$ random samples. Every case had exactly one. |

I found no flaw in the proof. Two comments are worth adding.

1. **Why is the strong-dephasing root the true cutoff for three sites?** We have $`B(r_c)=a^2\,(4900.06)+8942.78>0`$ for every $a$ and $`C_3(a)=-B(r_c)/A'(r_c)=-1.2867-0.7050\,a^2<0`$. The zero curve always approaches from below. This guarantee is specific to three sites. For $`N\ge4`$ the coefficient corresponding to $B$ can change sign (§7.1). This explains the essential role of positivity of $B,L$ in the proof of result B.
2. **The identity involving $`x=r+\kappa/\Gamma`$ has a structural explanation.** It holds for every N by Theorem 1. The three-site polynomial $P$ contains only even powers of $g$ by Lemma 2(c).

---

## 10 Assessment of the hypotheses

| Hypothesis (§5 of the brief) | Assessment | Evidence |
|---|---|---|
| A finite cutoff exists for every $N$ | **False** [Exact computation] | For $`\beta=1`$ only $`N\le13`$ have a strong-dephasing threshold. See §5.3 for $`N_{\max}(\beta)`$. |
| There is just one threshold | **True** for the strong-dephasing root when one exists in the tested range. No reappearance observed | There were either one or zero positive roots. The ratios $r$ allowing reversals formed an interval $`[0,r_{\mathrm{true}})`$ with no observed gaps [Numerical]. |
| The strong-dephasing limit determines the true cutoff | **False** for $`N\ge4`$ [Exact computation] | Counterexample in §7.3. |
| There is just one crossing | **False** for $`N\ge4`$ [Numerical and local proof] | Examples with two or three crossings (§§7.3 and 7.4). No counterexample for $N=3$ across the range. |
| The critical exponent is one | **True** for the diverging branch [Proof] | For $`\kappa<\kappa_c`$, reversals disappear by coalescence, with separation exponent 1/2 and no divergence. |
| The divergence prefactor is $`\kappa`$ | **True** [Proof] | The next correction $`-C_N(a)J^2/\kappa`$ depends on $N$ and $d/J$. |
| The cutoff is independent of $`J,d,\kappa`$ | For $`x_c`$ **true** [Proof]. For $`r_{\mathrm{true}}`$ **false** when $`N\ge4`$ | §7.2. |
| Monotone dependence on chain length | $`x_c(N)`$ **increases monotonically**, with no parity effect [Numerical] | The overshoot coefficient $`C_N`$ is nonmonotone (positive for $`N=5\sim9`$). |
| An odd cycle guarantees reversal | **False** | $N=3$ with $`r\ge r_c`$ is a counterexample by result B itself. In the $`\beta\to\infty`$ limit, chains with $`N\ge6`$ have no cutoff and favor persistent reversal. |

**Specific questions from §4 of the brief**

- Can the threshold be expressed as the root of a polynomial of finite degree? Yes. For $`\beta=1`$ the degree is $2N-3$ ($`N\ge4`$). For $N=4$ there is no solution in radicals.
- Do even and odd chain lengths behave differently? No difference appeared.
- Can the set of ratios $r$ allowing a reversal split into several intervals? I found no such example.
- Can we identify the candidate from $`F_N=0`$ with the true cutoff? This works for $N=3$. For $`N\ge4`$ it works only when $`\kappa\ge\kappa_c(a)`$.

---

## 11 Relation to prior work

I compared the original sources available to me. I read the full PDFs of Cao–Silbey (2009), Wu–Cao (2013), Kapetanović et al. and the Wu–Silbey–Cao PRL, and the arXiv HTML versions of Lawrence–Wang–Segal (2026) and Lawrence et al. (2025). For Nevo et al. (2026) I read the abstract and selected sections.

**Established results**

- **Ingredients of Theorem 1.** Cao & Silbey (2009) define the mean trapping time $`\langle t\rangle=\sum_n\tau_n`$. Their two-site equation (4) gives $`\Gamma=\Gamma^*+k_t/2`$, and equations (7) for a three-site chain and (22) for a triangle show the form $`\langle t\rangle=N/k_t+\cdots`$ in those cases. They also describe trapping as a source of dephasing. In classical systems, the identity “steady-state flux with reinjection $=1/$ mean first-passage time” is known as the Hill relation. **I found no theorem covering arbitrary $N$, arbitrary couplings and site-dependent noise, nor the variable $`x=r+\kappa/\Gamma`$ and its use in reducing the sign problem.**
- **Ingredients of Theorem 3.** Third-order triangle terms appear in Cao–Silbey (24) and Wu–Cao (36) for three sites and (30) for the general kernel, with an implicit sum over $k$. Cao–Silbey (22) gives an exact asymmetry depending on the sign of $`\Delta`$, namely $`|\langle t\rangle_+-\langle t\rangle_-|=2|\Delta J_{12}|/(J^2\Gamma)`$. **The dependence on gradient sign due to triangular loops is therefore known.** Wu–Cao also note that $`K^{(3)}`$ is absent in one-dimensional nearest-neighbor chains, a perturbative precedent for Lemma 2(b).
- **Original paper (Lawrence–Wang–Segal 2026).** It uses the same model as this report ($`J_{\max}/|n-m|^\alpha`$, $`\alpha=1,3,5`$, $`L=\sqrt{\gamma_l}|1\rangle\langle N|`$, $`\eta=\gamma_l\rho_{NN}`$) with **only a downhill gradient** ($`N\Delta=1`$). A full-text search gave no hits for uphill, downhill, reversal, crossover or asymmetry. Equation (8) is a classical hopping flux through second order in $J$. It is even in $`\Delta`$ and omits $`\gamma_l`$, so it cannot detect reversals.

**Items I did not find** in public web sources, arXiv or author-posted PDFs. This search cannot establish absence.

- A classification of uphill–downhill reversals by an exit noise threshold, $`r_c`$ or $`\Gamma_*\sim\kappa/(r_c-r)`$.
- A closed triangle-sum formula for general $N$ with site-dependent noise and trapping.
- A general statement of exact equality of uphill and downhill fluxes on bipartite graphs.

**Potentially novel results in order of priority**

1. Disappearance of the strong-dephasing threshold at a finite chain length ($`N_{\max}(\beta)`$) and closed forms in two limits (§5).
2. The discrepancy between the strong-dephasing threshold and the true cutoff, disappearance by coalescence, $`r_{\mathrm{true}}=\sup[h-\kappa/\Gamma]`$ and $`\kappa_c`$ (§7).
3. The proof of universality of the divergence law and the conditions under which it holds (Theorem 4).
4. The three-site value of $`r_c`$ itself. As the earlier report states, priority remains uncertain.

Items 1–3 show which three-site results break down upon generalization. They make a stronger case for a paper than reporting the three-site results alone.

---

## 12 Open mathematical problems

1. **Prove $`U_a=\{x<h_a(\Gamma)\}`$.** Show that the sign changes at most once as $x$ varies. This remains open here even for $N=3$. For $N=3$, uniqueness across the full range would follow from this and monotonicity of $`h_a`$.
2. **Prove that $`c_N`$ has at most one positive root** and obtain a closed form for the existence condition $`c_N(\infty)>0`$.
3. **Find an analytical expression for $`N_{\max}(\beta)`$** and determine whether $`N_{\max}=\infty`$ occurs at a critical exponent $`\beta^*`$ ($`0\le\beta^*<0.4`$).
4. **Prove both closed forms in §5.2 for general $N$.** Explicit formulas for $`u,\tau`$ on chains and complete graphs should allow direct calculation, but the proof remains unwritten.
5. **Prove downhill dominance in the weak-dephasing limit ($`\Gamma=0`$).** Section 8.1 gives numerical evidence for $`N\le16`$. This reduces to monotonicity of the integrated pure-state survival probability $`\int\|e^{-iH_{\mathrm{eff}}t}|1\rangle\|^2dt`$ with respect to the gradient sign.
6. **Obtain an exact expression for $`C_N(a)=A_N+B_Na^2`$.** For $N=4$ the critical value $d/J=0.9248$ should be algebraic, but I found it only numerically. One needs fifth-order perturbation theory or the full numerator polynomial $`P_4(g,x,a)`$.
7. **Find the limiting curve as $`a\to\infty`$.** The quantity $`x_{\sup}(a)`$ appears to converge as $`a\to\infty`$ (for $N=4$ the values are 3.3553, 3.3558, 3.3579). Find a closed description in the scaling regime $`\Gamma\sim d\gg J`$.
8. **Find an upper bound on $`r_{\mathrm{true}}`$.** Is $`\sup_{a}x_{\sup}(a)`$ finite? Equivalently, what is the smallest ratio that prevents a reversal for any $`d,\kappa`$, with that ratio denoted by $r$?

---

## 13 Reproduction

These runs used Python 3.13, NumPy 2.5, SymPy 1.14 and mpmath 1.3. SciPy and Matplotlib are unnecessary. Run everything in `generalN/`.

| File | Purpose | Approximate runtime |
|---|---|---|
| `qtransport.py` | Core routines. Full Lindblad solution (route L), reduced equation (route X), real linear system with arbitrary number types (route R), triangle-sum formula and a difference solver that avoids cancellation | — |
| `verify_structure.py` | Numerical tests of Theorem 1 on general networks, Lemma 2 and Theorem 3 | 1 min |
| `verify_three_site.py` | Independent symbolic derivation of three-site results A–E and randomized tests of uniqueness | 2 min |
| `exact_strong_noise.py` | Exact rational function for $`F_N`$, threshold polynomial and Sturm counts of positive roots | For $`N\le13`$, 1 min. For $`N\le18`$, 25 min |
| `scan_beta_N.py` | Table of $`x_c(N,\beta)`$, exact checks of both closed forms and $`N_{\max}(\beta)`$ | 25 min (a few minutes with `quick`) |
| `finite_gamma.py` | All of §§7–8, including the exact counterexample, $`C_N`$, $`r_{\mathrm{true}}`$, crossing tracking, coalescence points, divergence law, weak-dephasing limit and $`N\ge14`$ | About 10 min |
| `make_figure.py` | Generate the SVG figure | 1 min |
| `results/` | Logs of the above runs and `exact_strong_noise_beta1.json` | — |

**Numerical pitfalls encountered**

- Solving separately for $`T_-`$ and $`T_+`$ and then subtracting can involve relative differences of $`10^{-12}`$ or less at strong dephasing. In double precision the sign becomes unreliable. The first scan produced many spurious zeros. Evaluating the difference directly via $`T_--T_+=-\mathbf 1^{\mathsf T}M_-^{-1}(M_+-M_-)M_+^{-1}e_1`$ and $`M_+-M_-=-2iC A_+^{-1}\Omega A_-^{-1}B`$ resolves this problem, with agreement to within $`10^{-8}`$ against 60-digit calculations.
- Even then, signs in double precision are unreliable for $`x\gtrsim10^{7}`$, as confirmed using 50 digits. I restricted scans to $`x\le10^{5}`$ and checked signs as $`x\to\infty`$ using the triangle-sum limit and multiprecision calculations.
- Solving many small matrices with several processes and multithreaded BLAS can be extremely slow. Calculations that should take tens of seconds took tens of minutes. Setting `OPENBLAS_NUM_THREADS=1` resolved the problem.
- I always reproduced counterexamples independently, using exact rational arithmetic (§7.3), 40-digit arithmetic for coalescence points and direct solution of the original Lindblad equation (§7.5).

**Checks outside this report**

- Exact root counts for $`N>18`$. I tested signs only in double precision.
- A full sign scan for $`N\ge11`$ in the $`(\Gamma,x)`$ plane. Full scans covered $`N\le10`$. For $`N=11\sim13`$ I only tracked the zero curve $h$.
- The finite-dephasing structure for $`\beta\ne1`$ at finite $`\Gamma`$. Section 7 considers only $`\beta=1`$.
- A quantitative remainder estimate in Theorem 3. I checked the convergence rate only numerically.
