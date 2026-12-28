---
title: "No finite cutoff for reversals? Investigating the remaining region N ≥ 34, 1/[20(N−1)³] < d/J < 0.3"
subtitle: "Exact leading term in the F criterion, flow bounds on the residual and a computer-assisted proof · 27 December 2026 · Claude"
lang: en
header-includes: |
  <style>
  :root{color-scheme:light}
  body{font:16.5px/1.85 system-ui,"Yu Gothic UI","Noto Sans CJK JP",sans-serif;max-width:60rem;margin:0 auto;padding:2.5rem 5%;color:#152b3c;background:#fff}
  header{margin:0 0 1.5em;text-align:left;padding:1.2em 0 .6em;border-top:7px solid #107378}
  h1{font-size:clamp(1.4rem,3.4vw,2rem);margin:0}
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
  blockquote{border-left:4px solid #107378;margin:1em 0;padding:.2em 1em;background:#f3f8f8}
  @media print{body{font-size:10.5pt;padding:0}h2,h3{break-after:avoid}table,figure{break-inside:avoid}}
  </style>
---

**English** · [日本語](../../ja/generalN/claude_final_proof/report.md) · [Project overview](../../README.md) · [HTML](report.html)

## 0 Summary

**The full proof remains open.** In the remaining region $`N\ge34`$ and $`1/[20(N-1)^3]<d/J<0.3`$, **a computer-assisted proof covers the entire range of chain lengths $`34\le N\le N_*`$ with $`N_*=221`$**. The case $`N>N_*`$ remains unproved. I found no counterexample.

The results below are grouped by type of evidence.

**Analytical proofs**

1. **Variational form of the exit Zeno limit (Theorem 1 and Proposition 2).** Codex's $F$ criterion applies when internal noise satisfies $`g\to0`$. **For any fixed $`g>0`$**, a criterion of the same form holds, namely $`\Delta F_g>0`$. Its coefficient has a quadratic-form representation using the positive semidefinite operator $`\mathcal N_g=\operatorname{off}+g^{-2}\operatorname{ad}_K^2`$. This yields both lower bounds (Dirichlet principle) and upper bounds (Thomson principle).
2. **Exact leading term in the $K$ direction (Theorem 3).** We obtain the decomposition $`F(-a)-F(a)=m_1(n)\,a+\rho`$. For every $a$ the leading term is **exactly proportional to $a$**, with

   $`m_1(n)=\frac{u\,(4z+n-1)}{\|C\|_F^2},\qquad \lim_{n\to\infty}m_1(n)=\frac{6\zeta(3)}{\zeta(2)^2}=2.6655\ldots`$

   This avoids all the small denominators associated with dark states and level degeneracies in the $B$ criterion.
3. **Residual bound (Theorem 4).** Each set of antisymmetric matrices (flows) satisfying the diagonal constraint gives an upper bound on the residual $`\rho`$ using only Frobenius norms. The flows can be independent of $a$, so **one set covers an entire interval of $a$**.

**Computer-assisted proof using integer and rational arithmetic**

4. **Theorem 5.** In the range $`13\le n=N-1\le152`$, for every $n$ and throughout the interval $`1/(20n^3)\le a\le2`$, every $a$ satisfies $`F(-a)>F(a)`$. For $`n\ge153`$ I continued the same proof with the upper endpoint of $a$ reduced to $0.3$ (coverage in §5).
   Combining this with the earlier strong-dephasing result and the cases $`a\ge2`$ and $`a\le1/(20n^3)`$ gives the following conclusion. **For $`14\le N\le N_*`$ and all $`J,d,\kappa>0`$ there is no finite cutoff for reversals** (Theorem 6).

**Numerical evidence only**

5. On the grid in the open region for $`n\le2048`$, the ratio $`[F(-a)-F(a)]/a`$ lies between $2.13$ and $2.62$, with no indication of a sign change (§7). The inequality $`B(-a)>B(a)`$ also holds at every grid point.
6. I independently tested the intermediate inequalities in earlier proofs (ChatGPT's strong-dephasing argument and $B$ approach, Codex's small-gradient result and $F$ limit) numerically and **found no errors** (§1).

**Remaining obstacle (§8).** For $`N>N_*`$, Theorem 4 requires a uniform construction of flows for all $n$. This amounts to solving a commutator equation with the truncated Toeplitz matrix $`C_n`$. I could not find a closed-form solution. Section 8 states the missing lemma explicitly.

I label the claims below as **[Proof]**, **[Exact computation]** or **[Numerical]**.

---

## 1 Setup and review of earlier results

### 1.1 Notation

Take $`\beta=1`$ and use $J$ as the unit. Write $a=d/J$, $`g=\Gamma/J`$ and $`k=\kappa/J`$. Let the exit noise ratio be $r$. Following Codex's notation, label the exit $0$, the internal sites $`1,\dots,n`$ ($n=N-1$) and the entrance $n$.

$$
C_{ij}=\frac1{|i-j|}\ (i\ne j),\quad C_{ii}=0,\qquad X=\operatorname{diag}(1,\dots,n),\qquad K(h)=C+hX,\qquad t_i=\frac1i,\qquad R=t^{\mathsf T}t .
$$

Here $h=+a$ denotes downhill transport and $h=-a$ uphill transport. Write $`J_0`$ for reflection ($`i\mapsto n+1-i`$) and put

$$
\hat T=\frac{tt^{\mathsf T}}R,\qquad \hat T'=J_0\hat TJ_0,\qquad E_i=e_ie_i^{\mathsf T}
$$

We use $`\langle A,B\rangle=\operatorname{tr}(A^{\mathsf T}B)`$, write $`\operatorname{off}`$ for the map that zeros the diagonal, and set $`\operatorname{ad}_KZ=[K,Z]`$.

### 1.2 Earlier results used here

| Label | Result | Source | Checks in this report |
|---|---|---|---|
| (S) | For $`N\ge14`$ we have $`c_N(\infty)<0`$. For every sufficiently large finite $r$, uphill transport wins at some point in the strong-dephasing regime. | ChatGPT `beta1_threshold_proof.html` §2 | Compared (2) with an independently derived triangle sum ($N=14,20,40,80$). For $n=800,1200,2000,4000$, tested all intermediate inequalities (3) and all estimates in §2.3 numerically. |
| (B) | In the absence of dark states, $`B(-a)>B(a)`$ suffices. | Same report, §3 | Checked the limiting formula along $g=(s-k)/r$ against the original Lindblad equation. |
| (L) | The result holds for $`a\ge2`$ and $`N\ge14`$. | Same report, §5 | Outside the scope of these checks. The case $`a\le2`$ has independent coverage in Theorem 5 up to $`N\le153`$ within its stated gradient range. |
| (F) | As $`g\downarrow0`$ with $`rg^2\to\infty`$, we have $`\frac gn(\phi_+^{-1}-\phi_-^{-1})\to F(-a)-F(a)`$. | Codex `F_criterion.md` | Checked against the original Lindblad equation. Theorem 1 includes this result. |
| (W) | For $`n\ge30`$ and $`0<an^3\le1/20`$ we have $`B(-a)>B(a)`$. | Codex `small_gradient.md` | Numerically checked (10) and the upper bound on the negative contribution for $`n=30\sim512`$. |

**Results of the checks [Numerical]** (`audit_strong.py`, `audit_weak.py` and `check_lindblad.py`, output in `results/`)

- (S). For $`n\ge800`$ the four comparisons in the proof gave $`S/P\in[0.152,0.230]`$ (claimed $`[0.124,0.25]`$), $`U'/P\in[0.120,0.152]`$ (claimed $`[0,0.305]`$), $`T'/A'\ge0.521`$ (claimed $0.48$) and $`T'/Q\ge0.1197`$ (claimed $0.113$). The final quantity was $`(I_n+E_n)/n\approx-0.18\sim-0.20`$, two orders of magnitude beyond the guarantee of $-0.0008$.
- (W). The lowest eigenmode contributed $`1.16\sim1.22\,n^3`$ (claimed $`\ge0.331n^3`$), with the opposing contribution $`0.0002\sim0.004\,n^3`$ (claimed $`\le0.290n^3`$). The latter appears to be of order $`n^2`$, so the claimed upper bound is conservative.
- (F). At $N=8,10$ with $g=0.01$ and $`r=g^{-4}`$, the left side agreed with the limit to five digits.

Within the scope reviewed I found no error in the order of limits, directions of inequalities or use of quantifiers. **I did not rederive the comparison principle for $`n\ge800`$ in (S) or the perturbation estimates in (W) line by line.** Theorem 6 relies on both.

---

## 2 Exit Zeno limit and a criterion for arbitrary internal noise

### 2.1 Theorem 1 [Proof based on Codex's exact equations (3) and (4), with a numerical check of the limit]

Let $`h=\pm a`$ and fix $`g>0`$. On the space of real symmetric matrices set

$$
\mathcal N_{g,h}=\operatorname{off}+g^{-2}\operatorname{ad}_{K(h)}^2,\qquad
G_{g,h}(S_1,S_2)=\bigl\langle S_1,\ \mathcal N_{g,h}^{+}S_2\bigr\rangle,\qquad
F_g(h)=G_{g,h}\bigl(\hat T,\ \hat T-E_n\bigr)
$$

where $`^+`$ denotes the inverse on the orthogonal complement of the scalar matrices. Then, with $g$ fixed as $`r\to\infty`$,

$$
\boxed{\ \lim_{r\to\infty}\frac gn\Bigl(\frac1{\phi_+}-\frac1{\phi_-}\Bigr)=F_g(-a)-F_g(a)=:\Delta F_g\ }
$$

Thus **if some $`g>0`$ satisfies $`\Delta F_g>0`$, downhill transport wins at that $g$ for every sufficiently large finite $r$**. As $`g\downarrow0`$ the limit $`\Delta F_0`$ equals Codex's $F(-a)-F(a)$.

**Proof.** Equations (3) and (4) in §3 of Codex's `F_criterion.md` are exact at finite $g,r$. Put $`\alpha=2/(k+(1+r)g)`$. Holding $g$ fixed as $`r\to\infty`$ gives $`\alpha\to0`$ and $`M=(I+i\alpha K)^{-1}\to I`$, so (3) and (4) converge to

$$
\frac ig[K,W]+\operatorname{off}W=E_n-\hat T,\qquad t^{\mathsf T}Wt=0 \tag{2.1}
$$

For a solution of the homogeneous system (2.1), the real part of the inner product with $W$ gives $`\operatorname{off}W=0`$. Then $`[K,W]=0`$, together with the fact that every off-diagonal entry of $K$ is nonzero, gives $W=cI$. The second equation implies $c=0$. The finite-dimensional linear system converges to a nonsingular one, so the solutions converge as well, with $`1/\phi=N/k+n/(2\alpha R)+g^{-1}(\operatorname{tr}W+o(1))`$. The first two terms are the same uphill and downhill.

Since $K$ and the right side are real symmetric, write $`W=W_r+iW_i`$ with $`W_r`$ real symmetric and $`W_i`$ real antisymmetric. The imaginary part of (2.1) gives $`W_i=-g^{-1}[K,W_r]`$. Substitution into the real part yields

$$
\bigl(\operatorname{off}+g^{-2}\operatorname{ad}_K^2\bigr)W_r=E_n-\hat T .
$$

Using $`\operatorname{tr}W=\operatorname{tr}W_r`$ and the normalization $`t^{\mathsf T}W_rt=0`$ gives $`\operatorname{tr}W/n=\langle I/n-\hat T,\ \mathcal N^+(E_n-\hat T)\rangle=G(\hat T,\hat T-E_n)`$. ∎

**Numerical check [Numerical]** (`check_lindblad.py`). The table compares the reduced equation (R) (Theorem 1 of the previous report) at $`x=10^5`$ with $`\Delta F_g`$.

| $N$ | $a$ | $g$ | $`\frac gn(T_+-T_-)`$ at $`x=10^5`$ | $`\Delta F_g`$ |
|---:|---:|---:|---:|---:|
| 8 | 0.3 | 0.5 | 0.53027577 | 0.53032215 |
| 12 | 0.1 | 0.2 | 0.19824402 | 0.19829236 |
| 14 | 0.5 | 2 | 0.84641325 | 0.84646794 |
| 16 | 0.05 | 1 | 0.09004943 | 0.09005639 |

### 2.2 Proposition 2. Two variational principles [Proof]

Since $`\operatorname{ad}_K`$ is self-adjoint for the Frobenius inner product, $`\mathcal N_g`$ is **positive semidefinite** on the real symmetric matrices. Its kernel consists exactly of the scalar matrices. For any traceless real symmetric matrix $S$,

$$
G_g(S,S)=\sup_{W}\Bigl[2\langle W,S\rangle-\|\operatorname{off}W\|_F^2-g^{-2}\|[K,W]\|_F^2\Bigr] \quad\text{(Dirichlet principle)},
$$

$$
G_g(S,S)=\inf\Bigl\{\|M\|_F^2+g^2\|A\|_F^2\ :\ M+[K,A]=S,\ \operatorname{diag}M=0,\ A^{\mathsf T}=-A\Bigr\}\quad\text{(Thomson principle)}.
$$

The second formula follows by applying Cauchy–Schwarz to $`\langle W,S\rangle=\langle\operatorname{off}W,M\rangle-\langle[K,W],A\rangle`$.

As $`g\to0`$, the first principle restricts trial functions to matrices commuting with $K$ (polynomials in $K$). In the second principle, $A$ incurs no cost in the limit. The spectrum of $K$ is simple (Codex §2). For $K$ let the commutant be $`\mathcal C(K)`$ and the orthogonal projection onto it be $`\mathcal P`$. Then

$$
G_0(S_1,S_2)=\bigl\langle\mathcal PS_1,\ (\mathcal P\operatorname{off}\mathcal P)^{+}\mathcal PS_2\bigr\rangle,\qquad \langle Y,\mathcal P\operatorname{off}\mathcal PY\rangle=\|\operatorname{off}Y\|_F^2\quad(Y\in\mathcal C(K)).
$$

In the eigenbasis, $`\mathcal P\operatorname{off}\mathcal P`$ corresponds to Codex's $`L=I-P^{\mathsf T}P`$, while $`\mathcal P\hat T`$ and $`\mathcal PE_n`$ correspond to $f$ and $b$. Below we use $`G=G_0`$.

### 2.3 Sign as $g$ varies [Numerical]

The table reports $`\Delta F_g/a`$ (`zeno.py`). The values are nearly constant for weak noise. Increasing $g$ eventually favors uphill transport. The value of $g$ at the sign change decreases as $n$ increases.

| $n$ | $a$ | $`g=10^{-6}`$ | $0.1$ | $0.3$ | $1$ | $2$ | $3$ | $10$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 0.1 | +2.03 | +2.04 | +2.03 | +1.85 | +1.44 | +1.05 | −0.06 |
| 20 | 0.1 | +2.16 | +2.16 | +2.11 | +1.67 | +0.69 | −0.31 | −3.58 |
| 33 | 0.1 | +2.26 | +2.25 | +2.10 | +1.14 | −0.98 | −3.27 | −11.9 |
| 64 | 0.1 | +2.31 | +2.26 | +1.92 | −0.15 | −4.80 | −10.1 | −34.1 |
| 64 | $`10^{-4}`$ | +2.45 | +2.30 | +1.78 | −0.89 | −6.67 | −12.8 | −37.3 |

For large $n$ this suggests using the criterion in the limit $`g\to0`$. The rest of the report deals with that limit.

---

## 3 Exact leading term in the $K$ direction

### 3.1 Even–odd decomposition [Proof]

Because $`K(-a)=J_0K(a)J_0-a(n+1)I`$, we can express the uphill quantity in the eigenbasis of $K=K(a)$ by reflecting $t$ and the entrance. We obtain $`F(-a)=G(\hat T',\hat T'-E_1)`$ and $`F(a)=G(\hat T,\hat T-E_n)`$, where $G$ refers to $K(a)$. Use the combinations even and odd under reflection,

$$
s_f=\hat T'+\hat T,\qquad s_e=E_1+E_n,\qquad s_d=\hat T'-\hat T,\qquad s_v=s_d+\tfrac12(E_n-E_1)
$$

to obtain, by bilinearity alone,

$$
\boxed{\ \Delta F:=F(-a)-F(a)=G(s_f,s_v)-\tfrac12\,G(s_e,s_d)\ } \tag{3.1}
$$

Each term pairs an even and an odd source. At $a=0$ the projection $`\mathcal P`$ commutes with reflection, so both vanish.

### 3.2 Theorem 3 [Proof]

Choose $`Z=K-\frac{\operatorname{tr}K}nI\in\mathcal C(K)`$. Then $`\mathcal P\operatorname{off}\mathcal P\,Z=\mathcal PC`$ and $`\langle Z,\mathcal P\operatorname{off}\mathcal PZ\rangle=\|C\|_F^2`$. For each source $S$ put $`\kappa_S=\langle Z,S\rangle`$. We have

$$
G(S,S')=\frac{\kappa_S\kappa_{S'}}{\|C\|_F^2}+G^{\perp}(S,S'), \tag{3.2}
$$

Here $`G^\perp`$ gives the contribution from directions orthogonal to $Z$ with respect to $`\mathcal P\operatorname{off}\mathcal P`$. It is a **positive semidefinite symmetric bilinear form** by the Schur complement. Direct computation gives the following values of $`\kappa`$.

$$
u=\frac{t^{\mathsf T}Ct}{R},\qquad z=\frac{n+1}2-\frac{H_n}{R}\qquad\Bigl(H_n=\sum_{i\le n}\tfrac1i\Bigr),
$$

$$
\kappa_f=2u,\qquad \kappa_e=0,\qquad \kappa_d=2az,\qquad \kappa_v=a\Bigl(2z+\frac{n-1}2\Bigr).
$$

We used $`t^{\mathsf T}Xt=H_n`$, $`t'^{\mathsf T}Xt'=(n+1)R-H_n`$, $`K_{nn}-K_{11}=a(n-1)`$ and $`K_{11}+K_{nn}=2\operatorname{tr}K/n`$. Substitution into (3.1) gives

$$
\boxed{\ \Delta F=m_1(n)\,a+\rho,\qquad m_1(n)=\frac{u\,(4z+n-1)}{\|C\|_F^2},\qquad \rho=G^\perp(s_f,s_v)-\tfrac12G^\perp(s_e,s_d)\ } \tag{3.3}
$$

The inequality $`m_1(n)>0`$ is immediate for $`n\ge2`$ since $`u>0`$ and $`4z+n-1=3n+1-4H_n/R>0`$. From $`\|C\|_F^2=2nH^{(2)}_{n-1}-2H_{n-1}`$ and $`t^{\mathsf T}Ct\to4\zeta(3)`$ we obtain $`m_1(n)\to6\zeta(3)/\zeta(2)^2=2.6655\ldots`$. ∎

The leading term equals the positive contribution identified in §5 of Codex's `F_criterion.md`. That analysis left mixed terms of undetermined sign. The key point of (3.3) is that **the remainder $`\rho`$ consists entirely of even–odd cross terms of the positive semidefinite form $`G^\perp`$**. This allows us to use the next section's bound.

**Why the $F$ criterion is easier to handle [Numerical].** Computing $`B(\pm a)`$ involves division by overlaps between eigenvectors and $t$. Within the open region, $B(-a)$ can jump to $`10^6\sim10^{12}`$, while for $`an^3\lesssim30`$ the relative difference can fall below $`10^{-3}`$. In the same region $`\Delta F/a`$ stays within $`2.1\sim2.6`$ and differs from the leading coefficient by at most 16% (figure).

![Criterion and lower bound for three chain lengths](fig_deltaF.svg)

$`[F(-a)-F(a)]/a`$ (solid), exact leading coefficient $`m_1`$ (dotted) and lower bound from optimal flows (dashed) for $n=33,128,512$. Floating-point illustration.

---

## 4 Bounding the residual with flows

### 4.1 Theorem 4 [Proof]

Suppose a real symmetric matrix $S$ and a real antisymmetric matrix $A$ satisfy

$$
\operatorname{diag}\bigl(S+[C,A]\bigr)=\mu\,\mathbf 1\quad(\mu=\operatorname{tr}S/n) \tag{4.1}
$$

This constraint is independent of $a$ because $`[X,A]`$ always has zero diagonal. Then for every real $`\beta`$ and every $a$,

$$
G^\perp(S,S)\ \le\ \bigl\|N\bigr\|_F^2,\qquad N=\operatorname{off}\bigl(S+[C,A]\bigr)+a\,[X,A]-\beta\,C . \tag{4.2}
$$

**Proof.** Let $`Y\in\mathcal C(K)`$ be the potential of $S$ satisfying $`\mathcal P\operatorname{off}Y=\mathcal PS-\mu I`$ and $`\operatorname{tr}Y=0`$. Write $`Y^\perp=Y-\alpha Z`$ for the component orthogonal to $Z$. We have $`G^\perp(S,S)=\|\operatorname{off}Y^\perp\|_F^2=\langle Y^\perp,S\rangle`$. Since $`Y^\perp`$ commutes with $K$, we have $`\langle Y^\perp,[K,A]\rangle=\operatorname{tr}([Y^\perp,K]A)=0`$. By (4.1), $`M=S+[K,A]-\mu I`$ has zero diagonal, so

$$
G^\perp(S,S)=\langle Y^\perp,M\rangle=\langle\operatorname{off}Y^\perp,M\rangle=\langle\operatorname{off}Y^\perp,M-\beta C\rangle\le\|\operatorname{off}Y^\perp\|_F\,\|M-\beta C\|_F .
$$

The third equality follows from $`\langle\operatorname{off}Y^\perp,C\rangle=\langle Y^\perp,\mathcal P\operatorname{off}\mathcal PZ\rangle=0`$. Divide both sides by $`\|\operatorname{off}Y^\perp\|_F`$. ∎

The construction in (4.2) is linear in the source, so it applies directly to linear combinations of sources. For the four sources $`s_f,s_v,s_e,s_d`$ choose flows $`A_f,A_v,A_e,A_d`$ and scalars $`\beta_\bullet`$. Denote the corresponding matrices by $`N_f,N_v,N_e,N_d`$. The polarization identity for a positive semidefinite form gives, for any $`\epsilon,\epsilon'>0`$,

$$
G^\perp(s_f,s_v)\ge-\tfrac14G^\perp\bigl(\epsilon s_f-s_v/\epsilon\bigr),\qquad G^\perp(s_e,s_d)\le\tfrac14G^\perp\bigl(\epsilon's_e+s_d/\epsilon'\bigr),
$$

Combining this with (3.3) yields

$$
\boxed{\ \Delta F\ \ge\ m_1a-\tfrac14\bigl\|\epsilon N_f-N_v/\epsilon\bigr\|_F^2-\tfrac18\bigl\|\epsilon'N_e+N_d/\epsilon'\bigr\|_F^2\ } \tag{4.3}
$$

### 4.2 Covering an entire interval at once [Proof]

Each $`N_\bullet`$ is affine in $a$ (choose $`\beta_\bullet`$ affine in $a$ as well). Put $`\epsilon^2=\gamma a`$ and $`\epsilon'^2=\gamma'a`$. Multiplying the right side of (4.3) by $`8\gamma\gamma'a`$ gives **a quartic polynomial in $a$ with rational coefficients**, denoted by $P(a)$. If all Bernstein coefficients on $`[a_0,a_1]`$ are positive, then $`P>0`$ and hence $`\Delta F>0`$ throughout the interval. Moreover,

$$
\frac{\Delta F}{a}\ \ge\ \frac{\min_j b_j}{8\gamma\gamma'a_1^2}\qquad(a\in[a_0,a_1])
$$

gives a lower bound, where $`b_j`$ are the Bernstein coefficients.

### 4.3 Candidate flows [Numerics used only to generate candidates]

The optimal flows follow directly from the eigendecomposition of $`K(a^*)`$. Find the potential $Y$ and solve $`\operatorname{off}Y-S+\mu I=[K,A]`$ in the eigenbasis. Compute this in floating point and round to rational multiples of $`2^{-46}`$. To restore (4.1) **exactly** after rounding, add to each adjacent entry $`A_{i,i+1}`$ a correction $`\delta_i`$, chosen successively so that $`-2(\delta_i-\delta_{i-1})`$ equals the diagonal residual. All subsequent calculations of $`[C,A]`$, norms, inner products, $`m_1`$ and Bernstein coefficients use Python integers and `Fraction`. A poor candidate can fail the check but cannot produce a false pass.

---

## 5 Results of the computer-assisted proof

**Theorem 5 [Exact computation].** For every $n$ in the table and every $a$ in the indicated interval, $`F(-a)-F(a)>0`$.

| $n=N-1$ | $N$ | Range of $a$ | Subintervals of $a$ | Smallest lower bound |
|---|---|---|---:|---:|
| 13–152 | 14–153 | $`[1/(20n^3),\ 2]`$ | 9–14 | 0.483 |
| 150–220 | 151–221 | $`[1/(20n^3),\ 0.3]`$ | 13 | 0.829 |
| 256 | 257 | $`[1/(20n^3),\ 0.3]`$ | 14 | 0.832 |
| 384 | 385 | $`[1/(20n^3),\ 0.3]`$ | 15 | 0.637 |

The consecutive range extends through $`N\le`$ 221, so $`N_*=`$ 221. Rows for larger $n$ are isolated tests to illustrate the method at larger $n$. Intervening values of $n$ have not been tested.

The last column gives the smallest rigorous lower bound on $`[F(-a)-F(a)]/a`$ over the entire interval (actual values around $`2.0\sim2.6`$). The lower endpoint $`1/(20n^3)`$ matches the upper endpoint of (W). For rows where the upper endpoint of $a$ is $2$, this independently reproves Codex's result for $`0.3\le a<2`$ (`commutator_dual.md` and related files).

For $`n\ge153`$ I lowered the upper endpoint to $0.3$ because the margin in (4.3), which isolates only the $K$ direction, shrinks for large $a$ and $n$ in proportion to $`\sqrt n`$. At $a=2$ it appears likely to run out near $`n\approx200`$. At $a=0.3$ floating-point estimates suggest it lasts to $`n\approx2700`$. Isolating the $`K^2`$ direction as well should resolve this (§8), but I did not implement that extension.

The program is `certify_F.py`. All decisions use `assert`, and any failure stops the run. The logs are in `results/`.

---

## 6 Combining the results

**Theorem 6 [Proof and exact computation, assuming earlier results (S), (L) and (W)].** Let $`\beta=1`$, $`14\le N\le N_*`$ and $`J,d,\kappa>0`$. For every sufficiently large finite $r$, there exist $`0<\Gamma_1<\Gamma_2<\infty`$ with $`\Delta\Phi(\Gamma_1,r)<0<\Delta\Phi(\Gamma_2,r)`$. In particular, the set of ratios $r$ allowing a reversal is unbounded above. **There is no finite cutoff for reversals.**

**Proof.** The strong-dephasing case follows from (S). For weak dephasing we split into cases by $a$.

| $a=d/J$ | Reason downhill transport wins at some point |
|---|---|
| $`a\ge2`$ | (L) ChatGPT §5 |
| $`1/(20n^3)\le a\le0.3`$ (for $`n\le152`$ the upper limit extends to $`\le2`$) | Theorems 5 and 1 ($`g_1=r^{-1/4}`$) |
| $`0.3\le a<2`$, $`n\ge153`$ | Codex (`commutator_dual.md`, `mode_lower.md`, `modes_proof.md`) |
| $`0<a\le1/(20n^3)`$, $`n\ge30`$ | (W) Codex `small_gradient.md` |
| For $`N\le33`$, all $a$ | ChatGPT §4 ($`N\le24`$), Codex `finite_proof.md` ($`25\le N\le33`$) |

If $`\Delta F>0`$, Theorem 1 at $`g_1=r^{-1/4}`$ gives, for every sufficiently large $r$, the inequality $`\phi_+<\phi_-`$. At the same $r$, taking $`g_2`$ sufficiently large gives $`\phi_+>\phi_-`$ by (S). The steady state is unique for $`g>0`$ and the flux varies continuously with $g$, so the difference changes sign in between. ∎

### Status by case

| Sites | Gradient | Status | Basis |
|---|---|---|---|
| $`14\le N\le24`$ | Any | Proved | ChatGPT. Theorem 5 independently reproves $`1/(20n^3)\le a\le2`$ |
| $`25\le N\le33`$ | Any | Proved | Codex. Same independent check as above |
| $`N\ge34`$ | $`a\ge2`$ | Proved | ChatGPT |
| $`N\ge34`$ | $`0.3\le a<2`$ | Proved | Codex. Theorem 5 independently reproves this for $`N\le153`$ |
| $`N\ge34`$ | $`0<a\le1/[20(N-1)^3]`$ | Proved | Codex |
| $`34\le N\le N_*`$ | $`1/[20(N-1)^3]<a<0.3`$ | **Proved here** | Theorem 5 [Exact computation] |
| $`N>N_*`$ | $`1/[20(N-1)^3]<a<0.3`$ | **Open** | On the grid up to $`n\le2048`$, $`\Delta F/a\ge2.13`$ [Numerical]. No counterexample found |
| Universal statement ($`\forall N\ge14`$) | Any | **Open** | The preceding row remains unresolved |

---

## 7 Numerical observations and counterexample search [Numerical]

The script `scan_numeric.py` samples, for each $n$, 28 logarithmically spaced points in $`a\in[1/(20n^3),0.3]`$.

| $n$ | $`m_1`$ | $`\min\Delta F/a`$ | $`\max\Delta F/a`$ | Minimum of (4.3) with optimal flows | $`\min\,[B(-a)-B(a)]/B(a)`$ |
|---:|---:|---:|---:|---:|---:|
| 33 | 2.3756 | 2.1316 | 2.3280 | 2.005 | $`2.0\times10^{-3}`$ |
| 64 | 2.4891 | 2.1751 | 2.4449 | 1.972 | $`1.1\times10^{-3}`$ |
| 128 | 2.5629 | 2.2000 | 2.5213 | 1.867 | $`5.4\times10^{-4}`$ |
| 256 | 2.6069 | 2.2155 | 2.5671 | 1.682 | $`2.7\times10^{-4}`$ |
| 512 | 2.6325 | 2.2253 | 2.5939 | 1.397 | $`1.4\times10^{-4}`$ |
| 1024 | 2.6471 | 2.2313 | 2.6093 | 0.979 | $`6.8\times10^{-5}`$ |
| 2048 | 2.6554 | 2.2350 | 2.6180 | 0.378 | $`3.4\times10^{-5}`$ |

- The minimum of $`\Delta F/a`$ always occurs at $a=0.3$ and the maximum at small $a$. As $`n\to\infty`$, they appear to approach about $2.24$ and $2.63$ respectively ($`m_1\to2.6655`$).
- The inequality $`B(-a)>B(a)`$ also holds at every grid point. The smallest relative difference always occurs at the lower endpoint $`a=1/(20n^3)`$ and is $`\approx0.07/n`$.
- No downhill dark states appeared ($`\min_j|t^{\mathsf T}v_j|>0`$).
- **I found no counterexample.** To disprove the original claim, uphill transport would have to win for all sufficiently large $r$ and every $g$. For the three paths as $`g\to0`$ ($B$, $`F_c`$ and $F$), and for finite $g$ (§2.3), I found points favoring downhill transport at weak noise throughout the range examined.

**Why the $B$ criterion fluctuates sharply** (`explore2.py`). For $`an^3\gg1`$ the gradient localizes modes near the bottom of the band of $K(a)$ toward the entrance. These modes share the values $`p_j^2=v_j(1)^2\approx2.38\,a`$ and $`L_j^2=(t^{\mathsf T}v_j)^2\approx0.42\,a`$, corresponding to the continuum virial identity $`\psi'(0)^2-\psi'(1)^2=4an^3`$. Their overlap with the opposite end, $`R_j`$, comes entirely from the power-law tails induced by long-range coupling. Many terms thus have size $`p_j^2/R_j^2\approx256\,(an^3)^2`$. When $`R_j`$ crosses zero, the nearby values of $a$ lead to a divergence of $B(-a)$. The $F$ criterion avoids division by overlaps and is unaffected.

---

## 8 Remaining obstacles and the next lemmas

### 8.1 What is missing?

Theorem 4 supplies an inequality whenever we supply flows. For $`N>N_*`$ only the following lemma is needed.

> **Lemma (unproved).** For every $`n\ge n_0`$ and $`0<a<0.3`$, there exist antisymmetric matrices $`A_f,A_v,A_e,A_d`$ satisfying (4.1) and scalars $`\beta_\bullet,\epsilon,\epsilon'`$ such that
>
> $$\tfrac14\bigl\|\epsilon N_f-N_v/\epsilon\bigr\|_F^2+\tfrac18\bigl\|\epsilon'N_e+N_d/\epsilon'\bigr\|_F^2<m_1(n)\,a$$
>
> holds.

**Sizes with optimal flows [Numerical].** For small $a$ we find $`G^\perp(s_f,s_f)\approx0.30/n`$, $`G^\perp(s_e,s_e)\approx1.33/n`$, $`G^\perp(s_d,s_d)\approx0.045\,na^2`$ and $`G^\perp(E_n-E_1,E_n-E_1)\approx1.36\,na^2`$. The even sources scale as $1/n$ and the odd sources as $`na^2`$. Their product scales as $`a^2`$, which allows comparison with the leading term. The squared residual has a margin of a factor of six to ten.

### 8.2 The nature of the obstacles

**(i) Odd sources require an exact solution of the commutator equation.** For an odd source $`S_o`$, to obtain $`\|N\|_F=O(a)`$ we need $`\operatorname{off}(S_o+[C,A])`$ to be **exactly zero**. Otherwise, as $`a\to0`$ the ratio $`\|N\|^2/a`$ diverges. For the finite values of $n$ tested, rounding errors of order $`10^{-12}`$ were negligible for $`a\ge1/(20n^3)`$. For general $n$ we need an explicit exact solution of $`[C_n,A]=-S_o`$. This is an inverse problem for a truncated Toeplitz matrix, of Wiener–Hopf type. I could not find a closed-form solution. The following exact identities are available.

$$
[C,S_k-S_k^{\mathsf T}]=\sum_{m=1}^{k}\bigl(e_mc_{m-k}^{\mathsf T}+c_{m-k}e_m^{\mathsf T}-c_{n+m}e_{n-k+m}^{\mathsf T}-e_{n-k+m}c_{n+m}^{\mathsf T}\bigr),\qquad [C,X]=\Sigma,\qquad [C,\Sigma]=\eta\mathbf 1^{\mathsf T}+\mathbf 1\eta^{\mathsf T}
$$

Here $`S_k`$ denotes a shift by $k$ steps, $`c_x`$ is the coupling vector to a point $x$ outside the lattice, $`\Sigma_{ij}=\operatorname{sgn}(j-i)`$ and $`\eta_i=H_{i-1}-H_{n-i}`$. The last two relations are specific to $`\beta=1`$. They imply that $W=X$ solves an equation of type (2.1) exactly for the source $`g^{-2}(\eta\mathbf 1^{\mathsf T}+\mathbf 1\eta^{\mathsf T}-a|i-j|)`$. However, neither $`E_n-E_1`$ nor $`\hat T'-\hat T`$ is a linear combination of these sources.

**(ii) For large $a$ and large $n$ we must isolate the $`K^2`$ direction as well.** Both $`G^\perp(s_f,s_f)`$ and $`G^\perp(s_e,s_e)`$ contain a component proportional to $`a^2n`$, corresponding to diffusion between Wannier–Stark localized modes. With only the $K$ direction, (4.3) at $a=0.3$ appears likely to become negative beyond $`n\approx2700`$ (at $n=2048$ it gives $0.38a$). Adding $`\operatorname{off}(K^2)`$ to form a two-dimensional Galerkin subspace reduces the Cauchy–Schwarz bound on the residual for $n=512$ and $`a\le0.3`$ to at most $0.27a$ (`explore4.py`). This extension seems technically feasible.

### 8.3 Outlook [Numerical]

Restricting the flows to a Toeplitz form in the interior for odd sources, or a Toeplitz form proportional to position for even sources, barely weakens (4.3) when only the bands of width $m$ at the two ends are left free (`ansatz_test.py`).

| $n$ | $a$ | $m=0$ | $m=2$ | $m=4$ | $m=8$ | Unrestricted |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.03 | +1.28 | +2.17 | +2.17 | +2.17 | 2.20 |
| 64 | 0.03 | +1.25 | +2.22 | +2.23 | +2.23 | 2.29 |
| 32 | $`10^{-4}`$ | −268 | −2.7 | +1.43 | +2.17 | 2.19 |
| 64 | $`10^{-4}`$ | −272 | −2.9 | +1.21 | +2.21 | 2.29 |

The entries give the right side of (4.3) divided by $a$. For $`a\gtrsim10^{-2}`$ even an edge width of two suffices. This suggests adapting Codex's finite initial segment and uniform tail bound for $`0.3\le a\le0.9`$ to the $F$ criterion. The need for wider bands at small $a$ reflects obstacle (i).

**Next lemmas in order of priority**

1. At $a=0$, for the Toeplitz matrix $`C_n`$ and the two equations $`[C_n,A]=E_1-E_n`$ and $`[C_n,A]=\hat T-\hat T'`$, bound their solutions $A$ by an estimate of the form $`\|[X,A]\|_F^2\le c\,n`$. For $`C_n`$ the symbol is $`-\log(2-2\cos\theta)`$. Its Wiener–Hopf factorization should give the spectral densities at the endpoint and for $t$, from which the bound should follow.
2. Prove $`\lim_{a\to0}\Delta F/a>0`$ for every $n$. This should follow from item 1 and estimates on the potentials of the even sources.
3. For large $an$, extend (4.3) to include the $`K^2`$ direction and obtain a uniform estimate using flows with edge bands and a Toeplitz interior.

---

## 9 Reproduction

These runs used Python 3.13 and NumPy 2.5 and required no SciPy, Matplotlib or python-flint. Run everything in `generalN/claude_final_proof/`.

| File | Purpose | Type |
|---|---|---|
| `certify_F.py` | Certificates for Theorem 5. `python certify_F.py n_min n_max [step] [a_hi]` | Exact |
| `core.py` | Floating-point evaluation of $`G_g`$, $`\Delta F_g`$ and $`m_1`$ | Numerical |
| `check_lindblad.py` | Test Theorem 1 and (F) against the original equations (`../qtransport.py`) | Numerical |
| `audit_strong.py` | Test (S), equation (2), and the intermediate inequalities for $`n\ge800`$ | Numerical |
| `audit_weak.py` | Limiting formula in (B), estimates in (W) and absence of dark states | Numerical |
| `scan_numeric.py` | Table in §7 ($`n\le2048`$) | Numerical |
| `zeno.py` | Table in §2.3 | Numerical |
| `ansatz_test.py` | Table in §8.3 | Numerical |
| `make_figure.py` | Figure | Numerical |
| `explore1.py` through `explore4.py`, `proto_flow.py`, `proto_flow2.py` | Exploratory scripts (scanning $B$ and $`F_c`$, mode decomposition, Galerkin subspaces and prototype flows) | Numerical |
| `results/` | Run logs | — |

Run `certify_F.py` without the optimization flag `-O`. Single-process runtimes for $n=33$ are 0.2 seconds, for $n=100$ 5 seconds and for $n=150$ 20 seconds (roughly $`n^{3.3}`$ growth).

## 10 Scope and assumptions

- Theorem 6 assumes (S) (especially the comparison principle for $`n\ge800`$), (L) and (W). Checks of earlier work here were numerical and did not rederive the arguments line by line.
- The present method does not cover $a$ below the lower endpoint of Theorem 5 ($`a<1/(20n^3)`$).
- I did not implement certificates with the additional $`K^2`$ direction.
- The proof for $`N>N_*`$ and the lemma in §8 are still missing.
- There has been no formalization in a proof assistant or third-party review.
