# Extending the finite range with a single central cut

**English** · [日本語](README.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Set $`n=N-1,\ h=1/n`$. For a positive sequence $`f`$ satisfying $`(j/(j+1))^b\le f_{j+1}/f_j\le1`$, the following holds in each range below.

$$
 H=\frac{\rho^2 f_n c_N[f]}{2n}>\frac1{1000},\qquad
 a_j=f_j/f_n,\quad k_j=a_j^2,\quad \rho=h\sum_{j=1}^n k_j .
$$

| Exponent cap | Values of $`n`$ checked here | Certified lower bound for $`10^6 H`$ | Left endpoint of the $`z`$ interval giving the smallest bound |
|---|---:|---:|---:|
|0.225|131072 to 524288|16442|435/512|
|0.223|524288 to 1048576|31985|435/512|
|0.222|1048576 to 2097152|21360|440/512|

The [previous finite-range theorem](../../ratio_threshold/finite/README.en.md) covers $`2\le n\le131072`$ at $`b=0.225`$. By inclusion of the admissible classes the result holds for $`2\le n\le2^{21}`$ at $`b=0.222`$, $`2\le n\le2^{20}`$ at $`b=0.223`$ and $`2\le n\le2^{19}`$ at $`b=0.225`$. This chapter alone does not handle sizes above the respective endpoints.

## 1. Retaining two positive terms

We follow the notation of §§1–4 of the [original adjacent-ratio proof](../../general_coupling/ratio/README.en.md) and §1 of the [earlier large-size proof](../../ratio_threshold/large/README.en.md). Write $`s=2b,\ \alpha=1-s,\ t=1-b`$. The mean-zero solution of $`LF=k-\rho`$ has adjacent differences $`\nu_i=F_i-F_{i+1}\ge0`$. Use $`D=(L+\mathcal P)^{-1}`$, $`v_p=k_{n-p}-k_{n+1-p}`$ for $`p<n`$, $`v_n=0`$, $`\mu=h(k_1-1)`$ and $`\lambda=\rho/(\rho+\mu)`$ from the reflection formula. Retain the definitions of $`J_{pq},G_d,Q,\mathcal E,B`$ from those proofs.

The previous finite-range argument discarded two positive contributions. Retaining them and estimating the reflection correction explicitly gives

$$
 \begin{aligned}
 H\ge {}& B-Q(F,F)+2\mathcal E(F)
     +\lambda\sum_{i=1}^{n-1}\nu_i (J_i^r+T_i)
     -(1/t+C)\mu-\frac{2\mu+2h}{t^2},\\
 J_i^r={}&h^2\sum_{p\le i<q}J_{n+1-q,n+1-p},\qquad
 T_i=h\sum_{p\le i}a_{n-p}G_{n-p}(p-1),\\
 C={}&2\sqrt{\frac1{1-4b}-\frac1{\alpha^2}}.
 \end{aligned}
 \tag{1}
$$

Indeed, substitute $`U=\lambda(ne_n+\mathcal RF+Dv)`$ up to an additive constant. We use the existing estimates $`\lambda B\ge B-\mu/t`$, $`Q(F,\mathcal RF)=0`$ and $`Q(F,Dv)\ge-C\mu`$ and check $`2^b/t^2<2`$. The terms $`-\mathcal E(\mathcal RF)`$ and $`Q(F,ne_n)`$ give the respective contributions from $`J_i^r,T_i`$.

For the remainder use $`\mathcal E(Dv)\le\langle Da,v\rangle/t`$. This follows from symmetry and nonnegativity of $`D`$ together with $`v\ge0`$, $`dh\,a_d\le1`$ and $`h\sum a_q\le1/t`$. The sequence $`Da`$ is nonincreasing, by the minimum principle for adjacent differences applied to $`L(Da)=a-\overline a`$. Since the mean of $`Da`$ is at most $`1/t`$, for $`p\ge n/2`$ we have $`(Da)_p\le2/t`$. For $`p<n/2`$ the adjacent-ratio condition gives $`v_p\le s2^{1+s}h<2h`$. The mean of $`v`$ is $`\mu`$, so $`\mathcal E(Dv)\le(2\mu+2h)/t^2`$.

At $`x=ih`$ the inequality $`a_d\ge1`$ gives

$$
 J_i^r\ge h^3\sum_{p\le i<q}(q-p)=\frac{x(1-x)}2,\qquad
 T_i\ge h^3\sum_{p\le i}\sum_{j=1}^{p-1}(2j+n-p)=\frac{x(x-h)}2.
$$

Thus the combined weight of the two contributions is at least $`x(1-h)/2`$.

## 2. Comparison with a central cut

Use $`k=\lfloor n/2\rfloor`$ as the cut position in this section and set $`y=kh`$. The indexed quantities $`k_j`$ still denote squared normalized amplitudes. Summing the first $`k`$ rows of $`LF=k_\bullet-\rho`$ and cancelling internal terms gives

$$
 P_h(y)=h\sum_{p\le k}(k_p-\rho)
 =\sum_i\nu_i M_h(ih,y),\qquad
 M_h(ih,y)=h^2\sum_{p\le\min(i,k),\,q>\max(i,k)}k_{q-p}.
$$

This identity follows by substituting $`F_p-F_q=\sum_{p\le i<q}\nu_i`$. Using the actual grid point $`y`$ avoids interpolation error. By $`k_{q-p}\le((q-p)h)^{-s}`$ and convexity, the value of the pure power at the mean distance of each cell pair is at most its average over that pair. Thus

$$
 M_h(x,y)\le M_*(x,y)=\int_0^{\min(x,y)}\int_{\max(x,y)}^1
 (v-u)^{-s}\,dv\,du .
$$

For $`x\le y`$, $`M_*(x,y)`$ is convex in $`x`$ and vanishes at $`x=0`$. For $`x\ge y`$ it is nonincreasing, so in either case $`M_*(x,y)\le x M_*(y,y)/y`$. Write $`n_0\le n\le n_1,\ h_0=1/n_0,\ y_0=1/2-h_0`$. Since $`y_0\le y\le1/2`$,

$$
 \frac{M_*(y,y)}y
 =\frac{1-y^{1+\alpha}-(1-y)^{1+\alpha}}{\alpha(1+\alpha)y}
 \le M_0=\frac{1-2^{-\alpha}}{\alpha(1+\alpha)y_0}.
$$

Here we use $`\mu\le\mu_0=(n_0^s-1)/n_0`$. Monotonicity of the right-hand side follows by checking $`\alpha n_0^s>1`$. By $`\lambda\ge1-\mu_0`$ and $`(1-\mu_0)(1-h_0)\ge 2(33/50)M_0`$ we obtain

$$
 \lambda\sum_i\nu_i(J_i^r+T_i)\ \ge\ \frac{33}{50}\,P_h(y).
 \tag{2}
$$

## 3. Bounding the cut sum from one amplitude

At the cut $`d=\lceil n/128\rceil`$ from the previous finite-range proof use the value $`z=(dh)^b a_d`$. With $`\kappa=1/128+h_0`$ we have

$$
 k_p\ge z^2\max(ph,\kappa)^{-s}.
$$

For $`p<d`$ this follows from $`a_p\ge a_d`$ and for $`p\ge d`$ from $`(ph)^b a_p\ge z`$. Since $`y_0>\kappa`$, right-endpoint sums for monotone functions yield

$$
 \begin{aligned}
 h\sum_{p\le k} k_p
 &\ge z^2\left(\int_0^{y_0}\max(x,\kappa)^{-s}dx-h_0\kappa^{-s}\right)
 =z^2\left(\frac{y_0^\alpha-s\kappa^\alpha}{\alpha}-h_0\kappa^{-s}\right),\\
 h\sum_{p>k} k_p
 &\le \int_{y_0}^1 x^{-s}dx=\frac{1-y_0^\alpha}{\alpha}.
 \end{aligned}
$$

Weight the first and second sums by $`1-y,-y`$ respectively and add to obtain $`P_h(y)`$. Monotone decrease also gives $`P_h(y)\ge0`$. Consequently,

$$
 P_h(y)\ge [p_* z^2-q_*]_+,\qquad
 p_*=\frac{y_0^\alpha-s\kappa^\alpha-\alpha h_0\kappa^{-s}}{2\alpha},
 \qquad q_*=\frac{1-y_0^\alpha}{2\alpha}.
$$

## 4. Rational verification

Use $`b\le0.225,\ c=0.610`$ from the [earlier row lemma](../../ratio_threshold/finite/row.en.md) together with the completion of the square and equation (4) in §§1 and 3 of the [previous finite proof](../../ratio_threshold/finite/README.en.md). Apply the same procedure to $`B-Q(F,F)+2\mathcal E(F)`$ in (1). For each $`z\in[z_-,z_+]`$ add the following to the earlier lower bound in equation (4).

$$
 \frac{33}{50}[p_*z_-^2-q_*]_+-\frac{2\mu_0+2h_0}{t^2}
$$

We check $`p_*>0`$. We divide the range of $`y=q/n`$ into 1024 parts and that of $`z`$ into 512. The constant for completing the square is $`\ell=49/50`$. Here $`y`$ denotes the summation variable of the previous equation (4).

Round $`M_0,q_*,\mu_0`$ upward and $`p_*`$ downward. Integer comparisons at scale $`10^9`$ determine the floor of each rational power. The [verification code](check.py) imports the earlier integral-bound functions. The [execution record](results.txt) corresponds to the opening table.

Run the following at the repository root. The first two commands recheck the earlier row lemma and finite range. All three use the standard library of Python 3.10 or later.

~~~sh
python -B generalN/ratio_threshold/finite/row.py
python -B generalN/ratio_threshold/finite/finite.py
python -B generalN/ratio_next/finite/check.py
~~~
