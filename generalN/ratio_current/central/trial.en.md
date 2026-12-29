# Reference profiles and trial residuals at the candidate critical exponent

**English** · [日本語](trial.md) · [Appendix index](../../../APPENDICES.md)

[Verification](check.py) · [Quadrature](sums.cpp) · [Cell integrals](joint.cpp) · [Reference positions](summary.csv)

Set $`b=b_*`$ and $`s=2b,\ a=1-s,\ q=1-b`$. The [enclosure of the critical exponent](../../ratio_tide/upper/README.en.md) gives

$$
 .2296348528949907<b<.2296348528949908 .
$$

In each row the reference position is $u=U/10^6$. The initial integer $i$ satisfies

$$
 i/1000-2\cdot10^{-6}<u^s\le i/1000 .
$$

To check this, set $z=(1-x)/(1+x)$, take the first 50 terms of $`-\log x=2\sum_{j\ge0}z^{2j+1}/(2j+1)`$ and bound the tail by $2z^{101}/(101(1-z^2))$.

## 1. Reading the columns

As in the [previous analysis of reference profiles and residuals](../../ratio_reef/lower/README.en.md), set

$$
 F(x)=(u/\min(x,u))^b,\quad P=F^2,\quad
 A=1+su/a,\quad j=\int xP=\frac12+\frac{su^2}{2(2-s)} .
$$

Write $`\mathcal R`$ for reflection. For the Laplacians $`L,U_W`$ and the quantities $T,I,B,e$, follow [Continuum notation, §2](../../ratio_wave/variation/README.en.md). Use integer coefficients to construct sums $`p,p_{\rm ad}`$ of polynomials and fractional powers on the three intervals in §1 of the preceding analysis. Start with

$$
 z=p+P/A,\qquad
 \lambda=p_{\rm ad}+j(2F+\mathcal RF)/A-I_0(2P+\mathcal RP)/A^2
$$

and subtract the mean from each. The column z1 encloses $`z_1=(1+\langle\mathcal RP,z\rangle)/A-1`$. The residuals and trial values are

$$
 \begin{aligned}
 D&=Lz-P+A,\qquad R=L\lambda-T-2e+\mathcal Re+2U_Wz+(I/A)\mathcal RP,\\
 H_v&=B+\langle T,z-z_1\rangle+\langle e,2z-\mathcal R z\rangle
       -\langle z,U_Wz\rangle,\qquad J=H_v-\langle\lambda,D\rangle .
 \end{aligned}
$$

In summary.csv, Rhi bounds $`\epsilon=\|D\|_2`$ from above and Rlhi bounds $`\eta=\|R\|_2`$ from above. The columns z2hi and l2hi bound the integrals of the squares of the centered trial functions. Intervals for $A,I,B$ give $C=I/A$. **Hlo and Hhi bound the true value of $H[F]$ from below and above.** To pass to $J$ use the following error estimate.

Take $v=L^{-1}D$ with mean zero. By the [endpoint correction identity](../../ratio_surf/upper/derivation.en.md),

$$
 H[F]=J+\langle R,v\rangle-\langle v,U_Wv\rangle .
$$

Since $`L\ge1`$ and $`|W|\le F(d)/q\le1.30 P(d)`$, we obtain $`|\langle v,U_Wv\rangle|\le1.30\epsilon^2`$. It follows that

$$
 J\ge\mathrm{Hlo}-\epsilon(\eta+1.30\epsilon).
$$

Here Hlo is expressed in the original units. If $`U_W\le \gamma L`$ has been proved separately as a quadratic form inequality, reflection reverses the sign of $W$ while preserving $L$, allowing us to reduce $1.30$ to $`\gamma`$.

## 2. Quadrature error

Use the partition, cancellation of the means, correction to $v(1)$, integration of the leading terms of $`H_v`$ and auxiliary residual $`E_0`$ from [the preceding analysis, §1](../../ratio_reef/lower/README.en.md). The quantities $`v,l,V,E_l`$ there correspond respectively to $`z,\lambda,D,R`$ here. The exponent in C++ is $`.22963485289499074\pm10^{-16}`$. In the complex strip, $`b\le.23`$ and the degree is at most 8. On each interval the absolute coefficients of the regular part sum to less than 435 on the primal side and 887 on the adjoint side. This permits the same upper bounds as before. On the real axis check $`3j/A+3I_0/A^2<3`$ and, before subtracting the means, use $`|z|\le436x^{-s},\ |\lambda|\le890\min(x,1-x)^{-s}`$.

The maximum index and step are $224,.268$ in the inner sum and $565,.151$ in the outer sum. Using the strip constant $M$ and the real-axis constants $`B_0,\beta`$, the table bounds the expression

$$
 \frac{2M}{\exp(4.8\pi/h)-1}+
 \frac{4 B_0\exp(-(1-\beta)nh)}{1-\beta}
$$

As before, multiply the inner errors for $`Kz,U_Wz`$ by $x^{-s}$ and the error for $`K\lambda`$ by $`\min(x,1-x)^{-s}`$. Here $K$ is the integral operator with kernel $`P(|x-y|)`$ and $`J_e=e/F`$.

|Integral|$M$|$`B_0`$|$`\beta`$|Error bound|
|---|---:|---:|---:|---:|
|Inner $Kz$|$10^{10}$|8000|.46|$`5\cdot10^{-10}`$|
|Inner $`J_e,\mathcal R J_e`$|2000|24|.46|$`1.5\cdot10^{-12}`$|
|Inner $`U_Wz`$|$`4\cdot10^{11}`$|22000|.46|$`1.4\cdot10^{-9}`$|
|Inner $`K\lambda`$|$`2\cdot10^{10}`$|33000|.46|$`2.1\cdot10^{-9}`$|
|Outer $D^2$|$10^{19}$|$10^8$|0|$10^{-23}$|
|Outer $`E_0^2`$|$10^{25}$|$`1.5\cdot10^{10}`$|.46|$`1.1\cdot10^{-9}`$|
|Outer, corrected quadratic term of $`H_v`$|$`4\cdot10^{19}`$|$`7\cdot10^6`$|.46|$10^{-12}$|
|Outer, remainder of $`H_v`$|$`4\cdot10^{19}`$|$10^4$|.69|$`4.3\cdot10^{-7}`$|
|Outer $T,B$|2000|5|.23|$10^{-20}$|

**Small coefficients.** If the sum of absolute coefficients on each interval is at most 20 on the primal side and 100 on the adjoint side, replace the real-axis bounds 436 and 890 by 21 and 104. Round $`6\cdot21\cdot3,\ 6\cdot21\cdot2\cdot4,\ 6\cdot104\cdot6`$ upward to obtain the three inner constants $`B_0`$ in order. After the leading terms of $`P,\mathcal RP`$ cancel in $`E_0`$, the previous bound on $`|K\lambda|`$ becomes $`104\cdot38`$ and that on $`|U_Wz-IP/A|`$ becomes $`20\cdot2.6+20+21\cdot1.3\cdot8`$. The other terms together are at most $`1000\min(x,1-x)^{-b}`$ by the row sum $2.6$, the endpoint estimate $`|m-A|\le3x^a`$ and its reflection. Thus $`|E_0|\le8000\min(x,1-x)^{-b}`$ and $`2\cdot8000^2/.54<3\cdot10^8`$. For terms of $`H_v`$ other than the quadratic one use $`1.3(1+5\cdot21)/.31<500`$. This changes only the following rows.

|Integral|$`B_0`$|Error bound|
|---|---:|---:|
|Inner $Kz$|380|$`2.5\cdot10^{-11}`$|
|Inner $`U_Wz`$|1010|$`6.5\cdot10^{-11}`$|
|Inner $`K\lambda`$|3800|$`2.4\cdot10^{-10}`$|
|Outer $`E_0^2`$|$`3\cdot10^8`$|$`2.2\cdot10^{-11}`$|
|Outer, remainder of $`H_v`$|500|$`2.2\cdot10^{-8}`$|

Let $`\mathcal S`$ denote the finite outer sum. A hat indicates replacement of the inner integral by a finite sum. As before use $`\mathcal S[x^{-2s}]\le\mathcal S[P^2]/u<50`$ and its reflection. Check $`|I-I_0|<10^{-8},\ \|P\|_2<3.5`$ and take

$$
 \epsilon\le\sqrt{\mathcal S[\widehat D^2]+10^{-23}}+10^{-8},
 \qquad \eta\le\sqrt{\mathcal S[\widehat E_0^2]+e_0}+2\cdot10^{-7}
$$

Here $`e_0`$ denotes the tabulated error for $`E_0^2`$. The term outside the second square root rounds up
$`10(2.1\cdot10^{-9}+3\cdot1.5\cdot10^{-12}+2\cdot1.4\cdot10^{-9})+3\cdot3.5\cdot10^{-8}`$. Round the finite endpoint correction sum outward in units of $10^{-9}$, add two units on either side and check that a margin of $`6\cdot10^{-10}`$ remains beyond the ball radius.

The inner contribution to the error in $`H_v`$ is at most $`50\cdot436(3\cdot1.5\cdot10^{-12}+1.4\cdot10^{-9})`$ plus twice the endpoint correction error. Combining this with the two outer rows and the error in $I$ gives the bound $`4\cdot10^{-5}`$. For small coefficients replace 436 by 21 and use the second table to obtain $`1.2\cdot10^{-7}`$. By $`\|\lambda\|_2<2.2,\ \epsilon,\eta<.001`$ and the identity in §1, widening both ends by $`2.21\epsilon`$ encloses $H[F]$. Take the maximum of the lower endpoint and zero by [nonnegativity for all single breakpoints](../../ratio_reef/stationary/README.en.md). For the table of $I,B$ expand the output by $10^{-15}$ on either side.

## 3. Cell tables and triple products

Mean subtraction, enclosures of regular parts at the endpoints, cell averages of the trial functions and their squares, and the formula for the trial sensitivity density $`D_v`$ follow [the preceding analysis, §2](../../ratio_reef/lower/README.en.md). Each cell has width $1/2048$. The regular parts at either end cover two cells each. In fields.csv the first column is the reference ID, followed by the zero-based cell index. Columns from Dlo onward are **valid only for indices $`2,\ldots,2044`$**. Dhi is the final column.

Only the treatment of absolute values of triple products changes. Write $j,k$ for the cell indices of distance $d$ and position $t$, respectively, and consider $`J_0(d,t)`$ from the preceding analysis. If $`j,k\ge1,\ j+k<2046`$, enclose the range after adding the three terms. At the upper end use the smaller of the expression obtained by inserting the lower bound for $`R_d(t)`$ and the previous upper bound. Store the absolute bound on this sum in TEhi and set the corresponding contributions to Qhi and Qrhi to zero. Elsewhere use the previous absolute contribution bounds. In particular, the combination of intervals when $t$ touches the origin stays the same. All terms of $`J_0`$ share the same three amplitude factors, so this procedure applies when each amplitude has the same coefficient across those terms. The sum of Bhi, TEhi, Qhi and Qrhi thus bounds the absolute contributions. Dlo and Dhi bound the full signed density from below and above.

For the last three cells use the [right endpoint estimate, §3](../../ratio_reef/lower/README.en.md) with $`m=.0086,\ n=.055,\ Z=1.8,\ L=2.2,\ A_+=1.85,\ v_+=1.1`$ and the upper bound 3.5 for $`\|P\|_2`$. The verifier checks $`2(I_0-10^{-8})/A>A/2`$, the endpoint signs and the norms. Positivity in the first cell follows from the regular part check in joint.cpp. The negative sign of the adjoint in the final cell follows from negativity of its regular part on the right and $`j/A-I_0 F(1/2048)/A^2<0`$. The same four terms as before sum to less than $0.12$. The Slower column at the left endpoint is unused and carries no information.

## 4. Reproducing the checks

As before, table entries are in units of $10^{-6}$ except for I0, which uses $10^{-15}$. The first lines of trials.txt, sums.txt and heads.csv are data. The Python check combines the analytical error bounds using the stored tables. As in [Rounding finite sums, §5](../../ratio_tide/global/quadrature.en.md), C++ requires binary64 round-to-nearest with no reassociation or contraction of multiply-add operations.

~~~powershell
python -B generalN/ratio_current/central/check.py
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/central/sums.cpp
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/central/joint.cpp
python -B generalN/ratio_current/central/check.py --joint .\joint.exe
python -B generalN/ratio_current/central/check.py --joint .\joint.exe --sums .\sums.exe
~~~

The last two commands recompute and compare the cells alone or both the cells and the quadrature sums. To regenerate all tables from the trial functions, use a separate working copy, supply both executables and add the `--build` flag. Use `--source` only to aggregate the original partitioned output. Check table agreement and coverage of the required range of reference IDs separately.
