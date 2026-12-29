# Extending Lemma A to all finite chains, including the critical exponent

**English** · [日本語](../../ja/generalN/beta_positivity/proof.md) · [Combined edition with appendices (English HTML)](report.en.html) · [Verification guide (Japanese)](README.en.md) · [Earlier numerical study](../claude_beta_star/README.md) · [Appendix index](../../APPENDICES.md)

## 1. Statement and the meaning of the endpoint

Consider the coefficient $`c_N=c_N(\infty,\beta)`$ defined by the finite sum in [§1 of the earlier report](../claude_beta_star/report.en.md). Write $n=N-1$. Let $`\beta_{\ast}`$ be the unique zero on $[0,0.23]$ of the function $K$ defined by the integral equation in §3.3 of that report. The following bounds are computer-assisted.

$$
 0.2298032773285294 < \beta_{\ast} < 0.2298032773285295 .
$$

$$
\boxed{
 0\le\beta\le\beta_{\ast},\quad N\ge3
 \ \Longrightarrow\ c_N(\infty,\beta)>\frac{(N-1)^{5\beta}}{32}>0 .
}
$$

For $`\beta_{\ast}<\beta\le0.23`$, every sufficiently large $N$ satisfies $`c_N<0`$. Thus the set of exponents $`\beta\ge0`$ for which some finite chain has a negative coefficient has infimum exactly $`\beta_{\ast}`$. The infimum itself lies outside the set. The argument requires no information about zeros for $`\beta>0.23`$. It makes no claim about the sign of the flux difference at a finite dephasing rate.

In particular, **if we enter the decimal $0.2298033$ exactly, positivity for every $N$ fails**. Section 8 gives an explicit counterexample. At the true zero, we obtain

$$
 \frac{c_N}{n^{1+\beta_{\ast}}}\longrightarrow0,\qquad
 c_N\sim C_{\ast} n^{5\beta_{\ast}},\qquad C_{\ast}>0 .
$$

With the normalization $`n^{1+\beta}`$ used in the original lemma, the uniform lower bound $1/770$ therefore cannot hold all the way to the endpoint. Dividing by $`n^{5\beta}`$ gives a uniform positive lower bound that includes the endpoint.

### Division of the proof

| Range | Method |
|---|---|
| $`2\le n\le1024`$ | [Integer inequalities for adjacent differences](small/README.en.md) |
| $`1024\le n\le 2^{34}`$ | [Piecewise constant subsolutions and supersolutions with interval bounds](blocks/README.en.md) |
| $`n\ge 2^{34}`$ | Uniform error estimates in §§2–7 below and the [proof for the continuum coefficient](root/README.en.md) |

The first two rows cover the entire real interval $`0\le\beta\le0.23`$ directly. For the last row, the key is to isolate the singular term at the exit as a square before taking the difference between the lattice sum and the integral. Monotonicity fixes the sign of the right-endpoint quadrature error. The first cell alone supplies the lower bound we need.

## 2. Variables and exact identities for the finite sum

### Starting formula

Site $1$ is the entrance and site $N$ is the exit. For $`1\le i,j\le n`$, set $`\tau_{ij}=|i-j|^{-\beta}`$ when $`i\ne j`$, and put $`b_i=(N-i)^{-\beta}`$, $`R=\sum_i b_i^2`$ and $`\pi_i=b_i^2/R`$. The earlier finite sum reads

$$
\begin{aligned}
 (\Lambda g)_i&=\sum_{j\ne i}\tau_{ij}^2(g_i-g_j),&
 \Lambda u&=\mathbf e_1-\pi,\quad \Lambda v=\mathbf1-n\pi,\\
 W^{\mathrm{orig}}_{ij}
 &=\tau_{ij}\sum_{\ell\ne i,j}^{n}(2\ell-i-j)\tau_{i\ell}\tau_{\ell j},\\
 c_N&=2\sum_{i<j}W^{\mathrm{orig}}_{ij}(u_i-u_j)(v_i-v_j)\\
 &\quad+\frac2R\sum_{i<j}(j-i)\tau_{ij} b_i b_j
 \{v_i-v_j+n(u_i-u_j)\}.
\end{aligned}
$$

We take this formula as our starting point. All indices range over $`1,\ldots,n`$. For $i<j$, the terms with $`i<\ell<j`$ cancel under $`\ell\mapsto i+j-\ell`$. The remaining sums on either side give the difference of two values of $`G_D`$ below.

### Coordinates measured from the exit

Throughout the rest of the proof, let $`0\le b=\beta\le0.23`$ and set

$$
 s=2b,\quad a=1-s,\quad t=1-b,\quad h=1/n,\quad
 X=X(x)=h\lceil x/h\rceil,\quad Y=X(y).
$$

Unless stated otherwise, all integrals are over the unit interval $(0,1]$. Extend the value at distance $p=N-i$ from the exit to the whole cell with $X=ph$. Write $`\mathcal Rg(x)=g(1-x)`$ for reflection. On the grid, use $`p\mapsto n+1-p`$, with the grid convention taking precedence on the null set of cell boundaries. Define

$$
 f=x^{-s},\quad f_h=X^{-s},\quad A=\int f=1/a,\quad A_h=\int f_h,\qquad
 k=|x-y|^{-s},\quad k_h=(\max\{h,|X-Y|\})^{-s}.
$$

Let $`L g=\int k(x,y)(g(x)-g(y))\,dy`$ and define $`L_h`$ analogously. Write $`m=\int k(x,y)\,dy=A(x^a+(1-x)^a)`$ and $`m_h=\int k_h(x,y)\,dy`$. Fix the additive constants by imposing zero mean and solve

$$
 Lz=f-A,\qquad L_h z_h=f_h-A_h.
$$

Since $`k,k_h\ge1`$, both operators are self-adjoint on the mean-zero subspace of $L^2$ and bounded below by $I$. Indeed, the quadratic form for the continuum operator is $`\frac12\iint k|g(x)-g(y)|^2`$, and the grid formula is analogous. The row integrals are bounded, so the operators are bounded as well. The solutions therefore exist and are unique. For $z(1)$, use the endpoint value given by $`m z=f-A+\int k z`$. Since $s<1/2$, the endpoint row also belongs to $L^2$.

Rescale the two solutions of the finite system by setting $`V_p=n^{1-s}v_{N-p},\ U_p=n^{2-s}u_{N-p}`$. Let $`\mathbf e_n`$ denote the indicator of the last cell. The earlier formula gives

$$
 L_h V=1-f_h/A_h,\qquad L_h U=n\mathbf e_n-f_h/A_h .
$$

Define $`b_h(p)=((n-p)h)^{-s}`$ for $p<n$ and $`b_h(n)=1`$. Then $`L_h(n\mathbf e_n)=n A_h\mathbf e_n-b_h`$, where $`b_h`$ is a permutation of $`f_h`$. Set $`\eta=b_h-\mathcal R f_h`$ and take the mean-zero solution of $`L_h d_h=\eta`$. Up to additive constants, we have

$$
 A_h V=-z_h,\qquad
 A_h(U-V)=n\mathbf e_n+\mathcal R z_h+d_h. \tag{1}
$$

The term $`d_h`$ accounts for a one-index shift in the distance measured from the entrance. Omitting it would invalidate the finite-grid identity.

### Weights and functionals

With $`d=|x-y|`$ and $`D=|X-Y|`$, define

$$
 W(x,y)=\frac{d^{-b}}t\left([(1-x)(1-y)]^t-(xy)^t\right),\quad
 E(x,y)=d^t(xy)^{-b},\quad T(x)=-W(x,1),\quad B=\int E(x,1)\,dx .
$$

Thus $T=x^t(1-x)^{-b}/t$ and $`B=\int x^{-b}(1-x)^t\,dx`$. Set $`E_h=D^t(XY)^{-b}`$. For $X<Y$, write

$$
 G_D(M)=h\sum_{j=1}^{M/h}(2jh+D)[jh(jh+D)]^{-b},\qquad
 W_h=D^{-b}\{G_D(1-Y)-G_D(X-h)\}.
$$

Extend $`W_h`$ by symmetry and set it to zero on the grid diagonal. Put $`T_h=-W_h(\,\cdot\,,1)`$ and $`B_h=\int E_h(x,1)\,dx`$. We have used the closed form in §2 of the earlier report. **Our sign convention takes the exit side as positive. To obtain $`W_h`$, negate the internal weight in that report and divide by $n^{2-3b}$.**

Define the functionals

$$
\begin{aligned}
 Q(g,j)&=\tfrac12\iint W(x,y)(g(x)-g(y))(j(x)-j(y))\,dx\,dy,\\
 \mathcal E(g)&=\int_{x<y} E(x,y)(g(x)-g(y))\,dx\,dy,\qquad
 \mathcal T(g)=\int T(x)(g(x)-g(1))\,dx .
\end{aligned}
$$

A subscript $h$ denotes the same expression with the grid weights. Since both $`W_h,W`$ change sign under reflection, symmetry gives $`Q_h(g,\mathcal R g)=Q(g,\mathcal Rg)=0`$. Substituting (1) and collecting the terms that multiply $`n\mathbf e_n`$ separately gives

$$
\begin{aligned}
 H_h:=\frac{A_h^2 c_N}{2 n^{1+b}}
 &=B_h+\mathcal T_h(z_h)+\mathcal E_h(2z_h-\mathcal Rz_h)
   -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h),\\
 H:=\frac{A^2 K(b)}2
 &=B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)-Q(z,z).
\end{aligned} \tag{2}
$$

The second line follows from §3.3 of the earlier report after substituting $`\varphi=-z/A`$ and changing to coordinates measured from the exit. So far we have made no assumption that the finite sums converge to the integral equation.

## 3. Isolating the singular part of the difference

From now on, assume $`h\le 2^{-34}`$. For any $`0\le u<1`$, the error in the right-endpoint sum satisfies

$$
 0\le\int(x^{-u}-X^{-u})\le h^{1-u}/(1-u). \tag{3}
$$

This follows by using $`X\le x+h`$ and translating the integral. Set $`\delta=f-f_h\ge0`$ and $`P=\delta/m`$. We will prove the decomposition

$$
 z=z_h+P+r,\qquad
 \|P\|_1\le h^a,\quad\|P\|_2\le4,\quad\|r\|_2\le40h^a. \tag{4}
$$

First, $`1\le A<2`$, $`m\ge A`$ and $`\|f\|_2=(1-2s)^{-1/2}<4`$. The solutions $`z,z_h`$ both have $L^2$ norm at most $4$. Each row of $k$ has $L^2$ norm bounded by $`\sqrt{2/(1-2s)}\le5`$. For $`k_h`$, including the same-cell contribution $h^{1-2s}$ to the squared norm still gives a norm of at most $6$.

Off the cell containing the row point, each row satisfies $`\int |k-k_h|\le 2Ah^a`$. To see this, consider a cell at grid distance $jh$ on either side. The actual distance varies over an interval of length $h$ between $(j-1)h$ and $(j+1)h$. The integrated absolute error is bounded by the difference between the integrals of $u^{-s}$ over $[(j-1)h,jh]$ and $[jh,(j+1)h]$. Indeed, split the integral at $jh$ and sum the two contributions. The bound then telescopes over the cells. The contribution from the cell containing the row point is at most $2^sAh^a$, giving $`\int|k-k_h|\le 8h^a`$ in total. Since the difference of the two values of $`z_h`$ vanishes within a cell, the row-integral estimate for symmetric kernels gives

$$
 \|(L-L_h)z_h\|_2\le 4Ah^a\|z_h\|_2\le32h^a .
$$

The remainder satisfies $`Lr=\int k(x,y)P(y)\,dy-(A-A_h)-(L-L_h)z_h`$. The first two terms on the right give the output of the integral operator with its mean subtracted. Its norm is at most $`5\|P\|_1`$. The absolute value of the mean of $r$ equals $`\int P`$, so the inverse bound yields (4).

Adding the projection onto constants to $`L_h`$ gives the sum of $I$ and the Laplacian with weights $`k_h-1\ge0`$. By the minimum principle the inverse has nonnegative entries. It is symmetric and every row sums to one. It therefore acts as a contraction on both $`L^1,L^\infty`$, and we obtain

$$
 \|z_h\|_\infty\le h^{-s},\qquad
 |z_h(x)|\le28\quad(x\ge1/2),\qquad
 |z_h-f_h/m|\le34 . \tag{5}
$$

For the second bound, use $`m_h z_h=f_h-A_h+\int k_h z_h`$ and $`m_h\ge1`$. The third follows from $`m z_h-f_h=(m-m_h)z_h-A_h+\int k_h z_h`$ and $`8h^{a-s}+2+6\cdot4\le34`$.

## 4. Estimates for the weights

Write $`\|M\|_{\mathrm{row}}=\sup_x\int |M(x,y)|\,dy`$. The continuum kernel satisfies

$$
 \|W\|_{\mathrm{row}}\le 2^b/t^2<2,\qquad
 \sup_x\|W(x,\cdot)\|_2\le \sqrt{2^s A}/t<2.5 .
$$

These bounds follow from $`|W|\le d^{-b}/t`$ and $`\sup_x\int d^{-s}dy=2^s A`$. We also have $`\|T\|_2\le\sqrt A/t<2`$. The coefficient functions of $`\mathcal E,\mathcal E_h`$ are bounded in absolute value by $x^{-b}/t$ and have $L^2$ norm at most 2. The form associated with a symmetric kernel is the difference between a diagonal multiplication term and an integral-operator term. Hence

$$
 |Q(g,j)|\le 2\|W\|_{\mathrm{row}}\|g\|_2\|j\|_2
 \le4\|g\|_2\|j\|_2 . \tag{6}
$$

We also need the estimates

$$
 \|W-W_h\|_{\mathrm{row}}\le25h^t,\quad
 \|T-T_h\|_1\le25h^t,\quad
 \iint|E-E_h|\le6h^t,\quad |B-B_h|\le3h^t. \tag{7}
$$

The summand in $`G_D`$ splits into an increasing term $`2u^t(u+D)^{-b}\le2`$ and a decreasing term $`D[u(u+D)]^{-b}\le u^{-b}`$. The error between the integral $[M(M+D)]^t/t$ and the right-endpoint sum is at most $(2+1/t)h^t$. By $`|u^t-v^t|\le |u-v|^t`$, after factoring $D^{-b}$ out of $`W_h`$ and $d^{-b}$ out of $W$, the two remaining expressions differ by at most $`(4+6/t)h^t\le12h^t`$ on distinct cells.

Off the row point's own cell, the row integral of $D^{-b}$ is at most $2^b/t$. Replacing $s$ by $b$ in the row comparison of §3 bounds the row integral of $`|D^{-b}-d^{-b}|`$ on distinct cells by $2h^t/t$. On the same cell, the integral of $d^{-b}$ is at most $2^b h^t/t$. The constant $`12\cdot2^b/t+(2+2^b)/t^2<25`$ therefore suffices, including for the endpoint row. For $E$, use $`|D^t-d^t|\le h^t`$ and (3) to obtain $3h^t/t^2$. For $B$, the bound is $2h^t/t$.

## 5. The term with a definite sign

Let $`w(x)=\int W(x,y)\,dy`$ and $`w_0=w(0)=B/t`$. We have $`|w|\le2`$ and

$$
 \left|\frac{w(x)}{m(x)^2}-\frac{w_0}{A^2}\right|\le\frac{12x^a}{A^2}. \tag{8}
$$

To verify (8), the change in $(1-x)^t$ and the term in $x^t$ contribute at most $`2\cdot 2^b x^t/t^2`$ together. For the remaining integral of the absolute difference between $`|x-y|^{-b}`$ and $y^{-b}$, split the range $y<x$ at $y=x/2$. This gives $2(2^b-1)x^t/t$ on that side. The contribution from $y>x$ is at most $x^t/t$. Now use $`1\le m/A\le1+x^a`$ and $`1-(1+u)^{-2}\le2u`$. The resulting constant is $`(2\cdot2^b+2(2^b-1)+1)/t^2+4<12`$, proving (8).

The quantity to isolate is

$$
 D_s(h)=\int(f^2-f_h^2)=\frac1{1-2s}-h\sum_{p=1}^n(ph)^{-2s}.
$$

The integrand is nonnegative, so retaining just the first cell gives a lower bound. Equation (3) gives the upper bound. Together they yield

$$
 \frac{2s}{1-2s}h^{1-2s}\le D_s(h)\le \frac{h^{1-2s}}{1-2s}. \tag{9}
$$

We claim that

$$
 \left|Q(z,z)-Q_h(z_h,z_h)-\frac{w_0}{A^2}D_s(h)\right|
 \le 3000 h^a . \tag{10}
$$

By (4) and (6), replacing $z$ by $`z_h+P`$ costs at most $`4\cdot40(4+4+4)h^a=1920h^a`$. The off-diagonal part of the difference $`Q(P,2z_h+P)`$ has absolute value at most $`\|P\|_1\cdot2.5\cdot12\le30h^a`$. The diagonal part is $`\int wP(2z_h+P)`$. By (5), replacing $`z_h`$ by $`f_h/m`$ costs at most $136h^a$ and leaves exactly

$$
 \int \frac{w}{m^2}(f^2-f_h^2)
$$

Since $`x^a(f^2-f_h^2)\le2x^{a-s}\delta\le2\delta`$, replacing the prefactor in the integral by its value at zero costs at most $24h^a$ by (8). Finally, (7) bounds the difference between $`Q(z_h,z_h)`$ and $`Q_h(z_h,z_h)`$ by $`2\cdot25\cdot4^2h^t\le800h^a`$. The sum of these errors is less than the right-hand side of (10).

## 6. The entrance shift and the linear terms

### Entrance shift

The function $`\eta`$ is nonnegative for $p<n$ and equals $1-h^{-s}$ on the last cell. Thus $`\|\eta\|_1\le2h^a`$. For $`x\le1/2`$ the mean value theorem gives $`|\eta|\le2h`$. By the contraction property from §3, $`\|d_h\|_1\le2h^a`$, and

$$
 d_h=\eta/m_h+v_0,\qquad
 \|v_0\|_2\le 6\|d_h\|_1\le12h^a .
$$

From (5) we obtain $`\int|\eta z_h|\le(2\cdot4+2\cdot28)h^a`$. Applying (6) and separating the diagonal and off-diagonal terms gives

$$
 |Q(z_h,d_h)|\le(4\cdot4\cdot12+2\cdot64+2.5\cdot4\cdot2)h^a=340h^a .
$$

We need the grid form $`Q_h`$, so we must also account for the change of kernel. Since $`\|d_h\|_2\le\|\eta\|_2\le 2\|f_h\|_2\le8`$, (7) bounds the difference by $1600h^t$. For $`\mathcal E_h`$ we obtain $`|\mathcal E_h(d_h)|\le[24+(2/t+4)/t]h^a<34h^a`$. These three contributions sum to at most $400h^a+1600h^t$.

### Endpoint value

Subtracting the equations for the endpoint rows gives

$$
 A(z(1)-z_h(1))=A_h-A+\int k(1,y)(z-z_h)(y)\,dy
 +\int (k(1,y)-k_h(1,y))(z_h(y)-z_h(1))\,dy .
$$

For two functions monotone in opposite directions on the unit interval, the integral of their product is at most the product of their integrals. To see this, integrate the product of their differences at two points. In particular, $`\delta(y)\le y^{-s}-(y+h)^{-s}`$. The right-hand side is decreasing and has integral at most $Ah^a$, so $`\int(1-y)^{-s}P(y)\,dy\le Ah^a`$. The first integral in the endpoint identity is therefore bounded in absolute value by $`(2+4\cdot40)h^a`$.

For the last integral, the pointwise kernel difference on $`y\le1/2`$ is bounded by $2h$. On the remaining half, the integrated absolute difference is at most $Ah^a$. The same cell contributes $(A-1)h^a$, and the difference between the left-endpoint sum and the integral on the other cells is at most $h^a$. The last integral is thus bounded in absolute value by $`[2(4+28)+2\cdot56]h^a`$. It follows that $`|z(1)-z_h(1)|\le340h^a`$. The same argument with opposite monotonicities gives $`\int TP\le Ah^a/t`$. Together with (4), (5) and (7), this yields

$$
 |\mathcal T(z)-\mathcal T_h(z_h)|
 \le800h^a+50h^{1-3b}. \tag{11}
$$

### Exit term

Since $`x^{-b}\delta\le x^{-3b}-X^{-3b}`$, (3) gives $`\int x^{-b}\delta\le h^{1-3b}/(1-3b)`$. The same estimate holds for the reflected term by the monotone majorant above. Indeed, $`\int x^{-b}(\mathcal R\delta)\le Ah^a/t`$ and $`1/(at)\le1/(1-3b)`$. Equations (4) and (7) then give

$$
\begin{aligned}
 &|\mathcal E(2z-\mathcal R z)-\mathcal E_h(2z_h-\mathcal R z_h)|\\
 &\qquad\le240h^a+\left(\frac{3}{t(1-3b)}+18\right)h^{1-3b}
 \le240h^a+31h^{1-3b}.
\end{aligned} \tag{12}
$$

### Combined estimate

Combining (2), (7) and (10)–(12) gives the uniform bound

$$
\boxed{
 \left|H_h-H-\frac{w_0}{A^2}D_s(h)\right|
 \le 6500h^a+100h^{1-3b}.
} \tag{13}
$$

The constant $18$ in (12) comes from two facts. By symmetry, the integral of $`|E-E_h|`$ over $x<y$ is half the full integral, and the difference between the values of $`2z_h-\mathcal Rz_h`$ at two points is at most $6h^{-s}$. In (13) we used $`h^t\le h^a`$. The two sums of coefficients are bounded respectively by $3000+400+1600+800+240+3=6043$ and $50+31=81$. This estimate is independent of the formal asymptotic expansion in the earlier report.

## 7. A uniform bound up to and including the zero

We use the following results from the [proof and computational records for the continuum coefficient](root/README.en.md).

- On $[0,0.22]$, we have $K>0.54$.
- On $[0.22,0.23]$, we have $K'<-28$.
- At the left endpoint of the enclosure in §1, $K>0$. At the right endpoint, $K<0$.

The zero is therefore unique in the stated range, and $`b\le\beta_{\ast}`$ implies $`H\ge0`$. Assume $`n\ge2^{34}`$ and consider two cases.

**Case 1.** For $`0\le b\le0.21`$, we have $H>0.27$. The right-hand side of (13) is bounded by $6500/2^{19}+100/2^{12}<0.04$. Hence $`H_h>0.23`$.

**Case 2.** For $`0.21\le b\le\beta_{\ast}`$, we have $`w_0=\int y^{-b}(1-y)^t\,dy/t\ge1/(t^2(t+1))`$ because $`(1-y)^t\ge1-y`$. Thus (9) gives

$$
 \frac{w_0}{A^2}\frac{D_s(h)}{h^{1-2s}}
 \ \ge\ \frac{0.54^2}{0.79^2\cdot1.79}\frac{0.84}{0.16}>1.35 .
$$

Dividing the error in (13) by the same factor $h^{1-2s}$ gives

$$
 6500h^s+100h^b\le 6500/2^{14}+100/2^7<1.18 .
$$

Consequently, $`H_h>H+0.17h^{1-2s}`$. **Strict positivity persists even at the endpoint where $H=0$.** Since $`A_h<2`$, combining both cases gives

$$
 \boxed{\quad n\ge2^{34},\quad 0\le\beta\le\beta_{\ast}
 \quad\Longrightarrow\quad c_N(\infty,\beta)>0.085\,n^{5\beta}.\quad}
$$

For the remaining sizes, both proofs in the table in §1 give $`c_N/n^{1+\beta}>1/32`$. Each verifies inequalities over a closed interval of $`\beta`$, and adjacent ranges of $n$ overlap at their endpoints. Since $`1+\beta>5\beta`$ and $0.085>1/32$, this proves the claim for every $`N\ge3`$.

## 8. A counterexample for the rounded value and asymptotics at criticality

For $`0\le b\le0.23`$, equations (3), (9) and (13) imply $`c_N/n^{1+b}\to K(b)`$. Thus at each fixed $`\beta_{\ast}<b\le0.23`$ the coefficient is negative for all sufficiently large $N$.

In particular, at $b=0.2298033$ the [root verification record](root/results.txt) gives $`K<-1.9\cdot10^{-6}`$. Taking $n=2^{400}$, we obtain from (9) and (13)

$$
 H_h<-9.5\cdot10^{-7}
       +25\cdot2^{-32}+6500\cdot2^{-216}+100\cdot2^{-124}<0 .
$$

Thus **$N=2^{400}+1$ is a counterexample for the rounded decimal**. This calculation leaves the first $N$ with a negative coefficient undetermined.

Finally, for $0<u<1$ let

$$
 Z(u)=\sum_{j=1}^{\infty}\left(\int_{j-1}^j x^{-u}\,dx-j^{-u}\right)
$$

Every term is positive, and for $`j\ge2`$ it is at most $(j-1)^{-u}-j^{-u}$. The series therefore converges, with a remainder bounded by $n^{-u}$ after $n$ terms. The quantity $`D_s(h)/h^{1-2s}`$ is the partial sum of $Z(2s)$ through term $n$. At $`\beta=\beta_{\ast}`$, equation (13) therefore gives

$$
 c_N\sim C_{\ast} n^{5\beta_{\ast}},\qquad
 C_{\ast}=\left.\frac{2w_0}{A^4}Z(4\beta)\right|_{\beta=\beta_{\ast}}>0 .
$$

This representation requires neither analytic continuation of the zeta function nor the three-term asymptotic formula proposed in the earlier report.

## 9. Corollary on the divergence of the first size with a negative coefficient

Define $`N_c(\beta)=\min\{N\ge3:c_N(\infty,\beta)<0\}`$. By the results above this minimum is finite for $`\beta_{\ast}<\beta\le0.23`$. As $`\beta\downarrow\beta_{\ast}`$, we have

$$
 \boxed{\displaystyle
 N_c(\beta)\sim
 \left(\frac{C_{\ast}}{-K'(\beta_{\ast})\,(\beta-\beta_{\ast})}\right)^{1/(1-4\beta_{\ast})}.}
$$

To prove this, on $[0.22,0.23]$ let $p(b)=1-4b$ and $`C(b)=2w_0 Z(4b)/A^4`$. The remainder bound for the series in §8 shows that $C$ is continuous and positive. Equations (3) and (13), together with $`A_h\ge1`$, give the following expansion uniformly on this closed interval.

$$
 c_N/n^{1+b}=K(b)+n^{-p(b)}(C(b)+o(1)).
$$

The error from replacing $`A_h`$ is $O(n^{-a})$, the error from (13) is $O(n^{-(1-3b)})$, and truncating the series contributes $O(n^{-1})$. All three terms are of smaller order than $n^{-p(b)}$.

For each finite $N$, the coefficient $`c_N`$ depends continuously on $b$ because the matrix defining it is invertible on the mean-zero subspace. We have already proved $`c_N(\beta_{\ast})>0`$. Hence any finite set of chain lengths has simultaneously positive coefficients in some neighborhood of $`\beta_{\ast}`$. It follows that $`m=N_c(b)-1\to\infty`$. Apply the uniform expansion at the first negative index $n=m$ and at the preceding index $n=m-1$ to obtain

$$
 C(b)+o(1)<-K(b)m^{p(b)},\qquad
 -K(b)(m-1)^{p(b)}\le C(b)+o(1).
$$

Thus $`-K(b)m^{p(b)}\to C_{\ast}`$. Since $`K'(\beta_{\ast})<0`$ and $`1/p(b)-1/p(\beta_{\ast})=O(b-\beta_{\ast})`$, the limit $`(b-\beta_{\ast})\log(b-\beta_{\ast})\to0`$ gives the claimed asymptotic equivalence. The argument requires no monotonicity in $N$.

The [interval bounds for the constants](root/critical_results.txt) give

$$
\begin{aligned}
 2.117515282630 &< C_{\ast} < 2.117515282631,\\
 12.378245919727 &< 1/(1-4\beta_{\ast}) < 12.378245919728,\\
 0.02508716808 &< C_{\ast}/(-K'(\beta_{\ast})) < 0.02508716814 .
\end{aligned}
$$

The equivalence describes the limit as the exponent approaches $`\beta_{\ast}`$ from above. It does not determine the integer $`N_c`$ at an arbitrary distance from the threshold.
