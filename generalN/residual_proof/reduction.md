# Reducing the unresolved band to bounds on two sequences

**English** · [日本語](../../ja/generalN/residual_proof/reduction.md) · [Project overview](../../README.md)

This appendix gives **sufficient conditions** for covering the unresolved band. Define two sequences $`P_n`$ and $`Q_m`$. Neither contains a continuous gradient variable. Each term can be estimated using finite matrices and sums.

$$
\begin{array}{lll}
\text{Condition I} & P_n\le 2.58 & (n\ge3516),\\
\text{Condition II} & Q_m\le 2.18 & (m\ge5000).
\end{array}
$$

If both conditions hold, then for all $`N\ge14,\ a>0`$ we have $`\Delta F/a\ge .01`$. We also prove

$$
 \limsup_{n\to\infty}P_n<1.63,\qquad
 \limsup_{m\to\infty}Q_m<1.62
$$

Hence each inequality can fail at only finitely many indices. **We have not shown that these sets are empty.** In particular, one index in Condition II can correspond to infinitely many chain lengths, so this does not imply that only finitely many physical parameter pairs remain open.

## 1  A sequence using the whole chain

In the decomposition removing just one direction from [§2 of the joint limit proof](joint.md), set

$$
 R_f=M_f-1.778C/n,\quad R_e=M_e,\quad
 R_d=a(V_d-\alpha_n C),\quad R_v=a(V_v-1.5\alpha_n C).
$$

Here $`V_s`$ denotes the position commutators in [§2 of the small-gradient proof](small.md) and $`\alpha_n=1/(2R_n)`$. The even representatives $`M_e,M_f`$ are given in §3 of the same appendix. Put $z=6.4/n$ and evaluate the following right-hand side once at gradient $z$.

$$
 P_n=\frac{\|R_f(z)\|_F\|R_v(z)\|_F+
            \|R_e(z)\|_F\|R_d(z)\|_F/2}{z}.
$$

For even sources the constant and linear terms of $`R_s`$ are orthogonal by reflection. For odd sources $`R_s`$ has zero constant term. Hence for $`0<a\le z`$ we have $`|\rho|/a\le P_n`$. Since $`m_1(n)>2.60`$, Condition I covers this range. Solving the two commutator equations in rational arithmetic gives all matrices without evaluating eigenvectors.

Using the norms directly before polarizing the projection in (3) of the joint limit proof gives

$$
 \limsup P_n\le
 .481\sqrt{.555^2+6.4^2\cdot.594^2/3}
 +.109\sqrt{1.155^2+6.4^2\cdot1.294^2/3}<1.63 .
$$

## 2  A sequence using only edge corrections

In the remaining band suppose $`an>6.4`$. For $`m=\lfloor 3.2/a\rfloor`$ we have

$$
 m\ge5000,\quad n\ge 2m,\qquad 3.199<3.2m/(m+1)<am\le 3.2 .
$$

Use the notation of [§§1–2 of the edge corrections](edge.md). The candidates of width $m$, denoted by $`H_s`$, are specified below. Section 4 defines $`u_s,t_s,y_s`$ to satisfy the bounds of §2 of that appendix. Use the same formula to form $`x_s`$. We apply the triangle inequality without assuming signs for the inner products. Set $k=.305$ and evaluate all of $`w,l_s,j_s,g`$ on the right at $n=2m$.

$$
 \begin{aligned}
 X_s&=k x_s+l_s+\mathbf1_{\mathrm{even}}(w+g),\\
 Y_s&=\sqrt2\,k\,y_s+j_s,\qquad
 Z_s=\sqrt{mX_s^2+3.2^2Y_s^2/m},\\
 Q_m&=(Z_f Z_v+Z_e Z_d/2)/3.199 .
 \end{aligned}
$$

For the even sources $f,e$ use the one-sided matrices for $d,b$ respectively and the even formula for $`j_s`$. The gradient- and size-dependent correction bounds do not increase for $`n\ge 2m`$. Orthogonality by reflection gives $`\sqrt m\|R_s\|_F\le Z_s`$. In this section $`R_s`$ denotes the residual with two directions removed. Hence

$$
 |\Delta F/a-M(n)|\le (Z_fZ_v+Z_eZ_d/2)/(am)\le Q_m.
$$

Here $`M(n)>2.19`$. Condition II would therefore imply the conclusion with no upper limit on chain length.

## 3  Specifying the candidates

Apply [§1 of the edge taper](taper.md) with width $m$ and coefficient $`\alpha_m=1/(2R_m)`$. Write $`U_b=A,\ U_d=B/R_m`$ and put $`T_s=F(U_s-J)F`$. Use the coefficient of $J$ equal to $`\alpha_m`$ as well. For each $s=b,d$ define

$$
 H_s^0=T_s/\alpha_m,\qquad
 z_i=[C_m,H_s^0]_{ii}/2,\qquad
 H_s=H_s^0+Y\left(\left(\sum_{i\le j}z_i\right)_{j=1}^{m-1}\right),
 \qquad H_v=H_d+H_b/2 .
$$

Since $Y$ uses its argument as the superdiagonal sequence, $`\operatorname{diag}[C_m,H_s]=0`$ holds exactly. All these matrices are rational and depend only on $m$.

Consider the half-line matrices $`A_s=D^s+[C,H_s],\ B_s=[X,H_s+Y(w^s)]`$ of the [edge corrections](edge.md). Here $`D_s,Y_s^{\circ}`$ denote the angular functions $`D_s,Y_s`$ in [§1 of the joint limit proof](joint.md). Write $`\alpha_\infty=1/(2\zeta(2))`$ and use subscript $0$ for the first $m$ sites. Then

$$
 \begin{aligned}
 \sqrt m\|A_{s,0}\|_F&\longrightarrow
      2\|D_s\|_2/(\sqrt3\,\alpha_\infty),\qquad
 \sqrt m\|A_s-A_{s,0}\|_F\longrightarrow0,\\
 \|B_{s,0}\|_F/\sqrt m&\longrightarrow
      \|Y_s^{\circ}\|_2/(\sqrt5\,\alpha_\infty).
 \end{aligned}\tag{1}
$$

To see the connection, take the taper lemma’s $E$ divided by $`\alpha_m`$ and add $`[C,Y(w^s)]`$. The off-diagonal part agrees with $`D^s`$. The diagonal vanishes for $d$, while for $b$ only the first entry $`2(\zeta(2)-R_m)`$ remains. Indeed, for $`i\ge1`$ we have $`w_i^d-w_{i-1}^d=p_i-i^{-2}`$ and $`w_i^b-w_{i-1}^b=p_i-\zeta(2)\mathbf1_{i=1}`$, where $`p_i=\sum_{r\ge i}r^{-3}`$. Thus $`A_s`$ is the off-diagonal part of $`\mathcal R/\alpha_m`$ after an adjacent-diagonal correction. The correction cancels the diagonal except at the first entry for $b$, where an $O(1/m)$ term remains. A linear combination leaves half that exception for $v$.

In detail, the combined adjacent sequence is $`w_j^s+\sum_{i\le j}z_i`$, taking $`z_i`$ to vanish for $`i>m`$. For $`j<m`$ it differs from the cumulative sum of half the diagonal of $`\mathcal R/\alpha_m`$ by only $O(1/m)$. For $`j\ge m`$ we have $`\sum z_i=0`$, leaving just $`w_j^s`$. Since the symbol $`D_s`$ of [matrix limit (4)](symbols.md) has mean zero, $`\|\operatorname{diag}\mathcal R\|_2=o(m^{-1/2})`$ and the 2-norm of the first differences of the combined sequence is also $`o(m^{-1/2})`$. The sequence itself is uniformly $o(1)$ inside and $O(1/j)$ outside, so its 2-norm is $`o(\sqrt m)`$. Together with (13) of the [even-component lemma](Z_bounds.md), this makes the correction negligible in (1). The exterior estimate of the taper lemma bounds the half-line sum directly. Thus (4) and (8) of the matrix limits give (1). For $v$ combine approximations before taking the norm.

## 4  Replacing infinite sums with finite sums

Put $`u_s=\|A_{s,0}\|_F,\ y_s=\|B_{s,0}\|_F+2b_s/\sqrt{m-1}`$. For $`t_s`$ sum directly up to $`K_0=2m`$. For the remaining $`i\le m,\ j>K_0`$ use the coefficients $`a_{ki},\gamma,b_s`$ of [§3 of the edge corrections](edge.md). For $`k,l=0,\ldots,m+1`$ define

$$
 W_{kl}=\sum_{j>K_0}\frac1{(j-k)(j-l)}
 =\begin{cases}
 \zeta(2)-\sum_{r=1}^{K_0-k}r^{-2}& k=l,\\
 (H_{K_0-k}-H_{K_0-l})/(l-k)& k\ne l .
 \end{cases}
$$

Here $`H_j`$ denotes the harmonic number. The second identity follows by partial fractions. With $`L=K_0-m-1`$ set

$$
 \begin{aligned}
 U_s^{\rm tail}&=
 \sqrt{\sum_{i=1}^m\sum_{k,l=0}^{m+1}a_{ki}W_{kl}a_{li}}
 +\frac{\sqrt m(\gamma+2b_s)}{\sqrt{3L^3}},\\
 t_s^2&=2\sum_{i\le m<j\le K_0}|(A_s)_{ij}|^2
       +2(U_s^{\rm tail})^2+c_s^2/m^2 .
 \end{aligned}
$$

The square root is the exact norm of the rectangular part of $`\sum_k a_{ki}/(j-k)`$. The second term bounds the remainder and is $O(1/m)$. Thus $`t_s`$ gives the required upper bound, and (1) with the triangle inequality preserves $`\sqrt m\,t_s\to0`$. These calculations require only rationals, $`\zeta(2),\zeta(3)`$ and square roots.

## 5  Upper limits of the sequences

By (1) and the formula for $`x_s`$ in [§2 of the edge corrections](edge.md), the limit of $`\sqrt m\,x_s`$ equals $`\sqrt{8/3}\|D_s\|_2/\alpha_\infty`$. We have $`\sqrt m\,w\to 5.4k`$. The quantities $`l_s,g`$ tend to zero when multiplied by $`\sqrt m`$, and $`j_s`$ tends to zero when divided by $`\sqrt m`$. Thus with $`c=k/\alpha_\infty<.305\cdot 2\cdot1.645`$,

$$
 \lim Z_s=
 \sqrt{\left(c\sqrt{8/3}\,\|D_s\|_2+\mathbf1_{\mathrm{even}}\,5.4k\right)^2
       +3.2^2 c^2(2/5)\|Y_s^{\circ}\|_2^2}.
$$

Substituting the integral bounds gives, in the order $f,v,e,d$, values strictly below $`2.558,\ 1.147,\ 4.493,\ .978`$. Hence

$$
 \limsup Q_m <(2.558\cdot1.147+4.493\cdot .978/2)/3.199 < 1.62.
$$

Proving both conditions requires effective bounds on these convergence errors or direct uniform bounds on the sequences. A violation at a particular index would not by itself imply $`\Delta F\le0`$.
