# Extending the initial power law farther from the origin

**English** · [日本語](extend.md) · [Appendix index](../../../APPENDICES.md) · [Offline HTML](../report.en.html) · [Latest theorem](../../ratio_current/README.en.md)

Combining the [origin theorem](README.en.md) and [right endpoint lemma](tail.en.md) extends the range of (1) of the origin theorem as follows. The endpoint lemma is independent of the conclusion of the origin theorem. It requires only intermediate estimates for general profiles such as monotonicity of $`T`$.

|Exponent $`b`$|Length $`R`$|Coefficient $`c`$|
|---|---|---|
|$`[0.227,0.230]`$|$`2^{-18}`$|$`1.63`$|
|$`[0.228,0.230]`$|$`9/2^{20}`$|$`1.15`$|
|$`[0.2296,0.230]`$|$`2^{-16}`$|$`2.17`$|

If $`\alpha=b`$ almost everywhere on $`(0,r)`$ and $`0<r\le R`$, then for every admissible exponent on $`(r,1)`$,

$$
 S_F(r)<-c\,\frac{I}{A^2}\,rF(r)^4 .
$$

Thus in [§1 of the origin theorem](README.en.md) we may replace $`R`$ by the tabulated values. In particular, at $`b=b_{\ast}`$, if a competitor exists we can choose the required additional positive-height stationary point among profiles whose exponent on $`(0,2^{-16})`$ is $`b_{\ast}`$ and on $`(0.998,1)`$ is $`0`$.

## 1. Integral and row constants

Use the equation numbers and notation of the [proof at the origin](README.en.md) with $`r\le\varepsilon^2=R,\ \varepsilon\le1/256`$. Set $`M=F(r),\ q_j=1/(1-0.230j),\ J=\int yP(y)dy`$. On $`[0,r]`$ denote the integral of $`P`$ by $`p`$. Sections 1–2 of the [right endpoint proof](tail.en.md) and §3 of the [integral estimates](../slope/README.en.md) used there give

$$
 \|z\|_2\le2.332,\quad \|Z\|_2\le2.5,\quad \|\lambda\|_2\le8.04,\quad
 I<1.122,\qquad J\le1/1.54<0.65.
$$

**Primal solution.** The four error coefficients $`18,25,34,52`$ in (4) can be reduced to $`9,16,21,30`$ respectively. Indeed $`3.54\|Z\|_2<9`$. Also $`m(1-x)Z(1-x)=P(1-x)-1+\langle K_{1-x}-K_1,Z\rangle`$ gives $`\varepsilon+6.13\|Z\|_2<16`$. The third estimate follows from $`\sqrt r|z(r)|\le2.332`$, giving $`(7.08+q_2)2.332<21`$, and the last is $`9+21`$. Hence $`\|Z\|_{L^2(0,r)}\le3.66\sqrt r M^2`$ and the factor $`400`$ in (5) reduces to $`2\cdot3.66\cdot8.04<59`$.

**Adjoint solution.** By $`r^{0.77}\le\varepsilon/16`$ we may replace $`I-24\varepsilon`$ in the first line of (6) with $`I-24\varepsilon/16`$. For $`y<r`$ bound each absolute row integral by $`2\cdot1.3q_1 r^{0.77}`$. The remaining error coefficient is

$$
 21\cdot1.122+1.3\sqrt{2q_2}\cdot2.5+4\varepsilon<30
$$

Thus in the second line of (6) replace $`1-50\varepsilon`$ by $`(1-3\varepsilon)(1-2\varepsilon)\ge1-5\varepsilon`$ and $`85`$ by $`30`$.

For $`\langle e,2z-\mathcal Rz\rangle`$ the error coefficient apart from $`I(M^2-1)`$ is

$$
 9\cdot1.122+2\cdot0.65\cdot1.4\cdot2.5+1.01\cdot1.3\cdot2.5<18
$$

In the column integral at fixed $`v>1-r`$ we used $`F(v)\le1.01`$. Also $`T(x)\le1.01\cdot1.3 r^{0.77}\le0.1\varepsilon`$ and $`F(1-x)\le1+\varepsilon^2`$. Consequently in (7) replace $`1-52\varepsilon`$ by $`(1-5\varepsilon)(1-2\varepsilon)\ge1-7\varepsilon`$. For $`600`$ the estimate

$$
 0.1+\varepsilon+2\cdot30+18+1.21\cdot12.5+6.13\cdot8.04<143
$$

allows the replacement $`143`$.

**Three directions.** Bound the errors of (8) in units of $`\varepsilon M^2`$.
For $`d=x`$ the coefficient is $`2q_2(16+3.66^2)+30\varepsilon<110`$.
For $`w=x`$ we obtain $`2q_2(16+3.66^2)\varepsilon^2+20\varepsilon+16q_2\varepsilon^2<1`$. For $`t=x`$, the integral multiplying $`-R_0`$ is bounded using $`Z(y)\le5`$ ($`y\ge1/2-r`$) and $`\|Z\|_2\le2.5`$ by $`(50q_1+2.4\cdot2.5^2)x<80x`$. Including the remaining terms gives

$$
 80\varepsilon+2\cdot2.4\cdot2.5+0.65(2\cdot9+2\cdot30)+4q_2\varepsilon<64 .
$$

Thus in (8) replace $`400`$, by virtue of $`\varepsilon+110+1+64<176`$, with $`176`$.

## 2. Integral ratio and one-variable verification

Take $`t=1/M`$ from now on. By (2) of the [right endpoint proof](tail.en.md),

$$
 I\ge B+\tfrac12\int(F-1)\ge\tfrac12+\tfrac32\int(F-1).
$$

Set $`\xi(t)=\min(t/(1+t),1/3)`$. As in §5 of the origin proof, $`\int(F-1)\ge(A-1-p)/(M+1)`$, and nonnegativity gives $`\int(F-1)\ge(A-1-p)\xi(t)`$. Thus

$$
 v=1/I\le V(t,A)=\frac{1}{(1-2\varepsilon)(1/2+(3/2)(A-1)\xi(t))},\qquad
 J/I\le j(t,A)=\min(1,0.65 V(t,A)).
$$

Both $`A V(t,A)`$ and $`A j(t,A)`$ are nondecreasing in $`A`$. Indeed the derivative of $`A V`$ has the sign of $`1/2-(3/2)\xi(t)\ge0`$.

With all these changes the right-hand side of (9) is bounded above by

$$
 \begin{aligned}
 &-4(1-7\varepsilon)\left(\frac1{1-4b}-q_2\right)
 +6q_3 A t j\\
 &\quad+2q_2 A[A t^2+(1+1.21V(A-1))(1-t^2)]\\
 &\quad+q_1 A^2 t[V t^2+2j(2(1-t^2)-1/A)_+]\\
 &\quad+\varepsilon V[176 q_1 A^2t+2q_2 A(143+59A)].
 \end{aligned}
$$

Again we may increase $`A`$ to $`1+0.852(1-t^{12/5})+2\varepsilon`$. With $`t=u^5`$ split $`u`$ into 4,096 equal parts and choose endpoints as in the [origin check](check.py). For the additional $`\xi(t)`$ use the left endpoint. The [rational check on all intervals](extend.py) and [output](extend.txt) give every upper bound strictly below $`-c`$.

~~~sh
python -B generalN/ratio_peak/stationary/extend.py
~~~
