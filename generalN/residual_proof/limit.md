# Upper bounds on integrals of squared limiting functions

**English** · [日本語](../../ja/generalN/residual_proof/limit.md) · [Project overview](../../README.md)

## 1  Notation and results

Let $`\theta`$ be uniform on $`[0,\pi]`$ and let $`\|\cdot\|_2`$ denote the norm for this probability measure.

$$
 c=\cos\theta,\quad \lambda=-\log(2-2c),\quad
 R=\pi^2/6,\quad \alpha=1/(2R),\quad \phi(y)=\frac{y}{1-e^{-y}} .
$$

Let $`\lambda'`$ be an independent copy of $`\lambda`$ and define

$$
 q=\exp\mathbb E_{\lambda'}\log\phi(\lambda-\lambda'),\qquad
 h=\mathbb E_{\lambda'} H(\lambda-\lambda'),\qquad
 H(y)=\frac1y-\frac1{e^y-1}
$$

At the origin $`\phi(0)=1,\ H(0)=1/2`$. We use the following functions.

$$
\begin{gathered}
 K_b=(1+c)/q,\qquad K_d=(1+c)q/R,\\
 V_b=(c+(1+c)h)/q,\qquad V_d=(c-(1+c)h)q/R,\\
 D(\theta)=\sum_{r\ge1}\frac{\sin(r\theta)}{r^2},\qquad
 S=2\alpha\cot(\theta/2)D(\theta),\qquad
 Q=2S-\alpha\lambda^2.
\end{gathered}
$$

**Lemma.** The following seven upper bounds hold. Decimals denote exact rationals.

| Function | Strict upper bound on $`\|\cdot\|_2`$ |
|---|---:|
| $`S-K_b`$ | 1.33 |
| $`S-K_d`$ | 0.55 |
| $`\tfrac32S-K_d-\tfrac12 K_b`$ | 0.38 |
| $`V_b-\alpha\lambda`$ | 1.18 |
| $`V_d-\alpha\lambda`$ | 0.22 |
| $`\tfrac12V_b+V_d-\tfrac32\alpha\lambda`$ | 0.49 |
| $Q$ | 2.50 |

The accompanying `limit.py` rounds both bounds of each integral outward and verifies the table. This lemma concerns the limiting functions themselves. Application to finite-dimensional quantities requires a separate convergence proof.

## 2  Fourier representation and derivatives

By $`\cot(\theta/2)\sin(r\theta)=1+2\sum_{k=1}^{r-1}\cos(k\theta)+\cos(r\theta)`$ we have

$$
 S=1+2\alpha\sum_{k\ge1}
 \left(2\sum_{r\ge k}r^{-2}-k^{-2}\right)\cos(k\theta).
$$

This identity holds in $`L^2`$. Indeed, truncating $D$ on the left after term $m$ changes the coefficients on the right. For $`k\le m`$ the differences are $O(1/m)$ and for $`k>m`$ they are $O(1/k)$. The sum of their squares tends to zero. The left side also converges pointwise for $`\theta>0`$.

We have $`D(\theta)=\operatorname{Im}\operatorname{Li}_2(e^{i\theta})`$ and, for $`0<\theta\le\pi`$,

$$
 D'(\theta)=-\log(2\sin(\theta/2))=\lambda/2 .
$$

This follows by taking the real part of $`\sum_{j\ge1} e^{ij\theta}/j`$. The series converges uniformly on closed intervals away from the origin. The Fourier coefficients also give $`\mathbb E\lambda=0,\ \mathbb E\lambda^2=2R`$.

Put $`L(y)=\log\phi(y)=-\log\int_0^1 e^{-sy}\,ds`$. Then $L'=H$ is the mean on $`[0,1]`$ under the density proportional to $`e^{-sy}`$ of the variable $s$, while $H'$ is the negative variance and $H''$ the third central moment. Thus

$$
 0\le H\le1,\qquad -1/4\le L''=H'\le0,\qquad |H''|\le1/4.
$$

The last inequality uses $`|s-\mathbb E s|^3\le |s-\mathbb E s|^2`$. In particular $q$ is nondecreasing in $`\lambda`$ and $h$ is nonincreasing.

## 3  Endpoint estimates

Set $`t=\theta/\pi,\ J=40,\ \epsilon=2^{-J}`$. For $`0<t<\epsilon`$ let $`u=1+\log(1/t)`$, so that $`0\le\lambda\le 2\log(1/t)`$. Concavity and the second derivative bounds above give

$$
 L(\lambda)-R/4\le\log q\le L(\lambda).
$$

Hence $`1/2\le q\le1+\lambda\le2u`$. Also $`0\le D(\theta)\le \theta u`$ and $`\cot(\theta/2)\le2/\theta`$ imply $`0\le S\le4\alpha u`$. Together with $`R>1,\ \alpha<1/2,\ 0\le h\le1`$ these bound the absolute values of all seven functions by $`12u^2`$. Thus the contribution to the outer integral of the square from $`[0,\epsilon]`$, writing $`U=1+J\log2`$, satisfies the following bound.

$$
 144\epsilon(U^4+4U^3+12U^2+24U+24)
$$

The same estimate applies to each function.

In the outer integral take $`t\ge\epsilon`$ and denote the inner variable by $t'$. If $`0<t'<\epsilon`$ then $`\lambda'\ge\lambda\ge-\log4`$. By $`|L(\lambda-\lambda')|\le\lambda'+\log4`$, omitting this interval in the inner integral gives errors for $`\log q`$ of at most $`\epsilon(2J+4)`$ and for $h$ of at most $`\epsilon`$.

## 4  Verifying the remaining intervals

In $`[\epsilon,1]`$ divide each interval $`[2^{-j},2^{1-j}]`$ into
$`\max(1,\lfloor m/2^{\lfloor(j-1)/2\rfloor}\rfloor)`$ equal parts. The inner integral uses $m=64$ for 280 intervals and the outer integral $m=4096$ for 16396 intervals. All partition points are dyadic rationals represented exactly by the program.

**Inner integral.** On each interval $`[a,b]`$ use the mean of $`\lambda'`$ given by

$$
 \overline\lambda_{ab}=\frac{2(D(\pi b)-D(\pi a))}{\pi(b-a)}
$$

Approximate the integrals of $`L(\lambda-\lambda')`$ and $`H(\lambda-\lambda')`$ by their respective values at $`\lambda'=\overline\lambda_{ab}`$ multiplied by $(b-a)$. The first-order Taylor term averages to zero. The variance of $`\lambda'`$ in the interval is at most the squared range times $1/4$, so by the second derivative bounds the error in each integral has the following upper bound.

$$
 (b-a)\big(\lambda(\pi a)-\lambda(\pi b)\big)^2/32
$$

The program sums these errors and adds the inner error from §3 to produce an interval. For arguments containing the origin it avoids division by using $`|L'|\le1,\ |H'|\le1/4`$.

**Outer integral.** Evaluate $`q,h,c,\lambda,\cot(\theta/2)`$ at both endpoints and enclose their values throughout the interval by monotonicity. For $D$ the two endpoints suffice if $`\lambda`$ keeps its sign. If its sign is uncertain, use the derivative formula to obtain

$$
 D(\pi t)\in D(\pi a)+[0,1]\frac{\pi(b-a)}2
 [\lambda(\pi b),\lambda(\pi a)] .
$$

For each of the seven functions, square the bound on its absolute value on each interval, multiply by the interval width, sum, add the outer error from §3 and take the square root.

**Reproduction.** Use python-flint in Python with Arb precision set to 96 bits. Use Arb and Acb interval arithmetic for real and complex elementary functions and the dilogarithm. Run `limit.py` without optimization. Rounded upward to six decimal places, the norm bounds in table order are $`1.320702,\ 0.531477,\ 0.365680,\ 1.170070,\ 0.217681,\ 0.480606,\ 2.470481`$, all strictly below the stated values.
