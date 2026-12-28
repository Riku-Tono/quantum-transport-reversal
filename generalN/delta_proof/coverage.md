# Combining the width-1024 certificate with the small-gradient estimate

**English** · [日本語](../../ja/generalN/delta_proof/coverage.md) · [Project overview](../../README.md)

In [equation (1) of the preceding report](../residual_proof/report.md), the leading coefficient after removing two directions is

$$
M(n)=\frac{5n-4}{(n-1)R_n^2}
 \sum_{j=1}^n \frac{H_{j-1}}{j^2}.
$$

Since $`R_n=\sum_{i=1}^n i^{-2}<1.645`$, for $`n\ge10000`$ we have

$$
 M(n)>\frac5{1.645^2}\sum_{j=1}^{10000}\frac{H_{j-1}}{j^2}>2.219 .
$$

We checked the last inequality by rounding down the summands of each harmonic number and then each term of the outer sum in increments of $`10^{-20}`$. This coefficient differs from $`m_1(n)`$ in the [small-gradient argument](small675.md), where we remove one direction.

## 1. Revising the gradient endpoints for long chains

Keep the width $m=1024$ already checked in equation (2) of the [edge correction proof](../residual_proof/edge.md). The following table gives the [verified upper bounds](../residual_proof/verify.txt) multiplied by $`10^5`$.

| Source | $`10^5 x_s`$ | $`10^5 y_s`$ | $`10^5 u_s`$ | $`10^5 t_s`$ |
|---|---:|---:|---:|---:|
| $b$ | 24355 | 5502643 | 15991 | 3443 |
| $d$ | 9649 | 1005289 | 6290 | 1344 |
| $v$ | 6988 | 2257575 | 4452 | 1165 |

The script [coverage.py](coverage.py) checks these values and bounds $`2.219-P_{fv}(a)-P_{ed}(a)/2`$ from below using equations (3) and (4) of that appendix. Set $k=0.305$. Round each summand in $`H_n`$ upward in increments of $`10^{-12}`$ and each nonnegative square root upward in increments of $`10^{-15}`$. In each row the loss is nonincreasing in $n$ and, at fixed $n$, convex in $a$. Thus checking both gradient endpoints proves $`\Delta F/a\ge0.01`$ on the entire closed interval.

| Lower bound on $n$ | Range of $`10^6a`$ | Lower bound at left | Lower bound at right |
|---:|---:|---:|---:|
| 12000 | 500–550 | .050807 | .238285 |
| 13500 | 490–500 | .039961 | .081541 |
| 13775 | 485–490 | .023667 | .045061 |
| 13917 | 482–485 | .013219 | .026257 |
| 14000 | 481–482 | .010342 | .014721 |
| 16384 | 475–481 | .021642 | .047860 |
| 20000 | 465–475 | .019609 | .063961 |
| 24000 | 460–465 | .031445 | .053997 |
| 32000 | 450–460 | .032162 | .077801 |
| 65536 | 435–450 | .045901 | .115574 |
| 131072 | 425–435 | .049084 | .097136 |

## 2. Chain lengths covered for every positive gradient

Earlier work covers $`13\le n\le3515`$ for all positive gradients. The [new small-gradient estimate](small675.md) covers $`n\ge3516`$ with $`0<a\le6.75/n`$ and extends the existing table through $n=12272$. Writing the left endpoint in each of the first five rows above as $`u\,10^{-6}`$, the successive values of $`\lfloor6750000/u\rfloor`$ are

$$
13500,\quad13775,\quad13917,\quad14004,\quad14033 .
$$

Each reaches the next required lower bound without a gap. Returning to $N=n+1$ gives $`14\le N\le14034`$. At $n=14034$ we have $`14034\cdot0.000481=6.750354>6.75`$. This is the first chain length where a gap opens between the certificate and the sufficient condition. The gap leaves the existence of a reversal undecided.

## 3. Reproduction

We verified the calculations with Python 3.13, python-flint 0.9.0 and NumPy 2.5.5. Run the commands below in this directory. The first three use Arb interval arithmetic. The last uses integers and rationals.

~~~text
python -X utf8 -B delta.py
python -X utf8 -B leak.py
python -X utf8 -B small675.py
python -X utf8 -B coverage.py
~~~

The saved outputs cover the [column sums](delta.txt), [third term](leak.txt), [small gradients](small675.txt) and [interval coverage](coverage.txt). To regenerate the original row for width $1024$, run verify.py as described in the [earlier verification instructions](../residual_proof/README.md). This report combines mathematical derivations with checks of constants. It has not been verified in a proof assistant.

Run [build_report.py](build_report.py) to generate the combined report with Pandoc. The formulas are embedded as MathML.
