# 01. Finite sums and zeta functions

**English** · [日本語](01_exact_representation.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Set $`H_m^{(u)}=\sum_{j=1}^m j^{-u}`$ with $`H_0^{(u)}=0`$.
The [Hurwitz zeta shift formula](https://dlmf.nist.gov/25.11#E4) gives

$$
 H_n^{(u)}=\zeta(u)-\zeta(u,n+1)
 =\zeta(u)-\zeta(u,N),\qquad A_h=h^{1-s} H_n^{(s)} .
$$

At $`u=1`$ subtract the common pole with residue 1 and take the limit to get $`H_n^{(1)}=\psi(n+1)-\psi(1)`$. The original interior Laplacian has diagonal $`H_{p-1}^{(s)}+H_{n-p}^{(s)}`$. For $`d=D/h>0,\ m=M/h`$ the two-point product of $`G_D`$ also admits the following absolutely convergent series.

$$
 G_D(M)=h^{2-2b}\sum_{l\ge0}\frac{(b)_l d^l}{l!}
 \left[2(H_{m+d}^{(2b+l-1)}-H_d^{(2b+l-1)})
 -d(H_{m+d}^{(2b+l)}-H_d^{(2b+l)})\right].
$$

Indeed $`[j(j+d)]^{-b}=(j+d)^{-2b}(1-d/(j+d))^{-b}`$, and $`d/(j+d)<1`$ for each of the finitely many $`j`$.
This series is slow for large $`d`$, so direct finite summation is preferable in code.
Also for $`|w|<1`$ we have $`\sum_{n\ge1}H_n^{(u)}w^n=\operatorname{Li}_u(w)/(1-w)`$, and
for $`\Re u>0`$ we have $`H_n^{(u)}=\Gamma(u)^{-1}\int_0^\infty v^{u-1}(1-e^{-nv})/(e^v-1)\,dv`$.
We have $`B=\mathrm B(t+1,t)=\Gamma(t+1)\Gamma(t)/\Gamma(2t+1)`$. These identities do not reduce the inverse of the linear system to finitely many special functions.

## Right-endpoint sum errors

Set $`0<u<1`$ and $`D_u=\int_0^1(x^{-u}-X^{-u})\,dx`$.

$$
 D_u=h^{1-u}\sum_{j=1}^n \left(\int_{j-1}^j x^{-u}dx-j^{-u}\right),
 \qquad Z_u=-\zeta(u)>0,\qquad
 0\le Z_u h^{1-u}-D_u\le h .
$$

The expression in parentheses is positive and at most $`(j-1)^{-u}-j^{-u}`$ for $`j\ge2`$. To identify the infinite sum with $`-\zeta(u)`$,
analytically continue the limit of $`\sum_{j=1}^n j^{-u}-n^{1-u}/(1-u)`$ to $`\Re u>0,\ u\ne1`$.
Indeed the cell differences starting with the second are uniformly $`O(j^{-1-\Re u})`$ on compact subsets. On $`\Re u>1`$ the limit is the original zeta series.
This avoids direct summation of a divergent series at $`0<u<1`$.
Moreover the [Euler–Maclaurin formula](https://dlmf.nist.gov/25.11#E43) or the [corrected trapezoidal rule](../beta_positivity/root/README.en.md) in §4 of the earlier proof gives

$$
 D_u=Z_u h^{1-u}-h/2+u h^2/12+O(h^4).
$$

At $`u=0`$ we have $`D_0=0`$. Neglecting the $`h`$ term at $`u\downarrow0`$ is nonuniform. Computing the pole of $`u\uparrow1`$ and $`n^{u-1}`$ separately causes cancellation. At $`u=1`$ return to the finite sum.
