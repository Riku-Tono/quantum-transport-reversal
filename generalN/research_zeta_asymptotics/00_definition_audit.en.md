# 00. Starting point and audit

**English** · [日本語](00_definition_audit.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

Follow the [general derivation and sign audit](../general_coupling/audit/README.en.md) and §1 of the [finite sum](../claude_beta_star/report.en.md).
Write $`N`$ for the number of sites and $`n=N-1`$ for the number excluding the exit. Index by distance $`p=N-i=1,\ldots,n`$ from the exit. To obtain $`c_N(\infty,b)`$ first define the strong-dephasing coefficient at a finite exit ratio, then send that ratio to infinity in the coefficient. Below we use $`b=\beta`$, amplitude $`j^{-b}`$ and rate $`j^{-2b}`$.
The minus sign in the flux formula must be taken into account when interpreting the sign of $`c_N`$.

## Finite-grid identity

In the notation of §2 of the [earlier proof](../beta_positivity/proof.md),
put $`h=1/n,\ s=2b,\ a=1-s,\ t=1-b,\ X=h\lceil x/h\rceil,\ Y=h\lceil y/h\rceil`$.
$`f=x^{-s},\ f_h=X^{-s},\ A=\int f=1/a,\ A_h=\int f_h`$.
$`k(x,y)=|x-y|^{-s}`$, $`k_h=\max(h,|X-Y|)^{-s}`$.
Write $`Lz=mz-\int k(x,y)z(y)\,dy`$, where $`m=A(x^a+(1-x)^a)`$ is the row integral. A subscript $`h`$ denotes substitution of the grid kernel.

$$
 Lz=f-A,\quad L_h z_h=f_h-A_h,\qquad
 L_h d_h=\eta=b_h-\mathcal R f_h,\qquad \mathcal Rg(x)=g(1-x).
$$

Fix every solution by imposing mean zero. The successive values of $`b_h`$ are
$`((n-1)h)^{-s},\ldots,h^{-s},1`$. Reflection maps the grid index to $`n+1-p`$.
For the finite-sum variables $`u,v`$ set $`V=n^{1-s}v,\ U=n^{2-s}u`$. Up to constants,
we have $`A_hV=-z_h,\ A_h(U-V)=n e_n+\mathcal R z_h+d_h`$. This follows immediately from $`L_h(n e_n)=n A_h e_n-b_h`$.

Set $`x<y,\ d=y-x`$ and write

$$
 W=\frac{d^{-b}}{t}\{[(1-x)(1-y)]^t-(xy)^t\},\quad
 E=d^t(xy)^{-b},\quad T(x)=-W(x,1),\quad B=\int E(x,1)\,dx.
$$

Extend $`W,E`$ symmetrically. On the grid for $`D=Y-X>0`$,
$`G_D(M)=h\sum_{j=1}^{M/h}(2jh+D)[jh(jh+D)]^{-b}`$,
$`W_h=D^{-b}[G_D(1-Y)-G_D(X-h)]`$, $`E_h=D^t(XY)^{-b}`$.
Both vanish for $`X=Y`$. Within a cell $`k_h`$ multiplies a difference of grid values and drops out.
Construct $`T_h,B_h`$ from the endpoint row. Since $`W`$ takes the exit side as positive, its sign is opposite to the original interior sum.

$`\Delta g=g(x)-g(y)`$, $`Q(g,v)=\int_{x<y}W\Delta g\Delta v`$,
Set $`\mathcal T(g)=\int T(g-g(1))`$ and $`\mathcal E(g)=\int_{x<y}E\Delta g`$.
Extract the entrance jump and cancel $`Q_h(z_h,\mathcal Rz_h)=0`$ by reflection to obtain

$$
\begin{aligned}
 C_n&=c_{n+1}(\infty,b)/n^{1+b}=2H_h/A_h^2,\\
 H_h&=B_h+\mathcal T_h(z_h)+\mathcal E_h(2z_h-\mathcal R z_h)
 -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h),\\
 H&=B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)-Q(z,z),\qquad K=2H/A^2 .
\end{aligned}
$$

The final expression substitutes $`\varphi=-z/A`$ in the earlier integral equation. Below we verify that $`K`$ is the limit.
At $`b=0`$ we have $`z_h=d_h=0,\ A_h=1,\ B_h=(1-h)/2`$, giving $`c_N=N-2`$.

## Status of the evidence

- The three-term expression in §3.5 of the [earlier study](../claude_beta_star/report.en.md) was originally a formal prediction.
- Equation (13) of the [earlier computer-assisted proof](../beta_positivity/proof.md) retains the first correction and includes the next order in the error. This already proves positivity at criticality. A rerun matched every line of the [stored record](../beta_positivity/verification.txt).
- The grid comparisons in the [independent checks](../claude_beta_positivity_review/report.en.md) provide numerical support. The original certificates enclose entire intervals. Intermediate sizes rely on IEEE 754 binary64.
- Here we also track changes in the solution, integral weights and normalization to separate the second and third corrections. These are asymptotic expansions without any assumption of convergence of the infinite series.
