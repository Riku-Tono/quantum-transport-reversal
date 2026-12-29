# 01　有限和とゼータ関数

[English](01_exact_representation.en.md) · **日本語**

$H_m^{(u)}=\sum_{j=1}^m j^{-u}$ とする。$H_0^{(u)}=0$。
[Hurwitz ゼータのシフト公式](https://dlmf.nist.gov/25.11#E4) から

$$
 H_n^{(u)}=\zeta(u)-\zeta(u,n+1)
 =\zeta(u)-\zeta(u,N),\qquad A_h=h^{1-s} H_n^{(s)} .
$$

$u=1$ では共通の留数 1 を差し引いた極限を取り $H_n^{(1)}=\psi(n+1)-\psi(1)$。元の内部ラプラシアンの対角は $H_{p-1}^{(s)}+H_{n-p}^{(s)}$。$G_D$ の二点積も、$d=D/h>0,\ m=M/h$ なら次の絶対収束級数にできる。

$$
 G_D(M)=h^{2-2b}\sum_{l\ge0}\frac{(b)_l d^l}{l!}
 \left[2(H_{m+d}^{(2b+l-1)}-H_d^{(2b+l-1)})
 -d(H_{m+d}^{(2b+l)}-H_d^{(2b+l)})\right].
$$

実際 $[j(j+d)]^{-b}=(j+d)^{-2b}(1-d/(j+d))^{-b}$ であり、有限個の各 $j$ で $d/(j+d)<1$。
$d$ が大きいとこの級数は遅いので、実装では直接の有限和が適する。
また $|w|<1$ で $\sum_{n\ge1}H_n^{(u)}w^n=\operatorname{Li}_u(w)/(1-w)$、
$\Re u>0$ では $H_n^{(u)}=\Gamma(u)^{-1}\int_0^\infty v^{u-1}(1-e^{-nv})/(e^v-1)\,dv$。
$B=\mathrm B(t+1,t)=\Gamma(t+1)\Gamma(t)/\Gamma(2t+1)$。これらは線形方程式の逆まで有限個の特殊関数に還元するものではない。

## 右端和の誤差

$0<u<1$ とし、$D_u=\int_0^1(x^{-u}-X^{-u})\,dx$ とする。

$$
 D_u=h^{1-u}\sum_{j=1}^n \left(\int_{j-1}^j x^{-u}dx-j^{-u}\right),
 \qquad Z_u=-\zeta(u)>0,\qquad
 0\le Z_u h^{1-u}-D_u\le h .
$$

括弧内は正、$j\ge2$ では $(j-1)^{-u}-j^{-u}$ 以下。無限和と $-\zeta(u)$ の一致は、
$\sum_{j=1}^n j^{-u}-n^{1-u}/(1-u)$ の極限を $\Re u>0,\ u\ne1$ に正則に延長すれば分かる。
実際、第 2 項以降のセル差はコンパクト集合で一様に $O(j^{-1-\Re u})$、$\Re u>1$ ではこの極限は元のゼータ級数である。
従って $0<u<1$ で発散級数をそのまま加えていない。
さらに [Euler–Maclaurin 公式](https://dlmf.nist.gov/25.11#E43) または先行証明の [補正台形則](../beta_positivity/root/README.md) §4 より

$$
 D_u=Z_u h^{1-u}-h/2+u h^2/12+O(h^4).
$$

$u=0$ では $D_0=0$ であり、$u\downarrow0$ で $h$ 項を無視するのは一様でない。$u\uparrow1$ の極と $n^{u-1}$ を別々に評価すると桁落ちが起こる。$u=1$ では有限和に直接戻る。
