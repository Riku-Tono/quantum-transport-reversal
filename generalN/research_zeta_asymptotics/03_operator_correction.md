# 03　積分方程式の解に伝わる補正

[English](03_operator_correction.en.md) · **日本語**

[記号](00_definition_audit.md) を使う。以下 $b$ は $(0,1/4)$ 内の任意の固定したコンパクト区間を動く。$o,O$ はこの区間上で一様である。
$\mathcal K$ は核 $k$ による積分作用素、$X=h\lceil x/h\rceil$ とする。

## 1　作用素と端点

$L,L_h$ は行積分が有界な対称作用素で、平均ゼロ上では完全グラフとの比較から $L,L_h\ge I$。
$0<u<1$ に対して $|x-y|^{-u}$ を格子核に替えると各行の絶対積分誤差は $O(h^{1-u})$。
実際、距離 $jh$ の格子セルで格子との差は、$[(j-1)h,jh]$ と $[jh,(j+1)h]$ の積分の差以下である。
各側で和を取ると最初のセルの積分しか残らない。同じセルの積分も同じ次数である。
$|v-w|^2\le |v^2-w^2|$ により $2u<1$ なら行の $L^2$ 誤差は $O(h^{1/2-u})$。これらから

$$
 \|m-m_h\|_\infty+\|L-L_h\|_{2\to2}=O(h^a),\qquad
 \sup_x\|k(x,\cdot)-k_h(x,\cdot)\|_2=O(h^{1/2-s}).
$$

さらに **固定した関数に作用させると小さい**。

$$
 h^{-a}(L-L_h)g\longrightarrow0\quad\text{in }L^2 .
$$

連続 $g$ については対角から距離 $\epsilon$ 以内で二点差の上界を連続度 $\omega_g(\epsilon)$ で抑え、外側では核の誤差が $O_\epsilon(h)$ である。先に $h\to0$、次に $\epsilon\to0$ とする。作用素ノルムの一様有界性と稠密性で $L^2$ に延びる。
$b\mapsto z$ は右辺と作用素のノルム連続性、逆の一様有界性により $L^2$ 連続であり、像はコンパクトなのでこの結論は $g=z(b)$ にも一様である。

$z_h\to z$ が $L^2$ で成立する。実際 $\|f-f_h\|_2^2\le D_{2s}$ と上の作用素評価で十分である。
$\mathcal K z$ は $k$ の行の $L^2$ 平行移動連続性から連続で、$b$ についても一様な連続度を持つ。
以下を定める。

$$
 u(x)=z(x)-f(x)/m(x)=\frac{\mathcal Kz(x)-A}{m(x)},\qquad
 u_0=u(0)=\frac{\int fz-A}{A}.
$$

$u$ は連続で $z(x)=x^{-s}/A+u_0+o(1)$。ここで $m(x)-A=O(x^a)$ かつ $a>s$ を使った。
また $u_h=z_h-f_h/m$ とすると $u_h\to u$ が一様収束する。
実際、$m u_h=\mathcal K_h z_h-A_h+(m-m_h)z_h$。
最後の項は $O(h^{a-s})$ である。$L_h$ に平均射影を加えた逆は非負、各行和 1 なので $\|z_h\|_\infty\le h^{-s}$。
特に任意の $[\epsilon,1]$ 上で $z_h\to z$ は一様である。

## 2　出口だけに集中する成分

$\delta_j=x^{-j}-X^{-j}$ と書く。[右端和の結果](01_exact_representation.md) により

$$
 h^{j-1}\delta_j\,dx\rightharpoonup Z_j\,\delta_0^{\rm Dirac}
 \qquad(0<j<1).
$$

実際、全質量は $Z_j+O(h^j)$、原点から離れた部分での密度は $O_\epsilon(h^j)$。
$P=\delta_s/m$ とおき $z-z_h=P+r_h$ と分ける。すると

$$
 Lr_h=\mathcal KP-(A-A_h)-(L-L_h)z_h,\qquad
 \int r_h=-\int P .
$$

$h^{-a}\mathcal KP\to (Z_s/A)f$ が $L^2$ で成立する。
上の測度収束を $y\mapsto k(\cdot,y)$ に適用すればよい。この写像は $L^2$ 値連続であり、定数関数による局所近似で同じ議論が使える。
一方 $h^{-a}(L-L_h)z_h\to0$ が §1 から従う。平均ゼロで解いて平均を戻すと

$$
 \boxed{r_h/h^a\longrightarrow r_*=\frac{Z_s}{A}\,(z-1)\quad\text{in }L^2.}
$$

端点値も $r_h(1)/h^a\to r_*(1)$。実際、

$$
 A(z(1)-z_h(1))=A_h-A+\int k(1,y)(P+r_h)(y)\,dy
 +\int(k(1,y)-k_h(1,y))(z_h(y)-z_h(1))\,dy.
$$

最後の積分は $o(h^a)$。端から離れた部分は $O_\epsilon(h)$、近い部分では一様収束と連続度を使う。
$P$ の項を $h^a$ で割ると $Z_s/A$ に収束する。$y=1$ 近くでの $\delta_s=O(h)$ と核の可積分性も使った。
$\mathcal K z(1)=Az(1)-1+A$ と $P(1)=0$ を代入すれば主張を得る。特に $\int r_*=-Z_s/A$ である。

## 3　入口側の一格のずれ

$\eta=b_h-\mathcal Rf_h$ は $p<n$ で非負、$p=n$ で $1-h^{-s}$ である。
$\int\eta=0,\ \|\eta\|_1\le2h^a$ で、任意の $[0,1-\epsilon]$ では $O_\epsilon(h)$。
従って $h^{-a}\eta\,dx$ は全変動が有界で、正負が同じ端点に集まって弱くゼロに収束する。
$\xi_h=\eta/m_h$ とおくと
$h^{-a}\int\xi_h\to0$、$h^{-a}\mathcal K_h\xi_h\to0$ が $L^2$ で成立する。
ここで $m_h\to m$ と核の列の $L^2$ 一様収束を使った。
$L_h(d_h-\xi_h)=\mathcal K_h\xi_h$ なので

$$
 d_h=\xi_h+o_{L^2}(h^a).
$$

このため $\int v_h d_h=o(h^a)$ が、$L^2$ で一様有界かつ入口近傍で $(x,b)$ の連続関数へ一様収束する任意の $v_h$ に対して成立する。入口から離れた部分では $\xi_h=O_\epsilon(h)$ を使う。
特に $v_h$ を $\mathcal E_h$ の係数関数、または
$\int W_h(x,y)(z_h(x)-z_h(y))\,dy$ としてよい。
後者では重みの行が $L^2$ で一様に収束する。異なるセルでは $W_h$ の $D^{-b}$ を除いた因子の一様誤差が $O(h^t)$ で、対角セルを含む距離因子の行誤差は §1 による。前者の入口での収束は [02](02_asymptotic_expansion.md) の $\ell_h$ の評価からも分かる。
従って $Q_h(z_h,d_h)-\mathcal E_h(d_h)=o(h^a)$。この相殺には入口の最後のセルを含めた符号付きの差が必要となる。
