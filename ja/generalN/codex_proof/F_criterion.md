# 弱い内部ノイズと強い出口ノイズを組み合わせた十分条件

[English](../../../generalN/codex_proof/F_criterion.md) · **日本語** · [研究概要](../../README.md)

> 検算用のファイルはリポジトリ直下の [generalN/codex_proof/](../../../generalN/codex_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

## 1　何が言えるか

$`\beta=1`$、$`N\ge 3`$、$`n=N-1`$ とする。出口を $`0`$、内部を $`1,\dots,n`$、入口を $n$ と数える。$`a=d/J>0`$、$`g=\Gamma/J`$、$`k=\kappa/J>0`$、流束 $`\phi_\pm=\Phi_\pm/J`$、出口ノイズ比 $r$ とする。次の行列の引数 $h$ は、下りでは $`a`$、上りでは $-a$ である。

$$
C_{ij}=\begin{cases}1/|i-j|&i\ne j,\\0&i=j,\end{cases}
\quad K(h)=C+h\operatorname{diag}(1,\ldots,n),\quad
t_i=1/i,\quad R=t^\mathsf Tt,\quad
H(h)=\begin{pmatrix}0&t^\mathsf T\\t&K(h)\end{pmatrix}.
$$

$K(h)$ の正規直交固有ベクトルを列に持つ実行列を $V$ とし、次の量を定める。

$$
P_{ij}=V_{ij}^2,\quad f_j=\frac{(V^\mathsf T t)_j^2}{R},\quad
b_j=V_{nj}^2,\quad L=I-P^\mathsf T P,\quad
F(h)=f^\mathsf T L^+(f-b).
$$

$`L^+`$ は定数ベクトルに直交する空間での逆行列を、定数方向でゼロとしたもの。この文書の $F(h)$ と、元の報告書の強ノイズ係数 $`F_N(r,\beta)`$ は別の関数である。

**定理**　$`g\downarrow0`$、$`r g^2\to\infty`$ の任意の経路で

$$
\boxed{\lim \frac{g}{n}\left(\frac1{\phi_+}-\frac1{\phi_-}\right)=F(-a)-F(a).} \tag{1}
$$

特に $`F(-a)>F(a)`$ なら、$`g=r^{-1/4}`$ と選ぶことにより、十分大きい全ての有限な $r$ で下り優勢となる。$`N\ge14`$ については従来の強ノイズ側の結果を組み合わせれば、同じ $r$ のまま $g$ を大きくすると上りが優勢になる。流束の連続性により少なくとも一度は逆転し、有限の消滅境界は存在しない。ここで同じ $r$ に対する強ノイズ側の $g$ は $r$ に応じて大きくしてよい。

この条件では $`V^\mathsf Tt`$ の各成分で割る必要がない。上り側に出口の成分がゼロの固有状態がある場合にも (1) が適用できる。$`F(-a)>F(a)`$ は十分条件であり、全ての $n,a$ に関するこの不等式を以下で仮定なしに証明しているわけではない。

## 2　単純固有値と $L$ の正則性

$`h\ge0`$ の $K(h)$ には $`t^\mathsf T v=0`$ を満たす固有ベクトル $v$ がない。元の追加報告 §3.1 の議論を記す。$`v_i/i=u_i-u_{i-1}`$、$`u_0=u_n=0`$、$`c_j=1/|j|`$（$`c_0=0`$）、$`z_i=\sum_{j=1}^{n-1} c_{i-j}u_j`$ とする。すると

$$
\frac{(K(h)v)_i}{i}=z_i-z_{i-1}+h i(u_i-u_{i-1})-\frac{u_i+u_{i-1}}i .
$$

両辺に $`u_i+u_{i-1}`$ を掛け、$`i=1,\ldots,n`$ について足すと、固有値の項は望遠和で消える。$`z`$ の項も係数の反対称性で消え、
$`0=-h\sum_{i<n}u_i^2-\sum_i (u_i+u_{i-1})^2/i`$。従って $v=0$ となり矛盾する。重複固有値があれば固有空間内で $t$ と直交する非零ベクトルが作れるので固有値は単純である。$`K(-a)`$ は $K(a)$ の順序を逆にして定数倍の単位行列を差し引いたものだから、そちらでも単純性が成り立つ。

実ベクトル $x$ に対し $`U=V\operatorname{diag}(x)V^\mathsf T`$ とすれば、

$$
x^\mathsf T Lx=\|U\|_F^2-\|\operatorname{diag}U\|^2=\|\operatorname{off} U\|_F^2.
$$

ここで $`\operatorname{off}`$ は対角成分をゼロにする作用素。$`Lx=0`$ なら $U$ は対角行列で、全ての非対角成分が非零の $K(h)$ と可換なのでスカラー行列に限る。従って $`\ker L=\operatorname{span}\{\mathbf1\}`$。$`f,b`$ はともに成分和が 1 であり、$`L^+(f-b)`$ は一意に定まる。

## 3　出口の消去

以下では $K=K(h)$ と書く。元の定常状態を $`\rho`$ とし、$`X=\rho/\phi-I/k`$ と変換する。$`X_{00}=0`$ であり、$`1/\phi=N/k+\operatorname{tr}X`$。出口と内部を結ぶ成分の減衰率は $`1/\alpha`$、内部の非対角成分の減衰率は $g$ である。ただし

$$
\alpha=\frac2{k+(1+r)g},\quad M=(I+i\alpha K)^{-1},\quad
T=tt^\mathsf T,\quad E=e_ne_n^\mathsf T.
$$

$`X=\left(\begin{smallmatrix}0&z^\dagger\\z&Y\end{smallmatrix}\right)`$ と書く。定常方程式 $`-i[H,X]`$ に各成分の減衰と入口・出口での源泉 $`E-|0\rangle\langle0|`$ を加えると、内部から出口への列について $`z=i\alpha MYt`$ となる。内部ブロックに代入すれば

$$
i[K,Y]+g\operatorname{off}Y+\alpha(MYT+TYM^\dagger)=E. \tag{2}
$$

(2) のトレースは $`2\alpha\operatorname{Re}(t^\mathsf T MYt)=1`$。発散する共通項を取り除くため、

$$
W=g\left(Y-\frac{I}{2\alpha R}\right)
$$

と置く。このとき正確に

$$
\frac{i}{g}[K,W]+\operatorname{off}W+\frac{\alpha}{g}(MWT+TWM^\dagger)
=E-\frac{MT+TM^\dagger}{2R}, \tag{3}
$$

$$
\operatorname{Re}(t^\mathsf T MWt)=\frac{g\alpha}{2R}\|MKt\|^2. \tag{4}
$$

(4) は $`\operatorname{Re}M=(I+\alpha^2K^2)^{-1}`$ を使った。$`r g^2\to\infty`$ なら $`\alpha/g\to0`$ と $`M\to I`$ が両方成立する。

## 4　極限の正当化と符号

$W$ が有界でないと仮定し、$`\|W\|_F\to\infty`$ となる列を取り、単位ノルムに正規化して収束する部分列を選ぶ。その極限を $`W_*`$ とする。(3) に $`g/\|W\|_F`$ を掛けて極限を取ると $`[K,W_*]=0`$。単純固有値なので $`W_*=V\operatorname{diag}(x)V^\mathsf T`$ となる。

次に (3) を $`\|W\|_F`$ だけで割り、$`K`$ の固有基底で対角を取れば、交換子の寄与は恒等的に零であり、極限で $Lx=0$ となる。(4) からは $`f^\mathsf T x=0`$。従って $x=0$ となり、単位ノルムに反する。これで $W$ は有界と分かる。

同じ議論を正規化せず適用すれば、全ての集積点で

$$
W_*=V\operatorname{diag}(x)V^\mathsf T,\qquad Lx=b-f,\qquad f^\mathsf T x=0.
$$

解は $`x=L^+(b-f)+F(h)\mathbf1`$ の一つだけだから $W$ はこの行列に収束し、$`\operatorname{tr}W/n\to F(h)`$。従って

$$
\frac1\phi=\frac Nk+\frac{n}{2\alpha R}+\frac{n}{g}\bigl(F(h)+o(1)\bigr).
$$

上り・下りで最初の二項は共通で、差を取れば (1) を得る。逆流束差が正なら上りの流束が小さく、下りが優勢である。$`\square`$

### 系　出口ノイズ比の上げ方を変えると従来の $B$ 条件にもつながる

任意の $`0<\lambda<\infty`$ を固定し、$`g\downarrow0`$、$`rg^2\to\lambda`$ とする。$`c=4R/\lambda`$ とし、

$$
D_f=\operatorname{diag}(f)-ff^\mathsf T,\qquad
F_c(h)=f^\mathsf T(L+cD_f)^+(f-b)
$$

と置くと、(1) の極限値は $`F_c(-a)-F_c(a)`$ に変わる。従って一つでも $`c>0`$ でこの差が正なら $`g=\sqrt{4R/(cr)}`$ を選べる。

実際、$`\alpha/g\to2/\lambda`$ なので (3) の第3項は固有基底の対角に $`c\operatorname{diag}(f)x`$ を与える。(4) の極限は $`f^\mathsf T x=0`$ のままだから、$`\operatorname{diag}(f)x=D_f x`$ となる。$`D_f`$ は確率重み $f$ に関する分散の行列で半正定値、かつ $`D_f\mathbf1=0`$。よって $`L+cD_f`$ の核も定数方向だけである。発散列の排除、集積点の一意性は上と同じ議論で従う。

$c=0$ では $`F_0=F`$。さらに $f$ の全成分が正なら $`D_f`$ も定数直交空間で正定値となるため、

$$
\lim_{c\to\infty} cF_c(h)=f^\mathsf T D_f^+(f-b)
=\frac1n\sum_j\frac{b_j}{f_j}-1=\frac Rn B(h)-1.
$$

中央の等式は $`y_j=1-b_j/f_j`$ と置くと $`D_f y=f-b`$、$`f^\mathsf T y=0`$ となるので、$`y`$ の算術平均を各成分から引けば確認できる。最後の $B(h)$ は従来の追加報告 §3.2 の定義である。これは固定 $c$ で流束の極限を取った後の係数の極限であり、極限順序を交換していない。

## 5　正の寄与を一つ取り出す

この節の式だけでは残余項の符号は決まらない。どこまでを一括して評価できるかを明記する。

$`D=\operatorname{diag}(i-(n+1)/2)`$、$`H_c=C+aD`$ とし、$`w`$ を $`H_c`$ の固有値ベクトルとする。$`L`$ は $K(a)$ から作り、固有ベクトルの順序を同じにする。$`F(a)`$ に現れる $f,b$ を $`f_L,e_R`$ と書き、その定義における $`t,e_n`$ を反転したものを $`f_R,e_L`$ と書く。反転対称性から

$$
F(-a)-F(a)=
\langle f_R-f_L,f_R+f_L\rangle_*
-\tfrac12\langle f_R-f_L,e_R+e_L\rangle_*
+\tfrac12\langle e_R-e_L,f_R+f_L\rangle_*,
$$

ただし $`\langle x,y\rangle_*=x^\mathsf T L^+y`$ とした。各内積から $w$ 方向の寄与 $`(x^\mathsf T w)(y^\mathsf T w)/(w^\mathsf T Lw)`$ を取り出せる。$`w^\mathsf T Lw=\|C\|_F^2`$ であり、

$$
u=t^\mathsf T C t/R>0,\qquad z=-t^\mathsf T D t/R>0
$$

（$`z>0`$ は $`t_i^2`$ が狭義減少するため）と置くと、$`f_L^\mathsf T w=u-az,\ f_R^\mathsf T w=u+az,\ e_R^\mathsf T w=-e_L^\mathsf T w=a(n-1)/2`$。従ってこの方向の寄与は

$$
\boxed{\frac{a u(4z+n-1)}{\|C\|_F^2}>0.}
$$

ただし各内積の残余は混合項である。正の方向を一つ見つけたことのみから総和の正値性は従わない。

## 6　再計算

同じディレクトリの `verify_F.py` は NumPy を使う数値照合用であり、有限の $g,r$ で (3) および (4) を解き、極限値と比べる。$`w`$ 方向、$`w^2`$ から $w$ 方向を除いた方向、その他の成分に分けた合計も照合する。

```powershell
python verify_F.py --N 25 --a 0.4 --k 1
python verify_F.py --N 1000 --a 0.03 --skip-finite
```

$`N=25,\ a=0.4,\ k=1`$ で計算した $F(-a)-F(a)$ は $`0.823633257117`$。有限の $`r=g^{-4}`$ での (1) 左辺は次のとおり。

| $g$ | $`g(\phi_+^{-1}-\phi_-^{-1})/n`$ |
|---:|---:|
| 0.1 | 0.820748842111 |
| 0.01 | 0.823611992381 |
| 0.001 | 0.823633045171 |
| 0.0003 | 0.823633238042 |

これらは符号と極限の数値照合であり、$`a>0`$ 全域の符号証明とは区別する。
