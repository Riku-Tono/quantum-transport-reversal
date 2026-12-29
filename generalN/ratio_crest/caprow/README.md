# 指数 0.230 での末尾和と行の位置による改善

[English](README.en.md) · **日本語**

ここでは $b=23/100,\ s=2b=23/50,\ t=1-b=77/100,\ n\ge2^{24}$ とする。[一般の行補題](../row/README.md) と同じく、 $a_d=f(d)/f(n)$ は $a_n=1$、 $(d/(d+1))^b\le a_{d+1}/a_d\le1$ を満たす。以下の行補題自体には $a_1$ の上限は必要ない。

## 1　使える係数

$m=n-p+1,\ r=m/n,\ k_d=a_d^2$ とし、 $a(x)$ を両対数線形補間して最初の点より左側は一定、 $k(x)=a(x)^2,\ Z(x)=x^s k(x)$ と書く。[行の第一項](../../general_coupling/ratio/README.md) は

$$
 W^+_{p,d}=a_dG_d(m-1-d),\qquad
 G_d(M)=\frac1{n^2}\sum_{j=1}^M(2j+d)a_j a_{j+d}.
$$

従って元の $W_{p,p+d}$ には、以下の上界を使った後で $a_dG_d(p-1)$ を引くことができる。

**位置 $Y$ の上端に応じた参照定数。** $0.565\le c\le0.605$ を用いる。[重み付き三角形和](../../ratio_next/row/README.md) §§1–2 で $Y=17/32,\ p_0=1000,\ K=8192$ とする。[従来の表](../../ratio_break/large/rows.py) の各行で $1000c$ に $6$ を足し、全26行を [整数演算](rowref.py) で検査した。実際の各区画では $Z(Y)$ の上界を覆う欄から $c$ を選ぶ。[記録](rows.txt) によれば同証明の最終上界は $-4200\cdot10^{-6}$ 以下である。 $r\ge1/16$ なら $m\ge2^{20}>16384$。従って同証明 §2 の倍率 $r^{2-b}$ を保持でき、各 $D=1,\ldots,m-1$ で

$$
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le r^{2-b}c\sum_{d=D}^{m-1}k_d
 \le r^{2-3b}c\sum_{d=D}^{m-1}k_d .
$$

**三角形の係数表。** $\delta=1/1024,\ X=5/32,\ Y=17/32,\ \gamma=8/25$ とする。[専用の検査表](coefficients.csv) の各行 $(1000u,1000\ell,10^6 C)$ に対し、 $\ell\le Z(\delta),\ Z(Y)\le u$ であれば

$$
 \begin{aligned}
 U(x)&=\min(x^{-s},u\min(x,Y)^{-s}),\quad L(x)=\max(1,Z(Y)x^{-s}),\\
 \Delta&=\int_Y^1(k-L),\quad
 \Psi=\frac7{10}\int_X^Y(x-X)(U-k),\qquad
 c_\triangle=C+\gamma\Delta-\Psi
 \end{aligned}
$$

を使う。例えば $\ell=0.750,\ u=0.900$ の行は $C=0.573080$ である。 $0.54\le C\le0.76$、 $\Psi\le0.091(u-\ell)<0.04$、 $\Delta\le(1-Y)(Y^{-s}-1)$ を確認したので $1/2<c_\triangle<1$。

$c_{\ast}=\min(c,c_\triangle)$ と置き、三角形の係数表を使わないときは $c_{\ast}=c$ とする。全ての行、全ての末尾和について

$$
 \boxed{\displaystyle
 \sum_{d=D}^{m-1} W^+_{p,d}
 \le \begin{cases}
 r^{1.31}c_{\ast}\displaystyle\sum_{d=D}^{m-1}k_d,&r\ge1/2,\\
 r^{1.31}(c_{\ast}+0.00015)\displaystyle\sum_{d=D}^{m-1}k_d,&1/16\le r<1/2,\\
 0.020\displaystyle\sum_{d=D}^{m-1}k_d,&r<1/16.
 \end{cases}}
 \tag{1}
$$

各項に非負の非減少な重みを掛けた場合にも同じ係数が使える。全ての $r$ で $c_{\ast}$ 自体も上界となる。

## 2　指数を変えたときの証明

[一般の行補題](../row/README.md) §§2–5 の三因子の割線、長距離の分母の補正、単調性を使った前方和比較を同じ式で適用する。この部分の仮定 $0<b<1/2$ および各行での $Y^s\le u,\ \ell\ge0.6$ は満たされる。端点の冪から三角形の検査表まで今回の指数で計算した。従って $\delta\le z\le3/4$ で

$$
 \mathcal N(z)-c_\triangle\mathcal D(z)<-4\cdot10^{-6},\qquad
 \mathcal N(z)=\int_z^1\int_0^{1-x}(x+2y)a(x)a(y)a(x+y)\,dy\,dx,\quad
 \mathcal D(z)=\int_z^1 k(x)\,dx .
$$

有限和に移す定数を確認する。 $W^+_{p,d}/k_d\le r^{2t}(1-d/m)^t/(t a_d)$。 $r<1/16$ なら $16^{-77/50}/t<0.020$ であり、これは $5000^{50}<77^{50}16^{77}$ で確認できる。 $r\ge1/16$ なら $m\ge2^{20}$ である。 $d/m\ge3/4$ では $(1/4)^t/t<1/2$。 $(d-1)/m<\delta$ のときも $s>4/9$ より $a_d^2\ge k(\delta+2^{-20})>0.6\cdot16>4/t^2$ となる。従ってこの両端では $W^+_{p,d}/k_d\le r^{2-3b}/2$ である。

残る $z=(D-1)/m\in[\delta,3/4]$ では $3/((1-s)t)<8$、 $k(z)\le1024^s<25$。従って同補題 §1.1 の矩形積分の比較により

$$
 \frac1m\sum_{d=D}^{m-1}W^+_{p,d}\le r^{1.31}(\mathcal N(z)+8/m),\qquad
 K_m=\frac1m\sum_{d=D}^{m-1}k_d\ge\mathcal D(z)-25/m .
$$

$\mathcal N(z)+8/m\le c_\triangle K_m+33/m-4\cdot10^{-6}$ で、 $r\ge1/2$ なら $33/m\le33/2^{23}<4\cdot10^{-6}$。また $r\ge1/16$ の範囲では

$$
 \frac{33}{mK_m}\le\frac{33}{2^{20}/4-25}<0.000126<0.00015 .
$$

参照定数の評価と併せて (1) を得る。

## 3　検査

[主検査](triangle.py) の係数の倍率は $S=10^6$、分割数は $N=4096$。今回 $4096^s<46$ なので、同補題 §5 の符号付き前方和の中間計算には $3\cdot2176\cdot46\cdot20S^2<2^{63}$ を使う。最終和は $U_i<46$ でも $(1200+4)NS^2<2^{63}$ で足りる。その他の整数範囲と丸めは同じである。[検算](check_triangle.py) では各上端について選んだセルの三角形の積分を別に計算し、全行の始点の検査を Python の多倍長整数で行う。

~~~sh
python -B generalN/ratio_crest/caprow/rowref.py
python -B generalN/ratio_crest/caprow/triangle.py
python -B generalN/ratio_crest/caprow/check_triangle.py
~~~

[三角形の検証記録](results.txt)。表の再生成時だけ triangle.py に --generate を追加する。
