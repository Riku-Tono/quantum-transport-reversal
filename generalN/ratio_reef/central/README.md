# 中央の任意の変動を区間の重ね合わせで覆う

[English](README.en.md) · **日本語**

[全サイズへの適用](../README.md) ・ [基準関数と残差](../lower/README.md) ・ [区間演算の内容](interval.md) ・ [検査結果](replay.txt)

$b=229/1000,\ s=2b,\ q=1-b,\ \delta=1/1024$ とする。$\widetilde F(1)=1$ とし、$\log\widetilde F(x)=\int_x^1\alpha(t)\,dt/t,\ 0\le\alpha\le b$ とする。$\widetilde P=\widetilde F^2,\ Z(x)=x^s\widetilde P(x)$ とおく。以下で示すのは

$$
 \left.
 \begin{array}{l}
 \alpha=b\quad (0,1/750),\qquad \alpha=0\quad (0.998,1),\\
 Z(\delta)>0.54,\qquad Z(1/4)-Z(\delta)<0.125
 \end{array}
 \right\}
 \quad\Longrightarrow\quad \boxed{H[\widetilde F]>0.015}.
 \tag{1}
$$

指数の等式はほとんど至る所で課す。指数が二値を取るという仮定も、切替の個数や位置の制限もない。

## 1　集合の形を利用する

$i=54,\ldots,99$ で $i/100\le Z(\delta)\le(i+1)/100$ とする。表の $u>1/4$ は
$i/100-10^{-6}<c_0=u^s\le i/100$ を満たす。基準形と相対変化を

$$
 F(x)=\left(\frac{u}{\min(x,u)}\right)^b,\qquad P=F^2,\qquad
 p=\widetilde P/P-1
$$

で定める。$Z$ は非減少で、$(0,\delta)$ では一定だから $p\ge0$。$p$ は $u$ まで非減少でその後は非増加、$[0.998,1]$ でゼロである。$4^s<1.887$ と $\widetilde P(u)\le\widetilde P(1/4)$ から

$$
 w=\max p\le m=\min(1/c_0-1,\ 1.887(i/100+0.135)-1),\qquad
 p(0+)\le m_0=(i+1)/(100c_0)-1 .
$$

$p(x)$ の上界を $x<u$ では $M(x)=m$、$x\ge u$ では $M(x)=\min(m,x^{-s}-1)$ とする。各高さ $0<y<w$ において

$$
 p(x)=\int_0^w h_y(x)\,dy,\quad
 h_y=\mathbf1_{[a,d]},\qquad
 0\le a\le u\le d\le0.998,\quad y\le M(d).
$$

ここで $[a,d]$ は $\{x:p(x)\ge y\}$ の閉包である。$a=0$ なら $y\le m_0$、そうでなければ $a\ge\delta$ かつ $P(a)(1+y)\ge 1+w$ となる。最後の式は $\widetilde P(a)\ge\widetilde P(u)$ による。以下では高さの違う区間同士の包含関係さえ緩め、許される区間全ての下界を使う。

## 2　未知の解を二つの残差に移す

[連続変分の記号](../../ratio_wave/variation/README.md) §2 を使う。反射を $\mathcal R$、$A=\int P,\ C=I/A,\ U=L_W,\ Q(f,g)=\langle f,Ug\rangle$ と書く。$L$ は距離核 $P(|x-y|)$ のラプラシアンである。$z,\lambda$ は[基準形の主・随伴試行関数](../lower/README.md) $v,l$ で、どちらも平均ゼロ。以下では両方と端点値 $z_1$ を固定する。

$$
\begin{aligned}
 D&=Lz-P+A,\qquad D(1)=A(1+z_1)-1-\langle\mathcal RP,z\rangle,\\
 Y&=-T-2e+\mathcal Re+2Uz,\qquad R=L\lambda+Y+C\mathcal RP,\\
 H_F[z]&=B+\langle T,z-z_1\rangle+\langle 2e-\mathcal Re,z\rangle-Q(z,z),\\
 J&=H_F[z]+C D(1)-\langle\lambda,D\rangle .
\end{aligned}
$$

基準形に対して $D(1)=0$ となる $z_1$ を取り、表から $J\ge J_-$、$\|D\|_2\le\epsilon,\ \|R\|_2\le\eta$ を得る。$J_-$ は Hlo、$\epsilon,\eta$ は Rhi,Rlhi の各列の値である。

同じ定義で形だけを変えた量をチルダで表す。$D,R$ はどの形でも平均ゼロであり、主方程式の真の解との差は $-L^{-1}D$ である。端点での差は $-(D(1)+\langle\mathcal RP,L^{-1}D\rangle)/A$。代入して二次まで展開すると恒等式

$$
 H[\widetilde F]=\widetilde J+
 \langle\widetilde R,\widetilde L^{-1}\widetilde D\rangle
 -\widetilde Q(\widetilde L^{-1}\widetilde D,\widetilde L^{-1}\widetilde D)
 \tag{2}
$$

を得る。平均ゼロ上で $\widetilde L\ge1$ である。

## 3　三つの因子を各高さに配る

$B,T,e,W$ の三重積で引数ごとに $r_j=\sqrt{1+p_j}$ と書く。$B$ には変化ゼロの端点因子を含める。$r_j\ge1$ と相加相乗平均より

$$
 \sum_j(r_j-1)\le\prod_jr_j-1\le\frac13\sum_j(r_j^3-1).
$$

両端を同一の比率で内分すると、中央の差は厳密に $\sum_j\theta_j p_j$ と書ける。引数の置換に対称な選び方であり

$$
 \ell(p_j)=\frac1{1+r_j}\le\theta_j\le
 E(p_j)=\frac{1+r_j+r_j^2}{3(1+r_j)} .
$$

両端が等しい場合も下側の係数を使える。元の積に $\sum_j\theta_j h_y(x_j)$ を掛けたものから作る量を $\delta_y T,\delta_y e,\delta_y U,\delta_y I,\delta_y Y$ などと書く。$W$ では二つの積分の共通部分を同じ係数で処理して消す。この選択により $\int\delta_yY=-\delta_y I$ が各高さで成立する。必要な交換は $p\le m$ と基準の絶対可積分な積から従う。

$k_y=P h_y,\ g_y=\int k_y,\ d_y=\int k_y(1+z_1-\mathcal Rz)$ とし、$L_{k_y}$ は距離核のラプラシアンとする。すると $\widetilde D(1)=\int_0^w d_y\,dy$ であり、

$$
\begin{aligned}
 c_y&=(\delta_y I-\widetilde Cg_y)/A,\qquad
 \widetilde C-C=\int_0^w c_y\,dy,\\
 D_y&=L_{k_y}z-k_y+g_y,\\
 R_y&=L_{k_y}\lambda+\delta_yY+\widetilde C\mathcal R k_y+c_y\mathcal RP .
\end{aligned}
$$

$D_y,R_y$ も平均ゼロで、その高さ積分は $\widetilde D-D,\widetilde R-R$ である。$\widetilde C$ は $[0.5,0.600]$ で囲う。上端は [行の参照定数](../../ratio_tide/positive/rows.md) §5 の $u=1,z=0$ で $N_0(0)=\widetilde I,\ D_0(0)=\widetilde A$ を使う。下端は三重積の一次項から $\widetilde I\ge1/2+1.5\int(\widetilde F-1)$。実際、$\sigma(l)=|\{\widetilde F^2>l\}|$ とすると $l^{1/s}\sigma(l)$ は $l\ge1$ で非増加であり、$l^{-1/s}dl$ に関する同順の積の不等式から

$$
 \frac{\int(\widetilde F-1)}{\widetilde A-1}
 =\frac{\int_1^\infty \sigma(l)/(2\sqrt l)\,dl}{\int_1^\infty \sigma(l)\,dl}
 \ge\frac{1-s}{2-s}>\frac13
$$

となる。一定形は直接確認できる。

$a=0$ では距離核を $P$ から右の残りを引いたものとし、両残差の特異部を相殺する。すなわち $v_y=D_y-\mathbf1_{a=0}D,\ l_y=R_y-\mathbf1_{a=0}R$ とすれば

$$
 \widetilde D=(1+p(0+))D+\int_0^w v_y\,dy,\qquad
 \widetilde R=(1+p(0+))R+\int_0^w l_y\,dy .
 \tag{3}
$$

## 4　試行汎関数の下界

[試行密度](../lower/README.md) §2 を $D_v(x)$ とする。全ての $\theta_j$ を $1/2$ とした部分と $P$ の一次変化は、$C$ を固定した $J$ の方向 $h_y/2$ の対数振幅微分に一致する。基準で $D(1)=0$ なので密度の式に $C$ の微分項は不要である。従って

$$
 \widetilde J\ge J_-+\int_0^w
  \left[\underbrace{\tfrac12\int_a^d D_v(x)dx}_{\mathrm{lin}}
       +\underbrace{(\widetilde C-C)d_y}_{\mathrm{ep}}
       -\mathrm{cost}\right]dy .
 \tag{4}
$$

$[a,d]$ 上で、引数 $x$ を固定した三重積の絶対寄与の上界に
$\max(1/2-\ell(M(x)),E(M(x))-1/2)$ を掛けて積分したものを cost とする。絶対寄与には Bhi,TEhi,Qhi,Qrhi の和を使う。$a=0$ のとき左端の費用と線形積分は[別扱い](interval.md)とする。$d\le0.998$ のため無効な右端の列は使用しない。

## 5　符号付き二次形式を抑える

任意の実関数 $f\in L^2$ について $\widetilde Q(f,f)\le\gamma\langle f,\widetilde L f\rangle$ を次の係数で示す。

|$i$|54–60|61–65|66–75|76–99|
|---|---:|---:|---:|---:|
|$\gamma$|0.71|0.70|0.68|0.66|

[整数検査](energy.py)では $n=256$ 等分し、セル添字 $j,k$ は0始まり。$t$ を表の各列の最小の $i$ とする。セル対上では $X=\widetilde F(|x-y|)\ge f_{jk}$ で、

$$
 f_{jk}=\max\left(1,\sqrt{t/100-10^{-6}}\left(\frac{|j-k|+1}n\right)^{-b}\right).
$$

$j+k<n$ で $\widetilde W$ が正のときは、積分区間の重みを純べきで上から評価し

$$
 \widetilde W\le Xg_{jk},\qquad
 g_{jk}=\frac{[(1-j/n)(1-k/n)]^q-(jk/n^2)^q}{q}.
$$

これは $(t(t+d))^q/q$ の微分を使い、端点をセルの左端に寄せた式である。負の場合にも同じ上界が使える。$j+k\ge n$ なら積の因子は全て1以上なので $\widetilde W\le1-(j+k)/n$。従って $\gamma\widetilde P(|x-y|)-\widetilde W$ の下界は前者で $\min_{X\ge f_{jk}}(\gamma X^2-g_{jk}X)$、後者で $\gamma f_{jk}^2+(j+k)/n-1$ である。

下へ丸めた値の $10^7$ 倍を整数行列 $K$ とする。全行和が正であり、$\mathrm{diag}(K\mathbf1)-K+10^7\mathbf1\mathbf1^T$ は正定値である。後者を $n10^7$ で割り $S^2,\ S=256\cdot10^5$ を掛け、整数行列 $LL^T$ を引いた残りが正の対角成分を持つ狭義対角優位行列であることを検査した。浮動小数の分解は $L$ の提案にだけ使う。冪は整数比較で安全側を確かめる。セルごとの平均ゼロ部分には行和が、セル定数部分には行列の検査が効く。定数方向はラプラシアンの核なので、所要の二次形式の上界が従う。

## 6　高さ方向に一度だけ二乗する

基準の核 $P(\max(x,y))$ のラプラシアンを $L_0$ とすると $\widetilde L\ge L_0\ge1$ が平均ゼロ上で成立する。$m_F=xP(x)+\int_x^1 P$、$\|f\|_*^2=\langle f,L_0^{-1}f\rangle$ とおく。[区間平均を引く等長写像](../../ratio_crest/sensitivity/lower.md) §2 と部分積分より、平均ゼロの $f$ に対し

$$
 \|f\|_*^2=\int_0^1\frac{f^2}{m_F}
       +\int_0^1\frac{(\int_0^x f)^2}{x}\,d(1/m_F).
$$

(2) の補正の下界は $-\|\widetilde D\|_*\|\widetilde R-\gamma\widetilde D\|_*$。ここで二つの残差を組み合わせてから評価する。

$[0,m]$ を48等分し $w$ を含む小区間の上端を $h$ とする。$(w,h)$ は空の層で埋める。空なら $v_y,l_y,\mathrm{lin},\mathrm{ep},\mathrm{cost}$ はゼロとする。(3) から

$$
 X_y=\|v_y\|_*+(1+h)\epsilon/h,\qquad
 Y_y=\|l_y-\gamma v_y\|_*+(1+h)(\eta+\gamma\epsilon)/h
$$

の各積分が二つのノルムの上界となる。任意の $r>0$ について積を二乗和で抑え、それぞれに積分の Cauchy–Schwarz を用いると

$$
 \boxed{
 H[\widetilde F]\ge J_-+
 \int_0^h\left[\mathrm{lin}+\mathrm{ep}-\mathrm{cost}
       -\frac h2\left(rX_y^2+Y_y^2/r\right)\right]dy .}
 \tag{5}
$$

各 $w$ 区間で $[0,h]$ を192等分し、各高さ区間ごとに §1 と両立し得る全区間対と空の層について角括弧の下端の最小を取る。$r=0.8,1,1.2,1.4,1.6,1.8,2$ は **全ての高さに共通** に取り、積分後の最大を採用する。各基準形で48通りの最小を検査した。46件で最小の出力は $i=70$ の約 $0.015938039$。丸め前の下端で $0.0151$ を超えることを直接検査しており、(1) が従う。
