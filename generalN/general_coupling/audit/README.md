# 係数の監査と一般結合の導出

[English](README.en.md) · **日本語**

対象は $N\ge3$、$n=N-1$、入口 $1$、出口 $N$、距離だけに依存する実結合 $J f(|i-j|)$ である。数学的な出発点は [初期報告 §§1–4](../../../ja/generalN/report.md) の行列方程式とする。以下では特に、[独立点検 §8 項6](../../../ja/generalN/claude_beta_positivity_review/report.md) で未確認だった、元の方程式から出口比無限大の有限和への移行を証明する。

## 1　どの極限の符号か

$\Gamma,d,J,\kappa>0$、出口の比 $r\ge0$、$\sigma\in\{+1,-1\}$ とする。
$\sigma=+1$ が上り、$\Delta\Phi=\Phi_+-\Phi_-$ とする。ここで使う係数の定義は

$$
 c_N[f]=\lim_{r\to\infty}\lim_{\Gamma\to\infty}
 \frac{J\Gamma}{d}\left(\frac1{\Phi_+}-\frac1{\Phi_-}\right).
 \tag{1}
$$

最初は $N,r,f,J,d,\kappa$ を固定する。この順序なら、内側の極限 $c_N(r;f)$ と流束差の極限の関係は

$$
 \lim_{\Gamma\to\infty}\frac{\Gamma^3\Delta\Phi}{dJ^3}
 =-\frac{c_N(r;f)}{t_0(r;f)^2},\qquad t_0(r;f)>0 .
$$

後で示すように $t_0(r;f)$ は $r\to\infty$ で発散し、上式右辺そのものはゼロに収束する。
$c_N[f]>0$ なら十分大きい各有限 $r$ を固定したうえで、十分大きい $\Gamma$ について $\Delta\Phi<0$。
有限な全てのパラメータでの符号や、二つのパラメータを任意の経路で同時に発散させた場合の一様性はこの主張に含めない。

以下、$T_{ij}=f(|i-j|)$、$T_{ii}=0$ とし、特記しない限り $f(j)>0$。
導出には、内部 $1,\dots,n$ の非零辺のグラフが連結で、出口への非零辺が少なくとも一本あれば十分である。
例えば $f(1)\ne0$ なら、この二条件は他の値にかかわらず満たされる。符号付き実結合の場合も同じ導出が使える。

## 2　元の方程式を非対角成分で消去する

$P_i=|i\rangle\langle i|$、$D=\operatorname{diag}(0,1,\dots,N-1)$、
$H_\sigma=JT+\sigma d D$ とする。
$\mathcal D[A]\rho=A\rho A^*-(A^*A\rho+\rho A^*A)/2$ として

$$
 0=-\mathrm i[H_\sigma,\rho]+\sum_i\Gamma_i\mathcal D[P_i]\rho
      +\kappa\mathcal D[|1\rangle\langle N|]\rho,\quad
 \Gamma_i=\Gamma\ (i<N),\quad \Gamma_N=r\Gamma,\quad
 \operatorname{Tr}\rho=1,\quad\Phi_\sigma=\kappa\rho_{NN}.
$$

有限次元の定常密度行列の存在は、時間発展が密度行列を保つことから時間平均の収束部分列を取れば従う。
ここではその性質も直接確認できる。散逸項中の係数を各 $A$ の平方根倍率に吸収し、
$V=-\mathrm iH_\sigma-\sum A^*A/2$ とする。小さい時間刻み $h>0$ に対して
$\rho\mapsto(I+hV)\rho(I+hV)^*+h\sum A\rho A^*$ は正値半定性を保ち、
恒等作用素に $h$ 倍の生成作用素を加えたものと $O(h^2)$ で一致する。固定時間で刻みをゼロにした積極限が正値半定性を保ち、トレースの導関数はゼロである。

$x=r+\kappa/\Gamma$、$q=(1+x)/2$ とする。
$G$ は非対角成分に作用し、内部の対には $1$、出口を含む対には $q$ を掛ける。対角にはゼロとする。
再注入項を展開すれば $0=-\mathrm i[H_\sigma,\rho]-\Gamma G\rho+\Phi_\sigma(P_1-P_N)$。
$\Phi_\sigma=0$ なら $\rho$ との内積の実部から全ての非対角成分が消え、連結性から $\rho=I/N$ となり矛盾する。
したがって $X=\rho/\Phi_\sigma-I/\kappa$ は

$$
 -\mathrm i[H_\sigma,X]-\Gamma GX+P_1-P_N=0,\qquad X_{NN}=0,\qquad
 \frac1{\Phi_\sigma}=\frac{N}{\kappa}+\operatorname{Tr}X .
$$

同次方程式の解は同じ内積の議論でスカラー行列となり、$X_{NN}=0$ によりゼロになる。このため $X$ と定常状態は一意である。

行列空間の内積を $\langle X,Y\rangle=\operatorname{Tr}(X^*Y)$ とし、$Q$ は非対角への射影、$Pp=\operatorname{diag}(p_1,\ldots,p_n,0)$ は埋め込みとする。
$\operatorname{ad}_TZ=[T,Z]$ と置き、

$$
 A=Q\operatorname{ad}_T P,\quad
 C=Q\operatorname{ad}_T Q,\quad B=Q\operatorname{ad}_D Q,\quad
 S_\sigma=JC+\sigma d B,\quad U=G^{-1}\big|_{\operatorname{ran} Q}.
$$

最後の記号は非対角部分空間に制限してから逆を取る意味である。
$C,B$ は自己共役である。$X=Pp+\xi,\ \xi=QX$ と分けると

$$
 (\Gamma G+\mathrm i S_\sigma)\xi=-\mathrm i J A p,\qquad
 -\mathrm i J A^*\xi+e_1=0 .
$$

最後の対角行はトレースゼロにより従う。非対角部分を消去して

$$
 J^2 A^*(\Gamma G+\mathrm i S_\sigma)^{-1} A p=e_1 .
$$

$q>0$ を固定し、$\Gamma$ が十分大きいところでは逆行列のノイマン級数が収束する。
$A p$ は転置に対して反対称で、$B,C$ は対称と反対称を入れ替え、$U$ はどちらも保ち、$A^*$ は対称行列を消す。このため奇数回の $S_\sigma$ を含む項はゼロである。従って

$$
 \frac{J^2}{\Gamma}
 \left[\widehat L-\Gamma^{-2} A^* U S_\sigma U S_\sigma U A
       +O(\Gamma^{-4})\right]p=e_1,\qquad \widehat L=A^*UA .
$$

$\widehat L$ は出口を接地したラプラシアンで、辺重みは内部 $2T_{ij}^2$、出口 $2T_{iN}^2/q$ である。連結性から正定値である。
$\widehat u=\widehat L^{-1}e_1,\ \widehat v=\widehat L^{-1}\mathbf1$ とすると、
$t_0=\mathbf1^{\mathsf T}\widehat u>0$（最小値原理）である。逆行列を展開し $+$ と $-$ の差を取ると
$\operatorname{Tr}X_\sigma=\Gamma t_0/J^2+O(\Gamma^{-1})$ および

$$
 \frac{J\Gamma}{d}\big(\operatorname{Tr} X_+-\operatorname{Tr} X_-\big)
 =2\langle UA\widehat v,(CUB+BUC)UA\widehat u\rangle
 +O(\Gamma^{-2}) . \tag{2}
$$

この評価は各固定 $q>0$ のコンパクト近傍で一様である。各逆作用素のノルムをその近傍で有界にできるためである。
よって固定 $r$ の経路 $q=(1+r+\kappa/\Gamma)/2$ でも極限は (2) の右辺の主項で $q=(1+r)/2$ とした値になる。これが $c_N(r;f)$ である。
$\Delta\Phi=-\Phi_+\Phi_-(1/\Phi_+-1/\Phi_-)$ から §1 の符号が従う。

## 3　出口比の極限と一般の有限和

ここから添字 $i,j,\ell$ は $1,\ldots,n$ とする。$b_i=T_{iN}$、
$R=\sum b_i^2$、$w_i=b_i^2/R$、$D_b=\operatorname{diag}(b_i^2)$、

$$
 (Lz)_i=\sum_{j\ne i}T_{ij}^2(z_i-z_j),\qquad
 \widehat L=2(L+q^{-1}D_b).
$$

任意の $y$ に対し $\alpha=\mathbf1^{\mathsf T}y$ とし、
$2\widehat L^{-1}y=(q\alpha/R)\mathbf1+z_y(q)$ と分離する。
すると $(L+q^{-1}D_b)z_y(q)=y-\alpha w$ で、行を足すと $w^{\mathsf T}z_y(q)=0$。
$L$ は $w^\perp$ から $\mathbf1^\perp$ への同型で、$D_b$ もこの二空間の間の写像である。
従って $z_y(q)=z_y+O(q^{-1})$、$Lz_y=y-\alpha w$、$w^{\mathsf T}z_y=0$。
とくに

$$
 u=z_{e_1},\qquad v=z_{\mathbf1},\qquad
 Lu=e_1-w,\quad Lv=\mathbf1-nw,\qquad t_0=\frac{nq}{2R}+O(1).
$$

$2UA\widehat L^{-1}y$ の極限を $Z_y$ と書く。内部では
$(Z_y)_{ij}=T_{ij}((z_y)_j-(z_y)_i)$、出口では
$(Z_y)_{iN}=-\alpha b_i/R$、$(Z_y)_{Ni}=\alpha b_i/R$。
一方、$2UBUA\widehat L^{-1}y$ の極限 $Y_y$ は内部で $(i-j)(Z_y)_{ij}$、出口でゼロとなる。
(2) の極限は

$$
 \tfrac12\{\langle C Z_{\mathbf1},Y_{e_1}\rangle+
              \langle Y_{\mathbf1},C Z_{e_1}\rangle\}.
$$

内部での交換子は

$$
 (CZ_y)_{ij}=\sum_{\ell\ne i,j}T_{i\ell}T_{\ell j}
 ((z_y)_i+(z_y)_j-2(z_y)_\ell)+2\alpha b_i b_j/R
 \quad(i\ne j).
$$

$\Delta_{ij}g=g_i-g_j$ と略す。
$\Delta_{ij}u(v_i+v_j-2v_\ell)+\Delta_{ij}v(u_i+u_j-2u_\ell)$
は $2(\Delta_{i\ell}u\Delta_{i\ell}v-\Delta_{j\ell}u\Delta_{j\ell}v)$ に等しい。
これを各三角形でまとめると、辺 $ij$ に掛かる距離因子は $(\ell-i)+(\ell-j)$ になる。
従って一般の $f$ で厳密に

$$
\begin{aligned}
 W_{ij}&=T_{ij}\sum_{\ell\ne i,j}(2\ell-i-j)T_{i\ell}T_{\ell j},\\
 C_{\rm int}&=2\sum_{i<j} W_{ij}\Delta_{ij}u\,\Delta_{ij}v,\\
 C_{\rm exit}&=\frac2R\sum_{i<j}(j-i)T_{ij}b_i b_j(\Delta_{ij}v+n\Delta_{ij}u),\\
 c_N[f]&=C_{\rm int}+C_{\rm exit}.
\end{aligned} \tag{3}
$$

ここでは $N$ を固定している。$N$ を同時に動かす極限交換は使っていない。
(3) の導出自体は内部振幅と出口振幅が実対称な場合に有効で、次の畳み込み表示に距離依存性を用いる。

## 4　グラフと規格化

$d'=j-i>0$ とし $G_{d'}(M)=\sum_{m=1}^M(2m+d')f(m)f(m+d')$ と置く。
$i<\ell<j$ の項は $\ell\mapsto i+j-\ell$ で消え、従って

$$
 W_{ij}=f(d')\{G_{d'}(n-j)-G_{d'}(i-1)\}.
$$

正の $f$ では $G_{d'}$ が狭義増加なので $\operatorname{sgn}W_{ij}=\operatorname{sgn}(n+1-i-j)$。
この符号則は単調性やべき乗を使わない。

$L_W$ を辺重み $W_{ij}$ の符号付きラプラシアンとし、
$h_i=\sum_{j\ne i}(j-i)T_{ij}b_i b_j$ とする。$L^\dagger$ を平均ゼロ上の逆で定数を消すものとする。
$a=e_1-w,\ z=\mathbf1-nw$ と置けば

$$
 c_N[f]=2a^{\mathsf T}L^\dagger L_W L^\dagger z
 +\frac2R h^{\mathsf T}L^\dagger(z+na).
$$

$L^\dagger a$ は平均ゼロ上で
$\frac12\sum_{i<j}T_{ij}^2(\Delta_{ij}g)^2-a^{\mathsf T}g$ を最小にする一意の $g$ である。$L^\dagger z$ も同様。
この変分原理が直接評価するのは二つの解で、符号付き双線形項を含む $c_N$ の正性には別の評価が必要である。

$\lambda>0$ で $f\mapsto\lambda f$ とすると、$R,L$ は $\lambda^2$ 倍、$w$ は不変、
$u,v$ の差は $\lambda^{-2}$ 倍、$W,h$ は $\lambda^3$ 倍になる。従って

$$
 c_N[\lambda f]=\lambda^{-1}c_N[f].
$$

$f(1)>0$ のとき $J$ を $Jf(1)$ に、$f$ を $f/f(1)$ に取り直しても $H_\sigma$ は同じである。
係数の値は規格化に従って変わるが、正負は変わらない。同様に固定 $N$ の解析で $f(n)$ を単位にできる。

## 5　監査の結論と照合

**全結合。** $f=1$ では $w=\mathbf1/n,\ v=0$、定数を除き $u=e_1/n$ である。
内部項はゼロ、出口項は $2\sum_{j=2}^n(j-1)/n=n-1$。よって全ての $N\ge3$ で $c_N[1]=N-2$。

**逆距離。** [有理数の計算記録](results.csv) によれば $f(j)=1/j$ で $c_{13}=1.210647479654\ldots$、
$c_{14}=-4.896004871467\ldots$ である。$N=14$ の正確な分数は

~~~text
-219673476029993885669491262632073866530535977493646549692996962481323527006503
/44867903892453900622755698566429098704839048565653790870162788486543714174681
~~~

これは (1) と同じ順序で得た係数である。[初期の計算データ](../../results/exact_strong_noise_beta1.json) が $N=14$ で記録したのは符号のみなので、今回分子・分母も計算した。

**計算方法。** リポジトリ直下から次を実行する。Python 標準ライブラリだけを使う。

~~~sh
python -B generalN/general_coupling/audit/check.py
python -B generalN/general_coupling/audit/check_necessity.py
~~~

[check.py](check.py) は (2) と (3) から独立な二経路で求め、45 件で有理数として一致した。
$M=qL+D_b,\ D(q)=\det M$ は $n-1$ 次である。実際、$L$ は階数 $n-1$ で、
$q^{n-1}$ の係数は定数ベクトルに対応する $D_b$ の成分 $R/n$ と $L$ の非零固有値の積で正である。
$\widehat L^{-1}y=q\operatorname{adj}(M)y/(2D(q))$ で、余因子行列の最高次係数は定数方向への射影の定数倍。
内部の差を取ると最高次が消え、出口では $U$ が $q^{-1}$ を掛ける。
従って $D(q) UA\widehat L^{-1}y$ は多項式で高々 $n-1$ 次。
(2) より $qD(q)^2c_N(2q-1;f)$ は高々 $2n-1$ 次である。
$q=1,\ldots,2n+1$ の値から前進差分で分子の $2n-1$ 次係数と $D$ の $n-1$ 次係数を求め、前者を後者の二乗で割る。
これは有限な巨大 $q$ で値を近似する操作を含まない。
$N=3,\ f(2)=1/2$ では有限比でも初期報告の $F_3$ と一致する。
標本は全結合・逆距離の $N=3,\ldots,14$、非べき乗有理列・階段列・最近接のみの $N=3,\ldots,9$ で、倍率 $7/3$ も検査した。
最近接のみでは全三角形積がゼロになる。これらの有限検査と §§2–4 の一般証明を区別する。
[追加の必要性検査と証明](necessity.md) も参照されたい。

## 6　既存資料の依存関係

会話記録は論点と来歴の確認に利用した。log8–13 は初期の流束差と三地点問題、log14–17 は有限 $r$ の一般式と 13/14、log18–27 は有限位相緩和での境界や別の勾配条件、log28–30 は三角形分解と臨界指数の推測、log31–32 は全鎖の証明と反証テスト、log33–35 は応用や次の課題の提案である。今回の符号定理に必要な根拠は以下の数式・コード・計算記録から取った。無関係な勾配の定理や物理的応用を独立に再証明したとは主張しない。

|資料|点検した論点|一般の $f$ への移行|
|---|---|---|
|[初期報告](../../../ja/generalN/report.md)・[元の実装](../../qtransport.py)|定常状態、再注入、$x$、強位相緩和の符号。ここでの (2) は非対角空間で取り直した|実対称で連結なら可能。係数は有限個の振幅と比の有理関数であり、一般に $\beta$ 自体の有理関数ではない|
|[初期の有理数実装](../../exact_strong_noise.py)・[出口比無限大の実装](../../claude_beta_star/cinf.py)|接地行列、平方重み、内部の定数モード、出口の係数 2。大きい有限比での近似を §3 で極限として証明した|一般化可能|
|[既報の連続極限](../../../ja/generalN/claude_beta_star/report.md)|三角形の中間添字の相殺と両側の和、数値零点、粗視化|和の相殺は可能。$[m(m+d')]^{1-\beta}/(1-\beta)$ という原始関数、端点べきとゼータ項、相似な連続核にはべき乗を使用。初期の漸近式は形式的な導出|
|[全鎖の本文](../../../ja/generalN/beta_positivity/proof.md) §§2–6|平均ゼロ逆作用素、入口の一格ずれ、反射交差項の消失、特異差の二乗、規格化の復元|有限格子の反射と最小値原理は残る。$f(j)/f(n)=(j/n)^{-\beta}$ と連続核の特定、誤差の指数、特異差の下界をそのまま一般化できない|
|[小さい鎖](../../beta_positivity/small/README.md)・[中間の鎖](../../beta_positivity/blocks/README.md)|隣接差の非正非対角、正の行和、単調な上下解、三角領域の重み。前者は整数、後者は IEEE 754 の外向き評価|非増加なら隣接差の比較は残る。各距離を共通の一指数で上下から挟んだ既存の証明書を可変指数に転用できるとは限らない|
|[連続側](../../beta_positivity/root/README.md)・[検証記録](../../beta_positivity/verification.txt)|残差からのエネルギー評価、端点値、核の超幾何展開、複素円板と補間剰余、零点区間、正の先頭補正|ここで証明された零点の一意性の範囲は $[0,0.23]$。特別な有理指数で共鳴する試行基底を任意点の評価に使えない。各補間区間全体の包含は共鳴点にも及ぶ|
|[本文 §§7–9](../../../ja/generalN/beta_positivity/proof.md)・[反証レポート](../../../ja/generalN/claude_beta_positivity_review/report.md)|正の補正と剰余の分離、三領域の接続、発散則での直前のサイズの利用、丸め値の反例|既報のべき乗では有限鎖と連続側の評価を併用する。数値的に崩れなかったこと自体を証明の前提にしない|

とくに全鎖の本文 (13) は $h=1/n$ で $6500h^{1-2\beta}+100h^{1-3\beta}$ の残差を与える。
$0.21\le\beta\le0.23$ で主補正の次数 $h^{1-4\beta}$ で割ると、$n\ge2^{34}$ なら残差は $1.18$ 未満、第一セルの利得は $1.35$ を超える。
$0\le\beta\le0.21$ では同じ残差が $0.04$ 未満で連続側の下界 $0.27$ が勝る。
残るサイズの閾値 $1024,2^{34}$ は証明上の切り分けである。
数値的な独立点検はこの評価を補強するが、大小関係の証明は元の解析と検査コードに依存する。
旧報の全ての粗視化実験や感度テスト、数値ライブラリの実装そのものを再現・形式検証したわけではない。
