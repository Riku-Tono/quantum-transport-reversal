# 臨界候補での基準形と試行残差

[English](trial.en.md) · **日本語**

[検査](check.py) ・ [求積](sums.cpp) ・ [セル積分](joint.cpp) ・ [基準点の一覧](summary.csv)

ここでは $b=b_*$、$s=2b,\ a=1-s,\ q=1-b$ とする。[臨界候補の包囲](../../ratio_tide/upper/README.md) から
$$
 .2296348528949907<b<.2296348528949908 .
$$
各行の基準点は $u=U/10^6$ で、先頭の整数 $i$ に対して
$$
 i/1000-2\cdot10^{-6}<u^s\le i/1000 .
$$
この確認には $z=(1-x)/(1+x)$ として $-\log x=2\sum_{j\ge0}z^{2j+1}/(2j+1)$ の第50項までを使い、残りを $2z^{101}/(101(1-z^2))$ で抑えた。

## 1　各列の意味

[前巻の基準形と残差](../../ratio_reef/lower/README.md) と同じく
$$
 F(x)=(u/\min(x,u))^b,\quad P=F^2,\quad
 A=1+su/a,\quad j=\int xP=\frac12+\frac{su^2}{2(2-s)} .
$$
反射を $\mathcal R$ とし、ラプラシアン $L,U_W$、$T,I,B,e$ は [連続問題の記号](../../ratio_wave/variation/README.md) §2 に従う。整数係数から前巻 §1 と同じ三つの区間で多項式と分数冪の和 $p,p_{\rm ad}$ を作る。
$$
 z=p+P/A,\qquad
 \lambda=p_{\rm ad}+j(2F+\mathcal RF)/A-I_0(2P+\mathcal RP)/A^2
$$
からそれぞれ平均を除く。表中 z1 は $z_1=(1+\langle\mathcal RP,z\rangle)/A-1$ を包む。残差と試行値は
$$
 \begin{aligned}
 D&=Lz-P+A,\qquad R=L\lambda-T-2e+\mathcal Re+2U_Wz+(I/A)\mathcal RP,\\
 H_v&=B+\langle T,z-z_1\rangle+\langle e,2z-\mathcal R z\rangle
       -\langle z,U_Wz\rangle,\qquad J=H_v-\langle\lambda,D\rangle .
 \end{aligned}
$$
summary.csv で Rhi は $\epsilon=\|D\|_2$、Rlhi は $\eta=\|R\|_2$ の上界である。z2hi, l2hi は平均ゼロにした試行関数の二乗積分の上界。$A,I,B$ の区間から $C=I/A$ を作れる。**Hlo, Hhi は真の $H[F]$ の上下界**である。$J$ への移行には以下の誤差を使う。

$v=L^{-1}D$ を平均ゼロで取れば、[端点補正の恒等式](../../ratio_surf/upper/derivation.md) により
$$
 H[F]=J+\langle R,v\rangle-\langle v,U_Wv\rangle .
$$
$L\ge1$、$|W|\le F(d)/q\le1.30 P(d)$ より $|\langle v,U_Wv\rangle|\le1.30\epsilon^2$。したがって
$$
 J\ge\mathrm{Hlo}-\epsilon(\eta+1.30\epsilon).
$$
ここで Hlo は単位を戻した値である。別途 $U_W\le \gamma L$ が二次形式として証明されていれば、反射で $W$ は符号反転し $L$ は不変なので $1.30$ を $\gamma$ に下げられる。

## 2　求積誤差

[前巻 §1](../../ratio_reef/lower/README.md) の分割、平均の相殺、$v(1)$ の補正、$H_v$ の主項の積分、補助残差 $E_0$ と同じ式を用いる。以下では同章の $v,l,V,E_l$ を順に $z,\lambda,D,R$ と読み替える。C++ の指数は $.22963485289499074\pm10^{-16}$ である。複素帯上では $b\le.23$、次数8以下、各区間の正則部の係数絶対値和が主側435未満、随伴側887未満なので、前巻と同じ上界を使える。実軸上でも $3j/A+3I_0/A^2<3$ を確認し、平均を引く前の $|z|\le436x^{-s},\ |\lambda|\le890\min(x,1-x)^{-s}$ を使う。

内側の最大添字と刻みは $224,.268$、外側は $565,.151$。表の誤差は複素帯の定数 $M$、実軸の定数 $B_0,\beta$ を用いた
$$
 \frac{2M}{\exp(4.8\pi/h)-1}+
 \frac{4 B_0\exp(-(1-\beta)nh)}{1-\beta}
$$
の上界である。前巻と同じく内側の $Kz,U_Wz$ には $x^{-s}$、$K\lambda$ には $\min(x,1-x)^{-s}$ を別に掛ける。ここで $K$ は核 $P(|x-y|)$ による積分作用素で、$J_e=e/F$ とする。

|積分|$M$|$B_0$|$\beta$|誤差上界|
|---|---:|---:|---:|---:|
|内側 $Kz$|$10^{10}$|8000|.46|$5\cdot10^{-10}$|
|内側 $J_e,\mathcal R J_e$|2000|24|.46|$1.5\cdot10^{-12}$|
|内側 $U_Wz$|$4\cdot10^{11}$|22000|.46|$1.4\cdot10^{-9}$|
|内側 $K\lambda$|$2\cdot10^{10}$|33000|.46|$2.1\cdot10^{-9}$|
|外側 $D^2$|$10^{19}$|$10^8$|0|$10^{-23}$|
|外側 $E_0^2$|$10^{25}$|$1.5\cdot10^{10}$|.46|$1.1\cdot10^{-9}$|
|外側 $H_v$ の二次項の補正後|$4\cdot10^{19}$|$7\cdot10^6$|.46|$10^{-12}$|
|外側 $H_v$ の残り|$4\cdot10^{19}$|$10^4$|.69|$4.3\cdot10^{-7}$|
|外側 $T,B$|2000|5|.23|$10^{-20}$|

**小さい係数のとき。** 全区間で係数絶対値和が主側20以下、随伴側100以下なら実軸の436と890には21と104を使う。内側の $B_0$ は $6\cdot21\cdot3,\ 6\cdot21\cdot2\cdot4,\ 6\cdot104\cdot6$ を順に切り上げる。$E_0$ の $P,\mathcal RP$ の主項の相殺後、前巻での $|K\lambda|$ の上界は $104\cdot38$、$|U_Wz-IP/A|$ の上界は $20\cdot2.6+20+21\cdot1.3\cdot8$ となる。他の項は行和 $2.6$、端点の差 $|m-A|\le3x^a$ と反射版により、合わせて $1000\min(x,1-x)^{-b}$ 以下である。従って $|E_0|\le8000\min(x,1-x)^{-b}$、$2\cdot8000^2/.54<3\cdot10^8$。$H_v$ の二次項以外には $1.3(1+5\cdot21)/.31<500$ を使う。これで表の次の行だけを変更できる。

|積分|$B_0$|誤差上界|
|---|---:|---:|
|内側 $Kz$|380|$2.5\cdot10^{-11}$|
|内側 $U_Wz$|1010|$6.5\cdot10^{-11}$|
|内側 $K\lambda$|3800|$2.4\cdot10^{-10}$|
|外側 $E_0^2$|$3\cdot10^8$|$2.2\cdot10^{-11}$|
|外側 $H_v$ の残り|500|$2.2\cdot10^{-8}$|

外側の有限和を $\mathcal S$ とし、ハットは有限和で内側を置き換えたものを表す。前巻と同じく $\mathcal S[x^{-2s}]\le\mathcal S[P^2]/u<50$ と反射版を使う。$|I-I_0|<10^{-8},\ \|P\|_2<3.5$ を検査し
$$
 \epsilon\le\sqrt{\mathcal S[\widehat D^2]+10^{-23}}+10^{-8},
 \qquad \eta\le\sqrt{\mathcal S[\widehat E_0^2]+e_0}+2\cdot10^{-7}
$$
とする。$e_0$ は表の $E_0^2$ の誤差。二番目の平方根の外では、
$10(2.1\cdot10^{-9}+3\cdot1.5\cdot10^{-12}+2\cdot1.4\cdot10^{-9})+3\cdot3.5\cdot10^{-8}$ を切り上げた。端点補正の有限和は $10^{-9}$ 単位で外へ丸めて両側に2単位を加え、球の半径以外に $6\cdot10^{-10}$ の余裕があることを確認する。

内側からの $H_v$ の誤差は $50\cdot436(3\cdot1.5\cdot10^{-12}+1.4\cdot10^{-9})$ と端点補正の誤差の2倍以下である。外側の二行と $I$ の誤差を合わせた上界には $4\cdot10^{-5}$ を使う。小さい係数のときは436を21に替え、二番目の表の誤差を用いて $1.2\cdot10^{-7}$ を使える。$\|\lambda\|_2<2.2,\ \epsilon,\eta<.001$ と §1 の恒等式により、さらに $2.21\epsilon$ を加減すれば $H[F]$ を囲う。下端は [一折れ点全域での非負性](../../ratio_reef/stationary/README.md) から0との最大を取る。$I,B$ の表では出力の外側に $10^{-15}$ を足す。

## 3　セル表と三重積

平均を除く計算、端での正則部の包囲、試行関数と二乗のセル平均、感度の試行密度 $D_v$ の式は [前巻 §2](../../ratio_reef/lower/README.md) と同じである。セルの幅は $1/2048$。両端の正則部は各2セル分。fields.csv の先頭列は基準の番号、次が0始まりのセル添字であり、Dlo 以降の列は **添字 $2,\ldots,2044$ に限り有効** である。Dhi は最終列に置く。

三重積の絶対値の扱いだけを変更した。距離 $d$ と位置 $t$ のセル添字を $j,k$ とし、前巻の $J_0(d,t)$ を考える。$j,k\ge1,\ j+k<2046$ なら、三項の和を取ってから値域を囲う。上端には $R_d(t)$ の下界を代入した式と前巻の上界の小さい方を使う。TEhi にこの和の絶対値上界を入れ、Qhi と Qrhi のこの分は0にする。上記以外は前巻の絶対寄与の上界を使う。特に $t$ が原点に接する場合の区間の合成は変更しない。$J_0$ の全項に掛かる三つの振幅は同じなので、振幅ごとの係数を共通に選ぶ限りこの処理ができる。したがって Bhi, TEhi, Qhi, Qrhi は合計で絶対寄与を評価する列である。Dlo と Dhi は符号込みの全密度の下界と上界である。

最後の3セルでは [前巻 §3 の右端の評価](../../ratio_reef/lower/README.md) に $m=.0086,\ n=.055,\ Z=1.8,\ L=2.2,\ A_+=1.85,\ v_+=1.1$ を用い、$\|P\|_2$ の上界を3.5とする。検査では $2(I_0-10^{-8})/A>A/2$ と端の符号、ノルムを確認する。左の先頭セルの正符号は joint.cpp の正則部による検査、最後のセルの随伴の負符号は右の正則部の負号と $j/A-I_0 F(1/2048)/A^2<0$ による。前巻と同じ四項の和は $0.12$ 未満となる。左端の Slower 列は未使用であり、値に意味は持たせない。

## 4　再検査

表の単位は前巻と同じ $10^{-6}$、I0 だけ $10^{-15}$。trials.txt, sums.txt, heads.csv は先頭行もデータである。Python で保存表から解析誤差の合成を検査する。C++ の計算環境は [有限和の丸め](../../ratio_tide/global/quadrature.md) §5 と同じく binary64 の最近接丸めで、演算の再結合や積和の縮約を使わない。

~~~powershell
python -B generalN/ratio_current/central/check.py
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/central/sums.cpp
cl /O2 /fp:precise /std:c++17 /EHsc generalN/ratio_current/central/joint.cpp
python -B generalN/ratio_current/central/check.py --joint .\joint.exe
python -B generalN/ratio_current/central/check.py --joint .\joint.exe --sums .\sums.exe
~~~

後の二つはセルのみ、またはセルと求積和を再計算して比較する。別の作業用コピーで両方の実行ファイルを指定し --build を付ければ、試行関数から全表を再生成できる。--source は当初の分割出力を集約する場合に限る。表が同じであることと基準の番号が必要な範囲を覆うことは別々に確認する。
