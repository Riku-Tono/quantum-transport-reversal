---
title: "量子輸送の逆転判定と端の一様評価"
subtitle: "β = 1　｜　重み付きノルム、隣接補正、全勾配への接続"
lang: ja
---

[English](../../../generalN/theta_proof/report.md) · **日本語** · [研究概要](../../README.md) · [HTML](report.html)

> 検算用のファイルはリポジトリ直下の [generalN/theta_proof/](../../../generalN/theta_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

# 結論

$N$ を入口と出口を含む総地点数、 $`n=N-1,\ a=d/J>0`$ とする。
距離に反比例する結合、すなわち $`\beta=1`$ について、[前報](../delta_proof/report.md) で残っていた帯を覆う。
既報の解析補題と計算機援用証明を前提に、次を得た。

$$
 \boxed{\qquad N\ge14,\quad a>0\qquad\Longrightarrow\qquad
 \frac{F(-a)-F(a)}{a}\ge 0.01 .\qquad}
$$

**物理的な帰結**　 $`J,d,\kappa>0`$ を固定する。各 $`N\ge14`$ について、十分大きいすべての有限な出口ノイズ比 $r$ で、同じ $r$ のままノイズ強度を動かすと流束の優劣が少なくとも一度入れ替わる。従って逆転が永久に消える有限の上限はない。必要な $r$ の下限は $`N,d/J,\kappa/J`$ に依存してよい。任意の小さな $r$ での逆転や、交点の一意性はこの結果の範囲外である。

## 判定量と符号

[同時極限の判定式](../codex_proof/F_criterion.md) の向きに従い、出口を $`0`$、入口を $n$ とする。
$`C_{ij}=1/|i-j|`$（対角ゼロ）、 $`X=\operatorname{diag}(1,\ldots,n),\ t_i=1/i`$。
$C+h X$ の実正規直交固有ベクトルを列に並べた行列を $V$ とする。
$`P_{ij}=V_{ij}^2,\ f_j=(t^{\mathsf T}V_{\cdot j})^2/(t^{\mathsf T}t),\ b_j=P_{nj}`$ により

$$
 F(h)=f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b),\qquad
 \Delta F=F(-a)-F(a)
$$

と定める。 $+$ は定数方向でゼロ、その直交補空間での逆である。
この判定式の $F(h),P$ と、以降の幅 $m$ の行列 $`F,P_s`$ は区別する。

$`g=\Gamma/J`$、 $`\phi_\pm=\Phi_\pm/J`$ とする。上記の判定式により $`g\downarrow0,\ rg^2\to\infty`$ で
$`(g/n)(\phi_+^{-1}-\phi_-^{-1})\to\Delta F`$。従って $`g=r^{-1/4}`$ を選べば、十分大きい有限の $r$ で下り優勢になる。
[強ノイズ側の既報](../codex_proof/overview.md) によれば同じ $r$ で $g$ を十分大きくすれば上り優勢になる。流束の連続性から先の帰結を得る。

## どの区間を新しく証明したか

| 条件 | $`\Delta F/a`$ の保証 | 根拠 |
|---|---:|---|
| $`13\le n\le14033,\ a>0`$ | $`\ge .01`$ | [前報の接続](../delta_proof/coverage.md) |
| $`n\ge14034,\ 0<an\le6.75`$ | $`>.024`$ | [小勾配の評価](../delta_proof/small675.md) |
| $`n\ge14034,\ a\ge.000481`$ | $`\ge .01`$ | [既報の表](../residual_proof/report.md) と [幅 1024 の再評価](../delta_proof/coverage.md) |
| $`n\ge14034,\ an>6.75,\ 0<a<.000481`$ | **$`>.33`$** | [今回の両端の合算](finish.md) |

最後の行では $`m=\lfloor3.2/a\rfloor\ge6652`$ を選ぶ。整数 $m$ に上限を置かず、各幅に対応する実数勾配を全て含めた。
既報の十分条件 $`P_n\le2.58`$ や $`Q_m\le2.18`$ 自体の全称証明は行っていない。
ここでは直交射影の偏極公式を使って、残差の下側を直接評価した。

## 重み付きノルムと対角補正

幅 $m$ の鎖で $`R_m=t^{\mathsf T}t,\ H_b=e_1e_1^{\mathsf T},\ H_d=tt^{\mathsf T}/R_m`$ とする。
プライムは反転、 $`[A,B]=AB-BA`$ とする。 $`[C,U_s]=H_s-H_s'`$ の反対称解を用い、
$`G=[X,C],\ J_{ij}=\operatorname{sgn}(i-j)/(2R_m(i-j)^2)`$（対角ゼロ）、 $`W_s=U_s-J`$ と書く。
ここで $J$ は切り取り用の行列である。 $`K_b=-GU_b,\ K_d=\mathbf1(t+t')^{\mathsf T}/R_m-GU_d`$ とし、
$S$ は [切り取り §2](../residual_proof/taper.md) のテプリッツ行列とする。

$$
\begin{aligned}
 \delta_b&=U_b^{\mathsf T}\mathbf1,\qquad
 \delta_d=U_d^{\mathsf T}\mathbf1-(t-t')/R_m,\\
 (P_s)_{ij}&=\operatorname{sgn}(j-i)\delta_{s,j},\qquad
 \Theta_s=S-K_s+P_s \quad(s=b,d).
\end{aligned}
$$

$v$ には各行列を $d+b/2$ の順で合成してからノルムを取る。
$`m\ge6652,\ F_{ii}=(m-i)/(m-1)`$ で、 $`d(M)=\sqrt{3/m}\|MF+FM^{\mathsf T}\|_F/2`$ とする。
$h$ は $`\alpha_m=1/(2R_m)`$ を含む合成列、 $Y(h)$ は上隣接列が $h$ の反対称行列である。
次は全ての幅に共通の上界である。

| 評価した量 | $b$ | $d$ | $v=d+b/2$ |
|---|---:|---:|---:|
| [列和を分けた評価](theta.md) $`d(\Theta)`$ | 1.522 | .697 | .631 |
| [切り取りに使う評価](theta.md) $d(S-K)$ | 1.611 | .714 | .635 |
| [一次項](weighted_v.md) $`\lVert F[X,W]F\rVert_F/\sqrt m`$ | .642 | .172 | .314 |
| [定数項の補正](correction.md) $`\sqrt m\,\lVert\operatorname{off}[C,Y(h)]\rVert_F`$ | .158 | .0882 | .116 |
| [一次項の補正](correction.md) $`\lVert [X,Y(h)]_0\rVert_F/\sqrt m`$ | .0078 | .002 | .0036 |

**列和の扱い**　 $`\Theta=S-K+P`$ の $`P_{ij}=\operatorname{sgn}(j-i)\delta_j`$ は、
[同じ行を繰り返す行列](alt.md) で近似できる。重み付き誤差は $b,d,v$ の順に $.0092,.0070,.0111$ 未満。
この近似で $K$ の遠い固有値対との打ち消しを評価できる。残差へ戻すときは $S-K$ を直接評価し、列和を二度数える損失を避けた。

**符号を残す箇所**　偏極後の内積では $v=d+b/2$ から $b,d$ の交差項が消える。
[最後の検算](../../../generalN/theta_proof/finish.txt) でノルム積の和は $3.054$ 未満、残る混合内積による損失は $.718$ 未満となる。
両者に掛かる係数は $1/2$ なので、主要係数 $2.219$ の下界から $.33$ より大きな余裕が残る。

## 検算と依存関係

数式の導出と有限個の区間検査を組み合わせた計算機援用証明である。新しい計算のほか、
[既報の11件](../../../generalN/theta_proof/previous.txt) を再実行して保存済みの出力と行ごとに照合した。既報の解析部分を含め、外部査読と形式証明支援系による検証は受けていない。

このディレクトリで Python 3.13、python-flint 0.9.0、NumPy 2.5.5、Pandoc を使用した。
最適化オプションを外して実行する。既報の各フォルダーは同じ親ディレクトリに置く。

~~~text
python -X utf8 -B check.py
python -X utf8 -B previous.py
python -X utf8 -B build_report.py
~~~

- [check.py](../../../generalN/theta_proof/check.py) は [列和近似](../../../generalN/theta_proof/alt.py)、[一次項](../../../generalN/theta_proof/weighted_v.py)、[隣接補正](../../../generalN/theta_proof/correction.py)、[内側](../../../generalN/theta_proof/theta.py)、[合算](../../../generalN/theta_proof/finish.py) を再計算して記録と照合する。[結果](../../../generalN/theta_proof/checks.txt)
- [小行列での照合](../../../generalN/theta_proof/sanity.py) は恒等式の符号や係数を確認する浮動小数計算である。[結果](../../../generalN/theta_proof/sanity.txt) を一様評価には使わない。
- [previous.py](../../../generalN/theta_proof/previous.py) は既報の7件と前報の4件を一時ディレクトリで照合する。強ノイズ側の独立の結果は既報を引用した。
- [build_report.py](../../../generalN/theta_proof/build_report.py) は [統合版](report.html) の数式を MathML に変換し、参照先を検査する。
