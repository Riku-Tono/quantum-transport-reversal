---
title: "全地点数・全勾配の証明（theta_proof）の査読"
subtitle: "論理の点検、検算の再実行、実際の行列との突き合わせ　｜　β = 1, n = N − 1, a = d/J"
lang: ja
---

[English](../../../generalN/claude_theta_review/report.md) · **日本語** · [研究概要](../../README.md) · [HTML](report.html)

> 検算用のファイルはリポジトリ直下の [generalN/claude_theta_review/](../../../generalN/claude_theta_review/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

# 0　結論

査読の対象は [theta_proof/report.md](../theta_proof/report.md) の主張

$$
 N\ge14,\quad a>0\quad\Longrightarrow\quad \frac{F(-a)-F(a)}{a}\ge0.01
$$

であり、特に今回新しく覆われた帯

$$
 n\ge14034,\qquad an>6.75,\qquad 0<a<0.000481\qquad\Longrightarrow\qquad \Delta F/a>0.33
$$

の証明（[finish.md](../theta_proof/finish.md)、[theta.md](../theta_proof/theta.md)、[weighted_v.md](../theta_proof/weighted_v.md)、[correction.md](../theta_proof/correction.md)、[alt.md](../theta_proof/alt.md)）である。

**査読した範囲では、証明を崩す誤り、論理の穴、反例は一つも見つからなかった。** 新しい五つの文書は式を一行ずつ追い、検算コードは本文の式と対応することを確かめ、表に載っている上界はすべて実際の行列から測った値と比べた。測った値が上界を超えた箇所はない。

確認の強さは次の三つに分かれる。

| 区分 | 内容 | 節 |
|---|---|---|
| 論理を追って確認した | 場合分けの網羅、finish.md の全節、theta.md の全節、alt.md、correction.md、weighted_v.md の §1 と §3–5、五本の検算コードと本文の対応、各上界が幅 $m$ について悪化しないこと | §3 |
| 再実行して記録と一致した | 今回の 6 件（check.py）と既報の 11 件（previous.py） | §2 |
| 実際の行列と突き合わせて矛盾が無かった（浮動小数、証明ではない） | 幅 $m=6652$ と $8192$ での表の全項目、鎖全体での残差の式と符号、極限記号の積分定数、小勾配側の各式、帯の内側での $`\Delta F/a`$ | §4 |

「完全決着」と言い切る前に残る留保は三つある。いずれも今回の証明の誤りではなく、検証の範囲の限界である。

1. **既報の解析補題の証明そのものは、今回も全部は追い直していない。** 使われている補題の主張は数値で確かめたが（§4.4）、証明の再点検は [Z_bounds.md](../residual_proof/Z_bounds.md)、[diagonal.md](../residual_proof/diagonal.md)、[第 I 部](../toeplitz_proof/report.md) の §2 などで未了である。一覧は §7。
2. **「全ての $`m\ge6652`$」の一様性のうち、上界が $m$ について増えないという部分は、コードではなく文章で主張されている。** 各式を調べた限り正しい（§3.6）。検算コードに入れておくほうが安全である。
3. **形式証明支援系と外部の査読は受けていない。** 報告書自身が明記しているとおりである。

数値で見るかぎり、定理は余裕を持って成り立っている。帯の内側で定義から直接計算した $`\Delta F/a`$ は $2.48$ から $2.50$ で、証明の下界 $0.33$ の 7 倍ほどある。

# 1　査読の方法

依頼は「本当に穴がないか」の確認なので、結論を成立させる向きではなく、崩れる箇所を探す向きで調べた。

- **独立に作り直す。** 残差、候補行列、極限記号は、証明側のコードを使わずに定義から作り直した。同じ量を二通りの定義（[reduction.md](../residual_proof/reduction.md) §3 の $`D^s+[C,H_s]`$ と、finish.md の $`\operatorname{off}(E+[C,\mathcal T_s]+[C,Y(h)])`$）で作って一致を見た箇所もある。
- **上界は実測値と並べる。** 「全ての $`m\ge6652`$ で成り立つ」とされる上界は、 $m=6652$ と $8192$ の厳密解から測った値と比べた。超過が一つでもあればその表は誤りである。超過が無いことは証明にはならない。
- **符号と係数は鎖全体で確かめる。** 偏極のあとに符号を残す内積（finish.md §4）は、鎖全体で実際の残差を作り、主要式と誤差の上界の両方を確かめた。
- **検算コードは本文と照合する。** 区間演算のコードが本文と違う式を検査していないかを読んで確かめた。

区間演算と有理数演算の内部（Arb の丸め、整数化の誤差評価）は再実装していない。再実行して記録と一致することだけを確かめた。式を追った部分は私一人の読みであり、読み落としの可能性は残る。

# 2　検算の再実行

| コマンド | 結果 |
|---|---|
| `python -X utf8 -B check.py`（theta_proof） | alt、weighted_v、correction、theta、finish、sanity の 6 件が PASS し、保存済みの出力と行ごとに一致 |
| `python -X utf8 -B previous.py`（theta_proof） | residual_proof の 7 件と delta_proof の 4 件が保存済みの出力と一致し、PASS |

[finish.py](../../../generalN/theta_proof/finish.py) の合算は、区間演算を使わずに mpmath の 50 桁で書き直した（[assemble.py](../../../generalN/claude_theta_review/assemble.py)、[記録](../../../generalN/claude_theta_review/results/assemble.txt)）。同じ入力から

$$
 \text{ノルム積の和}=3.05325,\qquad \text{混合項の損失}=0.71720,\qquad
 2.219-\frac{3.05325+0.71720}{2}=0.33378
$$

となり、finish.txt と一致した。主要係数の下界 $`M(n)>2.219`$（ $`n\ge10000`$）は有理数で確かめた。値は $2.21908$ で、余裕は $`8\times10^{-5}`$ しかないが成り立つ。

# 3　論理の点検

## 3.1　場合分けは全ての組を覆っているか

[theta_proof/report.md](../theta_proof/report.md) の表の四行について、勾配の区間が切れ目なくつながることを確かめた。

- $`n\ge14034`$ では、 $`a\le6.75/n`$（小勾配）、 $`6.75/n<a<0.000481`$（今回）、 $`a\ge0.000481`$（幅 1024 の証明書）の三つで全ての $`a>0`$ を覆う。三つ目は [coverage.md](../delta_proof/coverage.md) の表の最初の 5 行（下限 $12000$ から $`14000`$）が $`[0.000481,0.00055]`$ を覆い、それより上は [既報の表](../residual_proof/report.md) の $`N\ge8193`$ と $`N\ge16385`$ の行が覆う。
- $`13\le n\le14033`$ は [coverage.md](../delta_proof/coverage.md) §2 のとおり、各行の左端 $u$ に対する $`\lfloor6.75/u\rfloor`$ が次の行の下限以上で、隙間は無い。
- 今回の帯では $`m=\lfloor3.2/a\rfloor`$ から $`m\ge6652`$、 $`3.199<am\le3.2`$、 $`n>(135/64)m`$、 $`m/(n-1)<0.475`$ が従う。四つとも確かめた。

## 3.2　finish.md（両端の合算）

最終の不等式は

$$
 \frac{\Delta F}{a}\ \ge\ M(n)+\frac{C_*}{2}-\frac{\|R_f\|\|R_v\|+\|R_e\|\|R_d\|/2}{2a}
$$

で、直交射影 $`\Pi`$ に対して $`2\Pi-I`$ が等長であることだけを使う。次を一つずつ確かめた。

- **偏極と偶奇。** $`R_{s,0}`$ は源と同じ反転の偶奇、 $`R_{s,1}`$ は逆の偶奇を持つ。従って $`\|R_s\|^2=\|R_{s,0}\|^2+a^2\|R_{s,1}\|^2`$ で、 $`C_*`$ には定数項と一次項の交差だけが残る。
- **規格化。** $`\widehat A_s=m\alpha_mA_{s,0}`$、 $`\widehat B_s=\alpha_mB_{s,0}`$ と、鎖全体の係数 $`\alpha_n`$ との比 $`\xi=\alpha_n/\alpha_m\le1`$、 $`\theta=\alpha_n/\alpha_\infty<1.0001`$ の入り方。偶の交差項が $`-4r_*\xi\theta\langle Q,\widehat A\rangle_*`$ になること。
- **式 (1)。** $`\widehat A_s`$ が切り取りの恒等式から $`\operatorname{off}\big((m/L)\{\mathcal L(M_s)+2D_1-(D_2-D_2')/L\}+m[C,Y(h)]_0\big)`$ になること。
- **差商の有限幅誤差 $`d_s^*`$。** $`|(D_1)_{ij}|\le2\tau_s\alpha_m/(ij)`$ と $`|(D_2)_{ij}-c|\le4\tau_s\alpha_m/j`$ を、 $b,d,v$ それぞれについて前進差と対角の微分から導き直した。
- **§2 の三つの内積。** $`\langle Q,\mathcal L(T_s)\rangle_*=\langle Q,T_s\rangle_*`$、重み $`\nu_j`$ に対する $`0\le\mu_2-\nu_j\le(m/2L)\min(j/m,1)`$、 $`f_if_j(f_i+f_j)\le f_i^3+f_j^3`$ から出る係数の範囲 $`[0,2\mu_3]`$。 $`z_*`$ の式も積分比較から導き直した。
- **§3 の $`X,Y^*,E,J^*`$。** 二つの正方形が重ならないこと、他方の端から入る部分が $`D^s`$ だけでノルムが $`c_s/m`$ 以下であること、外側で三角不等式を使うこと。
- **§4 の打ち消し。** $v=d+b/2$ を代入すると四つの内積が $`-4\langle\widehat A_d,\widehat B_d\rangle_*`$ だけになる。相手が $`\widehat B_b+\widehat B_d`$ になることも確かめた。 $`q_A<0`$、 $`a_B>0`$ のとき上界の向きが正しいことも確認した。

いずれも本文のとおりで、誤りは無かった。§4.2 で同じ内容を鎖全体の数値でも確かめている。

## 3.3　theta.md（内側の定数項）

最も込み入った文書なので、節ごとに追った。

- **§1。** $`K_s`$ の固有基底での非対角 $`O_{s,ij}=\epsilon_s2x_ih_j(H_j-H_i)/\Delta`$、近い対の上界 $`N_s`$、遠い対を一方向の和 $J$ に替えたときの残り $`B_s`$、奇ブロックが列和 $`\delta_s`$ で書けること。定数 $0.501$ は同符号の $`\sum h_i^2`$ が $`1/2\pm H_m/((m+1)R_m)`$ であることから出る。
- **§2。** 増分 $`D\le a_*t`$ の改良（ $`z\ge1/4`$ で $`3.08`$）は、 $c(b)$ の最初の $`\lceil b/8\rceil`$ 項に最小行和、残りに列和の評価 (1) を使う。代入して $m=6652$ で $3.0724$ を得た。平均による相殺の式 (2) は、二次式が $`\Delta\le G`$ でも $1$ 以上になる条件 $`d\ge2G`$ と、 $`D\ge d`$（ $u=d+2$ と (1) から出る）を使う。両方とも確かめた。 $D$ について増加することから $`D=a_*t`$ に替える操作も正しい。
- **§3。** $b,d$ で階数 1 の項と近い対が同符号なので交差項が非正になること。
- **§4。** 対角の誤差 $`\gamma_s`$、 $`k_s'`$ の上下界、圧縮の誤差。 $q$ の二乗と四乗の平均の上界 $`13,\ 633`$ は $`\int_0^1(1-2\log x)^jdx`$ の値と一致する。
- **§5。** $`F^2=I/4+W+W^2`$、 $`\|[C,W^2]\|_F^2=m(m-2)(m+1)/(6L^3)`$、 $`x_+^{\mathsf T}(I/4+W^2)p_+=1/2`$ を導き直した。

**最終の不等式に入るのは theta.md の表のうち第 2 数値列 $`d(M_s)`$ と第 3 数値列だけである。** $`d(\Theta_s)`$ の列と [alt.md](../theta_proof/alt.md)（列和の階数 1 近似、 $`J'_+`$、 $`o'_s`$）は finish.md に入らない。従ってこの部分は独立の結果であり、仮に誤りがあっても最終結論には影響しない。両方とも誤りは見つからなかった。

## 3.4　alt.md、correction.md、weighted_v.md

- **alt.md。** $`\mathcal E=\|\delta\|^2+\|\widetilde\eta\|^2-2\langle\eta,\widetilde\eta\rangle`$、 $`|P-\mathbf1\widetilde\eta^{\mathsf T}|_*^2=(L/m)\mathcal E+\|\widetilde\eta\|^2/m`$、差商の上界 $`a_ia_j+(a_i-a_j)^2/12`$、 $`\mathcal E\le(2/L)\{(5/6)A+(M/12)(1+H_LA)\}`$ を導き直した。
- **correction.md。** $`-2\|d\|^2=\langle\mathcal OV,[C_m,Y(y)]\rangle`$ と $`\|d\|\le\sqrt{1+\pi^2/8}\,\|\mathcal OV\|`$、差分の分解 (2) の $`a_i,\beta_i`$、上界 $`A_s=(0.83,0.208,0.35)`$ と $`B_s=(1.916,0.70,0.78)`$、合成列の展開 $`f_if_j=g_k^2+g_k(2t-p)/L-t(p-t)/L^2`$ と係数の和を確かめた。 $`A_v`$ は $b$ と $d$ の符号が逆であることを使わないと $0.35$ に入らない。本文はそれを使っている。
- **weighted_v.md。** §1 の近い対（ $d$ で $`\log\Phi`$ の凹性を使う勾配の改良）、§3 の $`q_-\le Q\le1/r\le q_+`$ と $`|q_\sigma-Q|\le2sQ^2/(1-2sQ)`$、五階微分が一階微分に $`1-30v+120v^2\in[-0.875,1]`$ を掛けたものになること（ $`v=u(1-u)`$）、中心差分の誤差、二次モーメントの式、§4 の対角誤差の式、§5 の $`\sum_i\|(z_i-x)\widehat v_i\|^2\le6`$ を導き直した。§2 の数値定数（ $`q'<1.1`$、 $`|q''|<0.18`$、 $`|Y_s'|\le A_s+B_se^{-\lambda}`$）は独立の求積で確かめた（[記録](../../../generalN/claude_theta_review/results/slopes.txt)）。

## 3.5　検算コードと本文の対応

[finish.py](../../../generalN/theta_proof/finish.py)、[theta.py](../../../generalN/theta_proof/theta.py)、[alt.py](../../../generalN/theta_proof/alt.py)、[correction.py](../../../generalN/theta_proof/correction.py)、[weighted_v.py](../../../generalN/theta_proof/weighted_v.py) を読み、検査している式が本文の式と同じであること、区間の両端の取り方が上界の向きになっていることを確かめた。食い違いは無かった。

## 3.6　幅 $m$ についての単調性

各コードは $`m=6652`$（ $`t=\log6652`$）だけで評価し、「 $m$ が増えても上界は増えない」ことは本文が主張している。該当する式を列挙して確かめた。

| 文書 | $m$ に依存する式 | 単調性の理由 |
|---|---|---|
| theta.md §2 | $D/t$ の上界、 $`a_*t[\cdots]/d_0^2`$、 $I'$ の上界 | $`t/(2t-c)^2`$ は $`2t+c>0`$ で減少。 $I'$ は $D$ について増加し、 $`R_*`$ は $`\max(a_*/2,\,a_*t_0/d_0(t_0))`$ 以下 |
| theta.md §4–5 | $`\gamma_s`$、圧縮の誤差、 $`M_s^*/\sqrt m`$、 $`M_s^*/m`$ | $`1/m`$、 $`\sqrt{t/m}`$、 $`t/\sqrt m`$ はこの範囲で減少 |
| alt.md | $`h(x)`$、 $`(1+H_LA)/L`$ | $u$ は $t$ について増加。 $`\log m/m`$ は減少 |
| weighted_v.md | $`M_2,e_1,e_2,\eta`$、対角誤差 | いずれも $1/m$ または $t/m$ に比例する項の和。セルごとに $`m\ge\max(6652,e^{\lambda/2})`$ の最小値で評価している |
| correction.md | $`(m/L)o_s`$、 $`mB_s/L^2`$ など | $m/L$ は減少 |
| finish.md | $`d^*_s,z_*,g,\ell,j,W`$ | $`(\log m)^2/m`$ などはこの範囲で減少。 $`q_A,q_B`$ は $m$ とともに増加 |

合算も $m$ を増やして計算した（[assemble.py](../../../generalN/claude_theta_review/assemble.py)）。下界は $m=6652$ で $`0.334`$、 $`10^4`$ で $`0.369`$、 $`10^6`$ で $`0.522`$、 $`10^{15}`$ で $0.543$ と増える。**単調性の主張に誤りは見つからなかった。** ただし検算コードはこの点を検査していない（§6 の指摘 1）。

# 4　実際の行列との突き合わせ

この節の値は倍精度の計算で、丸めを管理していない。証明には使えない。主張された上界に反する値が出ないかを調べるためのものである。

## 4.1　幅 $m=6652$ での表の全項目

幅 $m$ の鎖の厳密解 $`A,\ B/R_m`$ を固有分解で作り、各文書の表の量を定義から測った（[width.py](../../../generalN/claude_theta_review/width.py)、[記録](../../../generalN/claude_theta_review/results/width_6652.txt)、[記号との比較](../../../generalN/claude_theta_review/results/width_6652_sym.txt)）。各欄は「実測 / 上界」で、順に $b,d,v$ である。

| 文書 | 量 | $b$ | $d$ | $v$ |
|---|---|---:|---:|---:|
| theta.md | $`d(M_s)`$ | 1.343 / 1.611 | .5335 / .714 | .3729 / .635 |
| theta.md | $`d(\Theta_s)`$ | 1.319 / 1.522 | .5274 / .697 | .3629 / .631 |
| theta.md | $`\lvert\mathcal L(M_s-T_s)\rvert_*`$ | .2963 / .738 | .0927 / .327 | .1003 / .384 |
| theta.md | $`\lvert O_s\rvert_*`$ | .2965 / .427 | .0930 / .170 | .1005 / .182 |
| theta.md | $`J_+`$ | .2940 / .377 | .0922 / .139 | .0995 / .143 |
| theta.md | $`J'_+`$ | .0408 / .174 | .0143 / .075 | .0144 / .074 |
| theta.md | $`\lvert O_s-U_s\rvert_*`$ | .0563 / .262 | .0187 / .122 | .0202 / .181 |
| alt.md | $`\lVert\delta_s\rVert_2`$ | .2594 / .265 | .0803 / .083 | .0875 / .090 |
| alt.md | $`\lVert\eta-\widetilde\eta\rVert_2`$ | .0001 / .0067 | .0002 / .0056 | .0001 / .0089 |
| alt.md | $`\lvert P-\mathbf1\widetilde\eta^{\mathsf T}\rvert_*`$ | .0045 / .0075 | .0012 / .0057 | .0023 / .0090 |
| alt.md | $`d(P-\mathbf1\widetilde\eta^{\mathsf T})`$ | .0047 / .0092 | .0014 / .0070 | .0022 / .0111 |
| weighted_v.md | $`\lvert\mathcal OV_s\rvert_*`$ | .0269 / .057 | .0087 / .035 | .0100 / .045 |
| weighted_v.md | $`\lvert F(V_s-T_m(Y_s))F\rvert_*`$ | .0117 / .118 | .0038 / .074 | .0042 / .099 |
| weighted_v.md | $`\lvert FV_sF\rvert_*`$ | .5230 / .642 | .0967 / .172 | .2146 / .314 |
| weighted_v.md | $`\lvert V_s\rvert_*`$ | 1.170 / 1.338 | .2167 / .323 | .4800 / .620 |
| weighted_v.md | 対角の誤差 $`\lVert D_s\rVert_2/\sqrt m`$ | .0002 / .019 | .0001 / .059 | .0001 / .062 |
| correction.md | $`\sqrt m\,\lVert q\rVert`$ | .0040 / .071 | .0009 / .0397 | .0016 / .0521 |
| correction.md | $`\sqrt m\,\lVert\operatorname{off}D\rVert`$ | .0066 / .158 | .0013 / .0882 | .0026 / .116 |
| correction.md | $`\lvert[X,Y(h)]_0\rvert_*`$ | .0001 / .0078 | .00003 / .002 | .00001 / .0036 |
| finish.md (2) | $`\lvert\widehat A_s\rvert_*`$ | 1.550 / 2.044 | .6153 / .938 | .4304 / .887 |
| finish.md (2) | $`\lvert\widehat B_s\rvert_*`$ | .5230 / .6498 | .0967 / .174 | .2146 / .3176 |
| finish.md (2) | $`\sqrt m\,\alpha_m\lVert A-A_0\rVert_F`$ | .2916 / .402 | .0988 / .210 | .0983 / .213 |
| finish.md (2) | $`\lvert\widehat A_s-\mathcal L(T_s)\rvert_*`$ | .2939 / .922 | .0910 / .441 | .0994 / .538 |

$b+d$ の列（weighted_v.md）も順に $`.0221/.067`$、 $`.0094/.145`$、 $`.4686/.766`$、 $1.048/1.593$ で上界の内側である。符号を残す内積は次のとおり。

| 量 | 実測 | 証明が使う片側の値 |
|---|---:|---:|
| $`\langle Q,\widehat A_b\rangle_*`$ | $-0.4186$ | 下界 $-2.919$ |
| $`\langle Q,\widehat A_d\rangle_*`$ | $+0.7115$ | 下界 $-0.447$ |
| $`\langle Q,\widehat B_b+\widehat B_d\rangle_*`$ | $+0.3318$ | 下界 $-0.227$ |
| $`\langle\widehat A_d,\widehat B_d\rangle_*`$ | $-0.0366$ | 上界 $0.135$ |

**上界を超える実測値は一つも無かった。** 余裕が小さいのは、既報から引き継いだ $`\|\delta_s\|_2`$（上界の 97〜98%）と、それに連動する alt.md の $`\|\widetilde\eta\|_2`$、 $`\sup|g_b|`$（95〜97%）である。 $`\|\delta_s\|_2`$ の上界 $`0.828/\sqrt{\log m+1}`$ は極限の係数 $0.8167$ に近い値なので、きわどいのは当然である。最終の不等式に入るほかの量には 12% 以上の余裕がある。

同じスクリプトで、証明が使う恒等式も機械精度で確かめた。 $`K_s`$ の固有基底での対角と非対角の式、列和の式 $`v_i^{\mathsf T}\delta=\mathbf1_{\mathrm{奇}}\,p_ig_i`$、 $`\operatorname{diag}[C,H_s]=0`$、二通りに作った $`\widehat A_s`$ の一致、 $v=d+b/2$ による混合積の打ち消しである。奇符号の関数 $`P_-,q_-`$ を偶モードの固有値で求めるために、テプリッツ行列 $W(z)$ の逆行列をレビンソン法で計算した。固有ベクトルから求めた $`q_\sigma,P_\sigma`$ との相対差は $`10^{-9}`$ 以下だった。

幅 $m=8192$ でも同じ測定をした（[記録](../../../generalN/claude_theta_review/results/width_8192_sym.txt)）。全項目が上界の内側である。 $m=6652$ からの変化は、減少するか、増えても $`10^{-4}`$ 以下だった。

| 量 | $m=6652$ | $m=8192$ | 上界 |
|---|---:|---:|---:|
| $`d(M_b),\ d(M_d),\ d(M_v)`$ | 1.3430, .5335, .3729 | 1.3424, .5335, .3726 | 1.611, .714, .635 |
| $`\lVert\delta_b\rVert_2,\ \lVert\delta_d\rVert_2,\ \lVert\delta_v\rVert_2`$ | .2594, .0803, .0875 | .2568, .0795, .0865 | .265, .083, .090 |
| $`\lvert FV_bF\rvert_*,\ \lvert FV_dF\rvert_*,\ \lvert FV_vF\rvert_*`$ | .52297, .09667, .21463 | .52300, .09673, .21464 | .642, .172, .314 |
| $`\lvert\widehat A_b\rvert_*,\ \lvert\widehat A_d\rvert_*,\ \lvert\widehat A_v\rvert_*`$ | 1.5502, .6153, .4304 | 1.5496, .6154, .4301 | 2.044, .938, .887 |
| $`\sqrt m\,\alpha_m\lVert A-A_0\rVert_F`$（ $`b,d,v`$） | .2916, .0988, .0983 | .2876, .0964, .0969 | .402, .210, .213 |
| $`\lvert\mathcal L(M_s-T_s)\rvert_*`$（ $`b,d,v`$） | .2963, .0927, .1003 | .2922, .0913, .0989 | .738, .327, .384 |

## 4.2　鎖全体での残差の式と符号

長さ $n$ の鎖に幅 $m$ の候補を実際に入れ、五つの源の残差 $`R_{s,0},R_{s,1}`$ と射影 $`\Pi`$ を作った（[chain_check.py](../../../generalN/claude_theta_review/chain_check.py)、[記録](../../../generalN/claude_theta_review/results/chain_check.txt)）。

| $n$ | $m$ | $am$ | $`\Delta F/a`$（定義） | 分解との差 | ノルム積の和 $/a$ | $`C_*`$ | 主要式との差 | 偏極の下界 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 280 | 128 | 3.2 | 2.43514 | $`9\times10^{-15}`$ | 0.956 | $+0.2581$ | .0047 | 1.836 |
| 1081 | 512 | 3.1995 | 2.47979 | $`1\times10^{-14}`$ | 1.030 | $+0.2911$ | .0017 | 1.840 |
| 1100 | 512 | 3.2 | 2.47813 | $`1\times10^{-14}`$ | 1.028 | $+0.2884$ | .0017 | 1.840 |
| 4096 | 512 | 3.2 | 2.36793 | $`5\times10^{-14}`$ | 0.907 | $+0.1771$ | .0003 | 1.853 |
| 2200 | 1024 | 3.2 | 2.48644 | $`7\times10^{-15}`$ | 1.045 | $+0.2946$ | .0009 | 1.840 |

確かめた内容は次のとおりで、五組とも成り立った。

- 定義 $`F(h)=f^{\mathsf T}(I-P^{\mathsf T}P)^+(f-b)`$ から直接求めた $`\Delta F/a`$ と、二方向を除いた分解 $`M(n)+(\langle\Pi R_f,\Pi R_v\rangle-\langle\Pi R_e,\Pi R_d\rangle/2)/a`$ が 13 桁以上一致する。 $M(n)$ の式もこれで確かめられる。
- [edge.md](../residual_proof/edge.md) (1) の主要項（符号を含む）を引いた残りが、同付録の上界 $`l_s,\ g,\ j_s`$ 以下である。
- finish.md (3) に実測の $`u,w,y,\langle Q,\widehat A\rangle_*`$ を入れた $`X_s,Y_s^*`$ が、実際の $`\sqrt m\|R_{s,0}\|_F`$ と $`\|R_{s,1}\|_F/\sqrt m`$ の上界になっている。
- $`C_*`$ は主要式 $`-4\xi^2\langle\widehat A_d,\widehat B_d\rangle_*+r_*\xi\theta\langle Q,\widehat B_b+\widehat B_d\rangle_*`$ と符号まで一致し、差は $`L_{fv}+L_{ed}/2`$ 以下である。

実際の $`C_*`$ は正で、偏極の下界を押し上げる側に働いている。証明は $`-C_*<0.718`$ という損失として数えている。

## 4.3　極限記号の積分定数

[joint.md](../residual_proof/joint.md) §1 の表（Codex の区間計算）を、等比分割のガウス求積と FFT で独立に計算した（[symbols.py](../../../generalN/claude_theta_review/symbols.py)、[記録](../../../generalN/claude_theta_review/results/symbols.txt)）。

| 量 | 独立計算 | 表の上界または区間 |
|---|---:|---:|
| $`\lVert D_b\rVert_2,\lVert D_d\rVert_2,\lVert D_v\rVert_2`$ | 1.3188, .5283, .3630 | 1.321, .532, .366 |
| $`\lVert Y_b\rVert_2,\lVert Y_d\rVert_2,\lVert Y_v\rVert_2`$ | 1.1696, .2170, .4801 | 1.171, .218, .481 |
| $`\lVert Q_0\rVert_2`$ | 2.2492 | 2.26 |
| $`\langle D_d,Y_d\rangle`$ | $-0.0734$ | $(-.076,-.071)$ |
| $`\langle Q_0,Y_v-Y_d/2\rangle`$ | 0.4979 | $(.494,.502)$ |
| $`\langle Q_0,D_b\rangle,\ \langle Q_0,D_d\rangle`$ | $`-0.4280,\ 0.7210`$ | 下界 $`-.444,\ .707`$ |

全て表と整合する。幅 $6652$ の実測（§4.1）も $`|V_b|_*=1.1696`$、 $`d(\Theta_b)=1.3191`$ とこれらの極限値に近い。

## 4.4　小勾配側と既報の補助補題

最終結論は [small675.md](../delta_proof/small675.md)（ $`n\ge3516,\ an\le6.75`$ で $`\Delta F/a>0.024`$）にも依存する。これは私の側でまだ点検していなかったので、 $`n=600,\ 3516`$ で各式を確かめた（[small_check.py](../../../generalN/claude_theta_review/small_check.py)、[記録](../../../generalN/claude_theta_review/results/small_check.txt)）。

- 恒等式 (2) $`\langle V_s,G_j\rangle_*=-\frac{n+\varepsilon_s}{2n}\langle D_\ell,D_j\rangle_*`$ は四つの組で 8 桁一致。
- (3)、(4)、§4 の表、 $`\mathbb E\mathcal I<2.711`$ は全て成立（ $n=3516$ で $`\mathbb E\mathcal I=1.684`$）。
- 式 (1) の右辺を実際の行列で計算すると $0.885$ で、実際の $`-\rho/a=0.167`$ より大きく、証明の上界 $2.629$ より小さい。

今回の証明が引用する既報の補題も、主張を数値で確かめた（[記録](../../../generalN/claude_theta_review/results/aux_lemmas.txt)、[記録](../../../generalN/claude_theta_review/results/formula7.txt)）。

| 補題 | 確かめた内容 | 結果 |
|---|---|---|
| [symbols.md](../residual_proof/symbols.md) (7) | $`[X,U]`$ の同符号非対角の式と符号、 $H$ の対数勾配が $`[0,1]`$ | 機械精度で一致 |
| [Z_bounds.md](../residual_proof/Z_bounds.md) (3),(4),(5) | $`P_\pm,L_\pm`$ の表示、 $`mq_ip_i^2\le2-z/2`$、 $`\Phi/1.147\le q_i\le\Phi+.277`$ | 成立 |
| Z_bounds.md §3, §5 | 角度の挟み、偶の重みの平均と分散（ $`0.7076<0.72`$） | 成立 |
| Z_bounds.md §4 | 増分 $`z/D_b`$ の単調性、 $`c(b)\ge bz/(2\log b+1.16)`$ | 成立 |
| Z_bounds.md (13) | $`\lVert\operatorname{off}[C,Y]\rVert_F\le(\pi/\sqrt2)\lVert z\rVert_2`$ | 最大比 $`2.206`$（上界 $`2.221`$） |
| [列和の評価](../delta_proof/report.md) (1) | $`1/D_k\le1/u+3.29/u^3`$ | 最大比 $0.982$ |
| 列和の評価 (3) | 偶で $`q_i\ge Q`$、奇で $`q_i\le Q`$ | 成立 |
| theta.md、leak.md | $`D\le a_*t`$ | 最大比 $0.75$ |

## 4.5　帯の内側での直接計算

新しく覆われた帯の内側で、定義から $`\Delta F/a`$ を直接計算した（[記録](../../../generalN/claude_theta_review/results/direct_band.txt)）。

| $n$ | $an$ | $a$ | $`m=\lfloor3.2/a\rfloor`$ | $`\Delta F/a`$ |
|---:|---:|---:|---:|---:|
| 14034 | 6.7501 | $`4.8098\times10^{-4}`$ | 6653 | 2.49647 |
| 16384 | 6.76 | $`4.1260\times10^{-4}`$ | 7755 | 2.49656 |
| 16384 | 7.3 | $`4.4556\times10^{-4}`$ | 7182 | 2.48819 |
| 16384 | 7.88 | $`4.8096\times10^{-4}`$ | 6653 | 2.47969 |

四点とも $`an>6.75`$ かつ $`a<0.000481`$ を満たす。連立一次方程式の残差は $`10^{-17}`$ 以下だった。

証明の下界は $0.333$ である。帯の内側に $`\Delta F\le0`$ の兆候は無い。

# 5　余裕はどこにあるか

最終の余裕 $0.333$ は、主要係数 $2.219$ から損失の上界 $1.886$ を引いたものである。入力の表の値を 1% ずつ悪化させたときの下界の低下を求めた（[assemble.py](../../../generalN/claude_theta_review/assemble.py)）。

| 入力 | 1% 悪化での低下 |
|---|---:|
| $`\lVert Q_0\rVert_2\le2.26`$ | 0.0068 |
| $`d(M_d)\le0.714`$ | 0.0059 |
| $`\lvert FV_vF\rvert_*\le0.314`$ | 0.0047 |
| $`\lvert FV_dF\rvert_*\le0.172`$ | 0.0039 |
| $`d(M_v)\le0.635`$ | 0.0029 |
| 残り 28 個の合計 | 0.0170 |

全入力が同時に 1% 悪化すると下界は $0.041$ 下がる。従って **全ての上界が一斉に 8% ほど緩むと余裕は消える。** 逆に言えば、個々の上界に数 % の誤りがあっても結論は残る。

実際の値との距離は大きい。finish.md の合算式に $m=6652$ の実測値を入れると次のようになる（[記録](../../../generalN/claude_theta_review/results/assemble_measured.txt)）。

| | ノルム積の和 | $`-C_*`$ の上界 | $`\Delta F/a`$ の下界 |
|---|---:|---:|---:|
| 証明（一様な上界） | 3.054 | $+0.718$ | 0.333 |
| 同じ式に実測値 | 1.259 | $-0.257$ | 1.718 |
| 実際の $`\Delta F/a`$ | | | 2.48〜2.50 |

損失の大半は、内側の定数項 $`d(M_s)`$ と一次項 $`|FV_sF|_*`$ の一様上界が実測より 20〜80% 大きいことと、符号を残す三つの内積を符号ごと捨てていることから来ている。証明の構成そのものは実測値に対して十分な余裕を持つ。

# 6　指摘事項

誤りは無かったので、以下は証明を強くするための指摘である。重要な順に並べる。

1. **単調性を検算コードに入れる。** §3.6 のとおり、各コードは $m=6652$ だけを評価し、 $m$ についての単調性は本文の一文に任されている。調べた限り正しいが、ここは「全ての $`m`$」を支える要なので、コードで $`t\in[\log6652,\infty)`$ を区間として渡すか、単調性を補題として書き出して検査するほうがよい。
2. **依存する既報の補題を一度通して査読する。** 最終の不等式が使う補題は §7 の表のとおりである。今回は主張を数値で確かめただけで、証明は追っていない。特に Z_bounds.md §2.1（対数勾配）、§4（増分）と diagonal.md (3),(4) は、今回の theta.md と weighted_v.md が何度も使う。
3. **記号の衝突を整理する。** 同じ文字が文書内で別の意味に使われている。finish.md では $h$ が合成列と $`\log m+0.58`$、 $J$ が切り取り用の行列と $`J^*`$。theta.md では $D$ が増分の逆数、記号 $`D_s`$、 $`d(\cdot)`$ の三つ、 $`U_s`$ が反対称解と階数 1 の行列、 $J$ が一方向の和と $`\sqrt{m(m+1)/(6L^2)}`$。本文は都度断っているので誤読はしなかったが、外部の査読に出す前に改めたほうがよい。
4. **最終結論に要る部分と要らない部分を分けて書く。** alt.md と theta.md の $`d(\Theta_s)`$ の列は最終の不等式に入らない（§3.3）。統合版でその旨を明記すれば、査読すべき範囲が 2 割ほど減る。
5. **$`M(n)>2.219`$ の余裕は $`8\times10^{-5}`$ である。** 成り立つが、切り上げた $1.645$ を $`\zeta(2)`$ の区間に替えれば $`2.2192`$、さらに $`n\ge14034`$ を使えば $2.2197$ まで上がる。最終の余裕には効かないので優先度は低い。

# 7　今回も点検していないもの

| 対象 | 今回したこと | していないこと |
|---|---|---|
| [Z_bounds.md](../residual_proof/Z_bounds.md)、[diagonal.md](../residual_proof/diagonal.md)、[symbols.md](../residual_proof/symbols.md) | 使われる式と不等式を数値で確認（§4.4） | 証明の再点検 |
| [第 I 部](../toeplitz_proof/report.md) §2（ $`W^{-1}`$ の符号構造）、[finite.md](../toeplitz_proof/finite.md) | [edge.md](../residual_proof/edge.md) (1) を鎖全体で確認（§4.2） | 証明の再点検 |
| [leak.md](../delta_proof/leak.md)、[列和の評価](../delta_proof/report.md) §2–4 | 上界を実測と比較、(1) と (3) を数値で確認 | 証明の全ての行の再点検 |
| [small675.md](../delta_proof/small675.md) | 各式を $n=600,3516$ で確認（§4.4） | 区間計算 $`\mathbb E\mathcal I<2.711`$ の内部 |
| 幅 1024 の証明書、有限サイズの証明書（ $`13\le n\le540`$） | 再実行して記録と一致 | 整数演算の誤差評価の再点検 |
| 区間演算のコード（limit.py、delta.py、leak.py、diagonal.py、Z_bounds.py） | 再実行。積分定数は独立に計算（§4.3） | 丸めの扱いの再点検 |
| [出口ゼノン極限の判定式](../codex_proof/F_criterion.md)、[強ノイズ側](../codex_proof/overview.md) | なし | 物理的な帰結への接続は既報の引用のまま |

物理的な帰結（十分大きい有限の出口ノイズ比で逆転が起こる）は、 $`\Delta F>0`$ と最後の行の二つの既報を合わせて得られる。今回の査読は $`\Delta F>0`$ の側だけを対象にした。

# 8　再現手順

Python 3.13、NumPy 2.5、mpmath 1.3 を使った。このフォルダーで実行する。記録は [results](../../../generalN/claude_theta_review/results/) にある。

~~~text
python -X utf8 -B assemble.py
python -X utf8 -B symbols.py
python -X utf8 -B chain_check.py 1100 512 3.2
python -X utf8 -B small_check.py 600 3516
python -X utf8 -B width.py 6652 --lev
python -X utf8 -B width.py 6652 --sym
python -X utf8 -B width.py 8192 --sym
~~~

`width.py 6652 --lev` は 20 分ほどかかり、メモリーを 15 GB ほど使う。`--lev` を外せば 6 分で終わる。帯の内側の直接計算は [direct.py](../../../generalN/claude_residual_proof/direct.py) を使った。既存のファイルは変更していない。
