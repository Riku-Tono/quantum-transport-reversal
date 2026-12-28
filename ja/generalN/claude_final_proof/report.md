---
title: "逆転消滅境界の不存在：残った領域 N ≥ 34、1/[20(N−1)³] < d/J < 0.3 への挑戦"
subtitle: "F 判定の厳密な主要項・流れによる残差上界・計算機援用証明　｜　2026年12月27日　｜　担当：Claude"
lang: ja
header-includes: |
  <style>
  :root{color-scheme:light}
  body{font:16.5px/1.85 system-ui,"Yu Gothic UI","Noto Sans CJK JP",sans-serif;max-width:60rem;margin:0 auto;padding:2.5rem 5%;color:#152b3c;background:#fff}
  header{margin:0 0 1.5em;text-align:left;padding:1.2em 0 .6em;border-top:7px solid #107378}
  h1{font-size:clamp(1.4rem,3.4vw,2rem);margin:0}
  h2{font-size:1.4em;border-top:1px solid #b7cbd1;padding-top:.9em;color:#134765;margin:2em 0 .6em}
  h3{font-size:1.12em;color:#21686c;margin-top:1.6em}
  .subtitle{color:#537181;font-size:.95em}
  a{color:#035b85}
  table{border-collapse:collapse;display:block;overflow-x:auto;margin:1em 0;font-variant-numeric:tabular-nums;font-size:.93em}
  th,td{padding:.3em .7em;border-bottom:1px solid #d5dfe3;vertical-align:top}
  thead th{border-bottom:2px solid #7f9aa5;text-align:left;white-space:nowrap}
  math[display=block]{display:block;overflow-x:auto;margin:1.2em 0;padding:.2em 0}
  figure{margin:1.5em 0}figure img{max-width:100%;height:auto}figcaption{color:#537181;font-size:.92em}
  code{color:#005955;font-size:.9em}
  blockquote{border-left:4px solid #107378;margin:1em 0;padding:.2em 1em;background:#f3f8f8}
  @media print{body{font-size:10.5pt;padding:0}h2,h3{break-after:avoid}table,figure{break-inside:avoid}}
  </style>
---

[English](../../../generalN/claude_final_proof/report.md) · **日本語** · [研究概要](../../README.md) · [HTML](report.html)

> 検算用のファイルはリポジトリ直下の [generalN/claude_final_proof/](../../../generalN/claude_final_proof/) にあります。本文中の「このフォルダ」は、このリンク先を指します。

## 0　結論の要約

**完全証明には届かなかった。** 残った領域 $`N\ge34`$、 $`1/[20(N-1)^3]<d/J<0.3`$ のうち、**地点数に上限を付けた範囲 $`34\le N\le N_*`$、 $`N_*=221`$ を計算機援用で完全に証明した**。 $`N>N_*`$ は未証明のまま残る。反例は見つからなかった。

今回得たものを、証明の種類ごとに分けて書く。

**解析的に証明したこと**

1. **出口ゼノン極限の変分形式（定理1・命題2）**　Codex の $F$ 判定は「内部ノイズ $`g\to0`$」の場合だが、**任意の固定した $`g>0`$ でも**同じ形の判定式 $`\Delta F_g>0`$ が成り立つ。その係数は半正定値の作用素 $`\mathcal N_g=\operatorname{off}+g^{-2}\operatorname{ad}_K^2`$ の二次形式で書け、下界（ディリクレ原理）と上界（トムソン原理）の両方が使える。
2. **$K$ 方向の厳密な主要項（定理3）**　 $`F(-a)-F(a)=m_1(n)\,a+\rho`$ と分解でき、主要項は全ての $a$ で**厳密に $a$ に比例**する：

   $`m_1(n)=\frac{u\,(4z+n-1)}{\|C\|_F^2},\qquad \lim_{n\to\infty}m_1(n)=\frac{6\zeta(3)}{\zeta(2)^2}=2.6655\ldots`$

   $B$ 判定で問題になる小さな分母（暗状態、準位の縮退）は一切現れない。
3. **残差の上界（定理4）**　残差 $`\rho`$ は、対角成分を保つ反対称行列（流れ）を一組与えるごとに、フロベニウスノルムだけで上から押さえられる。流れは $a$ に依存させなくてよいので、**一組の流れが $a$ の区間全体を覆う**。

**計算機援用で証明したこと（整数・有理数演算）**

4. **定理5**　 $`13\le n=N-1\le152`$ の全ての $n$ と、 $`1/(20n^3)\le a\le2`$ の全ての $a$ で $`F(-a)>F(a)`$。 $`n\ge153`$ では $a$ の上端を $0.3$ に絞って同じ証明を続けた（到達範囲は §5）。
   既存の結果（強ノイズ側、 $`a\ge2`$、 $`a\le1/(20n^3)`$）と合わせると、**$`14\le N\le N_*`$ の全ての $`J,d,\kappa>0`$ で逆転の有限な消滅境界は存在しない**（定理6）。

**数値で確認しただけのこと**

5. $`n\le2048`$ の未証明領域の格子上で $`[F(-a)-F(a)]/a`$ は $2.13$ から $2.62$ の間にあり、符号が変わる気配はない（§7）。 $`B(-a)>B(a)`$ も全格子点で成り立つ。
6. 既存証明（ChatGPT の強ノイズ側と $B$ 経路、Codex の小勾配領域と $F$ 極限）の中間不等式を独立に数値で検算し、**誤りは見つからなかった**（§1）。

**残った障害**（§8）　 $`N>N_*`$ では、定理4 に入れる流れを全ての $n$ について一様に構成する必要がある。切り詰めたテプリッツ行列 $`C_n`$ との交換子方程式を解くことに当たり、閉じた形の解を見つけられなかった。必要な補題は §8 に明示した。

以下、主張ごとに **［証明］［厳密計算］［数値］** の区別を付ける。

---

## 1　設定と既存結果の査読

### 1.1　記号

$`\beta=1`$、 $J$ を単位とし $`a=d/J`$、 $`g=\Gamma/J`$、 $`k=\kappa/J`$、出口のノイズ比を $r$ とする。Codex の記法に合わせ、出口を $`0`$、内部を $`1,\dots,n`$（ $`n=N-1`$）、入口を $n$ と数える。

$$
C_{ij}=\frac1{|i-j|}\ (i\ne j),\quad C_{ii}=0,\qquad X=\operatorname{diag}(1,\dots,n),\qquad K(h)=C+hX,\qquad t_i=\frac1i,\qquad R=t^{\mathsf T}t .
$$

$h=+a$ が下り、 $h=-a$ が上り。反転を $`J_0`$（ $`i\mapsto n+1-i`$）とし、

$$
\hat T=\frac{tt^{\mathsf T}}R,\qquad \hat T'=J_0\hat TJ_0,\qquad E_i=e_ie_i^{\mathsf T}
$$

と置く。 $`\langle A,B\rangle=\operatorname{tr}(A^{\mathsf T}B)`$、 $`\operatorname{off}`$ は対角成分を 0 にする写像、 $`\operatorname{ad}_KZ=[K,Z]`$。

### 1.2　出発点にする既存の結果

| 記号 | 内容 | 出典 | 今回の検算 |
|---|---|---|---|
| (S) | $`N\ge14`$ で $`c_N(\infty)<0`$。十分大きい全ての有限な $r$ で、強ノイズ側に上り優勢の点がある。 | ChatGPT `beta1_threshold_proof.html` §2 | 式(2) を別導出の三角形和と照合（ $`N=14,20,40,80`$）。 $n=800,1200,2000,4000$ で中間不等式(3) と §2.3 の評価を全て数値で確認。 |
| (B) | 暗状態がなければ $`B(-a)>B(a)`$ で十分。 | 同 §3 | 経路 $g=(s-k)/r$ の極限式を元のリンドブラッド方程式で確認。 |
| (L) | $`a\ge2`$、 $`N\ge14`$ で成立。 | 同 §5 | 未検算（今回の範囲外）。 $`a\le2`$ は定理5 が $`N\le153`$ で独立に覆う。 |
| (F) | $`g\downarrow0`$、 $`rg^2\to\infty`$ で $`\frac gn(\phi_+^{-1}-\phi_-^{-1})\to F(-a)-F(a)`$。 | Codex `F_criterion.md` | 元のリンドブラッド方程式で確認。定理1 がこれを含む。 |
| (W) | $`n\ge30`$、 $`0<an^3\le1/20`$ で $`B(-a)>B(a)`$。 | Codex `small_gradient.md` | 式(10) と負の寄与の上界を $`n=30\sim512`$ で数値確認。 |

**検算の結果 ［数値］**（`audit_strong.py`、`audit_weak.py`、`check_lindblad.py`、出力は `results/`）

- (S)： $`n\ge800`$ の証明で使う四つの比較は、実際には $`S/P\in[0.152,0.230]`$（主張 $`[0.124,0.25]`$）、 $`U'/P\in[0.120,0.152]`$（主張 $`[0,0.305]`$）、 $`T'/A'\ge0.521`$（主張 $`0.48`$）、 $`T'/Q\ge0.1197`$（主張 $`0.113`$）。最終的な量は $`(I_n+E_n)/n\approx-0.18\sim-0.20`$ で、証明が保証する $-0.0008$ より二桁余裕がある。
- (W)：最低固有値のモードの寄与は $`1.16\sim1.22\,n^3`$（主張 $`\ge0.331n^3`$）、逆向きの寄与は $`0.0002\sim0.004\,n^3`$（主張 $`\le0.290n^3`$）。逆向きの寄与は実際には $`n^2`$ のオーダーで、主張の上界は安全側に大きく取られている。
- (F)： $N=8,10$ で $`g=0.01`$、 $`r=g^{-4}`$ のとき左辺は極限値と5桁一致。

査読として読んだ範囲では、極限操作の順序、不等式の向き、量化子の取り方に誤りは見つからなかった。**ただし (S) の $`n\ge800`$ の比較原理と (W) の摂動評価を一行ずつ再導出したわけではない**。今回の定理6 はこの二つを前提にしている。

---

## 2　出口ゼノン極限：任意の内部ノイズでの判定式

### 2.1　定理1 ［証明：Codex の厳密式 (3)(4) に基づく。極限は数値でも確認］

$`h=\pm a`$ とし、 $`g>0`$ を固定する。実対称行列の空間で

$$
\mathcal N_{g,h}=\operatorname{off}+g^{-2}\operatorname{ad}_{K(h)}^2,\qquad
G_{g,h}(S_1,S_2)=\bigl\langle S_1,\ \mathcal N_{g,h}^{+}S_2\bigr\rangle,\qquad
F_g(h)=G_{g,h}\bigl(\hat T,\ \hat T-E_n\bigr)
$$

と置く（ $`^+`$ はスカラー行列に直交する空間での逆）。このとき、 $g$ を固定して $`r\to\infty`$ とすると

$$
\boxed{\ \lim_{r\to\infty}\frac gn\Bigl(\frac1{\phi_+}-\frac1{\phi_-}\Bigr)=F_g(-a)-F_g(a)=:\Delta F_g\ }
$$

したがって **ある $`g>0`$ で $`\Delta F_g>0`$ なら、その $g$ で十分大きい全ての有限な $r$ に対し下りが優勢**である。 $`g\downarrow0`$ の極限 $`\Delta F_0`$ が Codex の $F(-a)-F(a)$ に等しい。

**証明**　Codex `F_criterion.md` §3 の式 (3)、(4) は有限の $g,r$ で厳密である。 $`\alpha=2/(k+(1+r)g)`$ とすると、 $g$ 固定で $`r\to\infty`$ のとき $`\alpha\to0`$、 $`M=(I+i\alpha K)^{-1}\to I`$ となり、(3)(4) は

$$
\frac ig[K,W]+\operatorname{off}W=E_n-\hat T,\qquad t^{\mathsf T}Wt=0 \tag{2.1}
$$

に収束する。(2.1) の斉次解は、 $W$ との内積の実部から $`\operatorname{off}W=0`$、すると $`[K,W]=0`$ と $K$ の非対角成分が全て非零であることから $`W=cI`$、第二式から $`c=0`$。有限次元の線形系が正則な系に収束するので、解も収束し、 $`1/\phi=N/k+n/(2\alpha R)+g^{-1}(\operatorname{tr}W+o(1))`$。上り・下りで最初の二項は共通である。

$K$ が実対称、右辺が実対称なので $`W=W_r+iW_i`$（ $`W_r`$ 実対称、 $`W_i`$ 実反対称）と分けると、(2.1) の虚部から $`W_i=-g^{-1}[K,W_r]`$、実部に代入して

$$
\bigl(\operatorname{off}+g^{-2}\operatorname{ad}_K^2\bigr)W_r=E_n-\hat T .
$$

$`\operatorname{tr}W=\operatorname{tr}W_r`$ と規格化 $`t^{\mathsf T}W_rt=0`$ から $`\operatorname{tr}W/n=\langle I/n-\hat T,\ \mathcal N^+(E_n-\hat T)\rangle=G(\hat T,\hat T-E_n)`$。∎

**数値確認 ［数値］**（`check_lindblad.py`）　簡約方程式 (R)（前報告の定理1）で $`x=10^5`$ とした値と $`\Delta F_g`$：

| $N$ | $a$ | $g$ | $`\frac gn(T_+-T_-)`$ at $`x=10^5`$ | $`\Delta F_g`$ |
|---:|---:|---:|---:|---:|
| 8 | 0.3 | 0.5 | 0.53027577 | 0.53032215 |
| 12 | 0.1 | 0.2 | 0.19824402 | 0.19829236 |
| 14 | 0.5 | 2 | 0.84641325 | 0.84646794 |
| 16 | 0.05 | 1 | 0.09004943 | 0.09005639 |

### 2.2　命題2：二つの変分原理 ［証明］

$`\operatorname{ad}_K`$ はフロベニウス内積について自己共役なので、 $`\mathcal N_g`$ は実対称行列の空間で**半正定値**、核はスカラー行列だけである。トレース 0 の実対称行列 $S$ に対し

$$
G_g(S,S)=\sup_{W}\Bigl[2\langle W,S\rangle-\|\operatorname{off}W\|_F^2-g^{-2}\|[K,W]\|_F^2\Bigr] \quad\text{（ディリクレ原理）},
$$

$$
G_g(S,S)=\inf\Bigl\{\|M\|_F^2+g^2\|A\|_F^2\ :\ M+[K,A]=S,\ \operatorname{diag}M=0,\ A^{\mathsf T}=-A\Bigr\}\quad\text{（トムソン原理）}.
$$

後者は $`\langle W,S\rangle=\langle\operatorname{off}W,M\rangle-\langle[K,W],A\rangle`$ にコーシー・シュワルツを使えば従う。

$`g\to0`$ では前者の試験関数が $K$ と可換な行列（ $K$ の多項式）に限られ、後者の $A$ には費用が掛からなくなる。 $K$ の固有値は単純（Codex §2）なので、 $K$ の可換子環 $`\mathcal C(K)`$ への直交射影を $`\mathcal P`$ として

$$
G_0(S_1,S_2)=\bigl\langle\mathcal PS_1,\ (\mathcal P\operatorname{off}\mathcal P)^{+}\mathcal PS_2\bigr\rangle,\qquad \langle Y,\mathcal P\operatorname{off}\mathcal PY\rangle=\|\operatorname{off}Y\|_F^2\quad(Y\in\mathcal C(K)).
$$

固有基底では $`\mathcal P\operatorname{off}\mathcal P`$ が Codex の $`L=I-P^{\mathsf T}P`$ に、 $`\mathcal P\hat T`$、 $`\mathcal PE_n`$ が $`f`$、 $b$ に対応する。以下 $`G=G_0`$ と書く。

### 2.3　 $g$ を動かしたときの符号 ［数値］

$`\Delta F_g/a`$（`zeno.py`）。弱い側は一定で、 $g$ を上げると上り優勢に変わる。符号が変わる $g$ は $n$ とともに下がる。

| $n$ | $a$ | $`g=10^{-6}`$ | $0.1$ | $0.3$ | $1$ | $2$ | $3$ | $10$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 0.1 | +2.03 | +2.04 | +2.03 | +1.85 | +1.44 | +1.05 | −0.06 |
| 20 | 0.1 | +2.16 | +2.16 | +2.11 | +1.67 | +0.69 | −0.31 | −3.58 |
| 33 | 0.1 | +2.26 | +2.25 | +2.10 | +1.14 | −0.98 | −3.27 | −11.9 |
| 64 | 0.1 | +2.31 | +2.26 | +1.92 | −0.15 | −4.80 | −10.1 | −34.1 |
| 64 | $`10^{-4}`$ | +2.45 | +2.30 | +1.78 | −0.89 | −6.67 | −12.8 | −37.3 |

大きな $n$ まで使える判定式は $`g\to0`$ の極限だと分かる。以下はこの極限を扱う。

---

## 3　 $K$ 方向の厳密な主要項

### 3.1　偶奇分解 ［証明］

$`K(-a)=J_0K(a)J_0-a(n+1)I`$ なので、上りの量は $K=K(a)$ の固有基底のまま、 $t$ と入口を反転したもので書ける： $`F(-a)=G(\hat T',\hat T'-E_1)`$、 $`F(a)=G(\hat T,\hat T-E_n)`$（ $G$ は $K(a)$ に対するもの）。反転について偶・奇の組合せ

$$
s_f=\hat T'+\hat T,\qquad s_e=E_1+E_n,\qquad s_d=\hat T'-\hat T,\qquad s_v=s_d+\tfrac12(E_n-E_1)
$$

を使うと、双線形性だけから

$$
\boxed{\ \Delta F:=F(-a)-F(a)=G(s_f,s_v)-\tfrac12\,G(s_e,s_d)\ } \tag{3.1}
$$

どちらの項も「偶の源」と「奇の源」の組である。 $a=0$ では $`\mathcal P`$ が反転と可換になり、両方とも 0 になる。

### 3.2　定理3 ［証明］

$`Z=K-\frac{\operatorname{tr}K}nI\in\mathcal C(K)`$ を取ると $`\mathcal P\operatorname{off}\mathcal P\,Z=\mathcal PC`$、 $`\langle Z,\mathcal P\operatorname{off}\mathcal PZ\rangle=\|C\|_F^2`$ である。源 $S$ に対し $`\kappa_S=\langle Z,S\rangle`$ と置くと

$$
G(S,S')=\frac{\kappa_S\kappa_{S'}}{\|C\|_F^2}+G^{\perp}(S,S'), \tag{3.2}
$$

ここで $`G^\perp`$ は $Z$ に $`\mathcal P\operatorname{off}\mathcal P`$ 直交する方向だけの寄与で、**半正定値の対称双線形形式**である（シューア補行列）。 $`\kappa`$ は直接計算できる：

$$
u=\frac{t^{\mathsf T}Ct}{R},\qquad z=\frac{n+1}2-\frac{H_n}{R}\qquad\Bigl(H_n=\sum_{i\le n}\tfrac1i\Bigr),
$$

$$
\kappa_f=2u,\qquad \kappa_e=0,\qquad \kappa_d=2az,\qquad \kappa_v=a\Bigl(2z+\frac{n-1}2\Bigr).
$$

（ $`t^{\mathsf T}Xt=H_n`$、 $`t'^{\mathsf T}Xt'=(n+1)R-H_n`$、 $`K_{nn}-K_{11}=a(n-1)`$、 $`K_{11}+K_{nn}=2\operatorname{tr}K/n`$ を使う。）(3.1) に代入して

$$
\boxed{\ \Delta F=m_1(n)\,a+\rho,\qquad m_1(n)=\frac{u\,(4z+n-1)}{\|C\|_F^2},\qquad \rho=G^\perp(s_f,s_v)-\tfrac12G^\perp(s_e,s_d)\ } \tag{3.3}
$$

$`m_1(n)>0`$ は $`n\ge2`$ で自明（ $`u>0`$、 $`4z+n-1=3n+1-4H_n/R>0`$）。 $`\|C\|_F^2=2nH^{(2)}_{n-1}-2H_{n-1}`$、 $`t^{\mathsf T}Ct\to4\zeta(3)`$ から $`m_1(n)\to6\zeta(3)/\zeta(2)^2=2.6655\ldots`$。∎

主要項は Codex が `F_criterion.md` §5 で「正の寄与を一つ取り出す」として得た量と同じものである。そこでは「残りは混合項で、符号は決まらない」とされていた。(3.3) の要点は、**残り $`\rho`$ が半正定値形式 $`G^\perp`$ の偶奇の交差項だけで書ける**ことで、次節の上界が使える。

**なぜ $F$ 判定が扱いやすいか ［数値］**　 $`B(\pm a)`$ は固有ベクトルと $t$ の内積で割るため、未証明領域の中で $B(-a)$ が $`10^6\sim10^{12}`$ まで跳ね上がり、 $`an^3\lesssim30`$ では逆に相対差が $`10^{-3}`$ 以下になる。 $`\Delta F/a`$ は同じ領域で $`2.1\sim2.6`$ に収まり、主要項との差は最大でも 16% である（図）。

![3通りの鎖の長さで判定量と下界を比較](../../../generalN/claude_final_proof/fig_deltaF.svg)

$`[F(-a)-F(a)]/a`$（実線）、厳密な主要項 $`m_1`$（点線）、最適な流れによる下界（破線）。 $`n=33,128,512`$。浮動小数による図示。

---

## 4　流れによる残差の上界

### 4.1　定理4 ［証明］

実対称行列 $S$ と実反対称行列 $A$ が

$$
\operatorname{diag}\bigl(S+[C,A]\bigr)=\mu\,\mathbf 1\quad(\mu=\operatorname{tr}S/n) \tag{4.1}
$$

を満たすとする（条件は $a$ を含まない。 $`[X,A]`$ の対角は常に 0 だからである）。このとき全ての実数 $`\beta`$ と全ての $a$ で

$$
G^\perp(S,S)\ \le\ \bigl\|N\bigr\|_F^2,\qquad N=\operatorname{off}\bigl(S+[C,A]\bigr)+a\,[X,A]-\beta\,C . \tag{4.2}
$$

**証明**　 $`Y\in\mathcal C(K)`$ を $S$ のポテンシャル（ $`\mathcal P\operatorname{off}Y=\mathcal PS-\mu I`$、 $`\operatorname{tr}Y=0`$）、 $`Y^\perp=Y-\alpha Z`$ を $Z$ に直交する成分とする。 $`G^\perp(S,S)=\|\operatorname{off}Y^\perp\|_F^2=\langle Y^\perp,S\rangle`$ である。 $`Y^\perp`$ は $K$ と可換だから $`\langle Y^\perp,[K,A]\rangle=\operatorname{tr}([Y^\perp,K]A)=0`$。 $`M=S+[K,A]-\mu I`$ は (4.1) により対角が 0 なので

$$
G^\perp(S,S)=\langle Y^\perp,M\rangle=\langle\operatorname{off}Y^\perp,M\rangle=\langle\operatorname{off}Y^\perp,M-\beta C\rangle\le\|\operatorname{off}Y^\perp\|_F\,\|M-\beta C\|_F .
$$

三つ目の等号は $`\langle\operatorname{off}Y^\perp,C\rangle=\langle Y^\perp,\mathcal P\operatorname{off}\mathcal PZ\rangle=0`$ による。両辺を $`\|\operatorname{off}Y^\perp\|_F`$ で割ればよい。∎

(4.2) は源について線形なので、源の線形結合にもそのまま使える。四つの源 $`s_f,s_v,s_e,s_d`$ に流れ $`A_f,A_v,A_e,A_d`$ と数 $`\beta_\bullet`$ を選び、対応する行列を $`N_f,N_v,N_e,N_d`$ とする。半正定値形式の分極公式から、任意の $`\epsilon,\epsilon'>0`$ で

$$
G^\perp(s_f,s_v)\ge-\tfrac14G^\perp\bigl(\epsilon s_f-s_v/\epsilon\bigr),\qquad G^\perp(s_e,s_d)\le\tfrac14G^\perp\bigl(\epsilon's_e+s_d/\epsilon'\bigr),
$$

したがって (3.3) と合わせて

$$
\boxed{\ \Delta F\ \ge\ m_1a-\tfrac14\bigl\|\epsilon N_f-N_v/\epsilon\bigr\|_F^2-\tfrac18\bigl\|\epsilon'N_e+N_d/\epsilon'\bigr\|_F^2\ } \tag{4.3}
$$

### 4.2　区間全体を一度に覆う ［証明］

各 $`N_\bullet`$ は $a$ の一次式（ $`\beta_\bullet`$ も $a$ の一次式に取る）なので、 $`\epsilon^2=\gamma a`$、 $`\epsilon'^2=\gamma'a`$ と置くと、(4.3) の右辺に $`8\gamma\gamma'a`$ を掛けたものは**有理数係数の $a$ の4次多項式** $P(a)$ になる。区間 $`[a_0,a_1]`$ 上のバーンスタイン係数が全て正なら $`P>0`$、すなわち $`\Delta F>0`$ が区間全体で従う。さらに

$$
\frac{\Delta F}{a}\ \ge\ \frac{\min_j b_j}{8\gamma\gamma'a_1^2}\qquad(a\in[a_0,a_1])
$$

が下界になる（ $`b_j`$ はバーンスタイン係数）。

### 4.3　流れの候補 ［数値は候補の生成だけに使う］

最適な流れは $`K(a^*)`$ の固有分解から直接書ける：ポテンシャル $Y$ を求め、 $`\operatorname{off}Y-S+\mu I=[K,A]`$ を固有基底で解く。これを浮動小数で計算し、 $`2^{-46}`$ 刻みの有理数に丸める。丸めで崩れた (4.1) は、隣接成分 $`A_{i,i+1}`$ に補正 $`\delta_i`$ を足して**厳密に**回復する（ $`-2(\delta_i-\delta_{i-1})`$ が対角の残差に等しくなるよう順に決める）。以後の $`[C,A]`$、ノルム、内積、 $`m_1`$、バーンスタイン係数は全て Python の整数・`Fraction` で計算する。候補が悪ければ検査が通らないだけで、誤って通ることはない。

---

## 5　計算機援用証明の結果

**定理5 ［厳密計算］**　次の範囲の全ての $n$ と、表の区間の全ての $a$ で $`F(-a)-F(a)>0`$。

| $n=N-1$ | $N$ | $a$ の区間 | $a$ の小区間の数 | 下界の最小値 |
|---|---|---|---:|---:|
| 13〜152 | 14〜153 | $`[1/(20n^3),\ 2]`$ | 9〜14 | 0.483 |
| 150〜220 | 151〜221 | $`[1/(20n^3),\ 0.3]`$ | 13 | 0.829 |
| 256 | 257 | $`[1/(20n^3),\ 0.3]`$ | 14 | 0.832 |
| 384 | 385 | $`[1/(20n^3),\ 0.3]`$ | 15 | 0.637 |

連続して覆えた範囲は $`N\le`$ 221、すなわち $`N_*=`$ 221 である。表にそれより大きい $n$ の行がある場合は、方法が大きな $n$ でも通ることを示すための単発の検査で、間の $n$ は検査していない。

「下界」は区間全体での $`[F(-a)-F(a)]/a`$ の厳密な下界の最小値（真の値は $`2.0\sim2.6`$）。区間の下端 $`1/(20n^3)`$ は (W) の上端に合わせた。 $a$ の上端を $2$ に取った範囲は、Codex の $`0.3\le a<2`$ の結果（`commutator_dual.md` ほか）とは別の方法による再証明になっている。

$`n\ge153`$ で上端を $0.3$ に絞ったのは、 $K$ 方向だけを取り出す (4.3) の余裕が $a$ と $n$ の大きい側で $`\sqrt n`$ に比例して減るためである（ $a=2$ では $`n\approx200`$ で尽きる見込み。 $a=0.3$ では浮動小数の見積もりで $`n\approx2700`$ まで持つ）。 $`K^2`$ 方向も取り出せば解消するが（§8）、今回は実装していない。

プログラムは `certify_F.py`。全ての判定は `assert` で行い、失敗すれば停止する。実行ログは `results/` にある。

---

## 6　統合

**定理6 ［証明＋厳密計算。既存の (S)(L)(W) を前提とする］**　 $`\beta=1`$、 $`14\le N\le N_*`$、 $`J,d,\kappa>0`$ とする。このとき十分大きい全ての有限な $r$ に対し、 $`0<\Gamma_1<\Gamma_2<\infty`$ で $`\Delta\Phi(\Gamma_1,r)<0<\Delta\Phi(\Gamma_2,r)`$ となるものが存在する。特に逆転が起こる $r$ の集合は上に有界でなく、**逆転の有限な消滅境界は存在しない**。

**証明**　強ノイズ側は (S)。弱ノイズ側は $a$ で場合を分ける。

| $a=d/J$ | 下り優勢の点の根拠 |
|---|---|
| $`a\ge2`$ | (L)：ChatGPT §5 |
| $`1/(20n^3)\le a\le0.3`$（ $`n\le152`$ では $`\le2`$） | 定理5 と定理1（ $`g_1=r^{-1/4}`$） |
| $`0.3\le a<2`$、 $`n\ge153`$ | Codex（`commutator_dual.md`、`mode_lower.md`、`modes_proof.md`） |
| $`0<a\le1/(20n^3)`$、 $`n\ge30`$ | (W)：Codex `small_gradient.md` |
| $`N\le33`$ の全ての $a$ | ChatGPT §4（ $`N\le24`$）、Codex `finite_proof.md`（ $`25\le N\le33`$） |

$`\Delta F>0`$ なら定理1 により $`g_1=r^{-1/4}`$ で十分大きい全ての $r$ に対し $`\phi_+<\phi_-`$。同じ $r$ で $`g_2`$ を十分大きく取れば (S) により $`\phi_+>\phi_-`$。定常解は $`g>0`$ で一意で流束は $g$ の連続関数だから、間に符号の変わる点がある。∎

### 命題ごとの判定

| 地点数 | 勾配 | 判定 | 根拠 |
|---|---|---|---|
| $`14\le N\le24`$ | 任意 | 成立 | ChatGPT。 $`1/(20n^3)\le a\le2`$ は定理5 が独立に再証明 |
| $`25\le N\le33`$ | 任意 | 成立 | Codex。同上 |
| $`N\ge34`$ | $`a\ge2`$ | 成立 | ChatGPT |
| $`N\ge34`$ | $`0.3\le a<2`$ | 成立 | Codex。 $`N\le153`$ は定理5 が独立に再証明 |
| $`N\ge34`$ | $`0<a\le1/[20(N-1)^3]`$ | 成立 | Codex |
| $`34\le N\le N_*`$ | $`1/[20(N-1)^3]<a<0.3`$ | **成立（今回）** | 定理5 ［厳密計算］ |
| $`N>N_*`$ | $`1/[20(N-1)^3]<a<0.3`$ | **未証明** | $`n\le2048`$ の格子では $`\Delta F/a\ge2.13`$ ［数値］。反例なし |
| 全称命題（ $`\forall N\ge14`$） | 任意 | **未証明** | 上の行が残る |

---

## 7　数値による観察と反例探索 ［数値］

`scan_numeric.py`。各 $n$ について $`a\in[1/(20n^3),0.3]`$ の対数等間隔28点。

| $n$ | $`m_1`$ | $`\min\Delta F/a`$ | $`\max\Delta F/a`$ | 最適な流れでの (4.3) の最小値 | $`\min\,[B(-a)-B(a)]/B(a)`$ |
|---:|---:|---:|---:|---:|---:|
| 33 | 2.3756 | 2.1316 | 2.3280 | 2.005 | $`2.0\times10^{-3}`$ |
| 64 | 2.4891 | 2.1751 | 2.4449 | 1.972 | $`1.1\times10^{-3}`$ |
| 128 | 2.5629 | 2.2000 | 2.5213 | 1.867 | $`5.4\times10^{-4}`$ |
| 256 | 2.6069 | 2.2155 | 2.5671 | 1.682 | $`2.7\times10^{-4}`$ |
| 512 | 2.6325 | 2.2253 | 2.5939 | 1.397 | $`1.4\times10^{-4}`$ |
| 1024 | 2.6471 | 2.2313 | 2.6093 | 0.979 | $`6.8\times10^{-5}`$ |
| 2048 | 2.6554 | 2.2350 | 2.6180 | 0.378 | $`3.4\times10^{-5}`$ |

- $`\Delta F/a`$ の最小は常に $`a=0.3`$、最大は小さい $a$ の側。 $`n\to\infty`$ でそれぞれ $2.24$ 前後、 $2.63$ 前後に近づくように見える（ $`m_1\to2.6655`$）。
- $`B(-a)>B(a)`$ も全ての格子点で成り立つ。相対差の最小は常に下端 $`a=1/(20n^3)`$ で、 $`\approx0.07/n`$。
- 下りの暗状態は無い（ $`\min_j|t^{\mathsf T}v_j|>0`$）。
- **反例は見つからなかった。** 元の命題を否定するには、十分大きい全ての $r$ と全ての $g$ で上りが優勢でなければならない。 $`g\to0`$ の三つの経路（ $`B`$、 $`F_c`$、 $`F`$）と有限の $`g`$（§2.3）のどれでも、調べた範囲では弱い側に下り優勢の点がある。

**$B$ 判定が荒れる理由**（`explore2.py`）　 $`an^3\gg1`$ では、 $K(a)$ の帯の底のモードが勾配で入口側に局在する。これらのモードは $`p_j^2=v_j(1)^2\approx2.38\,a`$、 $`L_j^2=(t^{\mathsf T}v_j)^2\approx0.42\,a`$ という共通の値を持ち（連続極限のビリアル等式 $`\psi'(0)^2-\psi'(1)^2=4an^3`$ に対応）、反対側の端との重なり $`R_j`$ は長距離結合で生じる冪的な裾だけで決まる。そのため $`p_j^2/R_j^2\approx256\,(an^3)^2`$ 程度の項が多数並び、 $`R_j`$ が零を横切る $a$ の近くで $B(-a)$ が発散する。 $F$ 判定は重なりで割らないので、この振る舞いを受けない。

---

## 8　残った障害と、次に必要な補題

### 8.1　何が足りないか

定理4 は「流れを与えれば不等式が出る」形なので、 $`N>N_*`$ に必要なのは次の補題だけである。

> **補題（未証明）**　全ての $`n\ge n_0`$ と $`0<a<0.3`$ に対し、(4.1) を満たす反対称行列 $`A_f,A_v,A_e,A_d`$ と数 $`\beta_\bullet,\epsilon,\epsilon'`$ で
>
> $$\tfrac14\bigl\|\epsilon N_f-N_v/\epsilon\bigr\|_F^2+\tfrac18\bigl\|\epsilon'N_e+N_d/\epsilon'\bigr\|_F^2<m_1(n)\,a$$
>
> を満たすものが存在する。

最適な流れでの大きさ ［数値］：小さい $a$ では $`G^\perp(s_f,s_f)\approx0.30/n`$、 $`G^\perp(s_e,s_e)\approx1.33/n`$、 $`G^\perp(s_d,s_d)\approx0.045\,na^2`$、 $`G^\perp(E_n-E_1,E_n-E_1)\approx1.36\,na^2`$。偶の源は $`1/n`$、奇の源は $`na^2`$ で、積が $`a^2`$ になり主要項と比べられる。余裕は残差の二乗で6倍から10倍ある。

### 8.2　障害の正体

**(i) 奇の源には交換子方程式の厳密な解が要る。**　奇の源 $`S_o`$ で $`\|N\|_F=O(a)`$ を得るには、 $`\operatorname{off}(S_o+[C,A])`$ を（小さくではなく）**0 に**しなければならない。 $`a\to0`$ で $`\|N\|^2/a`$ が発散するからである。有限の $n$ では数値解を丸めた誤差 $`10^{-12}`$ 程度が $`a\ge1/(20n^3)`$ に対して無視できたが、一般の $n$ では $`[C_n,A]=-S_o`$ の厳密解を式で与える必要がある。切り詰めたテプリッツ行列の逆問題（ウィーナー・ホップ型）で、閉じた解を見つけられなかった。使える厳密な等式は

$$
[C,S_k-S_k^{\mathsf T}]=\sum_{m=1}^{k}\bigl(e_mc_{m-k}^{\mathsf T}+c_{m-k}e_m^{\mathsf T}-c_{n+m}e_{n-k+m}^{\mathsf T}-e_{n-k+m}c_{n+m}^{\mathsf T}\bigr),\qquad [C,X]=\Sigma,\qquad [C,\Sigma]=\eta\mathbf 1^{\mathsf T}+\mathbf 1\eta^{\mathsf T}
$$

（ $`S_k`$ は $k$ 段のシフト、 $`c_x`$ は格子の外の点 $x$ との結合ベクトル、 $`\Sigma_{ij}=\operatorname{sgn}(j-i)`$、 $`\eta_i=H_{i-1}-H_{n-i}`$）である。後の二つは $`\beta=1`$ に固有の関係で、 $W=X$ が源 $`g^{-2}(\eta\mathbf 1^{\mathsf T}+\mathbf 1\eta^{\mathsf T}-a|i-j|)`$ に対する (2.1) 型方程式の厳密解になることを意味する。しかし $`E_n-E_1`$ と $`\hat T'-\hat T`$ はこれらの線形結合では書けない。

**(ii) 大きな $a$ と大きな $n$ では $`K^2`$ 方向も取り出す必要がある。**　 $`G^\perp(s_f,s_f)`$、 $`G^\perp(s_e,s_e)`$ には $`a^2n`$ に比例する成分があり（ワニエ・シュタルク局在したモードの間の拡散に当たる）、 $K$ 方向だけの (4.3) は $a=0.3$ で $`n\approx2700`$ を超えると負になる見込みである（ $n=2048$ で $`0.38a`$）。 $`\operatorname{off}(K^2)`$ を加えた2次元のガレルキン部分空間にすれば、 $`n=512`$、 $`a\le0.3`$ で残差のコーシー・シュワルツ上界は $0.27a$ 以下に下がる（`explore4.py`）。こちらは技術的な拡張で、原理的な障害ではない。

### 8.3　見通し ［数値］

流れを「内部はテプリッツ型（奇の源）または位置に比例するテプリッツ型（偶の源）、両端の幅 $m$ の帯だけ自由」という形に制限しても、(4.3) はほとんど悪くならない（`ansatz_test.py`）：

| $n$ | $a$ | $m=0$ | $m=2$ | $m=4$ | $m=8$ | 制限なし |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.03 | +1.28 | +2.17 | +2.17 | +2.17 | 2.20 |
| 64 | 0.03 | +1.25 | +2.22 | +2.23 | +2.23 | 2.29 |
| 32 | $`10^{-4}`$ | −268 | −2.7 | +1.43 | +2.17 | 2.19 |
| 64 | $`10^{-4}`$ | −272 | −2.9 | +1.21 | +2.21 | 2.29 |

（数字は (4.3) の右辺を $a$ で割ったもの。）$`a\gtrsim10^{-2}`$ では端の帯が幅2でも足りる。これは Codex が $`0.3\le a\le0.9`$ で使った「有限の頭部＋尾部の一様評価」と同じ型の証明が、 $F$ 判定でも組めることを示唆する。小さい $a$ で帯の幅が要るのは (i) の現れである。

**次に必要な補題（優先順）**

1. $a=0$ のテプリッツ行列 $`C_n`$ について、 $`[C_n,A]=E_1-E_n`$ と $`[C_n,A]=\hat T-\hat T'`$ の解 $A$ の $`\|[X,A]\|_F^2\le c\,n`$ 型の評価。 $`C_n`$ の記号 $`-\log(2-2\cos\theta)`$ のウィーナー・ホップ分解から、端の点と $t$ のスペクトル密度を求めれば得られるはずである。
2. $`\lim_{a\to0}\Delta F/a>0`$ の全ての $n$ に対する証明。1 と偶の源のポテンシャルの評価から従う。
3. $an$ が大きい側での、 $`K^2`$ 方向を加えた形の (4.3) と、端の帯＋テプリッツ型の流れによる一様評価。

---

## 9　再現方法

Python 3.13、NumPy 2.5 で実行した。SciPy・Matplotlib・python-flint は使わない。全て `generalN/claude_final_proof/` で実行する。

| ファイル | 内容 | 種別 |
|---|---|---|
| `certify_F.py` | 定理5 の証明書。`python certify_F.py n_min n_max [step] [a_hi]` | 厳密計算 |
| `core.py` | $`G_g`$、 $`\Delta F_g`$、 $`m_1`$ の浮動小数計算 | 数値 |
| `check_lindblad.py` | 定理1 と (F) を元の方程式（`../qtransport.py`）で照合 | 数値 |
| `audit_strong.py` | (S) の式(2) と $`n\ge800`$ の中間不等式の検算 | 数値 |
| `audit_weak.py` | (B) の極限式、(W) の評価、暗状態の不在 | 数値 |
| `scan_numeric.py` | §7 の表（ $`n\le2048`$） | 数値 |
| `zeno.py` | §2.3 の表 | 数値 |
| `ansatz_test.py` | §8.3 の表 | 数値 |
| `make_figure.py` | 図 | 数値 |
| `explore1.py`〜`explore4.py`、`proto_flow.py`、`proto_flow2.py` | 探索に使った途中のスクリプト（ $B$ と $`F_c`$ の走査、モード別の分解、ガレルキン部分空間、流れの試作） | 数値 |
| `results/` | 実行ログ | — |

`certify_F.py` は最適化オプション `-O` を付けずに実行する。所要時間は1プロセスで $n=33$ が 0.2 秒、 $n=100$ が 5 秒、 $n=150$ が 20 秒（ $`n^{3.3}`$ 程度で増える）。

## 10　実行していないこと・前提にしていること

- 定理6 は (S)（特に $`n\ge800`$ の比較原理）、(L)、(W) を前提にしている。これらは数値で検算しただけで、一行ずつの再導出はしていない。
- 定理5 の下端より小さい $`a`$（ $`a<1/(20n^3)`$）は、今回の方法では覆っていない。
- $`K^2`$ 方向を加えた証明書は実装していない。
- $`N>N_*`$ の証明、§8 の補題の証明。
- 証明支援系による形式化、第三者の査読。
