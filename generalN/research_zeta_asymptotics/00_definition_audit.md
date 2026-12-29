# 00　出発点と監査

[English](00_definition_audit.en.md) · **日本語**

[一般形の導出と符号の監査](../general_coupling/audit/README.md) および [有限和](../../ja/generalN/claude_beta_star/report.md) §1 に従う。
$N$ は全サイト数、$n=N-1$ は出口を除く数、添字は出口からの距離 $p=N-i=1,\ldots,n$ である。対象は有限の出口比で先に強位相緩和展開の係数を定め、その係数で出口比を無限大とした $c_N(\infty,b)$。以下 $b=\beta$、振幅 $j^{-b}$、率 $j^{-2b}$。
負号を伴う流束の式と $c_N$ の正負を混同しない。

## 有限格子上の恒等式

[先行証明](../../ja/generalN/beta_positivity/proof.md) §2 の記号で
$h=1/n,\ s=2b,\ a=1-s,\ t=1-b,\ X=h\lceil x/h\rceil,\ Y=h\lceil y/h\rceil$ とする。
$f=x^{-s},\ f_h=X^{-s},\ A=\int f=1/a,\ A_h=\int f_h$。
$k(x,y)=|x-y|^{-s}$、$k_h=\max(h,|X-Y|)^{-s}$。
$Lz=mz-\int k(x,y)z(y)\,dy$、$m=A(x^a+(1-x)^a)$ は行積分。添字 $h$ では格子核に置き換える。

$$
 Lz=f-A,\quad L_h z_h=f_h-A_h,\qquad
 L_h d_h=\eta=b_h-\mathcal R f_h,\qquad \mathcal Rg(x)=g(1-x).
$$

解は全て平均ゼロで固定する。$b_h$ は順に
$((n-1)h)^{-s},\ldots,h^{-s},1$。反射では格子添字を $n+1-p$ とする。
有限和の $u,v$ から $V=n^{1-s}v,\ U=n^{2-s}u$ とすると定数を除き
$A_hV=-z_h,\ A_h(U-V)=n e_n+\mathcal R z_h+d_h$ である。これは $L_h(n e_n)=n A_h e_n-b_h$ から直ちに確認できる。

$x<y,\ d=y-x$ として

$$
 W=\frac{d^{-b}}{t}\{[(1-x)(1-y)]^t-(xy)^t\},\quad
 E=d^t(xy)^{-b},\quad T(x)=-W(x,1),\quad B=\int E(x,1)\,dx.
$$

$W,E$ は対称に拡張する。格子側では $D=Y-X>0$ のとき
$G_D(M)=h\sum_{j=1}^{M/h}(2jh+D)[jh(jh+D)]^{-b}$、
$W_h=D^{-b}[G_D(1-Y)-G_D(X-h)]$、$E_h=D^t(XY)^{-b}$。
$X=Y$ なら両方ゼロ。$k_h$ の同一セル内の値は格子関数の差に掛かって消える。
$T_h,B_h$ は端の行から作る。$W$ は出口側を正とするので元の内部和と逆符号である。

$\Delta g=g(x)-g(y)$、$Q(g,v)=\int_{x<y}W\Delta g\Delta v$、
$\mathcal T(g)=\int T(g-g(1))$、$\mathcal E(g)=\int_{x<y}E\Delta g$ とする。
入口の跳びを取り出し、$Q_h(z_h,\mathcal Rz_h)=0$ を反射で消すと

$$
\begin{aligned}
 C_n&=c_{n+1}(\infty,b)/n^{1+b}=2H_h/A_h^2,\\
 H_h&=B_h+\mathcal T_h(z_h)+\mathcal E_h(2z_h-\mathcal R z_h)
 -Q_h(z_h,z_h)+Q_h(z_h,d_h)-\mathcal E_h(d_h),\\
 H&=B+\mathcal T(z)+\mathcal E(2z-\mathcal R z)-Q(z,z),\qquad K=2H/A^2 .
\end{aligned}
$$

最後の式は既報の積分方程式に $\varphi=-z/A$ を代入したもの。$K$ が極限となることは以下で確認する。
$b=0$ は $z_h=d_h=0,\ A_h=1,\ B_h=(1-h)/2$ により $c_N=N-2$。

## 根拠の区別

- [既報](../../ja/generalN/claude_beta_star/report.md) §3.5 の三項式は当時、形式的な予測だった。
- [先行する計算機援用証明](../../ja/generalN/beta_positivity/proof.md) 式 (13) は第 1 補正を残して次の次数を誤差に含める。臨界点での正値性はこの段階で証明されている。今回その検証を再実行し [保存記録](../beta_positivity/verification.txt) と全行一致した。
- [独立点検](../../ja/generalN/claude_beta_positivity_review/report.md) の格子突き合わせは数値的な裏付けである。区間全体の包含には元の証明書を使う。中間範囲では IEEE 754 binary64 の前提がある。
- 今回はさらに、解のずれ、積分重み、規格化の三者を追って第 2、第 3 補正を分離する。いずれも漸近式であり、無限級数の収束は仮定しない。
