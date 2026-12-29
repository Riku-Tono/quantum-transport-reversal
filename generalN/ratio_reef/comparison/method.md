# 二つの残差を一つの平方で評価する

[English](method.en.md) · **日本語**

[判定の入口](README.md) · [区間検査](cells.md)

## 1　正規化と一次式

$\beta=b_*, u=u_*, F_*(x)=(u/\min(x,u))^\beta$ とする。$H[F_*]=S_*(u)=0$ は [一折れ点の定理](../../ratio_tide/upper/README.md) の結果である。[連続問題の記号](../../ratio_wave/variation/README.md) を使い、$P=F_*^2$、反射作用素を $\mathcal R$ とする。$z,\lambda$ はこの基準形での平均ゼロの主解と随伴解である。$A=\int P,\ C=I/A,\ U=U_W$ とする。

$0<m\le0.1,\ |h|\le1$ に対し $\widetilde F=F_*\sqrt{1+mh}$ と置く。端点 $x=1$ も含む。$\widetilde P=P(1+mh)$、$\widetilde L=L+mL_h$ は厳密に一次式である。$L_h$ は核 $P(d)h(d)$ のラプラシアン。ここでの下添字 $h$ は **二乗振幅の相対変化** による微分であり、対数振幅についての方向は $h/2$ である。三因子に対しては $h$ の和の半分が掛かる。

$$
\begin{aligned}
D&=L_hz-Ph+A_h,\quad A_h=\int Ph,\quad
d=D(1)=\int Ph(1+z(1)-\mathcal R z)-h(1),\\
c&=(I_h-CA_h)/A,\quad a=A_h/A,\\
R&=L_h\lambda-T_h-2e_h+\mathcal R e_h+2U_h z+
       C\mathcal R(Ph)+c\mathcal R P,\qquad X=1.84D-R .
\end{aligned}
$$

[端点補正の恒等式](../../ratio_surf/upper/derivation.md) を $\widetilde F$ で使う。$w=\widetilde L^{-1}(mD)$、端点を含めた試行値を $H_{\widetilde F}[z]$ と書き、
$$
\begin{aligned}
\widetilde R&=\widetilde L\lambda-\widetilde T-2\widetilde e+\mathcal R\widetilde e+
          2\widetilde U z+\widetilde C\mathcal R\widetilde P,\\
 H[\widetilde F]&=H_{\widetilde F}[z]+m\widetilde C d-
    m\langle \lambda,D\rangle+\langle\widetilde R,w\rangle-\langle w,\widetilde U w\rangle .
\end{aligned}\tag{1}
$$
三因子以外の線形部分は $mCd-m\langle\lambda,D\rangle$ である。$H_{\widetilde F}[z]$ の一次部分を加えたものを $mJ(h)$ とする。基準形での $H$ の対数微分の半分だから、$h=2\mathbf1_{r<x\le s}-1$ ならば $J(h)=S_*(s)-S_*(r)$ となる。$r=0,s=1$ のときの端点値には注意する。$S_*(0)=0$、$s=1$ の場合は端点を含むので $S_*(1)=3H[F_*]=0$ と置く。左極限 $S_*(1-)$ とは区別する。

## 2　三因子と端点の二次以上の項

$|a_i|\le1$ なら
$$
 \prod_{i=1}^3 \sqrt{1+ma_i}=1+\tfrac12m\sum_i a_i+m^2\kappa,
 \qquad -.65\le\kappa\le .39 .
$$
上側は相加相乗平均を使い、$|x|\le .1$ において $(1+x)^{3/2}\le1+1.5x+.39x^2$ を二乗して確かめる。下側は一変数ずつ凹なので頂点を調べる。同符号は凸性でよい。混合符号では $x=\pm m$ として、$(1+x)^2(1-x)-(1+x/2-.65x^2)^2=x^2(.05-.35x-.4225x^2)>0$。

$Z=z-z(1)$ は非負非増加。$H_{F_*}[z]=0$ の各項のうち負の寄与は、$W$ の二つの原始関数の共通範囲を消せば $x<y,\ x+y<1$ の二次項だけである。$W(x,y)\le F_*(d)G(d,1-d)$ より、その絶対積分は
$$
 \int_{x<y,\,x+y<1} W(\Delta z)^2\le I\int Z^2
 <.832(1.71^2+.554^2).
$$
正の寄与も同じ大きさなので、$H_{\widetilde F}[z]$ の二次以上の項は $-2.80m^2$ 以上である。

$\widetilde I=I+m I_h +m^2jA$ とすると $|j|\le.65C<.346$。従って
$$
 \widetilde C-C=m\frac{c+mj}{1+ma},
 \qquad \frac{(\widetilde C-C)d}{m}
 \ge -\frac{(c-.1d)^2}{.4}
 -\frac m{1-m}\left(.346|d|+\frac{d^2+100c^2}{20}\right).
$$
最後は $cd\ge-(c-.1d)^2/.4$ と $|cd|\le(d^2+100c^2)/20$ を順に用いた。

## 3　残差の比を選ぶ

[基準形のノルム評価](../../ratio_swell/short/near.md) と [混合項](../../ratio_swell/global/hessian.md) から
$$
\begin{gathered}
 \|P\|_2<2.92,\quad\|z\|_2<1.71,\quad |z(1)|<.554,\quad
 \|L\|\le2.2,\quad C<.532,\\
 \|T\|_2\le1.45,\quad\|e_{\rm abs}\|_2\le1.05,\quad
 \int_{x<y}|W|\,|\Delta z|\,|\Delta v|
 \le.82\|z\|_2\sqrt{2.2}\|v\|_2 .
\end{gathered}
$$
ここで $m^2$ の係数 $\kappa$ を $\kappa_0=-.13$ と残り $|\kappa-\kappa_0|\le.52$ に分ける。$\widetilde R-mR$ を $m^2$ で割った式において、$T,e,U$ の定数部分は $-\kappa_0(L\lambda+C\mathcal RP)$ である。$-\kappa_0 C\mathcal RP$ を後の項に回すと、残りのノルムは
$$
 .52(1.45+3\cdot1.05+2\cdot .82\cdot1.71\sqrt{2.2})+.13\cdot 2.2\cdot 1.96 <5.12
$$
以下。$W$ の差は共通部分を消してから評価した。$\widetilde C\widetilde P$ の二次以上の項に先の分を合わせると、反射前の形は
$$
 P\frac{(j-\kappa_0 C)(1+mh)+(c+m\kappa_0C)(h-a)}{1+ma}
$$
である。$|j-\kappa_0 C|\le.52 C$、$.52\cdot.532\cdot1.1+2\cdot .1\cdot .13\cdot.532 <.3186$ より
$$
 \|\widetilde R-mR\|_2 \le m^2 B(c),\qquad
 B(c)=5.12+\frac{2.92}{.9}(.3186+2|c|).
$$

[基準形の区間検査](cells.md) で $\sup_d G(d,1-d)/F_*(d)<.715$ を確認する。従って
$$
 |\widetilde W(x,y)|\le\widetilde P(d)\cdot.715\frac{1+m}{\sqrt{1-m}}
 \le .84\widetilde P(d).
$$
この比較こそが (1) の二つの誤差に同じ $w$ が出ることを生かす。$\widetilde L w=mD,\ \widetilde L\ge1-m$ なので
$$
\begin{aligned}
 \langle\widetilde R,w\rangle-\langle w,\widetilde Uw\rangle
 &\ge\langle w,\widetilde Lw\rangle-\langle1.84mD-\widetilde R,w\rangle\\
 &\ge -m^2\frac{(\|X\|_2+mB(c))^2}{4(1-m)}.
\end{aligned}
$$

## 4　二つの切断位置に関する平均

以上をまとめると
$$
 H[\widetilde F]\ge mJ(h)-m^2\mathcal E_m(X,c,d),
$$
$$
 \mathcal E_m=2.80+\frac{(c-.1d)^2}{.4}+
 \frac{m}{1-m}\left(.346|d|+\frac{d^2+100c^2}{20}\right)+
 \frac{(\|X\|_2+m B(c))^2}{4(1-m)} .
$$

右辺の損失係数 $\mathcal E_m$ は $X,c,d$ の凸関数で、$m$ について非減少である。$h$ が区間指示関数を使った $2\mathbf1_{r<x\le s}-1$ の確率平均であるとき、$X,c,d$ はすべて $h$ に線形なので、各区間に対する損失の平均を用いてよい。これらの積分は、有界な方向について上記の絶対積分の上界と $L^2$ 有界性があるため交換できる。
