# 原点の感度から最大振幅を制限する

[English](origin.en.md) · **日本語**

[変分の定義](../../ratio_wave/variation/README.md) の $P=F^2,\ A=\int P,\ Lz=P-A,\ \int z=0$、反射 $R$、随伴解 $\lambda$、$I=\int T,\ B=\int F RF/2$ を用いる。以下、$0<u\le1$ で $[u,1]$ 上で $F=1$、$1<M=F(0+)\le11.5$ と仮定する。$b$ によらず上限の指数で評価するため、

$$
 \beta=0.23,\quad s=2\beta,\quad p=1-\beta,\quad r=1-s,\quad
 k=A-1,\quad C=\int(F-1),\quad J=\int xP(x)dx
$$

と置く。$Q(z,h)=\int_{x<y}W(x,y)(z(x)-z(y))(h(x)-h(y))dxdy$、$\mathcal E=\langle z,Lz\rangle$、$Z=z-z(1)$ を使う。

## 1　振幅分布の比較

振幅の上限 $m\ge M$ について、$K_i(m)=i\beta(1-m^{i-1/\beta})/(1-i\beta)$、$i=1,2$ とする。振幅水準の変数 $l$ とその分布 $\sigma$ について

$$
 1<l<m^2,\qquad
 \sigma(l)=|\{x:P(x)>l\}|,\qquad
 0\le\sigma(l)\le u l^{-1/s},\qquad
 k=\int_1^{m^2}\sigma(l)dl\le u K_2(m).
$$

$x^sP(x)$ が非減少なので $\sigma(l)l^{1/s}$ は非増加である。実際、$1<l<M^2$ では $P(\sigma(l))=l$ であり、$l\ge M^2$ では $\sigma(l)=0$。従って $\sigma(l)dl/k$ による非増加関数の平均は、$l^{-1/s}dl/K_2(m)$ による平均以上である。これは同じ向きの単調関数の積の平均の不等式である。特に

$$
 C=\int_1^{m^2}\frac{\sigma(l)}{2\sqrt l}dl\ge k\frac{K_1(m)}{K_2(m)},\qquad
 q(l):=\int_l^{m^2}\sigma(t)dt\le
 \frac{k}{K_2(m)}\frac{s}{r}(l^{-r/s}-m^{-2r/s}).
 \tag{1}
$$

この比較は [終端側](terminal.md) でも使う。

## 2　原点の密度の恒等式

有界なので $F$ は原点に連続に延びる。主解、随伴解も行の式により連続である。[密度の式 (2)](../../ratio_crest/sensitivity/README.md) の全項に有界収束が使える。$z_0=z(0)$ とすると

$$
 Az_0=M^2-A+\mathcal E,\qquad
 A\lambda(0)=2MJ-I(1+2z_0)+2\langle T,Rz\rangle+H-Q(z,z).
$$

実際、$W(0,y)=T(1-y),\ T(0)=0,\ e(0)=MJ,\ e(1)=-B$ である。また $\langle P,\lambda\rangle=\langle z,L\lambda\rangle$ に $A z(1)=1-A+\langle RP,z\rangle$ を入れれば $\langle P,\lambda\rangle=H-B-Q(z,z)-I(1-1/A)$ となる。

密度の三角形の三方向では $t=0$ のみが残る。$R_0(d,0)=0$ で、後に残る重みは $2MdP(d)(Z(1-d)+z_0-z(d))$。従って $V(x)=xP(x)$ と書くと

$$
 \frac{D(0)}M=1+2J(z_0-z(1))+2\langle RV-V,z\rangle
 +\frac{2M}A\big[2MJ-2I z_0+2\langle T,Rz\rangle+H-Q(z,z)\big]. \tag{2}
$$

## 3　上からの評価

$z$ は非増加で $0\le -z(1)\le k$、$Z\ge0$ である。[既知の行と三重積の評価](../../ratio_peak/stationary/tail.md) から、または直接積分により

$$
 C\le0.3u,\quad I\ge\tfrac12+1.5C,\quad B\le A/2,\quad
 J\le\tfrac12+\frac{\beta}{2-s}u^2<\tfrac12+0.15u^2,\qquad
 \langle RV-V,z\rangle=\langle RV-V,Z\rangle\le k .
$$

最後は $0\le V\le1$ による。$G(d,1-d)\le 2J$ も使う。実際 $F(t)F(t+d)\le(P(t)+P(t+d))/2$ より
$$
 G(d,1-d)\le2J-\int_{1-d}^1(t+d/2)P(t)dt+\int_0^d(d/2-t)P(t)dt
 \le 2J-d+d^{1+r}/(2r).
$$

$T$ は [原点側の行の評価](../../ratio_peak/stationary/README.md) §3 により非減少なので $\langle T,Z\rangle\le-Iz(1)$。一方 $T(1-x)\le2JF(x)$、$e(x)\le JF(x)$ である。$-e(x)\le B$ は負側の積分で $t=xy$ とし、$F(xy)\le x^{-\beta}F(y)$ などで上げれば $x^{2-3\beta}B\le B$ となることによる。従って

$$
 \begin{aligned}
 &2\langle T,Rz\rangle+\langle T,Z\rangle+\langle 2e-Re,z\rangle\\
 &\qquad\le6J\langle F,z\rangle+(6J(1+C)+B-I)(-z(1)).
 \end{aligned}
$$

$Q$ が負になる部分では $x+y>1$、$x<y$ であり
$$
 -W(x,y)\le F(y-x)G(y-x,x)\le (y-x)^{-\beta}(xy)^p/p .
$$
最後は純べきの原始関数である。$y$ についての行和は $x^p\min(x,1-x)^p/p^2\le 1.18x$。従って
$$
 -Q(z,z)\le1.18\int xZ(x)^2dx\le0.59k^2
$$
となる。$xZ(x)\le\int_0^x Z$ を使った。

## 4　検査する実数式

$m=M$ として (1) を使う。次の量を用意する。

$$
 C_- = k K_1(M)/K_2(M),\quad I_-=\tfrac12+1.5C_-,\quad
 J_+=\tfrac12+0.15u^2,\quad B_+=A/2,\quad
 z_-=(M^2-A)/A,\quad a=2I_-/A-J_+/M .
$$

$a>0$ のとき $L\ge1$ なので

$$
 6J\langle F,z\rangle-a\mathcal E
 \le \frac{9J_+^2}a (k-2C_--C_-^2)_+=:Y .
$$

これは $\|z\|_2^2\le\mathcal E$ と $\operatorname{Var}(F)=k-2C-C^2$ による。$M\ge M_c(u)$ なら $z_->0$。式 (2) に $z_0=z_-+\mathcal E/A$ と $H=B+\langle T,Z\rangle+\langle 2e-Re,z\rangle-Q(z,z)$ を入れて

$$
 \begin{aligned}
 D(0)/M
 &\le 1+2J_+(z_-+k)+2k\\
 &\quad+\frac{2M}A\left\{2MJ_+-2I_-z_-+B_+
 +[6J_+(1+0.3u)+B_+-I_-]k+Y+1.18k^2\right\}.
 \end{aligned}
$$

[検査の origin 関数](check.cpp) は $u\in[0,1],\ M\in[M_c(u),11.5],\ k=uK_2(M)f,\ 0\le f\le1$ で $a>0$ とこの右辺が負であることを調べる。よって $D(0)\ge0$ なら $M<M_c(u)$ となる。
