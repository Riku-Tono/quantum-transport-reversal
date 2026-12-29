# 一折れ点の臨界指数と一般結合の上界

[English](README.en.md) · **日本語**

$F(x)=\min(x,u)^{-b}$、 $H(b,u)=H[F]$ とし、 $J=[0.666179,0.666216]$ で $H(\beta(u),u)=0$ となる [臨界指数の枝](../../ratio_wave/variation/convexity.md) の唯一の最小点を $u_{\ast}$、その値を $b_{\ast}=\beta(u_{\ast})$ とする。今回の包囲は

$$
 \boxed{\begin{aligned}
 0.666197291756451 &<u_{\ast}<0.666197291756648,\\
 0.22963485289499073204934399949 &< b_{\ast} <0.22963485289499073204934400884 .
 \end{aligned}}
$$

[上限の一致](../../ratio_crest/upper/cutoff.md) より $b_{\rm sup}\le b_{\ast}$。従って二行目の右端が一般結合の上界になる。左端は一般結合の下界には使えない。

**停留点。** $K=[0.66591,0.66688]$ に拡張し、 $b=b_{\ast}$ に固定すると $u\in K$ で $H(b_{\ast},u)$ と末端規格化後の $u^{3b_{\ast}}H(b_{\ast},u)$ は共に $u_{\ast}$ の左で厳密に減少し、右で厳密に増加する。従って $K$ 内の一折れ点には別の停留点はない。[曲率と符号の証明](curve.md)

**有限サイズでの比較。**

$$
 v=0.66619729175,\quad w=0.66619729175655,\quad
 \bar b=0.2296348528949907320493440089 .
$$

正の結合列を $f_{u,n}(j)=\min(j,un)^{-\bar b}$ とすれば、全ての整数 $n=N-1\ge 2^{1150}$ に対して

$$
 \boxed{c_{n+1}[f_{w,n}]<0<c_{n+1}[f_{v,n}].}
$$

比較した二列は共に隣接比条件を満たす。折れ点 $un$ は丸めず、サイズごとに定める。このサイズは符号を分ける十分条件である。

## 1　微分から位置と指数へ

[求積と残差補正](derivation.md) ・ [判定](verify_peak.py) ・ [結果](results.txt)

$b_c=0.22963485289499073204934$ とし、[前巻](../../ratio_crest/upper/README.md) の主試行解に微分用と随伴用の二つの関数を追加した。微分の残差を随伴内積で補正し、値については随伴残差の両端で発散する項を打ち消した。Arb の包囲により

$$
 \begin{aligned}
 5.89478\cdot10^{-22}&<H(b_c,v)<5.89960\cdot10^{-22},\\
 -6.32141\cdot10^{-12}&<H_u(b_c,v)<-6.25149\cdot10^{-12}.
 \end{aligned}
$$

以下、計算には丸める前の球を使う。前巻の $|b_{\ast}-b_c|<2\cdot10^{-23}$ と $|H_{bu}|<3740$ から、 $g=H_u(b_{\ast},v)$ は $H_u(b_c,v)$ に半径 $3740\cdot2\cdot10^{-23}$ を足した球に入る。前巻で $|u_{\ast}-v|<8\cdot10^{-11}$。今回その両点を含む $|u-v|\le10^{-10}$ で $m=0.951<H_{uu}(b_{\ast},u)<0.969=M$ を得た。

従って $u_{\ast}\in v-g/[m,M]$。さらに

$$
 \frac{g^2}{2M}\le L=H(b_{\ast},v)-H(b_{\ast},u_{\ast})\le\frac{g^2}{2m}.
$$

実際、 $v$ での二次近似の下界を $u_{\ast}$ で評価し、上界を区間内の $v-g/M$ で評価するとよい。これにより $2.0164\cdot10^{-23}<L<2.1010\cdot10^{-23}$。 $H(b_{\ast},u_{\ast})=0$ であり、固定位置 $v$ の [指数微分](../../ratio_surf/upper/results.txt) は $-H_b\in D=[142.13485,142.13504]$ なので

$$
 \beta(v)\in b_c+\frac{H(b_c,v)}D,\qquad
 b_{\ast}\in b_c+\frac{H(b_c,v)-L}D .
$$

これで冒頭の包囲を得る。なお $0.22963485289499073204934414731<\beta(v)<0.22963485289499073204934415071$ であり、旧位置 $v$ と最小点の差は厳密に正である。

## 2　同じ指数と同じサイズでの符号の違い

$|w-u_{\ast}|<10^{-13}$ であるから $0\le H(b_{\ast},w)\le M(w-u_{\ast})^2/2$。 $|b_{\ast}-\bar b|<4\cdot10^{-23}$ より

$$
 \begin{aligned}
 H(\bar b,v)&\in H(b_c,v)+(b_c-\bar b)D,\\
 H(\bar b,w)&=H(\bar b,v)-L+H(b_{\ast},w)+R,\qquad
 |R|\le3740\cdot4\cdot10^{-23}|w-v|.
 \end{aligned}
$$

最後の誤差は四隅の差を混合微分の二重積分で抑えた。検査結果は $H(\bar b,v)>1.9673\cdot10^{-23},\ H(\bar b,w)<-5.02\cdot10^{-27}$。

[有限サイズへの転送](../../ratio_crest/upper/transfer.md) (1) により、 $u=v,w$ について $H_h=A_h^2c_{n+1}[f_{u,n}]/(2n F(1/n))$ の誤差は

$$
 |H_h-H(\bar b,u)|\le20 n^{-(1-4\bar b)}+151000 n^{-(1/2-\bar b)}
 <1.261\cdot10^{-27}\qquad(n\ge2^{1150}).
$$

ここで $A_h=n^{-1}\sum_{j=1}^nF(j/n)^2$、 $F$ の指数は $\bar b$。主項の上界は $I<1.5,\ A>1.8,\ C<1.1,\ 1-4\bar b>0.08$ を使った。両者の符号は有限格子でも変わらない。

## 3　再検査

リポジトリ直下から Python と python-flint で以下を実行する。

~~~sh
python -B generalN/ratio_peak/upper/curve.py
python -B generalN/ratio_peak/upper/verify_peak.py
python -B generalN/ratio_peak/upper/compare.py
~~~

[曲率の記録](curve.txt) ・ [微分・指数・有限符号](results.txt) ・ [独立な式との照合](compare.txt)

[補助検算](compare.py) は代表的な内部節点で直接和と反射を使った式を比較し、微分の外側6453点で定数、端点、質量、モーメントの和を再計算する。これらは実装の確認であり、誤差証明は解析的不等式と球演算による。上の判定は保存した和を読む。今回の四つの求積を再実行するには次を先に行う。--save を外すと結果を表示するだけで保存済みの和を上書きしない。

~~~sh
python -B generalN/ratio_peak/upper/tilt.py 0 --save
python -B generalN/ratio_peak/upper/tilt.py 1 --save
python -B generalN/ratio_peak/upper/refined.py --save
python -B generalN/ratio_peak/upper/pairing.py --save
~~~

[微分の偶数和](sum0.json) と [奇数和](sum1.json)、[新随伴残差](residual.txt)、[新随伴内積](pairing.txt) が対象である。主試行値・主残差・微分補正に用いた旧随伴のデータは [前巻 §5](../../ratio_crest/upper/README.md) の保存和を使用した。今回の四つは再求積した。[微分の候補生成](fit.py) と [随伴の候補生成](fit_dual.py) は NumPy による任意の補助計算で、判定では保存された整数表に対して残差を包囲する。
