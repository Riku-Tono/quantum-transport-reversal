"""Render observed differences and certified intervals on separate scales."""
from pathlib import Path
from html import escape
import csv
root=Path(__file__).resolve().parent
with (root/'middle/split.csv').open(encoding='utf-8-sig') as f:
    data={(float(q['width']),int(q['order'])):float(q['gap_per_width_squared']) for q in csv.DictReader(f)}
svg=['''<svg width="1060" height="430" viewBox="0 0 1060 430" xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc">
<title id="title">三折れ点の二次の増加と、一折れ点の最小位置</title>
<desc id="desc">左は求積を細かくしたときの数値差。右は一折れ点の位置の新旧の厳密な範囲で、同じ座標軸を使う。</desc>
<rect width="1060" height="430" rx="15" fill="#f2f7fa"/>
<rect x="533" y="15" width="512" height="400" rx="12" fill="#ffffff"/>
<g font-family="Yu Gothic UI,Meiryo,sans-serif">''']
ink='#113448';muted='#486878';teal='#067266';orange='#aa4c10';grey='#7290a0'
def label(x,y,t,sz=16,col=ink,w=500,a='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{sz}" fill="{col}" font-weight="{w}" text-anchor="{a}">{escape(str(t))}</text>')
def line(x,y,X,Y,col,w=1,dash="none"):
    svg.append(f'<path d="M{x},{y} L{X},{Y}" fill="none" stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def dot(x,y,c,r):
    svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
label(34,43,"数値探索   /   三折れ点と一折れ点",16,orange,700)
label(34,81,"幅の二乗で割ると差がほぼ一定に",23,ink,700)
label(34,112,"（三折れ点の H − 一折れ点の H）/ δ²",17,muted)
ys=lambda x:310-(x-.792)*40000
for j in range(5):
    val=.792+j*.001
    y=ys(val)
    label(77,y+5,f"{val:.3f}",15,muted,500,"end")
    line(89,y,483,y,'#c9dbe3')
for i,sub in enumerate(('²','³','⁴','⁵')):
    label(110+117*i,338,"10⁻"+sub,17,ink,600,'middle')
label(286,364,'片側の幅 δ',15,muted,500,'middle')
for idx,(n,col) in enumerate(((8,orange),(12,grey),(16,teal))):
    for i in range(4):
        x=110+117*i
        y=ys(data[10.**(-2-i),n])
        if i:line(x-117,prev,x,y,col,2.5)
        prev=y
        dot(x,y,col,4.5)
    x=87+idx*130
    dot(x,393,col,5)
    label(x+14,399,f'次数 {n}',16,col,700)
label(560,43,"厳密評価   /   一折れ点の臨界指数",16,teal,700)
label(560,81,"最小位置 u* の範囲を絞る",23,ink,700)
label(560,112,"中央の基準点  v = 0.66619729175",17,muted)
xs=lambda z:790+z*.82
line(790,134,790,315,'#90adb9',1.6,'4 4')
for y,left,right,col,t in [(177,-250,250,grey,'前回'),(264,-93,106,teal,'今回')]:
    label(563,y-19,t,16,col,700)
    line(xs(left),y,xs(right),y,col,8)
    for z in (left,right):
        x=xs(z)
        line(x,y-10,x,y+10,col,3)
        label(x,y+33,str(z).replace('-','−') if z<0 else '+'+str(z),16,col,700,'middle')
dot(790,264,ink,5)
label(790,329,'基準点からの差   10¹² × (u* − v)',16,muted,500,'middle')
label(790,368,"0.666197291657 < u* < 0.666197291856",19,teal,700,'middle')
label(790,397,'指定した一折れ点の枝での保証',15,muted,500,'middle')
svg.extend(['</g>','</svg>'])
(root/'switch.svg').write_text('\n'.join(svg),encoding='utf-8')
