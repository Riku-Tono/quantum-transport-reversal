"""Plot certified one-sided margins at mesh nodes. Drawing is illustrative only."""
from pathlib import Path
from html import escape
import csv, math
root=Path(__file__).resolve().parent
with (root/'sensitivity/density.csv').open(encoding='utf-8-sig') as f:
    cells={int(row['cell']):int(row['lower']) for row in csv.DictReader(f)}
N=8192
assert sorted(cells)==list(range(2,N-3))
j=5457
assert cells[j]>1.5*2**18
# Discard the central cell. In the central interval use the local analytical
# bound as well. Never plot an estimate of the exact sensitivity.
nodes={}
for side in [-1,1]:
    num=0
    for k in (range(j,1,-1) if side<0 else range(j+1,N-2)):
        u=.666197291683 if side<0 else .666197291830
        gap=side*(k/N-u)
        margin=num/2**31-.00003
        if .65<=k/N<=.68:
            margin=max(margin, gap*.5)
        assert margin>0
        nodes[k]=side*margin/1.331
        num+=cells.get(k-1 if side<0 else k,0)
svg=['''<svg width="1120" height="452" viewBox="0 0 1120 452" xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc">
<title id="title">一折れ点の左右の感度の保証と、一般結合の上限の範囲</title>
<desc id="desc">負の領域では感度の上界を、正の領域では下界を描く。右は前回と今回で保証された臨界上限の範囲を同じ目盛で比較。</desc>
<rect width="1120" height="452" rx="15" fill="#f0f6f7"/>
<rect x="604" y="14" width="502" height="424" rx="12" fill="#ffffff"/>
<g font-family="Yu Gothic UI,Meiryo,sans-serif">''']
ink='#103444';muted='#415e71';teal='#007465';orange='#ad460c';grey='#547485'
def label(x,y,t,sz=16,col=ink,w=500,a='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{sz}" fill="{col}" font-weight="{w}" text-anchor="{a}">{escape(str(t))}</text>')
def line(x,y,X,Y,col,w=1,dash="none"):
    svg.append(f'<path d="M{x},{y} L{X},{Y}" fill="none" stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def dot(x,y,c,r):
    svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
label(30,46,"01    一折れ点の臨界指数での保証",17,teal,700)
label(30,85,"感度の符号が変わるのは一度だけ",24,ink,700)
X=lambda t:85+476*t
Y=lambda v:198-32*math.asinh(v/.09)
for v in [-5,-1,-.2,0,.2]:
    y=Y(v)
    label(72,y+5,str(v).replace('-','−'),15,muted,500,'end')
    line(X(0),y,X(1),y,'#b9cdd6' if v else '#618390',1.2)
for x,t in [(0,'0'),(.25,'¼'),(.5,'½'),(.75,'¾'),(1,'1')]:
    label(X(x),383,t,16,muted,600,'middle')
    line(X(x),358,X(x),363,muted)
ux=X(.66619729175)
line(ux,122,ux,359,'#7196a1',1.6,'4 4')
label(ux-12,142,'u* ≈ 0.6661973',16,ink,700,'end')
for rng,color in [(range(2,j+1),orange),(range(j+1,N-2),teal)]:
    points=[f"{X(k/N):.2f},{Y(nodes[k]):.2f}" for k in rng]
    svg.append(f'<polyline points="{" ".join(points)}" fill="none" stroke="{color}" stroke-width="3.8" stroke-linecap="round"/>')
dot(ux,198,ink,5)
label(143,250,"左側は上界も負",17,orange,700)
label(564,119,"右側は下界も正",17,teal,700,"end")
label(315,421,'位置 r  /  縦軸は逆双曲線正弦による圧縮表示',15,muted,500,'middle')
label(632,46,"02    一般結合の保証区間",17,teal,700)
label(632,85,"上限を含む区間が約 23.3% 縮小",24,ink,700)
xs=lambda z:658+(z-.226)*111000
for val in [.226,.227,.228,.229]:
    x=xs(val)
    line(x,128,x,328,'#d3e0e4')
    label(x,355,f'{val:.3f}',16,muted,600,'middle')
for y,left,right,col,t,tx in [(191,31/137,.22963485289499073,grey,'前回','0.226277…'),(285,.227060988093314,.22963485289499073,teal,'今回','0.227060…')]:
    label(xs(left)-2,y-22,t+'   '+tx,17,col,700)
    line(xs(left),y,xs(right),y,col,8)
    for x in [xs(left),xs(right)]:
        line(x,y-10,x,y+10,col,3)
label(1077,143,'0.22963485…',16,ink,700,'end')
line(xs(.22963485),152,xs(.22963485),327,muted,1.4,'4 4')
label(852,393,'右端は一折れ点の反例による上界',17,ink,700,'middle')
label(852,420,'両回の上端の差はこの図の目盛より小さい',15,muted,500,'middle')
svg.extend(['</g>','</svg>'])
(root/'switch.svg').write_text('\n'.join(svg),encoding='utf-8')
