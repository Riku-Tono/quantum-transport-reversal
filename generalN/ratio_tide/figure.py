"""Draw the two proven intervals and the exact sufficient region in the plane of index changes."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from html import escape

getcontext().prec=55
old=(D(13744489)/60281750,D('0.22963485289499073204934400884'))
new=(D(2846536)/12476081,D('0.229634852894990732049344004181'))
def width(pair): return pair[1]-pair[0]
gain=100*(1-width(new)/width(old))
if not (old[0]<new[0]<new[1]<old[1] and D("9.52")<gain<D("9.53")):
    raise ValueError("bounds")

def draw():
    dark='#16354b'
    muted='#526f81'
    teal='#006b62'
    grid='#d2dfe5'
    copper='#ad4a20'
    items=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 400" width="1080" height="400" role="img" aria-labelledby="title desc">
<title id="title">一般結合の上限の範囲と一折れ点の近傍</title>
<desc id="desc">左は前回と今回の区間の比較。右は折れ点の左右で測った指数差の和が一万分の一以下の三角形。原点以外の緑の範囲に同率や逆転、別の停留点はない。</desc>
<style>text{font-family:"Yu Gothic UI","Meiryo","Noto Sans JP",sans-serif;font-variant-numeric:tabular-nums}</style>
<rect width="1080" height="400" rx="16" fill="#f4f8fa"/>''']
    def text(x,y,s,size=16,color=dark,weight=400,align="start"):
        items.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{align}">{escape(s)}</text>')
    def line(x,y,X,Y,c=grid,w=1):
        items.append(f'<path d="M{x},{y} L{X},{Y}" fill="none" stroke="{c}" stroke-width="{w}"/>')
    def point(x,y,c):
        items.append(f'<circle cx="{x}" cy="{y}" r="6.4" stroke-width="3" stroke="{c}" fill="white"/>')
    line(560,28,560,370)
    text(32,44,"一般結合の臨界指数",22,dark,700)
    text(32,76,f"上下界の幅が {gain:.2f}% 縮小",18,teal,700)
    def scale(b):return round(float(85+414*(b-D('.228'))/D('.002')),3)
    for i in range(3):
        value=D('.228')+D(i)/1000
        x=scale(value)
        line(x,101,x,295)
        text(x,319,str(value),15,muted,400,'middle')
    for (lo,hi),y,label,col in [(old,154,'前回',muted),(new,260,'今回',teal)]:
        l,r=scale(lo),scale(hi)
        text(38,y-23,label,17,col,700)
        text(510,y-23,f"幅 {hi-lo:.8f}",17,col,600,"end")
        line(l,y,r,y,col,7)
        point(l,y,col)
        point(r,y,col)
        text(l,y+28,"0."+str(lo).split('.')[1][:7]+"…",15,col,500,"middle")
        text(r,y+28,"0."+str(hi).split('.')[1][:7]+"…",15,col,500,"middle")
    line(scale(D('.229')),92,scale(D('.229')),296,copper,1.7)
    text(32,366,"茶色の縦線が b = 0.229。右端の差は図の解像度未満。",15,muted)
    text(592,44,"一折れ点からの指数のずれ",22,dark,700)
    text(592,76,"b = b* での左右の積分値を 1 万倍して表示",16,muted)
    x0,y0,k=659,301,180
    items.append(f'<path d="M{x0},{y0} h180 l-180,-180 Z" fill="#bde6dc"/>')
    for i in (0,0.5,1):
        x,y=x0+k*i,y0-k*i
        line(x,112,x,y0)
        line(x0,y,x0+190,y)
        text(x,y0+23,str(i),14,muted,500,'middle')
        if i:text(x0-13,y+5,str(i),14,muted,500,'end')
    line(x0,109,x0,y0,dark,1.5)
    line(x0,y0,x0+192,y0,dark,1.5)
    line(x0,y0-180,x0+180,y0,teal,3)
    text(611,119,'右',15,dark,600,"end")
    text(865,325,'左',15,dark,600)
    text(678,263,'和 ≤ 1',17,teal,700)
    point(x0,y0,copper)
    line(748,215,866,150,teal,1.4)
    text(874,145,"境界を含む",16,teal,600)
    text(874,173,"緑の範囲で",16,teal,600)
    text(874,200,"別の停留点なし",16,teal,600)
    text(874,266,"範囲の外は",16,muted)
    text(874,290,"未確定",16,muted)
    text(592,366,"原点の同率は候補自身に限られる。",15,copper,600)
    items.append("</svg>")
    (Path(__file__).resolve().parent/"bounds.svg").write_text('\n'.join(items)+'\n',encoding='utf-8',newline='\n')
    print(f"PASS widths {width(old):.12f} -> {width(new):.12f}, reduction {gain:.5f}%")
if __name__=='__main__':
    draw()
