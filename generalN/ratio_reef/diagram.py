"""Threshold interval and lower bounds obtained by the 46 central checks."""
from pathlib import Path
from html import escape
from math import floor

def draw():
    base=Path(__file__).resolve().parent
    lines=(base/'central/replay.txt').read_text().splitlines()
    data={int(r[1]):float(r[5]) for ln in lines if (r:=ln.split())[0]=='RESULT'}
    if sorted(data)!=list(range(54,100)) or min(data.values())<=.0151:
        raise ValueError("incomplete central replay")
    s=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="512" viewBox="0 0 960 512" role="img" aria-labelledby="title desc">',
       '<title id="title">一般結合の臨界指数の包囲と中央の検査結果</title>',
       '<desc id="desc">上図は臨界指数の残り区間を前回と比較する。下図は中央の各区間の下界を表示する。最小は0.70から0.71までの区間である。</desc>',
       '<rect width="960" height="512" rx="18" fill="#f5f8fb"/>',
       '<g font-family="Yu Gothic,Meiryo,Noto Sans CJK JP,sans-serif">']
    ink,muted,green,orange='#142e47','#4a6175','#006e68','#ae470a'
    def label(x,y,t,size=15,anchor='start',color=ink,bold=False):
        s.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" text-anchor="{anchor}" font-size="{size}" font-weight="{700 if bold else 500}">{escape(str(t))}</text>')
    def rect(x,y,w,h,color):
        s.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>')
    left, right=104,898
    w=right-left
    old=9083965/39772134
    new=59346121/259149000
    top=.22963485289499074
    mid=left+w*(new-old)/(top-old)
    label(35,38,'一般結合の臨界指数が残る範囲',21,bold=True)
    label(924,38,'前回から 48.89% 縮小',16,'end',green,True)
    label(left,72,'0.2284002412',15,'middle',muted)
    label(mid,72,'0.2290038587',15,'middle',green,True)
    label(right,72,'0.2296348529',15,'middle',muted)
    for y,t in [(86,'前回'),(122,'今回')]:
        label(36,y+17,t,15,color=muted)
        rect(left,y,w,22,'#c7d5e1')
    rect(left,122,mid-left,22,green)
    label((left+mid)/2,138,'新たに全サイズで正',14,'middle','white',True)
    label((mid+right)/2,138,'残りの幅は約 0.000631',14,'middle',ink)
    rect(mid-1,80,2,68,green)
    rect(34,177,892,1,'#cfdae4')
    label(35,212,'指数 0.229 で中央の変動を含めた H の下界',20,bold=True)
    label(923,212,'46 区間の検査',14,'end',muted)
    x=lambda j:left+w*(j-54)/46
    y=lambda v:436-1380*v
    for val in (0,.05,.10):
        rect(left,y(val),w,1,'#cedbe5')
        label(left-14,y(val)+5,f"{val:.2f}",14,'end',muted)
    for i,v in sorted(data.items()):
        v=floor(v*10000-0.001)/10000
        rect(x(i)+1,y(v),w/46-2,436-y(v),orange if i==70 else green)
    x0=x(70.5)
    rect(x0-1,304,2,y(.0159)-309,orange)
    label(x0,268,'最小の下界',15,'middle',orange,True)
    label(x0,292,'0.0159 以上',18,'middle',orange,True)
    for i in (54,60,70,80,90,100):
        label(x(i),458,f'{i/100:.2f}',14,'middle',muted)
    label((left+right)/2,488,'横軸は両端の置換後の Z(1/1024)　・　各棒の幅は 0.01',15,'middle',muted)
    (base/'bounds.svg').write_text('\n'.join(s+['</g></svg>'])+'\n',encoding='utf8',newline='\n')

if __name__=="__main__":
    draw()
