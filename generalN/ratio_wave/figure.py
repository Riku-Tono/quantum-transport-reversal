"""Draw the surveyed switching function and a separate certified bracket."""
import csv
from pathlib import Path
from html import escape
base=Path(__file__).resolve().parent
navy="#103949"
teal="#007267"
red="#b44522"
gray="#426071"
svg=['''<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="472" viewBox="0 0 1040 472" role="img" aria-labelledby="t desc">
<title id="t">数値で見た一次変分と、一折れ点の厳密な局所最小</title>
<desc id="desc">左は折れ点 0.6661973 での 121 点の探索。右は臨界指数を最小にする折れ点の証明済み範囲。</desc>
<rect width="1040" height="472" fill="#f5f9fa"/><g font-family="Meiryo,Yu Gothic,sans-serif">
<path d="M556 26V446" stroke="#b5c9d0"/>''']
def label(x,y,txt,color=navy,size=16,bold=False,pos="start"):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{pos}" font-weight="{700 if bold else 400}">{escape(txt)}</text>')
def line(x,y,X,Y,color="#cedddf",wd=1,dash="none"):
    svg.append(f'<path d="M{x} {y} L{X} {Y}" stroke="{color}" stroke-width="{wd}" stroke-dasharray="{dash}"/>')
def dot(x,y,c,r):
    svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')
label(30,40,"数値探索   /   一般の変分",teal,21,True)
label(30,73,"減衰率を距離 r の近くで増やしたときの感度",gray,16)
label(588,40,"厳密な区間   /   一折れ点",red,21,True)
label(588,73,"臨界指数 β(u) が局所的に最小になる位置",gray,16)
x=lambda r:64+448*r
y=lambda q:158-34*q
for j in [1,0,-2,-4,-6]:
    line(x(0),y(j),x(1),y(j),gray if j==0 else "#d0dedf",1.3)
    label(51,y(j)+5,str(j),gray,15,pos="end")
for j in range(6):
    v=j/5
    label(x(v),391,f"{v:.1f}",gray,15,pos="middle")
    line(x(v),y(-6),x(v),y(-6)+6,gray)
line(x(0),y(-6),x(0),y(1),gray)
label(64,110,"S(r)",gray,15,True)
label(530,391,"r",gray,16)
with (base/"variation"/"survey.csv").open(encoding="ascii") as f:
    pts=[(float(q["r"]),float(q["fine_S"])) for q in csv.DictReader(f)]
if len(pts)!=121:
    raise ValueError("survey data")
for a,b in pts:dot(x(a),y(b),teal if b<0 else red,2.85)
xx=x(.6661973)
line(xx,109,xx,360,gray,1.2,"4 5")
label(xx-8,117,"u₀",gray,16,True,"end")
label(90,176,"負",teal,17,True)
label(485,118,"正",red,17,True)
label(30,438,"u₀ = 0.6661973     b = 0.229634852896     121 点",gray,16)
label(588,122,"u₀ から左へ 8.0 ～ 8.5 × 10⁻⁹",navy,22,True)
d=lambda x:985+39*x
line(d(-10),214,d(0),214,gray,2)
line(d(-8.5),214,d(-8),214,teal,13)
for a in [-10,-8,-6,-4,-2,0]:
    line(d(a),225,d(a),231,gray)
    label(d(a),251,str(a),gray,15,pos="middle")
dot(d(0),214,red,6)
label(985,191,"u₀",red,17,True,"middle")
line(d(-8.25),164,d(-8.25),203,teal,2)
label(d(-8.25)+10,170,"u* の範囲",teal,17,True)
label(790,283,"10⁹ × ( u − u₀ )",gray,16,False,"middle")
line(588,311,1005,311)
label(588,349,"0.6661972915  <  u*  <  0.6661972920",teal,19,True)
label(588,391,"0.666179 ≤ u ≤ 0.666216 で一意。",navy,16)
label(588,426,"一般結合全体での最小性は未証明。",navy,16)
svg.append("</g></svg>")
(base/"switch.svg").write_text("\n".join(svg)+"\n",encoding="utf-8")