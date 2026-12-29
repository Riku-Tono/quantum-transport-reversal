"""Draw the coverage of the two proofs in their respective coordinates."""
from pathlib import Path
from html import escape
from math import log10

def draw(english=False):
    strings = {
        "一般形の証明範囲と一階停留点の必要条件": "Coverage of the proof and bounds on other stationary profiles",
        "近傍と中央の二つの証明は0.029から0.0319で重なる。別の一階停留点では振れ幅が0.000055と0.39の間である必要がある。": "The local and central proofs overlap from 0.029 to 0.0319. Any other nonconstant stationary profile has oscillation between 0.000055 and 0.39.",
        "01    大域最小性": "01    Global minimum",
        "両端をそろえた形での指数の距離  Δ = L + P": "Exponent distance after adjusting the endpoints    Δ = L + P",
        "近傍   0 ≤ Δ ≤ 0.0319": "Local proof    0 ≤ Δ ≤ 0.0319",
        "中央   Δ ≥ 0.029": "Central proof    Δ ≥ 0.029",
        "証明の重なり": "Overlap",
        "02    別の非定数一階停留点": "02    Other nonconstant stationary profiles",
        "折れ点を動かして測る振れ幅  d  （対数目盛）": "Oscillation d with a free breakpoint (log scale)",
        "未決定     H > 0.000006  が必要": "Open region    H > 0.000006 required",
        "排除": "Excluded",
        "Yu Gothic, Meiryo, Noto Sans CJK JP, sans-serif": "Arial, sans-serif"
    }
    s=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="464" viewBox="0 0 960 464" role="img" aria-labelledby="title desc">',
       '<title id="title">一般形の証明範囲と一階停留点の必要条件</title>',
       '<desc id="desc">近傍と中央の二つの証明は0.029から0.0319で重なる。別の一階停留点では振れ幅が0.000055と0.39の間である必要がある。</desc>',
       '<rect width="960" height="464" rx="18" fill="#f2f6fa"/>',
       '<g font-family="Yu Gothic, Meiryo, Noto Sans CJK JP, sans-serif">']
    ink,sub,sea,blue,amber="#153249","#415d71","#00786d","#26568d","#a94408"
    def label(x,y,t,size=16,anchor="start",color=ink,bold=False):
        s.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{700 if bold else 500}">{escape(t)}</text>')
    def rect(x,y,w,h,c,r=0):
        s.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" fill="{c}"/>')
    def rule(x1,x2,y):rect(x1,y,x2-x1,1,"#bdccd6")
    left,right=64,896
    def x(t):return left+(right-left)*t/.05
    label(35,39,"01    大域最小性",22,bold=True)
    label(923,38,"両端をそろえた形での指数の距離  Δ = L + P",16,"end",sub)
    a,b=x(.029),x(.0319)
    rect(a,78,b-a,115,"#c5e6e1")
    rect(left,86,b-left,36,sea,5)
    rect(a,144,right-a,36,blue,5)
    s.append(f'<path d="M{right-4} 144 l22 18 -22 18z" fill="{blue}"/>')
    label(left+14,110,"近傍   0 ≤ Δ ≤ 0.0319",17,color="white",bold=True)
    label(a+13,168,"中央   Δ ≥ 0.029",17,color="white",bold=True)
    label((a+b)/2,68,"証明の重なり",15,"middle",sea,True)
    rule(left,right,197)
    for n in [0,.01,.02,.029,.0319,.04,.05]:
        rect(x(n)-.5,197,1,7,sub)
        label(x(n),223,str(n),15,"end" if n==.029 else "start" if n==.0319 else "middle",sub)
    rule(32,928,250)
    label(35,288,"02    別の非定数一階停留点",22,bold=True)
    label(923,287,"折れ点を動かして測る振れ幅  d  （対数目盛）",16,"end",sub)
    def y(t):return left+(right-left)*(log10(t)+5)/5
    a,b=y(.000055),y(.39)
    rect(left,341,right-left,36,"#c4e7e0",5)
    rect(a,341,b-a,36,"#ffdcba")
    label((a+b)/2,365,"未決定     H > 0.000006  が必要",17,"middle",amber,True)
    for t,x0 in [("0.000055",a),("0.39",b)]:
        rect(x0-.8,332,1.6,48,ink)
        label(x0,326,t,16,"middle",ink,True)
    label(left+18,365,"排除",15,color=sea,bold=True)
    label(right-15,365,"排除",12 if english else 15,"end",sea,True)
    rule(left,right,396)
    for i in range(-5,1):
        z=y(10**i)
        rect(z-.5,396,1,7,sub)
        label(z,425,f"{10**i:.{-i}f}",15,"middle",sub)
    s.append('</g></svg>')
    graphic = "\n".join(s) + "\n"
    if english:
        for original, translated in strings.items():
            graphic = graphic.replace(escape(original), escape(translated))
        graphic = graphic.replace('x="82.0" y="365.0"', 'x="73.0" y="365.0"').replace('x="881.0" y="365.0"', 'x="895.0" y="365.0"')
    Path(__file__).with_name("bounds.en.svg" if english else "bounds.svg").write_text(graphic, encoding="utf8", newline="\n")
if __name__=="__main__":
    draw()
    draw(english=True)
