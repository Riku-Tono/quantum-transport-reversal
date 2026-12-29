"""Generate the threshold and the two-pivot projection directly from the inequalities."""
from pathlib import Path

def draw():
    s=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="494" viewBox="0 0 960 494" role="img" aria-labelledby="title desc">',
       '<title id="title">一般結合の臨界指数と指数0.229の短距離判定</title>',
       '<desc id="desc">一般結合の包囲の内側に0.229が残る。短距離に関する二つの十分条件と、他の判定が必要な範囲を示す。</desc>',
       '<rect width="960" height="494" fill="#f6f9fc" rx="15"/>',
       '<g font-family="Yu Gothic, Meiryo, Noto Sans CJK JP, sans-serif" fill="#182f48">']
    def txt(x,y,t,size=15,bold=400,anc="start",color="#182f48"):
        s.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anc}" font-weight="{bold}" font-size="{size}" fill="{color}">{t}</text>')
    def line(x,y,u,v,c="#c6d5de",width=1,extra=""):
        s.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" fill="none" stroke="{c}" stroke-width="{width}" {extra}/>')
    teal="#006d65"; gold="#9c4b02";ink="#182f48"
    txt(36,38,"一般結合の臨界指数の包囲",21,700)
    txt(920,38,"数値は表示桁で外向きに丸めた",13,400,"end","#536984")
    x=lambda b: 150+(b-.2281)*485000
    for y,lo,name,c,lbl in [(83,2846536/12476081,"前回","#75869a","0.22815946"),(129,9083965/39772134,"今回",teal,"0.22840024")]:
        txt(36,y+6,name,16,700,"start",c)
        l=x(lo);r=x(.229634852895)
        line(l,y,r,y,c,7)
        for q in (l,r):s.append(f'<circle cx="{q:.3f}" cy="{y}" r="5" fill="#fff" stroke="{c}" stroke-width="3"/>')
        txt(l-12,y+5,lbl,15,600,"end",c)
    line(x(.229),72,x(.229),151,gold,2,'stroke-dasharray="4 3"')
    txt(x(.229),64,"目標  0.229",15,700,"middle",gold)
    txt(r+7,159,"一折れ点の上界  0.22963486",14,600,"end")
    line(36,181,924,181)
    txt(36,217,"指数 0.229 で振幅比の上限を外せる二つの条件",20,700)
    # z = Z(delta), w = Z(1/4), with w>=z. Plot the order triangle.
    def pos(a,b):return (85+357*a,447-199*b)
    def poly(points,color):
        s.append('<polygon points="'+' '.join('%.2f,%.2f'%pos(a,b) for a,b in points)+f'" fill="{color}"/>')
    poly([(0,0),(0,1),(1,1)],"#fbe6c6")
    poly([(0,0),(0,1),(.875,1),(.54,.665),(.54,.54)],"#b6e5dc")
    line(85,248,442,248);line(85,248,85,447,ink);line(85,447,442,447,ink)
    line(85,447,442,248,"#6c8291")
    line(*pos(.54,.54),*pos(.54,.665),teal,2)
    line(*pos(.54,.665),*pos(.875,1),teal,2)
    line(*pos(.54,.54),*pos(.54,0),"#768ba2",1,'stroke-dasharray="3 3"')
    txt(37,242,"Z(1/4)",13,600);txt(68,254,"1",14);txt(66,451,"0",14)
    txt(pos(.54,0)[0],465,"0.54",13,500,"middle");txt(442,465,"1",13,500,"middle")
    txt(442,483,"Z(1/1024)",13,600,"end")
    txt(157,320,"全サイズで正",16,700,"middle",teal)
    txt(428,410,"Z の順序に反する",13,400,"end","#536984")
    for i,(t,c) in enumerate([("いずれか一つで十分",teal),("この二つだけでは未判定",gold)]):
        y=264+112*i
        s.append(f'<rect x="490" y="{y-15}" width="20" height="20" fill="{["#b6e5dc","#fbe6c6"][i]}" stroke="{c}"/>')
        txt(524,y,t,17,700,"start",c)
    txt(524,299,"Z(1/1024) ≤ 0.54",16)
    txt(524,330,"Z(1/4) − Z(1/1024) ≥ 0.125",16)
    txt(524,410,"四次モーメントや一折れ点までの距離で",15)
    txt(524,436,"さらに判定できる形がある。",15)
    s.append('</g></svg>')
    Path(__file__).with_name("bounds.svg").write_text('\n'.join(s)+'\n',encoding='utf-8')
if __name__=="__main__":draw()
