"""Build and check the local MathML report using the existing project renderer."""
from pathlib import Path
import runpy
import sys
import xml.etree.ElementTree as ET
import diagram

root = Path(__file__).resolve().parent
previous = root.parent / 'ratio_swell'
sys.path.insert(0, str(previous))
prior=runpy.run_path(str(previous / "build.py"))
books, order=prior["books"], dict(prior["order"])
chapters = ["README.md","central/README.md","central/interval.md","lower/README.md",
            "stationary/README.md","stationary/bounds.md","stationary/interpolation.md",
            "stationary/distance.md","stationary/far.md","comparison/README.md",
            "comparison/method.md","comparison/cells.md","comparison/prefix.md","comparison/balanced.md","comparison/stationary.md"]
order[root.name]=chapters
def main():
    for name,sources in order.items():
        folder=root.parent/name
        books.INDEX.update({folder / f:(folder,f"chap{i}") for i,f in enumerate(sources)})
    books.CHAPTERS={root:chapters}
    books.TITLES[root]="一般結合の全サイズでの正値性と非有界停留点"
    diagram.draw()
    ET.parse(root/"bounds.svg")
    page=books.build(root)
    page=page.replace("</head>", """<style>
figure{margin:1.6rem 0;overflow:auto}figure img,img{display:block;max-width:100%;height:auto}
figcaption{text-align:center;font-size:.86rem;color:#476574}
pre{overflow:auto}thead a{color:white}th{white-space:nowrap}
@media(max-width:680px){figure img{max-width:none;width:860px}}
</style>\n</head>""")
    seen={}
    count=0
    for url in books.re.findall(r'(?:href|src)="([^"]+)"',page):
        url=books.unquote(books.unescape(url))
        if url.startswith("data:image/svg+xml;base64,"):
            continue
        filename,_,anchor=url.partition("#")
        target=(root/filename).resolve() if filename else root/"report.html"
        if target!=root/"report.html" and not target.is_file():
            raise FileNotFoundError(url)
        if anchor:
            if target not in seen:
                seen[target]=page if target==root/"report.html" else target.read_text(encoding="utf-8")
            if f'id="{anchor}"' not in seen[target]:
                raise ValueError(url)
        count+=1
    if page.count('src="data:image/svg+xml;base64,')!=1:
        raise ValueError("expected one chart")
    (root/"report.html").write_text(page,encoding="utf-8",newline="\n")
    print("PASS",len(chapters),"chapters, chart,",count,"links and anchors")
if __name__=="__main__":
    main()
