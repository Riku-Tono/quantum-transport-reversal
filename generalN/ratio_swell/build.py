"""Publish only this local book with the existing Pandoc/MathML renderer and check links."""
from pathlib import Path
import runpy
import xml.etree.ElementTree as ET
import figure

root = Path(__file__).resolve().parent
prior = runpy.run_path(str(root.parent / "ratio_crest" / "build.py"))
books = prior["books"]
order = dict(prior["order"])
order['ratio_peak']=["README.md","positive/README.md","positive/inner.md","positive/short.md",
    "slope/README.md","upper/README.md","upper/derivation.md","upper/curve.md",
    "stationary/README.md","stationary/tail.md","stationary/extend.md",
    "stationary/isolation.md","global/README.md","global/amplitude.md"]
order['ratio_tide']=["README.md","lower/README.md","lower/rows.md","cap/README.md","positive/rows.md","moment/README.md",
          "global/README.md","global/quadrature.md","branch/README.md","global/exclusion.md","branch/distance.md",
          "upper/README.md","upper/errors.md","upper/wide.md"]
def sections(folder):
    files=[p for p in (root/folder).glob('*.md') if not p.name.endswith('.en.md')]
    return [p.relative_to(root).as_posix() for p in sorted(files,key=lambda p:(p.name!="README.md",p.name))]
chapters=["README.md"]+sum((sections(f) for f in ("lower","short","stationary","global","branch")),[])
order[root.name]=chapters
def main():
    for name,sources in order.items():
        folder=root.parent/name
        books.INDEX.update({folder / f:(folder,f"chap{i}") for i,f in enumerate(sources)})
    books.CHAPTERS={root:chapters}
    books.TITLES[root]="一般結合の下界と有界な非定数停留点の排除"
    figure.draw()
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
