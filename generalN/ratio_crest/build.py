"""Build the supplement with MathML, using the project's Pandoc renderer."""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "general_coupling"))
import build_reports as books

old = ["README.md", "finite/README.md", "large/README.md", "upper/README.md",
            "variation/README.md", "variation/certificate.md", "variation/branch.md", "narrow.md"]
previous = ["README.md", "positive/README.md", "positive/shift.md", "positive/triangle.md",
            "cap/README.md", "upper/README.md", "variation/README.md", "variation/convexity.md", "global.md"]
surf = ["README.md", "positive/README.md", "positive/triangle.md",
            "local/README.md", "local/certificate.md", "middle/README.md", "middle/approx.md",
            "upper/README.md", "upper/derivation.md", "upper/location.md"]
chapters = ["README.md","positive/README.md","row/README.md","cap/README.md","caprow/README.md",
            "sensitivity/README.md","sensitivity/mesh.md","sensitivity/constants.md","sensitivity/radius.md",
            "global.md","upper/README.md","upper/transfer.md","upper/critical.md","upper/cutoff.md",
            "sensitivity/rate.md","sensitivity/lower.md"]
order = {
    "ratio_surf": surf,
    "ratio_wave": previous,
    "ratio_break": old,
    "ratio_threshold": ["README.md", "finite/row.md", "finite/README.md", "alternative/README.md",
                        "large/README.md", "upper/README.md", "review/README.md", "review/05_revised.md"],
    "ratio_next": ["README.md", "finite/README.md", "row/README.md", "large/README.md",
                   "upper/README.md", "upper/extra.md"],
    root.name: chapters,
}
records = ["positive/finite.txt","positive/pairs.txt"]
records += [stem+suffix+".txt" for suffix in ("","_plus")
            for stem in ("positive/rows","row/results","positive/results")]
records += ["caprow/rows.txt","caprow/results.txt","cap/results.txt",
            "sensitivity/results.txt","sensitivity/check.txt","sensitivity/rate.txt",
            "upper/location.txt","upper/results.txt","upper/sizes.txt","upper/audit.txt",
            "upper/cutoff.txt","sensitivity/lower.txt"]

def main():
    for name,sources in order.items():
        folder = root.parent/name
        books.INDEX.update({folder / name: (folder, f"chap{i}") for i,name in enumerate(sources)})
    books.CHAPTERS = {root: chapters}
    books.TITLES[root] = "一般結合の臨界指数と一折れ点の全域感度"
    import figure
    ET.parse(root/"switch.svg")
    log = []
    for f in records:
        content = (root/f).read_text(encoding="utf-8-sig").strip()
        log.append("=== "+f+" ===\n"+content+"\n")
    (root/"verification.txt").write_text("\n".join(log), encoding="utf-8", newline="\n")
    page = books.build(root)
    page = page.replace("</head>", """<style>
figure{margin:1.6rem 0;overflow:auto}figure img,img{display:block;max-width:100%;height:auto}
figcaption{text-align:center;font-size:.86rem;color:#476574}
pre{overflow:auto}thead a{color:white}th{white-space:nowrap}
@media(max-width:650px){figure img{max-width:none;width:795px}}
</style>\n</head>""")
    for folder,anchor in set(books.INDEX.values()):
        if folder!=root and f'../{folder.name}/report.html#{anchor}"' in page:
            if f'id="{anchor}"' not in (folder/"report.html").read_text(encoding="utf-8"):
                raise ValueError((folder,anchor))
    for url in books.re.findall(r'(?:href|src)="([^"]+)"',page):
        url = books.unquote(books.unescape(url))
        if url.startswith("data:image/svg+xml;base64,"):
            continue
        filename, _, anchor = url.partition("#")
        if filename not in ("","report.html") and not (root / filename).is_file():
            raise FileNotFoundError(url)
        if not filename and anchor and f'id="{anchor}"' not in page:
            raise ValueError(url)
    if page.count('src="data:image/svg+xml;base64,')!=1:
        raise ValueError("expected one chart")
    (root/"report.html").write_text(page, encoding="utf-8", newline="\n")
    print("PASS report, chart, local links and chapter anchors")


if __name__=="__main__":
    main()
