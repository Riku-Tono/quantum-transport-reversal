"""Build this supplement only and preserve the earlier books and their links."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "general_coupling"))
import build_reports as books

if __name__ == "__main__":
    previous = root.parent / "ratio_threshold"
    order = ["README.md","finite/row.md","finite/README.md","alternative/README.md",
             "large/README.md","upper/README.md","review/README.md","review/05_revised.md"]
    chapters = ["README.md","finite/README.md","row/README.md","large/README.md",
                "upper/README.md","upper/extra.md"]
    for folder, sources in [(previous,order), (root,chapters)]:
        books.INDEX.update({folder / name: (folder, f"chap{i}") for i,name in enumerate(sources)})
    books.CHAPTERS={root:chapters}
    books.TITLES[root]="一般結合の臨界指数　全サイズの証明と折れ点一つの反例"
    books.main()
    page=(root/"report.html").read_text(encoding="utf-8")
    for folder,anchor in set(books.INDEX.values()):
        if folder == root:
            continue
        if f'../{folder.name}/report.html#{anchor}"' in page:
            if f'id="{anchor}"' not in (folder/"report.html").read_text(encoding="utf-8"):
                raise ValueError((folder,anchor))
    print("PASS cross-book anchors")
