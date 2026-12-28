"""Render the supplement only. Keep the other two books and their anchors."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "general_coupling"))
import build_reports as builder

if __name__ == "__main__":
    files = ["README.md", "finite/row.md", "finite/README.md",
             "alternative/README.md", "large/README.md", "upper/README.md",
             "review/README.md", "review/05_revised.md"]
    builder.CHAPTERS = {root: files}
    builder.INDEX.update({root / name: (root, f"chap{i}") for i, name in enumerate(files)})
    builder.TITLES[root] = "一般結合の臨界指数をはさむ　全サイズの正値性と有限反例"
    builder.main()
