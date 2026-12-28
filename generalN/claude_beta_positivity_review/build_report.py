"""Build the offline HTML of the Japanese review with Pandoc.

    python build_report.py        ->  ja/generalN/claude_beta_positivity_review/report.html
"""
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SRC = ROOT / "ja" / "generalN" / "claude_beta_positivity_review"
FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def main():
    text = (SRC / "report.md").read_text(encoding="utf-8-sig")
    text = text.replace(" · [HTML](report.html)", "", 1)
    text = re.sub(r'\$\x60([^\x60\n]+)\x60\$', r'$\1$', text)          # GitHub's protected inline math -> Pandoc
    options = ["pandoc", "-f", "markdown+tex_math_dollars", "--standalone", "--mathml", "--wrap=none",
               "--metadata=lang:ja", "--embed-resources",
               "--include-in-header=" + str(HERE.parent / "codex_proof" / "style.html")]
    result = subprocess.run(options, cwd=SRC, input=text.encode("utf-8"), stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, creationflags=FLAGS)
    if result.returncode != 0:
        sys.stderr.write(result.stderr.decode("utf-8", errors="replace"))
        raise SystemExit(result.returncode)
    doc = result.stdout.decode("utf-8").replace("\r\n", "\n")
    if doc.count('<math display="block"') != text.count("$$") // 2:
        raise ValueError("a display formula was lost in the conversion")
    (SRC / "report.html").write_text(doc, encoding="utf-8", newline="\n")
    for url in re.findall(r'href="([^"#][^"]*)"', doc):
        if not url.startswith(("http", "data:")) and not (SRC / url.split("#")[0]).exists():
            raise FileNotFoundError(url)
    print("report.html:", doc.count("<math "), "formulas,", len(doc) // 1024, "KiB, links checked")
    warn = result.stderr.decode("utf-8", errors="replace").strip()
    if warn:
        print(warn)


if __name__ == "__main__":
    main()
