"""Render the English proof in one offline HTML file using Pandoc and MathML."""
from base64 import b64encode
import os
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import diagram

ROOT = Path(__file__).resolve().parent
PAGES = [
    "README.en.md", "short/README.en.md", "far/README.en.md",
    "central/README.en.md", "central/trial.en.md",
    "near/README.en.md", "near/cells.en.md", "near/stationary.en.md",
    "near/distance.en.md", "far/depth.en.md"
]
INDEX = {ROOT / name: f"part-{i}" for i, name in enumerate(PAGES, 1)}


def section(path):
    def rebase(match):
        label, dest = match.groups()
        if dest.startswith(("#", "https://", "http://")):
            return match[0]
        target = (path.parent / dest).resolve()
        if target in INDEX:
            url = "#" + INDEX[target]
        elif target == ROOT / "report.en.html":
            url = "#TOC"
        else:
            url = Path(os.path.relpath(target, ROOT)).as_posix()
        return f"[{label}]({url})"

    title, body = path.read_text(encoding="utf8").split("\n", 1)
    body = re.sub(r"\[([^\]\n]+)\]\(([^)\n ]+\.(?:md|txt|py|csv|svg|html|cpp|json|gz|npz))\)", rebase, body)
    return title + " {#" + INDEX[path] + "}\n\n" + body.strip() + "\n"


def main():
    diagram.draw(english=True)
    svg = ROOT / "bounds.en.svg"
    ET.parse(svg)
    source = "\n".join(section(p) for p in INDEX)
    source = re.sub(r"\$\x60([^\x60\n]+)\x60\$", r"$\1$", source)
    source = re.sub(r"\\tag\{([^}]+)\}", r"\\qquad (\\mathrm{\1})", source)
    source = re.sub(r"\{\\rm ([^}]+)\}", r"{\\mathrm{\1}}", source)
    args = [
        "pandoc", "-f", "markdown+tex_math_dollars", "--standalone",
        "--mathml", "--wrap=none", "--metadata=lang:en",
        "--metadata=title:Quantum transport reversal and exit-site noise",
        "--metadata=subtitle:Global optimality of the single-breakpoint profile",
        "--metadata=author:Riku Tono", "--metadata=toc-title:Contents",
        "--toc", "--toc-depth=1",
        "--include-in-header=" + str(ROOT.parent / "codex_proof/style.html")
    ]
    result = subprocess.run(args, cwd=ROOT, input=source.encode("utf8"),
                            capture_output=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if result.returncode or result.stderr:
        raise RuntimeError(result.stderr.decode("utf8", "replace"))
    html = result.stdout.decode("utf8").replace("\r\n", "\n")
    body = html.partition("</nav>")[-1]
    counts = body.count('<math display="block"'), body.count('<math display="inline"')
    expected = source.count("$$") // 2, source.replace("$$", "").count("$") // 2
    if counts != expected:
        raise ValueError((counts, expected))
    html = html.replace('src="bounds.en.svg"', 'src="data:image/svg+xml;base64,' +
                        b64encode(svg.read_bytes()).decode("ascii") + '"')
    html = html.replace("</head>", """<style>
html{font-family:system-ui,sans-serif;line-height:1.65}
figure{margin:1.6rem 0;overflow:auto}figure img,img{display:block;max-width:100%;height:auto}
figcaption{font-size:.9rem;color:#456270}pre{overflow:auto}thead a{color:white}th{white-space:nowrap}
.subtitle{color:#026657;font-weight:600}.author{margin:.4em 0}
@media(max-width:680px){figure img{max-width:none;width:820px}}
</style>
</head>""")
    for link in re.findall(r'(?:href|src)="([^"]+)"', html):
        if link.startswith(("https:", "http:", "data:")):
            continue
        name, _, fragment = link.partition("#")
        if name and not (ROOT / name).is_file():
            raise FileNotFoundError(name)
        if not name and fragment and f'id="{fragment}"' not in html:
            raise ValueError(link)
    if html.count('src="data:image/svg+xml;base64,') != 1:
        raise ValueError("Expected one embedded chart")
    (ROOT / "report.en.html").write_text(html, encoding="utf8", newline="\n")
    print("PASS", len(PAGES), "chapters,", counts, "display and inline expressions")


if __name__ == "__main__":
    main()
