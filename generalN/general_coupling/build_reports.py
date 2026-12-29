"""Assemble the Japanese proofs, rebase links, render with MathML, check both books."""
from base64 import b64encode
from html import unescape
import os
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote

HERE = Path(__file__).resolve().parent
ZETA = HERE.parent / "research_zeta_asymptotics"
CHAPTERS = {
    HERE: ["README.md", "audit/README.md", "ratio/README.md", "ratio/sharpen.md",
           "extremal/README.md", "finite_negative.md", "regular.md", "oscillation.md",
           "experiments/README.md", "audit/necessity.md", "literature.md"],
    ZETA: ["FINAL_REPORT.md", *sorted(p.name for p in ZETA.glob("0*.md") if not p.name.endswith(".en.md")), "OPEN_PROBLEMS.md"],
}
INDEX = {root / name: (root, "chap" + str(i))
         for root, files in CHAPTERS.items() for i, name in enumerate(files)}
TITLES = {HERE: "距離依存結合の正値性と有限反例", ZETA: "べき乗結合のゼータ補正と臨界点"}


def convert(match, source, root):
    image, label, dest = match.groups()
    if dest.startswith(("http:", "https:", "#")):
        return match[0]
    path = (source.parent / dest).resolve()
    if path in INDEX:
        folder, anchor = INDEX[path]
        target = ("" if folder == root else "../" + folder.name + "/report.html") + "#" + anchor
    elif path.is_file():
        if path.suffix == ".md" and path.with_suffix(".html").is_file():
            path = path.with_suffix(".html")
        target = Path(os.path.relpath(path, root)).as_posix()
    else:
        return match[0]  # A mathematical expression may also match these delimiters.
    return f"{image}[{label}]({target})"


def chapter(path, root):
    title, body = path.read_text(encoding="utf-8").split("\n", 1)
    if not title.startswith("# "):
        raise ValueError(path)
    text = re.sub(r"(!?)\[([^\]\n]+)\]\(([^)\n]+)\)",
                  lambda m: convert(m, path, root), body)
    return title + " {#" + INDEX[path][1] + "}\n\n" + text.strip() + "\n"


def build(root):
    source = "\n".join(chapter(root / f, root) for f in CHAPTERS[root])
    source = re.sub(r"\\tag\{([^}]+)\}", r"\\qquad (\\mathrm{\1})", source)
    source = re.sub(r"\{\\rm ([^}]+)\}", r"{\\mathrm{\1}}", source)
    options = ["pandoc", "-f", "markdown+tex_math_dollars", "--standalone",
               "--mathml", "--wrap=none", "--metadata=lang:ja",
               "--metadata=title:" + TITLES[root], "--metadata=toc-title:目次",
               "--toc", "--toc-depth=1",
               "--include-in-header=" + str(HERE.parent / "codex_proof/style.html")]
    result = subprocess.run(options, input=source.encode("utf-8"), cwd=root,
                            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode or result.stderr:
        raise RuntimeError(result.stderr.decode("utf-8", errors="replace"))
    html = result.stdout.decode("utf-8").replace("\r\n", "\n")
    article = html.partition("</nav>")[-1]
    display = article.count('<math display="block"')
    inline = article.count('<math display="inline"')
    expected = (source.count("$$") // 2, source.replace("$$", "").count("$") // 2)
    if (display, inline) != expected:
        leftover = [line[:300] for line in re.sub(r'<math .*?</math>', '', article, flags=re.S).splitlines()
                    if "$" in line]
        raise ValueError((root.name, display, inline, expected, leftover[:10]))
    for dest in re.findall(r'<img src="([^"]+)"', html):
        data = b64encode((root / dest).read_bytes()).decode("ascii")
        html = html.replace(f'src="{dest}"', f'src="data:image/svg+xml;base64,{data}"')
    print(f"{root.name}: {display} display and {inline} inline formulas")
    return html


def main():
    books = {root / "report.html": build(root) for root in CHAPTERS}
    for path, html in books.items():
        for url in re.findall(r'(?:href|src)="([^"]+)"', html):
            url = unquote(unescape(url))
            if url.startswith(("https:", "http:", "data:")):
                continue
            filename, _, anchor = url.partition("#")
            target = (path.parent / filename).resolve() if filename else path
            if target in books:
                if anchor and f'id="{anchor}"' not in books[target]:
                    raise ValueError(url)
            elif not target.is_file():
                raise FileNotFoundError(target)
    for path, html in books.items():
        path.write_text(html, encoding="utf-8", newline="\n")
    print("PASS local links and chapter anchors")


if __name__ == "__main__":
    main()
