"""Build and check the combined offline MathML edition with Pandoc."""
from html import unescape
from pathlib import Path
import os
import re
import subprocess
from urllib.parse import unquote

HERE = Path(__file__).resolve().parent
JA = HERE.parents[1] / "ja/generalN/beta_positivity"
parts = ("small", "blocks", "root")


def link(match, base):
    target = (base / match[1]).resolve()
    if target.name == "README.md" and target.parent.name in parts:
        return "](#" + target.parent.name + ")"
    if target == JA / "proof.md":
        return "](#main)"
    if target.name == "report.md":
        target = target.with_suffix(".html")
    if not target.is_file():
        raise FileNotFoundError(target)
    return "](" + Path(os.path.relpath(target, JA)).as_posix() + ")"


def chapter(source, heading, anchor):
    title, body = source.read_text(encoding="utf-8").split("\n", 1)
    if anchor == "main":
        body = body.replace("[数式付きの一冊版](proof.html)", "[Markdown 原稿](proof.md)")
    else:
        heading += "　" + title[2:]
    body = re.sub(r"\]\(([^)]+)\)", lambda m: link(m, source.parent), body)
    if anchor == "main":
        body = body.replace("](#main)", "](proof.md)")
    return f"# {heading} {{#{anchor}}}\n\n{body.strip()}\n"


def main():
    source = chapter(JA / "proof.md", "本論　臨界点を含む全有限鎖の正値性", "main")
    for i, part in enumerate(parts):
        source += "\n" + chapter(HERE / part / "README.md", "付録 " + "ABC"[i], part)
    source = re.sub(r"\\tag\{(\d+)\}", r"\\qquad (\1)", source)
    source = re.sub(r"\{\\rm ([^}]+)\}", r"{\\mathrm{\1}}", source)
    options = [
        "pandoc", "-f", "markdown+tex_math_dollars", "--standalone",
        "--mathml", "--wrap=none", "--metadata=lang:ja",
        "--metadata=title:補題 A の拡張", "--metadata=toc-title:目次",
        "--toc", "--toc-depth=2", "--include-in-header=" + str(HERE.parent / "codex_proof/style.html"),
    ]
    res = subprocess.run(options, input=source.encode("utf-8"), cwd=JA,
                         creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    if res.stderr:
        raise RuntimeError(res.stderr.decode("utf-8", errors="replace"))
    html = res.stdout.decode("utf-8").replace("\r\n", "\n")
    # The table of contents repeats formulas from chapter titles.
    article = html.partition("</nav>")[-1]
    display = article.count('<math display="block"')
    inline = article.count('<math display="inline"')
    if display != source.count("$$") // 2 or inline != source.replace("$$", "").count("$") // 2:
        raise ValueError(f"Unexpected formula counts: {display}, {inline}")
    for url in re.findall(r'href="([^"]+)"', html):
        url = unquote(unescape(url))
        if url.startswith("#"):
            if 'id="' + url[1:] + '"' not in html:
                raise ValueError(url)
        elif not (JA / url).is_file():
            raise ValueError(url)
    (JA / "proof.html").write_text(html, encoding="utf-8", newline="\n")
    print(f"PASS {display} display equations, {inline} inline formulas, links checked")


if __name__ == "__main__":
    main()
