"""Build the English HTML reports offline with Pandoc. Run from any directory."""
import argparse
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CHAPTERS = {
    "generalN": ["report"],
    "quantum-reversal": ["proof"],
    "claude_final_proof": ["report"],
    "claude_residual_proof": ["report"],
    "claude_theta_review": ["report"],
    "toeplitz_proof": ["report", "finite"],
    "codex_proof": [
        "overview", "small_gradient", "commutator_dual", "mode_lower",
        "modes_proof", "F_criterion", "finite_proof", "README",
    ],
}
BUILDERS = {
    "residual_proof": "build.py",
    "delta_proof": "build_report.py",
    "theta_proof": "build_report.py",
}
FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def build(name):
    if name in BUILDERS:
        result = subprocess.run([sys.executable, "-B", BUILDERS[name]], cwd=HERE / name,
                                creationflags=FLAGS, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(name, result.stdout.decode("utf-8", errors="replace").strip())
        result.check_returncode()
        return
    folder = HERE if name == "generalN" else HERE / name
    if name == "quantum-reversal":
        folder = HERE.parent / name
    output = "proof.html" if name == "quantum-reversal" else "report.html"
    options = ["pandoc", "-f", "markdown+tex_math_dollars", "--standalone",
               "--mathml", "--wrap=none", "--metadata=lang:en"]
    if name in ("generalN", "claude_final_proof"):
        options.append("--embed-resources")
    else:
        options.append("--include-in-header=" + str(HERE / "codex_proof/style.html"))
    if name in ("codex_proof", "toeplitz_proof"):
        depth = 2 if name == "toeplitz_proof" else 1
        options.extend(["--toc", f"--toc-depth={depth}", "--metadata=toc-title:Contents"])
    if name == "codex_proof":
        options.append("--metadata=title:Quantum transport reversal and exit-site noise")
    if name == "quantum-reversal":
        options.append("--metadata=pagetitle:Sufficient conditions for quantum transport reversal")

    parts = []
    for chapter in CHAPTERS[name]:
        text = (folder / (chapter + ".md")).read_text(encoding="utf-8-sig")
        if not parts:
            # The language switch in the offline edition should open the other HTML file.
            text = text.replace("/" + chapter + ".md) · [Project overview]",
                                "/" + output + ") · [Project overview]", 1)
            text = text.replace(" · [HTML](" + output + ")", "", 1)
        if name == "toeplitz_proof" and chapter == "finite":
            text = text.replace("# ", "# Part II. ", 1)
        parts.append(text.strip())

    content = "\n\n".join(parts) + "\n"
    # Convert GitHub's protected inline math and equation labels to Pandoc MathML.
    content = re.sub(r'\$\x60([^\x60\n]+)\x60\$', r'$\1$', content)
    content = re.sub(r'\{\\rm ([^}]+)\}', r'{\\mathrm{\1}}', content)
    content = re.sub(r'\\tag\{([^}]+)\}', r'\\qquad (\\mathrm{\1})', content)
    result = subprocess.run(options, cwd=folder, input=content.encode("utf-8"),
                            stdout=subprocess.PIPE, creationflags=FLAGS, check=True)
    doc = result.stdout.decode("utf-8").replace("\r\n", "\n")
    if doc.count('<math display="block"') != content.count("$$") // 2:
        raise ValueError(f"Missing display math in {name}")
    (folder / output).write_text(doc, encoding="utf-8", newline="\n")
    print(name, doc.count("<math "), "MathML formulas")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", nargs="?", choices=[*CHAPTERS, *BUILDERS],
                        help="directory name, or omit to rebuild every English report with a Markdown source")
    args = parser.parse_args()
    for report in ([args.report] if args.report else [*CHAPTERS, *BUILDERS]):
        build(report)
