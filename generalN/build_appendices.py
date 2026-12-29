"""Build the English technical volumes with Pandoc and verify MathML and local links."""
from base64 import b64encode
from html import unescape
import os
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
VOLUMES = {
    "ratio_current": [
        "The unique global minimizer at the critical exponent",
        [
            "README.en.md",
            "short/README.en.md",
            "far/README.en.md",
            "central/README.en.md",
            "central/trial.en.md",
            "near/README.en.md",
            "near/cells.en.md",
            "near/stationary.en.md",
            "near/distance.en.md",
            "far/depth.en.md"
        ]
    ],
    "claude_beta_star": [
        "Numerical estimates for the first negative chain length",
        [
            "report.en.md",
            "results/tables.en.md"
        ]
    ],
    "beta_positivity": [
        "Power-law positivity at all finite sizes",
        [
            "README.en.md",
            "proof.md",
            "small/README.en.md",
            "blocks/README.en.md",
            "root/README.en.md"
        ]
    ],
    "claude_beta_positivity_review": [
        "Review of the all-size positivity proof",
        [
            "report.en.md"
        ]
    ],
    "research_zeta_asymptotics": [
        "Zeta corrections and finite-size scaling",
        [
            "FINAL_REPORT.en.md",
            "00_definition_audit.en.md",
            "01_exact_representation.en.md",
            "02_asymptotic_expansion.en.md",
            "03_operator_correction.en.md",
            "04_critical_sign.en.md",
            "05_finite_size_scaling.en.md",
            "06_double_scaling.en.md",
            "07_remainder_bounds.en.md",
            "08_numerical_verification.en.md",
            "09_literature_review.en.md",
            "OPEN_PROBLEMS.en.md"
        ]
    ],
    "general_coupling": [
        "General couplings and finite counterexamples",
        [
            "README.en.md",
            "audit/README.en.md",
            "ratio/README.en.md",
            "ratio/sharpen.en.md",
            "extremal/README.en.md",
            "finite_negative.en.md",
            "regular.en.md",
            "oscillation.en.md",
            "experiments/README.en.md",
            "audit/necessity.en.md",
            "literature.en.md"
        ]
    ],
    "ratio_threshold": [
        "Refined bounds and the corrected scaling argument",
        [
            "README.en.md",
            "finite/row.en.md",
            "finite/README.en.md",
            "alternative/README.en.md",
            "large/README.en.md",
            "upper/README.en.md",
            "review/README.en.md",
            "review/05_revised.en.md"
        ]
    ],
    "ratio_next": [
        "Finite-size and continuum estimates",
        [
            "README.en.md",
            "finite/README.en.md",
            "row/README.en.md",
            "large/README.en.md",
            "upper/README.en.md",
            "upper/extra.en.md"
        ]
    ],
    "ratio_break": [
        "Single-breakpoint profiles and critical exponents",
        [
            "README.en.md",
            "finite/README.en.md",
            "large/README.en.md",
            "upper/README.en.md",
            "variation/README.en.md",
            "variation/certificate.en.md",
            "variation/branch.en.md",
            "narrow.en.md"
        ]
    ],
    "ratio_wave": [
        "Variations and the continuum minimum",
        [
            "README.en.md",
            "positive/README.en.md",
            "positive/shift.en.md",
            "positive/triangle.en.md",
            "cap/README.en.md",
            "upper/README.en.md",
            "variation/README.en.md",
            "variation/convexity.en.md",
            "global.en.md"
        ]
    ],
    "ratio_surf": [
        "Local optimality and searches for competitors",
        [
            "README.en.md",
            "positive/README.en.md",
            "positive/triangle.en.md",
            "local/README.en.md",
            "local/certificate.en.md",
            "middle/README.en.md",
            "middle/approx.en.md",
            "upper/README.en.md",
            "upper/derivation.en.md",
            "upper/location.en.md"
        ]
    ],
    "ratio_crest": [
        "From finite chains to the continuum threshold",
        [
            "README.en.md",
            "positive/README.en.md",
            "row/README.en.md",
            "cap/README.en.md",
            "caprow/README.en.md",
            "sensitivity/README.en.md",
            "sensitivity/mesh.en.md",
            "sensitivity/constants.en.md",
            "sensitivity/radius.en.md",
            "global.en.md",
            "upper/README.en.md",
            "upper/transfer.en.md",
            "upper/critical.en.md",
            "upper/cutoff.en.md",
            "sensitivity/rate.en.md",
            "sensitivity/lower.en.md"
        ]
    ],
    "ratio_peak": [
        "Positivity through 0.228 and stationary profiles",
        [
            "README.en.md",
            "positive/README.en.md",
            "positive/inner.en.md",
            "positive/short.en.md",
            "slope/README.en.md",
            "upper/README.en.md",
            "upper/derivation.en.md",
            "upper/curve.en.md",
            "stationary/README.en.md",
            "stationary/tail.en.md",
            "stationary/extend.en.md",
            "stationary/isolation.en.md",
            "global/README.en.md",
            "global/amplitude.en.md"
        ]
    ],
    "ratio_tide": [
        "Branch estimates and exclusion by distance",
        [
            "README.en.md",
            "lower/README.en.md",
            "lower/rows.en.md",
            "cap/README.en.md",
            "positive/rows.en.md",
            "moment/README.en.md",
            "global/README.en.md",
            "global/quadrature.en.md",
            "branch/README.en.md",
            "global/exclusion.en.md",
            "branch/distance.en.md",
            "upper/README.en.md",
            "upper/errors.en.md",
            "upper/wide.en.md"
        ]
    ],
    "ratio_swell": [
        "Bounds for nonconstant stationary profiles",
        [
            "README.en.md",
            "lower/README.en.md",
            "lower/extension.en.md",
            "lower/first.en.md",
            "lower/rows.en.md",
            "short/README.en.md",
            "short/near.en.md",
            "short/sides.en.md",
            "stationary/README.en.md",
            "stationary/moments.en.md",
            "stationary/origin.en.md",
            "stationary/prefix.en.md",
            "stationary/terminal.en.md",
            "stationary/window.en.md",
            "global/README.en.md",
            "global/density.en.md",
            "global/gap.en.md",
            "global/hessian.en.md",
            "global/prefix.en.md",
            "branch/README.en.md"
        ]
    ],
    "ratio_reef": [
        "Comparison with the single-breakpoint branch",
        [
            "README.en.md",
            "central/README.en.md",
            "central/interval.en.md",
            "lower/README.en.md",
            "stationary/README.en.md",
            "stationary/bounds.en.md",
            "stationary/interpolation.en.md",
            "stationary/distance.en.md",
            "stationary/far.en.md",
            "comparison/README.en.md",
            "comparison/method.en.md",
            "comparison/cells.en.md",
            "comparison/prefix.en.md",
            "comparison/balanced.en.md",
            "comparison/stationary.en.md"
        ]
    ]
}
INDEX = {ROOT / folder / name: (ROOT / folder / 'report.en.html', f'part-{i}')
         for folder, (_, pages) in VOLUMES.items() for i, name in enumerate(pages, 1)}
STYLE = """<style>
html{font-family:system-ui,sans-serif;line-height:1.65}
figure{margin:1.6rem 0;overflow:auto}figure img,img{display:block;max-width:100%;height:auto}
figcaption{font-size:.92rem;color:#456270}pre{overflow:auto}thead a{color:white}
.subtitle{color:#026657;font-weight:600}.author{margin:.4em 0}
table{display:block;max-width:100%;overflow:auto}td{min-width:4em}
blockquote{border-left:.2rem solid #026657;background:#f4faf8;padding:.15rem 1rem;margin:1rem 0}
@media(max-width:680px){figure img{max-width:none;width:820px}nav>ul{columns:1}}
</style>"""


def section(path):
    output, anchor = INDEX[path]

    def rebase(m):
        label, url = m.groups()
        if url.startswith(('#', 'https:', 'http:', 'data:')):
            return m[0]
        filename, sep, fragment = url.partition('#')
        target = (path.parent / filename).resolve()
        if target == output:
            return label + '(#TOC)'
        if target in INDEX and not sep:
            target, fragment = INDEX[target]
            sep = '#'
        elif not target.exists() and not filename.endswith(('.md', '.svg', '.html')):
            return m[0]
        link = '' if target == output else Path(os.path.relpath(target, output.parent)).as_posix()
        return label + '(' + link + sep + fragment + ')'

    text = path.read_text(encoding='utf-8-sig')
    if text.startswith('---\n'):
        meta, text = text.split('\n---\n', 1)
        title, subtitle = [v.split(': ', 1)[1].strip('"') for v in meta.splitlines()[1:3]]
        text = '# ' + title.replace('β*', 'β∗') + '\n\n' + subtitle + '\n\n' + text.lstrip()
    text = re.sub(r'(\[[^\]\n]*\])\(([^()\n ]+)\)', rebase, text)
    title, body = text.split('\n', 1)
    if not title.startswith('# '):
        raise ValueError(path)
    return title + ' {#' + anchor + '}\n\n' + body.strip() + '\n'


def render(folder):
    subtitle, pages = VOLUMES[folder]
    directory = ROOT / folder
    src = '\n'.join(section(directory / name) for name in pages)
    src = re.sub(r'\$\x60([^\x60\n]+)\x60\$', r'$\1$', src)
    src = re.sub(r'\\tag\{([^}]+)\}', r'\\qquad (\\mathrm{\1})', src)
    src = re.sub(r'\{\\rm ([^}]+)\}', r'{\\mathrm{\1}}', src)
    cmd = ['pandoc', '-f', 'markdown+tex_math_dollars-smart',
           '--standalone', '--mathml', '--wrap=none', '--metadata=lang:en',
           '--metadata=title:Quantum transport reversal and exit-site noise',
           '--metadata=subtitle:' + subtitle, '--metadata=author:Riku Tono',
           '--metadata=toc-title:Contents', '--toc', '--toc-depth=1',
           '--include-in-header=' + str(ROOT / 'codex_proof/style.html')]
    result = subprocess.run(cmd, cwd=directory, input=src.encode('utf8'), capture_output=True,
                            creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    html = result.stdout.decode('utf8').replace('\r\n', '\n')
    body = html.partition('</nav>')[-1]
    actual = body.count('<math display="block"'), body.count('<math display="inline"')
    expected = src.count('$$') // 2, src.replace('$$', '').count('$') // 2
    if result.returncode or result.stderr or actual != expected:
        raise ValueError((folder, expected, actual, result.stderr.decode('utf8', 'replace')))

    def embed(m):
        svg = directory / unquote(m[1])
        ET.parse(svg)
        return 'src="data:image/svg+xml;base64,' + b64encode(svg.read_bytes()).decode('ascii') + '"'

    html = re.sub(r'src="([^"]+\.svg)"', embed, html)
    if html.count('src="data:image/svg+xml;base64,') != src.count('!['):
        raise ValueError('Missing figure in ' + folder)
    html = html.replace('</head>', STYLE + '\n</head>')
    out = directory / 'report.en.html'
    out.write_text(html, encoding='utf8', newline='\n')
    print(folder, len(pages), 'chapters, display and inline math', actual)
    return out


def main():
    outputs = [render(folder) for folder in VOLUMES]
    anchors = {p: set(re.findall(r' id="([^"]+)"', p.read_text(encoding='utf8'))) for p in outputs}
    for out in outputs:
        for i in range(1, len(VOLUMES[out.parent.name][1]) + 1):
            if f'part-{i}' not in anchors[out]:
                raise ValueError((out, i))
        for link in re.findall(r'(?:href|src)="([^"]+)"', out.read_text(encoding='utf8')):
            if link.startswith(('http:', 'https:', 'data:')):
                continue
            name, _, frag = unquote(unescape(link)).partition('#')
            target = (out.parent / name).resolve() if name else out
            if not target.exists():
                raise FileNotFoundError(str(out) + ' -> ' + name)
            if frag and target in anchors and frag not in anchors[target]:
                raise ValueError((out, link))
    print('Verified links in', len(outputs), 'English volumes')


if __name__ == '__main__':
    main()
