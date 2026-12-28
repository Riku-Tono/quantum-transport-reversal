"""Reproduce the README example. Use --svg to regenerate both language versions."""
import argparse
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from qtransport import brentq, delta_T_stable


def flux_difference(n, g):
    """Delta Phi / J at beta=1, J=d=kappa=1 and r=100."""
    # 1/Phi_s = n/kappa + T_s. Compute T_- - T_+ without cancellation.
    diff, up, down, _ = delta_T_stable(n, 1, 1, g, 100 + 1 / g, full=True)
    return diff / ((n + up) * (n + down))


def plot(crossing):
    """Scale by a positive factor to keep both curves visible at large g."""
    def x(g):
        return 82 + (g - 10) * 15

    def y(value):
        return 176 - value * 82

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 490" '
        'width="980" height="490" font-family="system-ui, sans-serif" fill="#193044">',
        '<title>{title}</title>',
        '<desc>{description}</desc>',
        '<rect width="980" height="490" rx="14" fill="#fafbfc"/>',
    ]

    def line(x1, y1, x2, y2, color="#d7e1e8", width=1):
        svg.append(f'<path d="M{x1} {y1} L{x2} {y2}" stroke="{color}" stroke-width="{width}"/>')

    def label(px, py, text, color="#43586b", size=17, anchor="start", weight=500):
        svg.append(f'<text x="{px}" y="{py}" fill="{color}" font-size="{size}" '
                   f'text-anchor="{anchor}" font-weight="{weight}">{text}</text>')

    teal, orange = "#006c73", "#ac4b12"
    label(29, 36, "{difference}  10⁴ g³ ΔΦ / J", "#193044", 20, weight=700)
    label(947, 36, "β = 1     J = d = κ = 1     r = 100", anchor="end")
    for g in range(10, 61, 10):
        line(x(g), 57, x(g), y(-3))
        label(x(g), 448, g, anchor="middle")
    for v in range(-3, 2):
        line(x(10), y(v), x(60), y(v), "#6a8193" if v == 0 else "#d7e1e8", 2 if v == 0 else 1)
        label(65, y(v) + 6, str(v).replace("-", "−"), anchor="end")
    label(457, 476, "{rate}  g = Γ / J", anchor="middle")
    label(99, 83, "{uphill}", teal, 18, weight=700)
    label(812, 399, "{downhill}", orange, 18, anchor="end", weight=700)
    for n, color in [(13, orange), (14, teal)]:
        points = []
        for i in range(201):
            g = 10 + i / 4
            py = y(1e4 * g**3 * flux_difference(n, g))
            points.append(f"{x(g):.2f},{py:.2f}")
        dash = ' stroke-dasharray="9 6"' if n == 13 else ""
        svg.append(f'<polyline points="{" ".join(points)}" fill="none" '
                   f'stroke="{color}" stroke-width="4" stroke-linejoin="round"{dash}/>')
        label(849, round(py) + 7, f"N = {n}", color, 22, weight=700)
    cx = round(x(crossing), 2)
    line(cx, y(0), cx, "{leader_top}", teal, 1.5)
    svg.append(f'<circle cx="{cx}" cy="{y(0)}" r="6" fill="white" stroke="{teal}" stroke-width="3"/>')
    label(cx + 11, "{caption_y}", "{reversal}" + f"  g ≈ {crossing:.3f}", teal, 18, weight=700)
    svg.append("</svg>")
    template = "\n".join(svg) + "\n"
    ja = template.format(
        title="13地点と14地点の流束差（出口ノイズ比100）",
        description=f"14地点では横軸の約{crossing:.3f}で下り優勢から上り優勢へ移る。"
                    "13地点では図の範囲の標本点すべてで下り優勢。",
        difference="流束差", rate="位相緩和率", uphill="上り優勢", downhill="下り優勢", reversal="逆転",
        leader_top=117, caption_y=122,
    )
    en = template.format(
        title="Flux difference for 13 and 14 sites at an exit noise ratio of 100",
        description=f"At 14 sites, uphill flux overtakes downhill flux at g ≈ {crossing:.3f}. "
                    "At 13 sites, downhill flux is higher at every sampled point shown.",
        difference="Scaled flux difference", rate="Dephasing rate",
        uphill="Higher uphill flux", downhill="Higher downhill flux", reversal="Reversal at",
        leader_top=105, caption_y=110,
    )
    for name, content in (("fig_13_14.svg", ja), ("fig_13_14_en.svg", en)):
        Path(__file__).with_name(name).write_text(content, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--svg", action="store_true", help="write fig_13_14.svg and fig_13_14_en.svg")
    args = parser.parse_args()
    print("DeltaPhi/J for beta=1, J=d=kappa=1, r=100")
    print("Gamma/J           N=13           N=14")
    for g in (10, 20, 25, 40, 60):
        print(f"{g:7d} {flux_difference(13, g):+14.6e} {flux_difference(14, g):+14.6e}")
    root = brentq(lambda g: flux_difference(14, g), 20, 25)
    print(f"N=14 crossing: Gamma/J = {root:.5f}")
    if args.svg:
        plot(root)
