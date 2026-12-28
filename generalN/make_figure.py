"""Draw fig_zero_curves.svg and fig_zero_curves_en.svg from the same zero curves.

Left  panel: N=3, d/J=3  (h approaches x_c from below: the strong-noise root is the true boundary)
Right panel: N=4, d/J=3  (h overshoots x_c: two reversals for r > x_c, fold at finite Gamma)
Orange: physical path x = r + kappa/Gamma.   No plotting library needed (plain SVG).

Run:  python make_figure.py
"""
from pathlib import Path

import numpy as np

from finite_gamma import crossings, h_curve, xc_strong

BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
W, H = 900, 400
PW, PH = 350, 270            # plot area per panel
X0 = (70, 510)               # left edges
Y0 = 60                      # top edge
LX = (-1.0, 3.0)             # log10 Gamma range
LYS = ((2.4, 3.2), (2.9, 3.5))   # x range of each panel (zoom around x_c; each panel has its own ticks)
LY = list(LYS[0])


def sx(p, lg):
    return X0[p] + (lg - LX[0]) / (LX[1] - LX[0]) * PW


def sy(v):
    return Y0 + (LY[1] - v) / (LY[1] - LY[0]) * PH


def poly(p, lgs, vals, color, width=2, dash=None):
    pts = " ".join(f"{sx(p, a):.1f},{sy(min(max(b, LY[0]), LY[1])):.1f}" for a, b in zip(lgs, vals)
                   if LY[0] - 0.05 <= b <= LY[1] + 0.05)
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{d}/>'


def text(xp, yp, s, size=12, color=INK2, anchor="start", weight="normal"):
    return (f'<text x="{xp:.1f}" y="{yp:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" '
            f'font-weight="{weight}">{s}</text>')


def main():
    panels = [dict(N=3, a=3.0, r=2.80, k=0.05,
                   up=(1.6, 2.55), down=(0.6, 3.12), hl=(0.25, 2.66), ticks=np.arange(2.4, 3.21, 0.2)),
              dict(N=4, a=3.0, r=3.30, k=0.05,
                   up=(1.6, 3.0), down=(1.2, 3.44), hl=(0.4, 3.05), ticks=np.arange(2.9, 3.51, 0.1))]
    ja = dict(
        title="流束差 ΔΦ の零点曲線 x = h(Γ)（青）と物理的な経路 x = r + κ/Γ（橙）",
        rate="位相緩和率 Γ / J（対数目盛）", ratio="x = r + κ/Γ（出口の実効ノイズ比）",
        root="強ノイズ根", up="上りが優勢（ΔΦ &gt; 0）", down="下りが優勢（ΔΦ &lt; 0）",
    )
    en = dict(
        title="Zero curve of ΔΦ, x = h(Γ) (blue), and physical path x = r + κ/Γ (orange)",
        rate="Dephasing rate Γ / J (log scale)", ratio="Effective exit noise ratio x = r + κ/Γ",
        root="Strong-noise root", up="Uphill wins (ΔΦ &gt; 0)", down="Downhill wins (ΔΦ &lt; 0)",
    )
    lg = np.linspace(LX[0], LX[1], 321)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
           f'font-family="system-ui, \'Noto Sans CJK JP\', \'Yu Gothic\', sans-serif">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
           text(W / 2, 26, "{title}", 15, INK, "middle", "600")]
    for p, P in enumerate(panels):
        N, a = P["N"], P["a"]
        LY[0], LY[1] = LYS[p]
        xc = xc_strong(N)
        hs = [h_curve(N, a, 10 ** l, xs=np.linspace(1.0, 4.5, 36))[0] for l in lg]
        # frame, grid, ticks
        for v in P["ticks"]:
            out.append(f'<line x1="{X0[p]}" y1="{sy(v):.1f}" x2="{X0[p] + PW}" y2="{sy(v):.1f}" stroke="{GRID}" stroke-width="1"/>')
            out.append(text(X0[p] - 8, sy(v) + 4, f"{v:.1f}", 11, INK2, "end"))
        for l in range(-1, 4):
            out.append(f'<line x1="{sx(p, l):.1f}" y1="{Y0}" x2="{sx(p, l):.1f}" y2="{Y0 + PH}" stroke="{GRID}" stroke-width="1"/>')
            lab = {-1: "0.1", 0: "1", 1: "10", 2: "100", 3: "1000"}[l]
            out.append(text(sx(p, l), Y0 + PH + 18, lab, 11, INK2, "middle"))
        out.append(f'<rect x="{X0[p]}" y="{Y0}" width="{PW}" height="{PH}" fill="none" stroke="#bdbdbd" stroke-width="1"/>')
        hmax = float(np.nanmax(np.array(hs, dtype=float)))
        panel = f"panel{p}"
        prefix = f"N = {N},  d/J = {a:g}"
        ja[panel] = prefix + ("：h は x_c に下から近づく" if p == 0 else f"：h は x_c を上回る（最大 {hmax:.4f}）")
        en[panel] = prefix + (" · h approaches x_c from below" if p == 0 else f" · h exceeds x_c (peak {hmax:.4f})")
        out.append(text(X0[p] + PW / 2, Y0 + PH + 40, "{rate}", 12, INK2, "middle"))
        out.append(text(X0[p], Y0 - 12, "{" + panel + "}", 13, INK, "start", "600"))
        if p == 0:
            out.append(f'<text x="22" y="{Y0 + PH / 2:.1f}" font-size="12" fill="{INK2}" text-anchor="middle" '
                       f'transform="rotate(-90 22 {Y0 + PH / 2:.1f})">{{ratio}}</text>')
        # strong-noise root
        out.append(f'<line x1="{X0[p]}" y1="{sy(xc):.1f}" x2="{X0[p] + PW}" y2="{sy(xc):.1f}" stroke="{INK2}" stroke-width="1" stroke-dasharray="5 4"/>')
        out.append(text(X0[p] + PW - 6, sy(xc) + (-6 if p == 0 else 15), f"{{root}} x_c = {xc:.4f}", 11, INK2, "end"))
        # zero curve and path
        out.append(poly(p, lg, hs, BLUE, 2.5))
        path = [P["r"] + P["k"] / 10 ** l for l in lg]
        out.append(poly(p, lg, path, ORANGE, 2))
        rts, _, _ = crossings(N, a, P["k"], P["r"], glo=-1, ghi=3, n=161)
        for g in rts:
            out.append(f'<circle cx="{sx(p, np.log10(g)):.1f}" cy="{sy(P["r"] + P["k"] / g):.1f}" r="5" fill="{ORANGE}" stroke="#ffffff" stroke-width="2"/>')
        # region labels
        out.append(text(sx(p, P["up"][0]), sy(P["up"][1]), "{up}", 12, INK, "start"))
        out.append(text(sx(p, P["down"][0]), sy(P["down"][1]), "{down}", 12, INK, "start"))
        out.append(text(sx(p, P["hl"][0]), sy(P["hl"][1]), "h(Γ)", 12, INK, "end", "600"))
        label = f"path{p}"
        params = f"r = {P['r']:.2f}, κ/J = {P['k']}"
        ja[label] = f"経路 {params}：交点 {len(rts)} 個"
        en[label] = f"r={P['r']:.2f}, κ/J={P['k']} · {len(rts)} crossing" + ("" if len(rts) == 1 else "s")
        out.append(text(X0[p] + PW - 6, sy(P["r"]) + (18 if p == 0 else -8), "{" + label + "}", 11, INK, "end"))
        print(en[panel], "x_c =", xc, "crossings:", rts, " max h =", hmax)
    out.append("</svg>")
    template = "\n".join(out)
    for name, labels in (("fig_zero_curves.svg", ja), ("fig_zero_curves_en.svg", en)):
        path = Path(__file__).with_name(name)
        svg = template.format_map(labels)
        if not path.exists() or path.read_text(encoding="utf-8") != svg:
            path.write_text(svg, encoding="utf-8", newline="\n")
        print("generated", name)


if __name__ == "__main__":
    main()
