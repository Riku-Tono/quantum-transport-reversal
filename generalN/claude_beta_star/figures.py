"""Draw the four figures of the report as static SVG files (no plotting library needed).

    fig_Nc.svg         N_c(beta): direct values, coarse-grained lattice, asymptotic formula, beta*
    fig_K.svg          K(beta) for 0 <= beta < 1/4 and its zero
    fig_approach.svg   c_N / n^(1+beta) against N just below, at and just above beta*
    fig_exponent.svg   growth exponent of |c_N| against beta

Reads results/*.json(l).  Run:  python figures.py
"""
import json
import math
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import continuum as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

# palette: reference categorical slots 1-3 (validated together), neutral inks for all text
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, AXIS, SURF = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#ffffff"
FONT = "system-ui, -apple-system, 'Segoe UI', 'Yu Gothic UI', Meiryo, sans-serif"
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
BETA_STAR = 0.2298033


def pow10(k):
    return "10" + str(k).translate(SUP)


class Fig:
    def __init__(self, W, H, x0, x1, y0, y1, ml=64, mr=24, mt=62, mb=48):
        self.W, self.H = W, H
        self.x0, self.x1, self.y0, self.y1 = x0, x1, y0, y1
        self.ml, self.mr, self.mt, self.mb = ml, mr, mt, mb
        self.out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
                    f'font-family="{FONT}" role="img">',
                    f'<rect width="{W}" height="{H}" fill="{SURF}"/>']

    def X(self, x):
        return self.ml + (x - self.x0) / (self.x1 - self.x0) * (self.W - self.ml - self.mr)

    def Y(self, y):
        return self.H - self.mb - (y - self.y0) / (self.y1 - self.y0) * (self.H - self.mt - self.mb)

    def text(self, x, y, s, size=12, color=INK2, anchor="start", weight="normal", raw=False):
        px, py = (x, y) if raw else (self.X(x), self.Y(y))
        self.out.append(f'<text x="{px:.1f}" y="{py:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" '
                        f'font-weight="{weight}">{s}</text>')

    def title(self, s):
        self.text(self.ml, 22, s, size=14, color=INK, weight="600", raw=True)

    def grid(self, xticks, yticks, xfmt=str, yfmt=str, xlabel="", ylabel=""):
        for y in yticks:
            self.out.append(f'<line x1="{self.ml}" x2="{self.W - self.mr}" y1="{self.Y(y):.1f}" y2="{self.Y(y):.1f}" stroke="{GRID}" stroke-width="1"/>')
            self.text(self.ml - 8, self.Y(y) + 4, yfmt(y), size=11, anchor="end", raw=True)
        base = self.H - self.mb
        self.out.append(f'<line x1="{self.ml}" x2="{self.W - self.mr}" y1="{base}" y2="{base}" stroke="{AXIS}" stroke-width="1"/>')
        for x in xticks:
            self.out.append(f'<line x1="{self.X(x):.1f}" x2="{self.X(x):.1f}" y1="{base}" y2="{base + 4}" stroke="{AXIS}" stroke-width="1"/>')
            self.text(self.X(x), base + 18, xfmt(x), size=11, anchor="middle", raw=True)
        if xlabel:
            self.text((self.ml + self.W - self.mr) / 2, base + 38, xlabel, size=12, anchor="middle", raw=True)
        if ylabel:
            self.text(12, self.mt - 16, ylabel, size=12, raw=True)

    def hline(self, y, color=AXIS, width=1):
        self.out.append(f'<line x1="{self.ml}" x2="{self.W - self.mr}" y1="{self.Y(y):.1f}" y2="{self.Y(y):.1f}" stroke="{color}" stroke-width="{width}"/>')

    def vref(self, x, label, dy=0, anchor="start"):
        self.out.append(f'<line x1="{self.X(x):.1f}" x2="{self.X(x):.1f}" y1="{self.mt}" y2="{self.H - self.mb}" stroke="{INK2}" '
                        f'stroke-width="1.5" stroke-dasharray="6 4"/>')
        self.text(self.X(x) + (6 if anchor == "start" else -6), self.mt + 12 + dy, label, size=12, color=INK, anchor=anchor, raw=True)

    def line(self, xs, ys, color, width=2):
        pts = " ".join(f"{self.X(x):.1f},{self.Y(y):.1f}" for x, y in zip(xs, ys))
        self.out.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"/>')

    def dots(self, xs, ys, color, r=4):
        for x, y in zip(xs, ys):
            self.out.append(f'<circle cx="{self.X(x):.1f}" cy="{self.Y(y):.1f}" r="{r}" fill="{color}" stroke="{SURF}" stroke-width="2"/>')

    def legend(self, items, x, y):
        """items: (kind, color, label) with kind 'dot' or 'line'; x, y in pixels."""
        for k, (kind, color, label) in enumerate(items):
            yy = y + 18 * k
            if kind == "dot":
                self.out.append(f'<circle cx="{x + 9}" cy="{yy - 4}" r="4" fill="{color}"/>')
            else:
                self.out.append(f'<line x1="{x}" x2="{x + 18}" y1="{yy - 4}" y2="{yy - 4}" stroke="{color}" stroke-width="2"/>')
            self.text(x + 26, yy, label, size=12, color=INK2, raw=True)

    def save(self, name):
        self.out.append("</svg>")
        path = os.path.join(HERE, name)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(self.out))
        print("wrote", name)


def load_jsonl(name):
    path = os.path.join(RES, name)
    if not os.path.exists(path):
        return []
    return [json.loads(line) for line in open(path, encoding="utf-8") if line.strip()]


def kreg_interp():
    tab = json.load(open(os.path.join(RES, "K_table.json" if os.path.exists(os.path.join(RES, "K_table.json")) else "K_table_quick.json")))
    bs = [r["beta"] for r in tab]
    ks = [r["Kreg"] for r in tab]

    def f(b):                                  # local cubic (Lagrange on the four nearest nodes)
        idx = sorted(range(len(bs)), key=lambda i: abs(bs[i] - b))[:4]
        val = 0.0
        for i in idx:
            li = 1.0
            for j in idx:
                if j != i:
                    li *= (b - bs[j]) / (bs[i] - bs[j])
            val += li * ks[i]
        return val
    return f, tab


def nc_asym(beta, kreg):
    """Root in n of  K_reg - a Z4 + a3 zeta(3 beta) n^-(1-3 beta) = 0  (three-term asymptotic form)."""
    a, a3 = C.a_coeff(beta), C.a3_coeff(beta)
    e4, e3 = 1.0 - 4.0 * beta, 1.0 - 3.0 * beta
    z4, z3 = float(mp.zeta(4 * beta)), float(mp.zeta(3 * beta))

    def f(L):
        Z4 = (L + float(mp.euler)) if abs(e4) < 1e-9 else 1.0 / e4 + z4 * math.exp(-e4 * L)
        return kreg - a * Z4 + a3 * z3 * math.exp(-e3 * L)
    lo, hi = math.log(30.0), math.log(1e60)
    if not (f(lo) > 0 > f(hi)):
        return None
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if f(m) > 0:
            lo = m
        else:
            hi = m
    return math.exp(0.5 * (lo + hi)) + 1.0


def fig_Nc():
    direct = sorted((r for r in load_jsonl("scan_Nc.jsonl") if r.get("Nc") and r["beta"] <= 0.4001), key=lambda r: r["beta"])
    seen = {}
    for r in direct:
        seen[round(r["beta"], 4)] = r
    direct = [seen[k] for k in sorted(seen)]
    cg = {}
    for r in load_jsonl("scan_cgl_nc.jsonl"):
        cg[round(r["beta"], 6)] = r
    cg = [cg[k] for k in sorted(cg) if k < 0.2699]
    kreg, _ = kreg_interp()
    F = Fig(760, 490, 0.22, 0.41, 0, 36, ml=64, mr=28, mb=50)
    F.title("符号が初めて負になるサイト数 N_c(β)")
    F.grid([0.22 + 0.02 * k for k in range(10)], [0, 6, 12, 18, 24, 30, 36], xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: pow10(int(v)),
           xlabel="減衰指数 β", ylabel="N_c（対数目盛）")
    F.vref(BETA_STAR, "β* = 0.22980")
    bs = [BETA_STAR + 0.00012 * 1.08 ** k for k in range(120)]
    bs = [b for b in bs if b <= 0.30]
    ys = [nc_asym(b, kreg(b)) for b in bs]
    pts = [(b, math.log10(v)) for b, v in zip(bs, ys) if v and math.log10(v) <= 36]
    F.line([p[0] for p in pts], [p[1] for p in pts], AQUA)
    F.dots([r["beta"] for r in direct], [math.log10(r["Nc"]) for r in direct], BLUE)
    F.dots([r["beta"] for r in cg], [math.log10(r["Nc"]) for r in cg], ORANGE)
    lab = {0.4: "246", 0.3: "5 195", 0.27: "66 299"}
    for r in direct:
        key = round(r["beta"], 2)
        if key in lab and abs(r["beta"] - key) < 1e-9:
            F.text(F.X(r["beta"]) + 4, F.Y(math.log10(r["Nc"])) - 12, lab[key], size=12, color=INK, raw=True)
    for r in cg:
        for b0, dx, dy in ((0.25, 6, -12), (0.2375, 10, 2), (0.2325, 10, 4), (0.2305, 10, 4), (0.2299, 10, 4)):
            if abs(r["beta"] - b0) < 1e-9:
                m, e = f"{r['Nc']:.1e}".split("e")
                F.text(F.X(r["beta"]) + dx, F.Y(math.log10(r["Nc"])) + dy, f"{m}×{pow10(int(e))}", size=12, color=INK, raw=True)
    F.legend([("dot", BLUE, "格子を直接計算（N_c は整数まで確定）"),
              ("dot", ORANGE, "粗視化した格子（端のサイト以外をまとめて計算）"),
              ("line", AQUA, "漸近式（3 項）の零点")], 430, 96)
    F.save("fig_Nc.svg")


def fig_K():
    kreg, tab = kreg_interp()
    F = Fig(760, 420, 0.0, 0.25, -2.0, 1.5, ml=64, mr=28, mb=50)
    F.title("連続極限の係数 K(β) = lim c_N / n^(1+β)")
    F.grid([0.05 * k for k in range(6)], [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5], xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}",
           xlabel="減衰指数 β", ylabel="K(β)")
    F.hline(0.0, AXIS, 1.5)
    xs = [0.0005 * k for k in range(0, 493)]
    ys = [kreg(b) - C.a_coeff(b) / (1 - 4 * b) for b in xs]
    keep = [(x, y) for x, y in zip(xs, ys) if y >= -2.0]
    F.line([p[0] for p in keep], [p[1] for p in keep], BLUE)
    F.vref(0.25, "β = 1/4（極）", anchor="end")
    F.dots([BETA_STAR], [0.0], BLUE, r=5)
    F.text(F.X(BETA_STAR) - 10, F.Y(0.0) - 10, "K = 0：β* = 0.22980", size=12, color=INK, anchor="end", raw=True)
    F.text(F.X(0.0) + 8, F.Y(1.0) + 16, "K(0) = 1", size=12, color=INK, raw=True)
    kmax = max(zip(ys, xs))
    F.text(F.X(kmax[1]), F.Y(kmax[0]) - 10, f"最大 {kmax[0]:.3f}（β = {kmax[1]:.2f}）", size=12, color=INK, anchor="middle", raw=True)
    F.save("fig_K.svg")


def fig_approach():
    rows = {round(r["beta"], 7): r for r in load_jsonl("scan_cgl_table.jsonl")}
    pick = [(0.2295, BLUE), (0.2298033, ORANGE), (0.2301, AQUA)]
    F = Fig(760, 440, 12, 40, -0.05, 0.25, ml=64, mr=178, mb=50)
    F.title("β* の前後での c_N / n^(1+β)")
    F.grid([12, 16, 20, 24, 28, 32, 36, 40], [-0.05, 0.0, 0.05, 0.1, 0.15, 0.2, 0.25], xfmt=lambda v: pow10(int(v)), yfmt=lambda v: f"{v:g}",
           xlabel="サイト数 N", ylabel="c_N / n^(1+β)")
    F.hline(0.0, AXIS, 1.5)
    for b, col in pick:
        r = rows.get(round(b, 7))
        if not r:
            continue
        pts = [(q["log10n"], q["c"]) for q in r["rows"] if q["log10n"] >= 12]
        F.line([p[0] for p in pts], [p[1] for p in pts], col)
        F.dots([p[0] for p in pts], [p[1] for p in pts], col, r=4)
        name = "β = β*" if abs(b - BETA_STAR) < 1e-6 else f"β = {b:.4f}"
        F.text(F.W - F.mr + 10, F.Y(pts[-1][1]) + 4, f"{name}　K = " + ("0" if abs(r["K"]) < 1e-4 else f"{r['K']:+.4f}"), size=12, color=INK, raw=True)
    F.save("fig_approach.svg")


def fig_exponent():
    path = os.path.join(RES, "exponents.json")
    if not os.path.exists(path):
        print("exponents.json missing: fig_exponent.svg skipped")
        return
    rows = json.load(open(path))
    F = Fig(760, 490, 0.0, 2.25, 0.8, 2.8, ml=64, mr=28, mb=118)
    F.title("|c_N| ∝ N^p の指数 p(β)")
    F.grid([0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25], [1.0, 1.5, 2.0, 2.5], xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}",
           xlabel="減衰指数 β", ylabel="p")
    F.line([0, 0.25, 0.5], [1.0, 1.25, 2.5], AQUA)                                   # derived and checked up to N = 1e40
    F.line([0.5, 0.75, 1.5, 2.0, 2.25], [2.5, 1.75, 2.5, 1.0, 1.0], AQUA, width=1)     # scaling estimate only
    cg = [r for r in rows if r["method"] == "cgl"]
    dr = [r for r in rows if r["method"] == "direct"]
    F.dots([r["beta"] for r in cg], [r["local"][1] for r in cg], ORANGE)
    F.dots([r["beta"] for r in dr], [r["local"][1] for r in dr], BLUE)
    F.legend([("line", AQUA, "予測（太線：導出と照合済み，細線：見積もりのみ）"),
              ("dot", ORANGE, "粗視化した格子，N = 10³⁰〜10⁴⁰ での傾き"),
              ("dot", BLUE, "直接計算，N ≈ 10⁴ での傾き（収束途中）")], 64, 438)
    F.text(F.X(0.5), F.Y(2.5) - 10, "β = 1/2：5/2", size=12, color=INK, anchor="middle", raw=True)
    F.text(F.X(1.5), F.Y(2.5) - 10, "β = 3/2：5/2", size=12, color=INK, anchor="middle", raw=True)
    F.save("fig_exponent.svg")


if __name__ == "__main__":
    fig_Nc()
    fig_K()
    fig_approach()
    fig_exponent()
