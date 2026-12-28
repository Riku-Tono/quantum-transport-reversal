"""Figure (plain SVG, no Matplotlib): Delta F / a, the exact main term m1 and the optimal
flow bound as functions of a = d/J for several n.  Float evaluation, illustration only."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
from core import main_term_coeff
from scan_numeric import survey

NS = (33, 128, 512)
COL = {33: "#1f77b4", 128: "#d95f02", 512: "#1b9e77"}
W, H, L, R_, T, B = 760, 420, 70, 20, 20, 55
x0, x1 = np.log10(1e-9), np.log10(2.0)
y0, y1 = 0.0, 3.0
X = lambda a: L + (np.log10(a)-x0)/(x1-x0)*(W-L-R_)
Y = lambda v: H-B - (v-y0)/(y1-y0)*(H-T-B)
out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" font-family="system-ui,sans-serif" font-size="12">' % (W, H),
       '<rect width="100%" height="100%" fill="white"/>']
for e in range(-9, 1):
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#e3e8ea"/>' % (X(10.0**e), Y(y0), X(10.0**e), Y(y1)))
    out.append('<text x="%.1f" y="%.1f" text-anchor="middle">1e%d</text>' % (X(10.0**e), Y(y0)+16, e))
for v in (0, 0.5, 1, 1.5, 2, 2.5, 3):
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#e3e8ea"/>' % (X(1e-9), Y(v), X(2.0), Y(v)))
    out.append('<text x="%.1f" y="%.1f" text-anchor="end">%.1f</text>' % (L-6, Y(v)+4, v))
out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="none" stroke="#7f9aa5"/>' % (L, T, W-L-R_, H-T-B))
out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#999" stroke-dasharray="3 3"/>' % (X(0.3), Y(y0), X(0.3), Y(y1)))
out.append('<text x="%.1f" y="%.1f" text-anchor="end" fill="#555">a = 0.3</text>' % (X(0.3)-4, Y(2.9)))
rows = []
for n in NS:
    grid = np.exp(np.linspace(np.log(max(1e-9, 1/(20*n**3))), np.log(2.0), 40))
    data = [survey(n, a) for a in grid]
    m1 = main_term_coeff(n)
    tr = " ".join("%.1f,%.1f" % (X(a), Y(d[0])) for a, d in zip(grid, data))
    bd = " ".join("%.1f,%.1f" % (X(a), Y(max(d[1], y0))) for a, d in zip(grid, data))
    out.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2"/>' % (tr, COL[n]))
    out.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (bd, COL[n]))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" stroke-dasharray="1 3"/>' % (X(grid[0]), Y(m1), X(2.0), Y(m1), COL[n]))
    rows.append((n, m1, min(d[0] for d in data), min(d[1] for d in data)))
for k, n in enumerate(NS):
    yy = T+18+18*k
    out.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2"/>' % (L+12, yy, L+40, yy, COL[n]))
    out.append('<text x="%d" y="%d">n = %d</text>' % (L+46, yy+4, n))
out.append('<text x="%d" y="%d" fill="#444">solid: Delta F / a,  dashed: optimal flow bound,  dotted: exact main term m1</text>' % (L+130, T+22))
out.append('<text x="%.1f" y="%d" text-anchor="middle">a = d/J</text>' % ((L+W-R_)/2, H-12))
out.append('<text x="18" y="%.1f" transform="rotate(-90 18 %.1f)" text-anchor="middle">[F(-a) - F(a)] / a</text>' % ((T+H-B)/2, (T+H-B)/2))
out.append('</svg>')
open("fig_deltaF.svg", "w", encoding="utf-8").write("\n".join(out))
for r in rows:
    print("n=%d m1=%.4f  min dF/a=%.4f  min flow bound/a=%.4f  (a in [max(1e-9,1/(20n^3)), 2])" % r)
