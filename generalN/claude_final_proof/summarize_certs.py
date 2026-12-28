"""Collect the certificate logs in results/ and print the table of Theorem 5 (Markdown).
With --write, also substitute the table and N_* into report.md (from report_template.md)."""
import re, sys, glob, os

pat = re.compile(r"n=(\d+) N=(\d+)\s+a in \[([\d.e+-]+), ([\d.]+)\]\s+intervals=(\d+)\s+m1=([\d.]+)\s+certified min DeltaF/a >= ([\d.]+)")
rows = {}
for f in sorted(glob.glob(os.path.join("results", "cert*.txt"))):
    for line in open(f, encoding="utf-8", errors="replace"):
        m = pat.search(line)
        if m:
            n = int(m.group(1)); ahi = float(m.group(4))
            key = (n, ahi)
            rows[key] = (int(m.group(5)), float(m.group(7)))

def contiguous(ns):
    ns = sorted(ns); out = []; s = p = ns[0]
    for x in ns[1:]:
        if x != p+1:
            out.append((s, p)); s = x
        p = x
    out.append((s, p))
    return out

lines = ["| $n=N-1$ | $N$ | $a$ の区間 | $a$ の小区間の数 | 下界の最小値 |", "|---|---|---|---:|---:|"]
nstar = None
n2 = sorted(n for (n, ahi) in rows if ahi == 2.0)
n03 = sorted(n for (n, ahi) in rows if ahi == 0.3)
top2 = None
if n2:
    for s, e in contiguous(n2):
        cnt = [rows[(n, 2.0)][0] for n in range(s, e+1)]; lb = min(rows[(n, 2.0)][1] for n in range(s, e+1))
        lines.append("| %d〜%d | %d〜%d | $[1/(20n^3),\\ 2]$ | %s | %.3f |" % (s, e, s+1, e+1, ("%d〜%d" % (min(cnt), max(cnt))) if max(cnt) > min(cnt) else str(cnt[0]), lb))
    top2 = contiguous(n2)[0][1]
    nstar = top2 + 1
if n03:
    for s, e in contiguous(n03):
        cnt = [rows[(n, 0.3)][0] for n in range(s, e+1)]; lb = min(rows[(n, 0.3)][1] for n in range(s, e+1))
        rng = ("%d〜%d" % (s, e), "%d〜%d" % (s+1, e+1)) if e > s else ("%d" % s, "%d" % (s+1))
        lines.append("| %s | %s | $[1/(20n^3),\\ 0.3]$ | %s | %.3f |" % (rng[0], rng[1], ("%d〜%d" % (min(cnt), max(cnt))) if max(cnt) > min(cnt) else "%d" % cnt[0], lb))
        if top2 is not None and s <= top2+1 and e+1 > nstar:
            nstar = e + 1
table = "\n".join(lines)
print(table)
print("N_* =", nstar, " (contiguous);  total certified (n, a-range) pairs:", len(rows))
if "--write" in sys.argv:
    src = open("report_template.md", encoding="utf-8").read()
    src = src.replace("CERT_TABLE_PLACEHOLDER", table)
    src = src.replace("N_*$（$N_*$ は §5 の表）", "N_*$、$N_*=%d$" % nstar)
    src = src.replace("NSTAR_VALUE", str(nstar))
    open("report.md", "w", encoding="utf-8").write(src)
    print("report.md written")
