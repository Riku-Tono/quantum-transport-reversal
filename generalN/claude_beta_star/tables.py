"""Print the Markdown tables of the report from results/*.jsonl (so that no number is copied by hand).

    python tables.py  >  results/tables.md
"""
import json
import math
import os
import sys

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figures as F  # noqa: E402

BETA_STAR, GAMMA, A = 0.2298033, 12.378241, 0.025087
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


def sci(v, digits=3):
    m, e = f"{v:.{digits}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def num(v):
    if v < 1e7:
        return f"{v:,.0f}".replace(",", " ")
    return sci(v)


def main():
    direct = {}
    for r in F.load_jsonl("scan_Nc.jsonl"):
        if r.get("Nc"):
            direct[round(r["beta"], 5)] = r
    cg = {}
    for r in F.load_jsonl("scan_cgl_nc.jsonl"):
        cg[round(r["beta"], 5)] = r
    kreg, _ = F.kreg_interp()
    print("| β | 直接計算 | 粗視化した格子 | 3 項の漸近式 | 2 項の漸近式 | べき則 | 格子／3 項 | 格子／2 項 | 格子／べき則 |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    keys = [b for b in sorted(set(direct) | set(cg), reverse=True) if b <= 0.3001]
    for b in keys:
        d = direct.get(b)
        c = cg.get(b)
        a3 = c.get("Nc_asym3") if c else F.nc_asym(b, kreg(b))
        a2 = c.get("Nc_asym2") if c else None
        pw = (A / (b - BETA_STAR)) ** GAMMA
        ref = c["Nc"] if c else float(d["Nc"])
        print(f"| {b:g} | {num(d['Nc']) if d else '—'} | {num(c['Nc']) if c else '—'} | {num(a3) if a3 else '—'} | {num(a2) if a2 else '—'} | "
              f"{sci(pw, 2)} | {ref / a3:.3f} | " + (f"{ref / a2:.3f}" if a2 else "—") + f" | {ref / pw:.3g} |")
    print()
    print("local exponent  -dlog N_c / dlog(beta - beta*)  between neighbouring coarse-grained points:")
    ks = [b for b in keys if b in cg]
    for b1, b2 in zip(ks[:-1], ks[1:]):
        e = -(math.log(cg[b2]["Nc"]) - math.log(cg[b1]["Nc"])) / (math.log(b2 - BETA_STAR) - math.log(b1 - BETA_STAR))
        print(f"   {b1:g} .. {b2:g}: {e:.2f}    (1/(1-4 beta) at the midpoint: {1 / (1 - 2 * (b1 + b2)):.2f})")
    print()
    for r in F.load_jsonl("scan_cgl_table.jsonl"):
        print(f"**β = {r['beta']}**（K = {r['K']:+.7f}）\n")
        print("| N | 格子 | 3 項の漸近式 | 差 | 入口寄りの内部 | 出口寄りの内部 | 出口三角形 |")
        print("|---:|---:|---:|---:|---:|---:|---:|")
        for q in r["rows"]:
            print(f"| $10^{{{q['log10n']}}}$ | {q['c']:.7f} | {q['asym3']:.7f} | {q['c'] - q['asym3']:+.1e} | "
                  f"{q['parts'][0]:+.5f} | {q['parts'][1]:+.5f} | {q['parts'][2]:+.5f} |")
        print()


if __name__ == "__main__":
    main()
