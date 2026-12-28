"""Combine finite-lattice Arb balls and the independent continuum expansion."""
import csv
from math import log10
from direct import BASE, A, check, ctx
from expansion import rational, coefficients, expansion, BETAS

MID = "0.22980327732852945"


def decimals(z, digits=14):
    return "" if z is None else z.mid().str(digits, radius=False)


def make_figure(samples):
    xs = [int(r['n']) for r in samples]
    colors = ["#075985","#be4b0b","#107051","#7c3a93"]
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 720" width="1050" height="720" '
        'font-family="Yu Gothic, Meiryo, sans-serif" font-size="18" fill="#16303f">',
        '<title>有限サイズ補正を一項ずつ加えた誤差</title>',
        '<desc>零点を挟む区間の中点で、有限和の値から連続極限および三つの補正を順に引いた絶対誤差を比較する。</desc>',
        '<rect width="1050" height="720" fill="#f8fbfb"/>',
        '<rect x="0" y="0" width="1050" height="7" fill="#107051"/>',
        '<text x="55" y="62" font-size="31" font-weight="700">有限サイズ補正を一項ずつ加えた誤差</text>',
        '<text x="55" y="100">β = '+MID+'（零点の挟み込み区間の中点）</text>',
        '<text x="55" y="150" font-size="17">絶対誤差</text>',
    ]
    x = lambda i: 121 + 854*i/(len(xs)-1)
    y = lambda z: 189 + 370*(0.2-log10(z))/2.9
    for u, label in [(1,"1"),(0.3,"0.3"),(0.1,"0.1"),(0.03,"0.03"),(0.01,"0.01"),(0.003,"0.003")]:
        lines.append(f'<path d="M 121 {y(u):.2f} H 975" stroke="#c8d8de"/>')
        lines.append(f'<text x="104" y="{y(u)+6:.2f}" text-anchor="end">{label}</text>')
    for i, n in enumerate(xs):
        lines.append(f'<path d="M {x(i)} 189 V 559" stroke="#e2ecef"/>')
        lines.append(f'<text x="{x(i)}" y="591" text-anchor="middle">{n}</text>')
    lines.append('<text x="975" y="625" text-anchor="end">n = N − 1</text>')
    for j,(col,title) in enumerate(zip(colors,["K のみ", "第1補正まで", "第2補正まで", "第3補正まで"])):
        vals = [abs(float(r[f'e{j}'])) for r in samples]
        check(all(189 <= y(z) <= 559 for z in vals), "chart range")
        points = " ".join(f'{x(i):.2f},{y(z):.2f}' for i,z in enumerate(vals))
        lines.append(f'<polyline points="{points}" fill="none" stroke="{col}" stroke-width="3.5"/>')
        for i,z in enumerate(vals):
            lines.append(f'<circle cx="{x(i):.2f}" cy="{y(z):.2f}" r="5" fill="{col}"><title>n={xs[i]}, {z:.8g}</title></circle>')
        loc = 218+205*j
        lines.append(f'<path d="M {loc-42} 147 h 30" stroke="{col}" stroke-width="4"/><text x="{loc}" y="153" fill="{col}">{title}</text>')
    lines.append('<text x="55" y="676" fill="#3b5967" font-size="17">縦横とも対数目盛。各点は有限和を直接計算した値との比較で、線は隣接点を結ぶ。</text></svg>')
    (BASE/'figures').mkdir(exist_ok=True)
    (BASE/'figures'/'errors.svg').write_text("\n".join(lines)+"\n", encoding="utf-8", newline="\n")


def save(name, data):
    with (BASE/'results'/name).open("w",newline="",encoding="utf-8") as f:
        w = csv.DictWriter(f, data[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def main():
    with (BASE/'results'/'direct.csv').open(encoding='utf-8') as f:
        data = list(csv.DictReader(f))
    check(len(data)==64, "run sample.py first")
    prev = {}
    rows, coeff_records = [], []
    for s in BETAS:
        b = rational(s)
        K,C1,C2,C3 = coeffs = coefficients(b)
        check(K.is_finite() and K.rad() < A("1e-12") and C1>0 and C2<0 and C3.rad() < A("1e-10"),"coefficients")
        coeff_records.append(dict(beta=s,K=K.str(30),A1=C1.str(36),A2=C2.str(36),A3=C3.str(30),
                                  p1=decimals(1-4*A(b),18),p2=decimals(1-3*A(b),18),
                                  p3=decimals(1-2*A(b),18)))
        for sample in data:
            if sample["beta"] != s:
                continue
            n = int(sample["n"])
            family = sample["series"]
            exact = A(sample["C_ball"])
            check(exact.rad() < A("1e-33"), "direct precision")
            if sample["repeat_ball"]:
                check(exact.overlaps(A(sample["repeat_ball"])), "repeat check")
            terms = expansion(n,b,coeffs)
            errors = [exact-terms[0]]
            for correction in terms[1:]:
                errors.append(errors[-1]-correction)
            r = dict(beta=s, series=family,sites_N=n+1,n=n,C=decimals(exact,25),K=decimals(K),
                     first=decimals(terms[1]),second=decimals(terms[2]),third=decimals(terms[3]))
            for j,err in enumerate(errors):
                old = prev.get((s,family,j))
                order = None
                if old:
                    m, e = old
                    order = abs(e/err).log() / (A(n)/m).log()
                prev[s,family,j] = (n,err)
                r[f"e{j}"] = decimals(err)
                r[f"abs_e{j}"] = decimals(abs(err))
                r[f"q{j}"] = decimals(order,10)
                r[f"e{j}_ball"] = err.str(24)
            r['A1_effective'] = decimals(errors[0]*A(n)**(1-4*A(b)))
            r['A2_effective'] = decimals(errors[1]*A(n)**(1-3*A(b)))
            r['scaled_e2'] = decimals(errors[2]*A(n)**(1-2*A(b)))
            rows.append(r)
            if n >= 2047:
                print(s, n, *[r[f'e{i}'] for i in range(4)], *[r[f'q{i}'] for i in range(4)], r['scaled_e2'], C3.str(12))
    save('coefficients.csv',coeff_records)
    save('comparison.csv',rows)
    make_figure([r for r in rows if r['beta']==MID and r['series']=='n'])
    print("PASS 64 comparison rows")


if __name__ == "__main__":
    main()
