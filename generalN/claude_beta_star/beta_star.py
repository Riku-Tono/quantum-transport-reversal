"""K_reg(beta) on a grid and the zero beta* of K(beta) = K_reg(beta) - a(beta)/(1 - 4 beta).

Run:  python beta_star.py quick      (meshes delta = 0.16, 0.08, 0.04; about 8 min; table and root)
      python beta_star.py root       (meshes delta = 0.08, 0.04, 0.02; root only; about 20 min)
      python beta_star.py            (fine meshes, table and root; about 1.5 h)
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import continuum as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def brent(f, a, b, fa, fb, tol=1e-12):
    """Plain bisection/secant hybrid (Illinois); f is expensive, so keep the count low."""
    side = 0
    for _ in range(40):
        x = (a * fb - b * fa) / (fb - fa)
        fx = f(x)
        if fx * fb > 0:
            b, fb = x, fx
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            a, fa = x, fx
            if side == 1:
                fb *= 0.5
            side = 1
        if abs(b - a) < tol or fx == 0.0:
            break
    return x


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    quick = mode == "quick"
    delta = 0.16 if quick else 0.08
    t0 = time.time()
    out = open(os.path.join(HERE, "results", {"quick": "beta_star_quick.txt", "root": "beta_star_root.txt"}.get(mode, "beta_star.txt")),
               "w", encoding="utf-8")

    def log(s):
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()

    log(f"Galerkin meshes: delta = {delta}, {delta / 2}, {delta / 4}; Richardson in delta^2 and delta^4; xi_min = 1e-24")
    betas = [0.0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.21, 0.22, 0.225, 0.23, 0.235, 0.24, 0.245,
             0.25, 0.26, 0.27, 0.28, 0.29, 0.30]
    table = []
    log(" beta     K_reg        err      a(beta)     K=K_reg-a/(1-4b)   entrance    exit-triangles   K_reg levels")
    for b in ([] if mode == "root" else betas):
        r = C.K_extrapolated(b, delta=delta, levels=3)
        table.append({k: r[k] for k in ("beta", "Kreg", "Kreg_err", "a", "K", "K_ent", "K_exit", "Kreg_levels")})
        log(f" {b:5.3f}  {r['Kreg']:.9f}  {r['Kreg_err']:.1e}  {r['a']:.8f}  {r['K']:+16.9f}  {r['K_ent']:.8f}  {r['K_exit']:.8f}   "
            + " ".join(f"{v:.8f}" for v in r["Kreg_levels"]) + f"   [{time.time() - t0:.0f}s]")
        with open(os.path.join(HERE, "results", "K_table_quick.json" if quick else "K_table.json"), "w") as fh:
            json.dump(table, fh, indent=1)

    def K(b):
        r = C.K_extrapolated(b, delta=delta, levels=3)
        val = r["Kreg"] - r["a"] / (1.0 - 4.0 * b)
        log(f"    root search: beta={b:.12f}  K_reg={r['Kreg']:.10f} (+-{r['Kreg_err']:.1e})  K={val:+.3e}")
        return val

    a, b = (0.22979, 0.22982) if mode == "root" else (0.2295, 0.2300)
    fa, fb = K(a), K(b)
    assert fa > 0 > fb
    bs = brent(K, a, b, fa, fb, tol=2e-10)
    r = C.K_extrapolated(bs, delta=delta, levels=3)
    eps = 1.0 - 4.0 * bs
    h = 1e-4
    dK = (C.K_extrapolated(bs + h, delta=delta, levels=3)["Kreg"] - C.K_extrapolated(bs - h, delta=delta, levels=3)["Kreg"]) / (2 * h)
    da = (C.a_coeff(bs + h) - C.a_coeff(bs - h)) / (2 * h)
    slope = dK - da / eps - 4.0 * r["a"] / eps ** 2
    import mpmath as mp
    K5 = -r["a"] * float(mp.zeta(4 * bs))
    log(f"beta* = {bs:.10f}")
    log(f"  1 - 4 beta* = {eps:.10f}   1/(1 - 4 beta*) = {1 / eps:.6f}")
    log(f"  K_reg(beta*) = {r['Kreg']:.9f} (+-{r['Kreg_err']:.1e})   a(beta*) = {r['a']:.9f}")
    log(f"  dK/dbeta at beta* = {slope:.5f}  (dK_reg/dbeta = {dK:.5f})")
    log(f"  K_5(beta*) = -a zeta(4 beta*) = {K5:.6f}")
    log(f"  => N_c ~ [ K_5 / (|K'| (beta - beta*)) ]^(1/(1-4 beta*)),  amplitude K_5/|K'| = {K5 / abs(slope):.6f}")
    log(f"  uncertainty of beta* from the K_reg error: {r['Kreg_err'] / abs(slope):.1e}")
    log(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
