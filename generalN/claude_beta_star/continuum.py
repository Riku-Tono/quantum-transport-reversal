"""Continuum limit of c_N(infinity, beta) for beta < 1/3:   c_N ~ K(beta) n^(1+beta)   (beta < 1/4).

With s = 2 beta and x = i/n the lattice equations become, at leading order,

    (Lc f)(x) = int_0^1 |x-y|^(-s) (f(x) - f(y)) dy
    Lc phi = 1 - (1-s) x^(-s),      vt(x) = phi(1-x),      ut(x) = phi(1-x) - phi(x)

    u_i - u_j  ~ n^(2 beta - 2) (ut(x) - ut(y))   (+ a jump (1-s) n^(2 beta - 1) at site 1)
    v_i - v_j  ~ n^(2 beta - 1) (vt(x) - vt(y))

    K = 2(1-s) F1 + F2 + 2(1-s) [ F3 + (1-s) B(2-beta, 1-beta) ]
    F1 = int_0^1 y^(-beta) (1-y)^(1-beta) / (1-beta) * (vt(0) - vt(y)) dy
    F2 = int int Wc(x,y) (ut(x)-ut(y)) (vt(x)-vt(y)) dx dy
         Wc(x,y) = |x-y|^(-beta) { [(1-x)(1-y)]^(1-beta) - (x y)^(1-beta) } / (1-beta)
    F3 = int int_{x<y} (y-x)^(1-beta) [(1-x)(1-y)]^(-beta) [ (ut+vt)(x) - (ut+vt)(y) ] dx dy

F2 contains int xi^(-4 beta) d xi near the exit (xi = 1 - x), a pole at beta = 1/4:

    K(beta) = K_reg(beta) - a(beta) / (1 - 4 beta),     a = 2 (1-2 beta)^4 B(2-beta, 1-beta) / (1-beta)

and K_reg is finite for beta < 1/3.

Numerics: Galerkin with piecewise constants on a mesh that is uniform in log(distance to the nearer
end), first panel [0, xi_min].  All pair integrals of |x-y|^(-sigma) over two panels are closed forms
(evaluated without cancellation).  The discretisation error is O(delta^2); `K_extrapolated` removes
it by Richardson extrapolation over delta, delta/2, (delta/4).
"""
from __future__ import annotations

import math

import numpy as np

GLX8, GLW8 = np.polynomial.legendre.leggauss(8)
GLX6, GLW6 = np.polynomial.legendre.leggauss(6)


def build_mesh(delta, xi_min=1e-24):
    m1 = max(2, int(round(math.log(0.5 / xi_min) / delta)))
    xi = np.concatenate(([0.0], xi_min * np.exp(np.linspace(0.0, math.log(0.5 / xi_min), m1 + 1))))
    xi[1] = xi_min
    xi[-1] = 0.5
    m = len(xi) - 1
    near = np.concatenate((xi[:-1], xi[:-1][::-1]))     # distance of the nearer panel edge to the panel's own end
    far = np.concatenate((xi[1:], xi[1:][::-1]))
    return dict(m=m, M=2 * m, near=near, far=far, w=far - near, xi_min=xi_min, delta=math.log(0.5 / xi_min) / m1)


def panel_int(mesh, p, q):
    """int over each panel of dist^p (1-dist)^q d(dist), dist = distance to the panel's own end.

    Left panels: x^p (1-x)^q.  Right panels: (1-x)^p x^q.  Gauss-Legendre in log(dist)."""
    near, far = mesh["near"], mesh["far"]
    out = np.empty_like(near)
    first = near == 0.0
    f = far[first]
    out[first] = f ** (p + 1) / (p + 1) * (1.0 - q * f * (p + 1) / (p + 2))
    a, b = near[~first], far[~first]
    half = 0.5 * np.log(b / a)
    acc = np.zeros_like(a)
    for xq, wq in zip(GLX6, GLW6):
        d = a * np.exp(half * (xq + 1.0))
        acc += wq * d ** (p + 1) * (1.0 - d) ** q
    out[~first] = acc * half
    return out


def pair_matrix(mesh, sigma, theta=0.3):
    """M x M matrix of int_{I_j} int_{I_k} |x-y|^(-sigma) dx dy  (sigma < 1, may be negative)."""
    M, m = mesh["M"], mesh["m"]
    near, far, w = mesh["near"], mesh["far"], mesh["w"]
    c1 = 1.0 - sigma
    c2 = 2.0 - sigma

    def Phi(z):
        return z ** c2 / (c1 * c2)

    A = np.zeros((M, M))
    A[np.arange(M), np.arange(M)] = 2.0 * Phi(w)
    for j in range(M - 1):
        k = np.arange(j + 1, M)
        if j < m:                                       # j on the left
            g = np.where(k < m, near[k] - far[j], 1.0 - far[j] - far[k])
        else:
            g = near[j] - far[k]
        g[0] = 0.0                                      # adjacent panel
        g = np.maximum(g, 0.0)
        w1 = w[j]
        w2 = w[k]
        ws = np.minimum(w1, w2)
        wl = np.maximum(w1, w2)
        val = np.empty(len(k))
        adj = g == 0.0
        val[adj] = Phi(w1 + w2[adj]) - Phi(w1) - Phi(w2[adj])
        small = (~adj) & (ws < theta * g)
        if small.any():
            gs, wss, wls = g[small], ws[small], wl[small]
            acc = np.zeros(len(gs))
            for xq, wq in zip(GLX8, GLW8):
                z = gs + 0.5 * wss * (xq + 1.0)
                acc += wq * z ** c1 * np.expm1(c1 * np.log1p(wls / z))
            val[small] = acc * 0.5 * wss / c1
        rest = (~adj) & (~small)
        if rest.any():
            gr, w2r = g[rest], w2[rest]
            val[rest] = Phi(gr + w1 + w2r) + Phi(gr) - Phi(gr + w1) - Phi(gr + w2r)
        A[j, j + 1:] = val
        A[j + 1:, j] = val
    return A


def a_coeff(beta):
    return 2.0 * (1.0 - 2.0 * beta) ** 4 * math.gamma(2 - beta) * math.gamma(1 - beta) / math.gamma(3 - 2 * beta) / (1.0 - beta)


def a3_coeff(beta):
    return 2.0 * (1.0 - 2.0 * beta) ** 3 / (1.0 - beta)


def solve_phi(mesh, beta):
    s = 2.0 * beta
    M, m = mesh["M"], mesh["m"]
    w = mesh["w"]
    A = pair_matrix(mesh, s)
    left = np.arange(M) < m
    xs = np.where(left, panel_int(mesh, -s, 0.0), panel_int(mesh, 0.0, -s))     # int x^(-s) over each panel
    g = w - (1.0 - s) * xs
    sq = np.sqrt(w)
    Lt = -A / np.outer(sq, sq)
    Lt[np.arange(M), np.arange(M)] += A.sum(1) / w
    Lt += np.outer(sq, sq)                                                       # fixes the mean: sum w phi = 0
    psi = np.linalg.solve(Lt, g / sq)
    phi = psi / sq
    resid = float(np.max(np.abs((A.sum(1) * phi - A @ phi - g)) / w ** 0.5))
    return phi, dict(sum_g=float(g.sum()), resid=resid)


def K_parts(beta, delta, xi_min=1e-24, return_fields=False):
    """Galerkin value of the pieces of K at mesh parameter delta (no extrapolation)."""
    s = 2.0 * beta
    mesh = build_mesh(delta, xi_min)
    M, m = mesh["M"], mesh["m"]
    w = mesh["w"]
    left = np.arange(M) < m
    phi, diag = solve_phi(mesh, beta)
    vt = phi[::-1].copy()
    ut = vt - phi
    c = (1.0 - s) ** 2
    a = a_coeff(beta)
    b1 = 1.0 - beta

    # F1
    om1 = np.where(left, panel_int(mesh, -beta, b1), panel_int(mesh, b1, -beta)) / b1
    F1 = float(om1 @ (vt[0] - vt))

    # F2
    Bm = pair_matrix(mesh, beta)
    Abar = np.where(left, panel_int(mesh, 0.0, b1), panel_int(mesh, b1, 0.0)) / w          # avg (1-x)^(1-beta)
    Bbar = np.where(left, panel_int(mesh, b1, 0.0), panel_int(mesh, 0.0, b1)) / w          # avg x^(1-beta)
    np.fill_diagonal(Bm, 0.0)
    uv = ut * vt

    def quad(Wm):                                    # sum_{j,k} W_jk (u_j-u_k)(v_j-v_k)
        return 2.0 * float(Wm.sum(1) @ uv) - 2.0 * float(ut @ (Wm @ vt))

    F2h = (quad(Bm * np.outer(Abar, Abar)) - quad(Bm * np.outer(Bbar, Bbar))) / b1
    del Bm
    # leading singular product near the exit: (c xi^(-s))^2, handled with the same panel averages
    xs_avg = panel_int(mesh, -s, 0.0)[~left] / w[~left]
    sing_sum = float(np.sum(w[~left] * (c * xs_avg) ** 2)) / c ** 2                         # ~ int_0^(1/2) xi^(-2s)
    eps = 1.0 - 2.0 * s
    tail = math.log(2.0) if abs(eps) < 1e-12 else (1.0 - 2.0 ** (-eps)) / eps
    F2reg = F2h + a * sing_sum + a * tail                                                    # = F2 + a/(1-4 beta)
    T2 = -a * xi_min ** eps * (1.0 / eps - 1.0 / (1.0 - s) ** 2) if eps > 0 else float("nan")

    # F3
    Cm = pair_matrix(mesh, beta - 1.0)
    abar = np.where(left, panel_int(mesh, 0.0, -beta), panel_int(mesh, -beta, 0.0)) / w     # avg (1-x)^(-beta)
    E = np.triu(Cm, 1) * np.outer(abar, abar)
    del Cm
    f = ut + vt
    F3h = float(E.sum(1) @ f) - float(E.sum(0) @ f)
    del E
    e3 = 1.0 - 3.0 * beta
    T3 = c / b1 * xi_min ** e3 * (1.0 / e3 - 1.0 / (b1 * (1.0 - s)))
    Bfn = math.gamma(2 - beta) * math.gamma(1 - beta) / math.gamma(3 - 2 * beta)

    exit_part = 2.0 * (1.0 - s) * (F3h + T3 + (1.0 - s) * Bfn)
    Kreg = 2.0 * (1.0 - s) * F1 + F2reg + exit_part
    out = dict(beta=beta, delta=mesh["delta"], M=M, F1=F1, F2h=F2h, F2reg=F2reg, F3=F3h + T3, T2=T2, T3=T3,
               K_exit=exit_part, K_ent=2.0 * (1.0 - s) * F1, Kreg=Kreg, a=a,
               K=(Kreg - a / eps) if eps > 0 else float("nan"),
               K_direct=(2.0 * (1.0 - s) * F1 + F2h + T2 + exit_part) if eps > 0 else float("nan"), **diag)
    if return_fields:
        x = np.where(left, 0.5 * (mesh["near"] + mesh["far"]), 1.0 - 0.5 * (mesh["near"] + mesh["far"]))
        out["fields"] = dict(x=x, phi=phi, ut=ut, vt=vt, w=w)
    return out


def K_extrapolated(beta, delta=0.08, levels=3, xi_min=1e-24, keys=("Kreg", "K_ent", "K_exit", "F2reg")):
    """Richardson extrapolation in delta^2 (then delta^4).  Returns values and an error indicator."""
    rows = [K_parts(beta, delta / 2 ** k, xi_min) for k in range(levels)]
    res = {}
    for key in keys:
        v = [r[key] for r in rows]
        t1 = [(4.0 * v[i + 1] - v[i]) / 3.0 for i in range(levels - 1)]
        if levels >= 3:
            best = (16.0 * t1[1] - t1[0]) / 15.0
            err = abs(best - t1[1])
        else:
            best = t1[0]
            err = abs(t1[0] - v[1])
        res[key] = best
        res[key + "_err"] = err
        res[key + "_levels"] = v
    a = rows[0]["a"]
    res["a"] = a
    res["beta"] = beta
    eps = 1.0 - 4.0 * beta
    res["K"] = res["Kreg"] - a / eps if eps > 0 else float("nan")
    return res


if __name__ == "__main__":
    import sys
    import time
    for bs in sys.argv[1:]:
        beta = float(bs)
        t = time.time()
        for delta in (0.16, 0.08, 0.04):
            r = K_parts(beta, delta)
            print(f"beta={beta} delta={r['delta']:.4f} M={r['M']}: Kreg={r['Kreg']:.9f} K={r['K']:.9f} K_direct={r['K_direct']:.9f} "
                  f"ent={r['K_ent']:.7f} exit={r['K_exit']:.7f} F2reg={r['F2reg']:.7f} sum_g={r['sum_g']:.1e} resid={r['resid']:.1e} "
                  f"[{time.time() - t:.0f}s]", flush=True)
