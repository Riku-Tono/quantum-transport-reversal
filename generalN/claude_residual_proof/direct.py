"""Direct floating-point evaluation of Delta F/a from the definition (numerical experiment)."""
import os, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
import numpy as np

def dF(n, a):
    x = np.arange(1, n+1, dtype=float)
    r = x[:, None] - x
    K = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    del r
    K[np.diag_indices(n)] = a*(x - (n+1)/2)
    lam, V = np.linalg.eigh(K)
    del K
    t = 1/x; R = t @ t
    P = V*V
    f1 = (t @ V)**2/R; b1 = P[-1].copy()          # F(a)  = G(T, T - E_n)
    f2 = (t[::-1] @ V)**2/R; b2 = P[0].copy()     # F(-a) = G(T', T' - E_1)
    Mx = -(P.T @ P)
    del P, V
    Mx[np.diag_indices(n)] += 1.0
    Mx += 1.0/n
    rhs = np.stack([f1 - b1, f2 - b2], axis=1)
    y = np.linalg.solve(Mx, rhs)
    res = np.abs(Mx @ y - rhs).max()
    Fa = f1 @ y[:, 0]; Fm = f2 @ y[:, 1]
    gap = np.min(np.diff(lam))
    return (Fm - Fa)/a, Fa, Fm, res, gap

def m1(n):
    x = np.arange(1, n+1, dtype=float)
    H = np.cumsum(1/x); R = np.sum(1/x**2)
    Ru = 4*np.sum(np.concatenate(([0.0], H[:-1]))/x**2)
    return (Ru/R)*(3*n + 1 - 4*H[-1]/R)/(2*n*R - 2*H[-1])

if __name__ == '__main__':
    n = int(sys.argv[1])
    for tau in map(float, sys.argv[2:]):
        t0 = time.time()
        val, Fa, Fm, res, gap = dF(n, tau/n)
        print(f"n={n} an={tau} a={tau/n:.6e}: dF/a={val:.6f}  m1={m1(n):.6f}  rho/a={val-m1(n):.6f}  F(a)={Fa:.9f} F(-a)={Fm:.9f} solve_res={res:.1e} min_gap={gap:.2e} time={time.time()-t0:.0f}s", flush=True)
