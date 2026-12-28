"""Numerical check of the exact identities quoted in the report (floating point)."""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np

def run(n):
    x = np.arange(1, n+1, dtype=float)
    r = x[:, None] - x
    C = 1/(np.abs(r) + np.eye(n)) - np.eye(n)
    t = 1/x; R = t @ t
    lam, V = np.linalg.eigh(C)
    V = V*np.sign(V[0])            # p_i > 0
    p = V[0].copy()
    one = np.ones(n)
    H = np.concatenate(([0.0], np.cumsum(1/x)))
    eta = H[n - np.arange(1, n+1)] - H[np.arange(0, n)]
    u = one @ V; b = eta @ V
    sig = np.sign(V[0]*V[-1])
    Wst = V.T @ np.diag((n+1)/2 - x) @ V
    d = lam[:, None] - lam[None, :]
    om = 2*Wst*p[None, :]/((n-1)*p[:, None])
    e0 = np.abs(om.sum(axis=1) - 1).max()
    e1 = np.abs((om*d).sum(axis=1) - 2*(u/p - 1)/(n-1))
    e2 = np.abs((om*d*d).sum(axis=1) - 2*(H[n-1]*u + b)/((n-1)*p))
    neg = om.min()
    # exact solutions
    q = (t @ V)/V[0]
    S = V[1:].T @ V[:-1]
    U = (S - S.T)/(q[:, None] + q)
    A = V @ U @ V.T
    delta = A.T @ one
    comp = delta @ V
    xodd = np.where(sig < 0, b, np.nan)
    e3 = np.nanmax(np.abs(np.where(sig < 0, comp - 2*p*p/xodd, comp)))
    # same-sign derivative identity: beta_sigma(lambda_i) = n(2-2c_i-z_i)/(2(1+c_i))
    c = np.einsum('ji,ji->i', V[1:], V[:-1])
    z = np.exp(-lam)
    e4 = np.abs(n*q*p*p - (1 + c)).max()
    beta = n*(2 - 2*c - z)/(2*(1 + c))
    print(f"n={n}: row sums {e0:.1e}, first moment {e1.max():.1e}, second moment {e2.max():.1e} (scale {np.abs((om*d*d).sum(axis=1)).max():.2e}), min weight {neg:.1e},"
          f" delta components {e3:.1e}, |delta|={np.linalg.norm(delta):.4f}, n q p^2=1+c {e4:.1e}, beta range [{beta.min():.4f},{beta.max():.4f}]")
    # distribution of E|delta| versus sqrt(E delta^2) for information
    Ea = (om*np.abs(d)).sum(axis=1); E2 = (om*d*d).sum(axis=1)
    idx = [0, 1, 2, n//10, n//4, n//2, 3*n//4, n-1]
    print("   mode(from top):", [n-1-i for i in idx])
    print("   E|delta|      :", np.round(Ea[[n-1-i for i in idx]], 4))
    print("   sqrt(E d^2)   :", np.round(np.sqrt(E2[[n-1-i for i in idx]]), 4))

for n in map(int, sys.argv[1:]):
    run(n)
