"""Independent numerical audit of the strong-noise side (ChatGPT, beta1_threshold_proof.html, sec. 2).

(a) formula (2):  c_N(inf)/(8n) = I_n + E_n   versus the triangle-sum formula of ../qtransport.py
(b) the intermediate inequalities (3) and the bounds of sec. 2.3 for n >= 800 (float evaluation).
This is a check of the statements, not a re-proof.
"""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import qtransport as qt

def pieces(n):
    i = np.arange(1, n+1, dtype=float)
    b = 1/(n+1-i)
    R = b@b
    w = b*b/R
    d = np.abs(i[:, None]-i[None, :]); np.fill_diagonal(d, 1.0)
    Lm = -2/d**2; np.fill_diagonal(Lm, 0.0); np.fill_diagonal(Lm, -Lm.sum(1))
    rhs = np.column_stack([-w, 1/n-w]); rhs[0, 0] += 1
    X = np.linalg.solve(Lm + 1.0/n, rhs)
    u, z = X[:, 0], X[:, 1]
    H = np.concatenate([[0.0], np.cumsum(1/i)])
    p = H[(n-i).astype(int)] - H[(i-1).astype(int)]
    return dict(i=i, b=b, R=R, u=u, z=z, H=H, p=p)

def I_E(n, q=None):
    q = q or pieces(n)
    i, b, R, u, z, p = q["i"], q["b"], q["R"], q["u"], q["z"], q["p"]
    du = u[:, None]-u[None, :]; dz = z[:, None]-z[None, :]
    dist = i[None, :]-i[:, None]
    up = np.triu(np.ones((n, n), dtype=bool), 1)
    I = np.sum(((p[:, None]+p[None, :])/np.where(up, dist, 1.0)*du*dz)[up])
    E = np.sum((np.outer(b, b)*(du+dz))[up])/(2*R)
    return I, E

print("== (a) formula (2) against the independent triangle-sum formula (x = 1e9) ==")
for N in (14, 20, 40, 80):
    n = N-1
    I, E = I_E(n)
    t0, c = qt.strong_noise(N, 1e9)
    print("N=%d  8n(I_n+E_n) = %.8f   c_N(x=1e9) = %.8f" % (N, 8*n*(I+E), c))

print("== (b) inequalities (3) and sec. 2.3 for n >= 800 ==")
for n in (800, 1200, 2000, 4000):
    q = pieces(n)
    u, z, H, p, R = q["u"], q["z"], q["H"], q["p"], q["R"]
    Dm = lambda f: f[:-1]-f[1:]
    Bm = lambda v: v[::-1]
    G = Dm(u-z); Z = Dm(z)
    S = G+Bm(G); U = Z+Bm(Z); A = G-Bm(G); T = Bm(Z)-Z
    V = 1/np.arange(1, n, dtype=float)
    P = V+Bm(V); Q = V-Bm(V)
    half = np.arange(1, n) < n/2
    r1 = (S/P).min(), (S/P).max(), (U/P).min(), (U/P).max()
    r2 = (T[half]/np.maximum(A[half], 1e-300)).min() if (A[half] > 0).all() else np.nan
    r3 = (T[half]/Q[half]).min()
    I, E = I_E(n, q)
    # W_n = 2 sum_{i<j, i+j<n+1} (p_i+p_j) P_ij Q_ij / (j-i),  Y_ij = sum_{k=i}^{j-1} Y_k
    cP = np.concatenate([[0.0], np.cumsum(P)]); cQ = np.concatenate([[0.0], np.cumsum(Q)])
    W = 0.0
    for i in range(1, n):
        j = np.arange(i+1, n+1-i)
        if len(j) == 0: break
        W += 2*np.sum((p[i-1]+p[j-1])*(cP[j-1]-cP[i-1])*(cQ[j-1]-cQ[i-1])/(j-i))
    Hn = H[n]
    print("n=%d: S/P in [%.4f, %.4f] (claim [0.124,0.25]);  U'/P in [%.4f, %.4f] (claim [0,0.305]);  min T'/A' = %.4f (claim >=0.48);  min T'/Q = %.4f (claim >=0.113)"
          % (n, r1[0], r1[1], r1[2], r1[3], r2, r3))
    print("        min G=%.2e min Z=%.2e (claim >=0);  I_n/n = %.5f  (claim <= -0.00278 W_n/n = %.5f, W_n/n = %.3f > 10);  E_n/n = %.5f (claim < 0.027; bound 0.262(H^3/6+2.5H)/n = %.5f);  (I_n+E_n)/n = %.5f"
          % (G.min(), Z.min(), I/n, -0.00278*W/n, W/n, E/n, 0.262*(Hn**3/6+2.5*Hn)/n, (I+E)/n))
    sys.stdout.flush()
