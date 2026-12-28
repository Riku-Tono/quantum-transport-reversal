"""Independent numerical audit of the earlier weak-noise statements (float; not a proof).

(a) ChatGPT sec. 3.3:  g = (s-k)/r, r -> infinity:
        1/phi_+ - 1/phi_-  ->  [A(-a)-A(a)]/s + s [B(-a)-B(a)]/4.
(b) Codex small_gradient.md:  0 < a n^3 <= 1/20, n >= 30:
        [B(-a)-B(a)]/(2a) > 0.04 n^3,  via  -c_n h_n >= 0.331 n^3,  sum_{c_j>0} c_j h_j <= 0.290 n^3.
(c) No dark state downhill:  min_j |t.v_j| > 0 for K(a), a >= 0.
"""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import qtransport as qt
from core import model

def AB(n, h):
    K, t = model(n, h)
    H = np.zeros((n+1, n+1)); H[1:, 1:] = K; H[0, 1:] = t; H[1:, 0] = t
    w, W = np.linalg.eigh(H)
    A = np.sum((W[n]/W[0])**2)
    w, V = np.linalg.eigh(K)
    B = np.sum((V[-1]/(V.T@t))**2)
    return A, B

print("== (a) the B-path limit ==")
for N, a, k, s in ((8, 0.5, 1.0, 3.0), (10, 0.2, 0.5, 2.0)):
    n = N-1
    Ad, Bd = AB(n, a); Au, Bu = AB(n, -a)
    target = (Au-Ad)/s + s*(Bu-Bd)/4
    row = []
    for r in (1e3, 1e5, 1e7):
        g = (s-k)/r
        fp = qt.lindblad_flux(N, +1, 1.0, a, g, r, k); fm = qt.lindblad_flux(N, -1, 1.0, a, g, r, k)
        row.append("%.6f" % (1/fp-1/fm))
    print("N=%d a=%g k=%g s=%g: 1/phi+ - 1/phi- at r=1e3,1e5,1e7: %s   formula: %.6f" % (N, a, k, s, " ".join(row), target))

print("== (b) small-gradient region (alpha = a n^3 = 1/20) ==")
for n in (30, 33, 64, 128, 256, 512):
    a = 0.05/n**3
    K, t = model(n, a)
    w, V = np.linalg.eigh(K)
    p, q = V[0], V[-1]; L, R = V.T@t, V.T@t[::-1]
    c = np.sum(V[1:]*V[:-1], axis=0)
    h = (p*L+q*R)/(2*L**2*R**2)
    lowest = -c[0]*h[0]
    neg = np.sum((c*h)[c > 0])
    tot = -np.sum(c*h)
    Bd = np.sum(q**2/L**2); Bu = np.sum(p**2/R**2)
    print("n=%d: -c_n h_n/n^3 = %.4f (claim >= 0.331);  sum_{c>0} c h /n^3 = %.5f (claim <= 0.290);  [B(-a)-B(a)]/(2a n^3) = %.4f = %.4f (claim > 0.04);  min h_j = %.3e"
          % (n, lowest/n**3, neg/n**3, tot/n**3, (Bu-Bd)/(2*a*n**3), h.min()))

print("== (c) no dark state downhill ==")
for n in (33, 100, 400):
    m = min(np.abs(np.linalg.eigh(model(n, a)[0])[1].T@model(n, a)[1]).min() for a in (0.0, 1e-6, 1e-3, 0.03, 0.3, 2.0))
    print("n=%d: min over a of min_j |t.v_j| = %.3e" % (n, m))
