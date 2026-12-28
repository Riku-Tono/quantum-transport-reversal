"""Independent check of the exit-Zeno limit against the residence-time equation (R)
and against the full Lindblad steady state (routes X and L of ../qtransport.py).

Claim:  at fixed g>0 and x -> infinity:   (g/n) [T_+ - T_-]  ->  Delta F_g,
        and for g -> 0 with x g^2 -> infinity the limit is Delta F_0 (Codex's F criterion).
Here T_s = tr X_s, s=+ uphill, 1/Phi_s = N/kappa + T_s  (J = 1).
"""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import qtransport as qt
from core import deltaF, F_single

print("== (1) consistency of the two formulas for Delta F (g=0) ==")
for n, a in ((12, 0.2), (20, 0.05), (33, 0.3)):
    d1 = deltaF(n, a); d2 = F_single(n, -a) - F_single(n, a)
    print("n=%d a=%g  bilinear form: %.12f   F(-a)-F(a): %.12f" % (n, a, d1, d2))

print("== (2) fixed g, x -> infinity, reduced equation (R) ==")
for N, a, g in ((8, 0.3, 0.5), (12, 0.1, 0.2), (14, 0.5, 2.0), (16, 0.05, 1.0)):
    n = N-1
    target = deltaF(n, a, g)
    row = []
    for x in (1e3, 1e5, 1e7):
        Tp = qt.residence_T(N, +1, 1.0, a, g, x)
        Tm = qt.residence_T(N, -1, 1.0, a, g, x)
        row.append("%.8f" % (g/n*(Tp-Tm)))
    print("N=%d a=%g g=%g  (g/n)(T+-T-) at x=1e3,1e5,1e7: %s   Delta F_g = %.8f" % (N, a, g, " ".join(row), target))

print("== (3) g -> 0 with r = g^-4, full Lindblad steady state ==")
for N, a, k in ((8, 0.3, 1.0), (10, 0.1, 0.5)):
    n = N-1
    target = deltaF(n, a)
    row = []
    for g in (0.1, 0.03, 0.01):
        r = g**-4
        fp = qt.lindblad_flux(N, +1, 1.0, a, g, r, k)
        fm = qt.lindblad_flux(N, -1, 1.0, a, g, r, k)
        row.append("%.6f" % (g/n*(1/fp-1/fm)))
    print("N=%d a=%g k=%g  (g/n)(1/Phi+ - 1/Phi-) at g=0.1,0.03,0.01: %s   Delta F_0 = %.6f" % (N, a, k, " ".join(row), target))
