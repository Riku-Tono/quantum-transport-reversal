import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from explore1 import model
n = int(sys.argv[1]); a = float(sys.argv[2]); top = int(sys.argv[3]) if len(sys.argv)>3 else 14
K, t = model(n, a)
w, V = np.linalg.eigh(K)
p, q = V[0], V[-1]
Lv, Rv = V.T@t, V.T@t[::-1]
c = np.sum(V[1:]*V[:-1], axis=0)
up = p**2/Rv**2; dn = q**2/Lv**2
print("n=%d a=%g an^3=%g  Bdn=%.5e Bup=%.5e" % (n, a, a*n**3, dn.sum(), up.sum()))
print(" j   E        c       p         q         L         R        dn=q2/L2   up=p2/R2   -c*h*2a")
order = np.argsort(-up)
sel = sorted(set(list(range(8)) + list(order[:top]) + list(range(n-4, n))))
for j in sel:
    h = (p[j]*Lv[j]+q[j]*Rv[j])/(2*Lv[j]**2*Rv[j]**2)
    print("%3d %+.4f %+.4f %+.3e %+.3e %+.3e %+.3e %.3e %.3e %+.3e" % (j, w[j], c[j], p[j], q[j], Lv[j], Rv[j], dn[j], up[j], -2*a*c[j]*h))
print("check qR-pL-ac max:", np.abs(q*Rv-p*Lv-a*c).max())
print("sum of up over modes with c<0: %.4e, c>0: %.4e ; dn c<0 %.4e c>0 %.4e" % (up[c<0].sum(), up[c>0].sum(), dn[c<0].sum(), dn[c>0].sum()))
