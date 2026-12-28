"""Can structured flows (Toeplitz in the bulk + boundary strips of width m) certify Delta F > 0?
Float experiment only.  Odd sources: antisymmetric Toeplitz; even sources: x-linear Toeplitz."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys
from core import model, sources, main_term_coeff, deltaF

def basis(n, parity, m, kmax=None):
    """List of antisymmetric basis matrices. parity=-1: J-odd flows (odd sources), +1: J-even flows."""
    out = []
    idx = np.arange(n)
    xc = (idx[:, None]+idx[None, :])/2 - (n-1)/2      # centre coordinate
    kmax = kmax or n-1
    for k in range(1, kmax+1):
        B = np.zeros((n, n))
        r = np.arange(n-k)
        B[r, r+k] = 1.0; B[r+k, r] = -1.0
        if parity == +1:
            B = B*xc/(n/2)
        out.append(B)
    # boundary strips: free entries A_ij with i < m (rows near left end), paired with mirror image
    for i in range(m):
        for j in range(i+1, n):
            B = np.zeros((n, n))
            B[i, j] = 1.0; B[j, i] = -1.0
            i2, j2 = n-1-i, n-1-j      # mirror: (J B J)
            Bm = np.zeros((n, n)); Bm[i2, j2] = 1.0; Bm[j2, i2] = -1.0
            out.append(B + parity*Bm)
    return out

def best_N(n, a, S, parity, m, kmax=None):
    C, _ = model(n, 0.0)
    idx = np.arange(1, n+1, dtype=float)
    Bs = basis(n, parity, m, kmax)
    off = ~np.eye(n, dtype=bool)
    cols, dcols = [], []
    for B in Bs:
        Mb = C@B - B@C
        dcols.append(np.diag(Mb).copy())
        Mb = Mb + a*(idx[:, None]-idx[None, :])*B
        cols.append(Mb[off])
    cols.append(-C[off])                                  # beta
    dcols.append(np.zeros(n))
    Amat = np.array(cols).T; Dmat = np.array(dcols).T
    mu = np.trace(S)/n
    rhs = -S[off]; drhs = mu - np.diag(S)
    w = 1e7
    sol = np.linalg.lstsq(np.vstack([Amat, w*Dmat]), np.concatenate([rhs, w*drhs]), rcond=None)[0]
    res = Amat@sol - rhs
    Nmat = np.zeros((n, n)); Nmat[off] = res
    return Nmat, np.abs(Dmat@sol-drhs).max()

def run(n, a, m, kmax=None):
    s = sources(n)
    Sv = s["df"]+0.5*s["de"]
    Nf, e1 = best_N(n, a, s["sf"], +1, m, kmax)
    Nv, e2 = best_N(n, a, Sv, -1, m, kmax)
    Ne, e3 = best_N(n, a, s["se"], +1, m, kmax)
    Nd, e4 = best_N(n, a, s["df"], -1, m, kmax)
    m1 = main_term_coeff(n)
    nf, nv, ne, nd = (np.linalg.norm(x) for x in (Nf, Nv, Ne, Nd))
    rem1 = 0.5*(nf*nv - np.sum(Nf*Nv)); rem2 = 0.25*(ne*nd + np.sum(Ne*Nd))
    return m1, (m1*a-rem1-rem2)/a, (n*nf**2, nv**2/a**2/n, n*ne**2, nd**2/a**2/n), max(e1, e2, e3, e4)

if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1].split(",")]:
        for a in (1e-4, 0.03):
            for m in (0, 2, 4, 8):
                m1, hb, sizes, err = run(n, a, m)
                print("n=%d a=%g strip m=%d: certified h/a=%+.3f (m1=%.3f true=%.3f)  n|Nf|^2=%.3f |Nv|^2/(a^2 n)=%.3f n|Ne|^2=%.3f |Nd|^2/(a^2 n)=%.4f  (diag err %.0e)" % (
                    n, a, m, hb, m1, deltaF(n, a)/a, *sizes, err))
                sys.stdout.flush()
