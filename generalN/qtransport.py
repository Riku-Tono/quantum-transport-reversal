"""Core solvers for the N-site dephasing-assisted transport model (general N).

Model (hbar = 1), sites 1..N (0-based indices 0..N-1 in the code):
    H_s   = sum_i s*(i-1)*d |i><i| + sum_{i<j} J/|i-j|**beta (|i><j| + h.c.)
    drho  = -i[H_s,rho] + sum_i Gamma_i D[|i><i|]rho + kappa D[|1><N|]rho
    Gamma_i = Gamma (i<N),  r*Gamma (i=N);   Phi_s = kappa*rho_NN^ss.

Three independent routes are implemented.

  Route L  lindblad_flux()   full Lindblad steady state (N^2 complex unknowns).
  Route X  residence_T()     reduced "residence-time" equation
                               -i[H,X] - gamma o X + |1><1| - |N><N| = 0,  X_NN = 0
                             whose only parameters are (J, d, Gamma, x), x = r + kappa/Gamma.
                             Theorem 1 of the report:  1/Phi_s = N/kappa + Tr X_s.
  Route R  real_system()     the same reduced equation written as a real linear system
                             with generic number types (Fraction / mpmath / sympy),
                             used for exact and arbitrary-precision checks.

  strong_noise()             closed "triangle-sum" formula for the leading strong-noise
                             coefficients t0(x), c(x):
                               T_s      = (Gamma/J^2) t0(x) + ...
                               T_+ - T_- = (d/(J*Gamma)) c(x) + O(Gamma^-3)
                               F_N(r)   = lim Gamma^3 DeltaPhi/(d J^3) = -c(r)/t0(r)^2.

Only numpy is required here (mpmath / sympy are used by the other scripts).
"""
from __future__ import annotations

import numpy as np


# ----------------------------------------------------------------------------
# model building blocks
# ----------------------------------------------------------------------------
def vmat(N: int, beta: float = 1.0) -> np.ndarray:
    """Dimensionless couplings v_ij = |i-j|**(-beta), zero diagonal.

    beta = np.inf gives the nearest-neighbour chain."""
    i = np.arange(N)
    dist = np.abs(i[:, None] - i[None, :]).astype(float)
    v = np.zeros((N, N))
    m = dist > 0
    if np.isinf(beta):
        v[dist == 1] = 1.0
    else:
        v[m] = dist[m] ** (-float(beta))
    return v


def hamiltonian(N, s, J, d, beta=1.0, v=None):
    v = vmat(N, beta) if v is None else np.asarray(v, dtype=float)
    return J * v + np.diag(s * d * np.arange(N))


# ----------------------------------------------------------------------------
# Route L : full Lindblad steady state
# ----------------------------------------------------------------------------
def lindblad_flux(N, s, J, d, Gamma, r, kappa, beta=1.0, v=None, return_rho=False):
    """Steady-state flux Phi_s = kappa*rho_NN from the full Lindblad generator."""
    H = hamiltonian(N, s, J, d, beta, v)
    I = np.eye(N)
    # row-major vec:  vec(A X B) = (A kron B^T) vec(X)
    Ls = -1j * (np.kron(H, I) - np.kron(I, H.T))
    rates = np.full(N, float(Gamma))
    rates[-1] = r * Gamma
    for i in range(N):
        P = np.zeros((N, N)); P[i, i] = 1.0
        Ls = Ls + rates[i] * (np.kron(P, P) - 0.5 * np.kron(P, I) - 0.5 * np.kron(I, P))
    Lop = np.zeros((N, N)); Lop[0, N - 1] = 1.0          # |1><N|
    PN = Lop.T @ Lop                                      # |N><N|
    Ls = Ls + kappa * (np.kron(Lop, Lop.conj()) - 0.5 * np.kron(PN, I) - 0.5 * np.kron(I, PN))
    A = Ls.copy()
    b = np.zeros(N * N, dtype=complex)
    A[0, :] = I.ravel()                                   # trace normalisation
    b[0] = 1.0
    rho = np.linalg.solve(A, b).reshape(N, N)
    phi = kappa * rho[N - 1, N - 1].real
    if return_rho:
        resid = np.abs(Ls @ rho.ravel()).max()
        return phi, rho, resid
    return phi


# ----------------------------------------------------------------------------
# Route X : reduced residence-time equation
# ----------------------------------------------------------------------------
def residence_T(N, s, J, d, Gamma, x, beta=1.0, v=None, return_X=False):
    """T_s(Gamma, x) = Tr X_s with X_NN = 0 (see module docstring)."""
    H = hamiltonian(N, s, J, d, beta, v)
    I = np.eye(N)
    gam = np.full((N, N), float(Gamma))
    gam[-1, :] = gam[:, -1] = 0.5 * Gamma * (1.0 + x)
    np.fill_diagonal(gam, 0.0)
    A = -1j * (np.kron(H, I) - np.kron(I, H.T)) - np.diag(gam.ravel())
    b = np.zeros(N * N, dtype=complex)
    b[0] = -1.0                                           # source |1><1|
    A[-1, :] = 0.0; A[-1, -1] = 1.0; b[-1] = 0.0          # gauge X_NN = 0
    X = np.linalg.solve(A, b).reshape(N, N)
    T = np.trace(X).real
    return (T, X) if return_X else T


def delta_T(N, J, d, Gamma, x, beta=1.0, v=None):
    """D = T_- - T_+ ; sign(D) = sign(Phi_+ - Phi_-)  (D>0: uphill wins)."""
    return residence_T(N, -1, J, d, Gamma, x, beta, v) - residence_T(N, +1, J, d, Gamma, x, beta, v)


# ----------------------------------------------------------------------------
# Route R : real linear system with generic number types
# ----------------------------------------------------------------------------
def real_system(N, s, J, d, Gamma, x, v, zero=0, one=1):
    """Real-form reduced system  A y = b  with generic arithmetic.

    Unknowns y = (p_1..p_{N-1}; then for each pair i<j: Re X_ij, Im X_ij).
    v[i][j] must hold the dimensionless couplings (same number type).
    Returns (A, b, npop) with A a list of rows; T = sum(y[:N-1]).
    """
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    pidx = {p: n for n, p in enumerate(pairs)}
    npop = N - 1
    nun = npop + 2 * len(pairs)

    def gam(i, j):
        return Gamma * (one + x) / 2 if (i == N - 1 or j == N - 1) else Gamma

    def re_im(a, b):
        """(column of Re, +1) and (column of Im, sign) for X_ab."""
        if a < b:
            n = pidx[(a, b)]
            return npop + 2 * n, npop + 2 * n + 1, one
        n = pidx[(b, a)]
        return npop + 2 * n, npop + 2 * n + 1, -one

    A, rhs = [], []
    # population equations i = 1..N-1 :  sum_k 2 V_ik Im X_ik = delta_i1
    for i in range(npop):
        row = [zero] * nun
        for k in range(N):
            if k == i:
                continue
            _, ci, sg = re_im(i, k)
            row[ci] = row[ci] + 2 * J * v[i][k] * sg
        A.append(row)
        rhs.append(one if i == 0 else zero)
    # coherence equations
    for (i, j) in pairs:
        g = gam(i, j)
        w = s * d * (i - j)
        cr, ci, _ = re_im(i, j)
        rre = [zero] * nun      # real part
        rim = [zero] * nun      # imaginary part
        rre[cr] = rre[cr] + g
        rre[ci] = rre[ci] - w
        rim[ci] = rim[ci] + g
        rim[cr] = rim[cr] + w
        # i V_ij (p_j - p_i) -> imaginary part
        if j < npop:
            rim[j] = rim[j] + J * v[i][j]
        rim[i] = rim[i] - J * v[i][j]
        for k in range(N):
            if k == i or k == j:
                continue
            # + i V_ik X_kj
            c_r, c_i, sg = re_im(k, j)
            rre[c_i] = rre[c_i] - J * v[i][k] * sg
            rim[c_r] = rim[c_r] + J * v[i][k]
            # - i X_ik V_kj
            c_r, c_i, sg = re_im(i, k)
            rre[c_i] = rre[c_i] + J * v[k][j] * sg
            rim[c_r] = rim[c_r] - J * v[k][j]
        A.append(rre); rhs.append(zero)
        A.append(rim); rhs.append(zero)
    return A, rhs, npop


def residence_T_real(N, s, J, d, Gamma, x, beta=1.0, v=None):
    """float64 solve of the real system (independent of residence_T)."""
    v = vmat(N, beta) if v is None else np.asarray(v, dtype=float)
    A, b, npop = real_system(N, s, float(J), float(d), float(Gamma), float(x), v.tolist(), 0.0, 1.0)
    y = np.linalg.solve(np.array(A, dtype=float), np.array(b, dtype=float))
    return float(y[:npop].sum())


# ----------------------------------------------------------------------------
# strong-noise triangle-sum formula
# ----------------------------------------------------------------------------
def strong_noise(N, x, beta=1.0, v=None, return_parts=False):
    """Leading strong-noise coefficients (t0, c) at fixed x (float64).

    t0 = 1^T Lr^{-1} e_1,   c = 2 * tau^T M3 u,
    Lr  : grounded Laplacian of the classical rates  k_ij = 2 v_ij^2 / ghat_ij
    u   = Lr^{-1} e_1 (steady populations), tau = Lr^{-1} 1 (first-passage times)
    M3  : gradient-odd third-order (triangle) rate correction, see report Sec. 3.
    """
    v = vmat(N, beta) if v is None else np.asarray(v, dtype=float)
    gh = np.ones((N, N))
    gh[-1, :] = gh[:, -1] = 0.5 * (1.0 + x)
    k = 2.0 * v ** 2 / gh
    np.fill_diagonal(k, 0.0)
    Lr = (np.diag(k.sum(1)) - k)[: N - 1, : N - 1]
    e1 = np.zeros(N - 1); e1[0] = 1.0
    u = np.zeros(N); u[: N - 1] = np.linalg.solve(Lr, e1)
    tau = np.zeros(N); tau[: N - 1] = np.linalg.solve(Lr, np.ones(N - 1))
    idx = np.arange(N)
    om = (idx[:, None] - idx[None, :]).astype(float)       # omega_ij / d  for s=+1
    Om = om / gh
    Gi = 1.0 / gh
    tot = 0.0
    du = u[:, None] - u[None, :]                            # u_j - u_k
    for i in range(N - 1):                                  # tau_N = 0
        vi = v[i]
        pref = vi[:, None] * v * vi[None, :]                # v_ij v_jk v_ki
        t1 = -du * (Om[i][:, None] + Om.T) * Gi[i][:, None] * Gi.T
        #      -(u_j-u_k)(Om_ij + Om_kj) Gi_ij Gi_kj        [Om.T[j,k] = Om_kj]
        t2 = (u[None, :] - u[i]) * (Om[i][:, None] + Om[i][None, :]) * Gi[i][:, None] * Gi[i][None, :]
        #      +(u_k-u_i)(Om_ij + Om_ik) Gi_ij Gi_ik
        tot += tau[i] * 2.0 * np.sum(pref * (t1 + t2))
    t0 = u.sum()
    c = 2.0 * tot
    if return_parts:
        return t0, c, u, tau
    return t0, c


def F_strong(N, r, beta=1.0, v=None):
    """F_N(r,beta) = lim_{Gamma->inf} Gamma^3 DeltaPhi_N/(d J^3) = -c(r)/t0(r)^2."""
    t0, c = strong_noise(N, r, beta, v)
    return -c / t0 ** 2


# ----------------------------------------------------------------------------
# small numerical helpers (no scipy dependency)
# ----------------------------------------------------------------------------
def brentq(f, a, b, xtol=1e-13, rtol=1e-13, maxiter=200):
    """Brent root bracketing (float)."""
    fa, fb = f(a), f(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb > 0:
        raise ValueError("root not bracketed")
    c, fc = a, fa
    dd = e = b - a
    for _ in range(maxiter):
        if fb * fc > 0:
            c, fc = a, fa
            dd = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol = 2 * rtol * abs(b) + 0.5 * xtol
        m = 0.5 * (c - b)
        if abs(m) <= tol or fb == 0:
            return b
        if abs(e) >= tol and abs(fa) > abs(fb):
            sfb = fb / fa
            if a == c:
                p = 2 * m * sfb
                q = 1 - sfb
            else:
                qq = fa / fc
                rr = fb / fc
                p = sfb * (2 * m * qq * (qq - rr) - (b - a) * (rr - 1))
                q = (qq - 1) * (rr - 1) * (sfb - 1)
            if p > 0:
                q = -q
            p = abs(p)
            if 2 * p < min(3 * m * q - abs(tol * q), abs(e * q)):
                e = dd
                dd = p / q
            else:
                dd = m
                e = m
        else:
            dd = m
            e = m
        a, fa = b, fb
        b = b + dd if abs(dd) > tol else b + (tol if m > 0 else -tol)
        fb = f(b)
    return b


# ----------------------------------------------------------------------------
# cancellation-free evaluation of D = T_- - T_+   (Schur-complement identity)
# ----------------------------------------------------------------------------
_PAIR_CACHE = {}


def _pair_structure(N, v):
    """Structure matrices for ordered coherences (i,j), i != j.

    A_s xi = -i B p,   i Cc xi = -e_1,   A_s = diag(gamma_ij + i s omega_ij) + i K.
    Returns K (nc x nc), B (nc x N-1), Cc (N-1 x nc), index arrays ii, jj.
    """
    pairs = [(i, j) for i in range(N) for j in range(N) if i != j]
    idx = {p: n for n, p in enumerate(pairs)}
    nc = len(pairs)
    K = np.zeros((nc, nc))
    B = np.zeros((nc, N - 1))
    Cc = np.zeros((N - 1, nc))
    for (i, j), n in idx.items():
        for k in range(N):
            if k == i or k == j:
                continue
            K[n, idx[(k, j)]] += v[i, k]        # + V_ik X_kj
            K[n, idx[(i, k)]] -= v[k, j]        # - X_ik V_kj
        if j < N - 1:
            B[n, j] += v[i, j]
        if i < N - 1:
            B[n, i] -= v[i, j]
            Cc[i, n] += v[i, j]                 # + V_ik X_ik
        if j < N - 1:
            Cc[j, n] -= v[i, j]                 # - V_jk X_kj  (row j, entry X_ij with k=i)
    ii = np.array([p[0] for p in pairs]); jj = np.array([p[1] for p in pairs])
    return K, B, Cc, ii, jj


def delta_T_stable(N, J, d, Gamma, x, beta=1.0, v=None, full=False):
    """D = T_- - T_+ without subtracting nearly equal numbers.

    Uses  M_s = Cc A_s^{-1} B  (M_s p = -e_1,  T_s = -1^T M_s^{-1} e_1)  and
          T_- - T_+ = -1^T M_-^{-1} (M_+ - M_-) M_+^{-1} e_1,
          M_+ - M_- = -2i Cc A_+^{-1} Omega A_-^{-1} B.
    """
    key = None
    if v is None:
        key = (N, float(beta))
        if key not in _PAIR_CACHE:
            _PAIR_CACHE[key] = _pair_structure(N, vmat(N, beta))
        K, B, Cc, ii, jj = _PAIR_CACHE[key]
    else:
        K, B, Cc, ii, jj = _pair_structure(N, np.asarray(v, dtype=float))
    gam = np.where((ii == N - 1) | (jj == N - 1), 0.5 * Gamma * (1.0 + x), float(Gamma))
    om = d * (ii - jj).astype(float)
    iK = 1j * J * K
    Ap = np.diag(gam + 1j * om) + iK
    Am = np.diag(gam - 1j * om) + iK
    YB = np.linalg.solve(Am, J * B)                       # A_-^{-1} B
    ZC = np.linalg.solve(Ap.T, (J * Cc).T).T              # Cc A_+^{-1}
    Mm = (J * Cc) @ YB                                    # M_-
    Mp = ZC @ (J * B)                                     # M_+
    dM = -2j * (ZC * om[None, :]) @ YB                    # M_+ - M_-
    e1 = np.zeros(N - 1); e1[0] = 1.0
    up = np.linalg.solve(Mp.real, e1)                     # M_+^{-1} e_1
    tm = np.linalg.solve(Mm.real.T, np.ones(N - 1))       # 1^T M_-^{-1}
    D = -(tm @ dM.real @ up)
    if full:
        Tp = -up.sum()
        Tm = -np.linalg.solve(Mm.real, e1).sum()
        return D, Tp, Tm, max(np.abs(Mp.imag).max(), np.abs(Mm.imag).max(), np.abs(dM.imag).max())
    return D
