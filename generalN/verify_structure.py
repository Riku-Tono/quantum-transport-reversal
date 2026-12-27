"""Numerical verification of the structural theorems (general N).

  [T1] Theorem 1 for ARBITRARY networks: random complex Hermitian H, random local
       dephasing rates Gamma_i >= 0, random kappa:   1/Phi = N/kappa + Tr X,
       with X the solution of the reduced equation (no re-injection term, no kappa
       except through the coherence decay rates of the exit site).
  [T1'] our model: Phi depends on (r, kappa) only through N/kappa and x = r + kappa/Gamma.
  [L2] transposition symmetry T(J,d) = T(-J,-d); bipartite (nearest-neighbour) chain: T_+ = T_-.
  [T3] strong-noise limit: Gamma^3 DeltaPhi/(d J^3) -> F_N(r)  (O(1/Gamma) corrections at fixed kappa, since x -> r).
  [L2'] only even powers of 1/Gamma in the expansion of Gamma*(T_+ - T_-) at fixed x.

Run:  python verify_structure.py
"""
import numpy as np

from qtransport import (F_strong, delta_T_stable, lindblad_flux, residence_T,
                        strong_noise, vmat)

rng = np.random.default_rng(2026)


def general_lindblad_flux(H, rates, kappa):
    N = H.shape[0]
    I = np.eye(N)
    Ls = -1j * (np.kron(H, I) - np.kron(I, H.T))
    for i in range(N):
        P = np.zeros((N, N)); P[i, i] = 1
        Ls = Ls + rates[i] * (np.kron(P, P) - 0.5 * np.kron(P, I) - 0.5 * np.kron(I, P))
    Lop = np.zeros((N, N)); Lop[0, N - 1] = 1
    PN = Lop.T @ Lop
    Ls = Ls + kappa * (np.kron(Lop, Lop) - 0.5 * np.kron(PN, I) - 0.5 * np.kron(I, PN))
    A = Ls.copy(); b = np.zeros(N * N, complex)
    A[0, :] = I.ravel(); b[0] = 1
    rho = np.linalg.solve(A, b).reshape(N, N)
    return kappa * rho[-1, -1].real


def general_residence_T(H, rates, kappa):
    N = H.shape[0]
    I = np.eye(N)
    gam = 0.5 * (rates[:, None] + rates[None, :])
    gam[-1, :] += 0.5 * kappa
    gam[:, -1] += 0.5 * kappa
    np.fill_diagonal(gam, 0.0)
    A = -1j * (np.kron(H, I) - np.kron(I, H.T)) - np.diag(gam.ravel())
    b = np.zeros(N * N, complex); b[0] = -1
    A[-1, :] = 0; A[-1, -1] = 1; b[-1] = 0
    X = np.linalg.solve(A, b).reshape(N, N)
    return np.trace(X).real


def main():
    worst = 0
    for _ in range(300):
        N = int(rng.integers(2, 9))
        M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
        H = (M + M.conj().T) / 2 * 10 ** rng.uniform(-1, 1)
        rates = 10 ** rng.uniform(-2, 2, size=N)
        kappa = 10 ** rng.uniform(-2, 2)
        phi = general_lindblad_flux(H, rates, kappa)
        T = general_residence_T(H, rates, kappa)
        worst = max(worst, abs(1 / phi - N / kappa - T) * phi)
    print(f"[T1 ] random Hermitian networks (N=2..8, complex couplings, random Gamma_i): max |1/Phi - N/kappa - TrX| * Phi = {worst:.1e}")

    worst = 0
    for _ in range(200):
        N = int(rng.integers(3, 9)); beta = rng.choice([0.5, 1.0, 2.0])
        d = 10 ** rng.uniform(-1, 1); G = 10 ** rng.uniform(-1, 2); xx = 10 ** rng.uniform(-0.5, 1.5)
        vals = []
        for _ in range(3):                                   # three different (r, kappa) with the same x
            r = rng.uniform(0, xx); k = (xx - r) * G
            s = +1
            vals.append(1 / lindblad_flux(N, s, 1.0, d, G, r, k, beta) - N / k)
        T = residence_T(N, +1, 1.0, d, G, xx, beta)
        worst = max(worst, max(abs(v - T) / T for v in vals))
    print(f"[T1'] 1/Phi - N/kappa depends on (r,kappa) only through x = r + kappa/Gamma: max rel. deviation = {worst:.1e}")

    worst = 0; worstb = 0
    for _ in range(200):
        N = int(rng.integers(3, 9)); beta = rng.choice([0.5, 1.0, 2.0])
        d = 10 ** rng.uniform(-1, 1); G = 10 ** rng.uniform(-2, 2); xx = 10 ** rng.uniform(-1, 1.5); s = rng.choice([-1, 1])
        t1 = residence_T(N, s, 1.0, d, G, xx, beta)
        t2 = residence_T(N, -s, -1.0, d, G, xx, beta)       # (J,d) -> (-J,-d)
        worst = max(worst, abs(t1 - t2) / t1)
        tb1 = residence_T(N, +1, 1.0, d, G, xx, np.inf); tb2 = residence_T(N, -1, 1.0, d, G, xx, np.inf)
        worstb = max(worstb, abs(tb1 - tb2) / tb1)
    print(f"[L2 ] T(J,d) = T(-J,-d): max rel. deviation = {worst:.1e};  nearest-neighbour chain T_+ = T_-: {worstb:.1e}")

    print("[T3 ] Gamma^3 DeltaPhi/(d J^3) at Gamma = 1e2, 1e3, 1e4 (full model, kappa = 0.7, d = 0.4)  vs  F_N(r) = -c/t0^2")
    for (N, r, beta) in [(3, 1.0, 1.0), (4, 2.0, 1.0), (6, 5.0, 1.0), (10, 3.0, 1.0), (14, 20.0, 1.0), (5, 1.0, 2.0), (7, 4.0, 0.5)]:
        out = []
        for G in (1e2, 1e3, 1e4):
            k, d = 0.7, 0.4
            xx = r + k / G
            D, Tp, Tm, _ = delta_T_stable(N, 1.0, d, G, xx, beta, full=True)
            dphi = D / ((N / k + Tp) * (N / k + Tm))
            out.append(G ** 3 * dphi / d)
        print(f"      N={N:<2} r={r:<4} beta={beta}: {out[0]:+.6f} {out[1]:+.6f} {out[2]:+.6f}  ->  F = {F_strong(N, r, beta):+.6f}")

    print("[L2'] R(Gamma) = Gamma*(T_+ - T_-)*J/d - c(x):  R(G)/R(2G) should be 4 (only even powers of 1/Gamma)")
    for (N, xx, a) in [(3, 1.0, 0.5), (4, 3.0, 2.0), (6, 2.0, 1.0), (9, 8.0, 0.3)]:
        c = strong_noise(N, xx)[1]
        R = [(-delta_T_stable(N, 1.0, a, G, xx)) * G / a - c for G in (50.0, 100.0, 200.0)]
        print(f"      N={N} x={xx} a={a}: ratios {R[0] / R[1]:.4f}, {R[1] / R[2]:.4f}")


if __name__ == "__main__":
    main()
