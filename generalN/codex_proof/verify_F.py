"""Numerically cross-check the weak internal noise / strong exit criterion.

Python 3 + NumPy.  The exact polynomial verification is a separate script.
All indices in this file exclude the exit.  N = n+1 includes it.
"""
import argparse
import numpy as np


def model(N, a):
    i = np.arange(1, N, dtype=float)
    t = 1/i
    C = 1/(abs(i[:, None]-i) + np.eye(N-1)) - np.eye(N-1)
    return C + np.diag(a*i), t


def coefficient(N, a):
    K, t = model(N, a)
    _, V = np.linalg.eigh(K)
    n = len(t)
    P = V**2
    f = (V.T @ t)**2 / (t @ t)
    b = P[-1]
    L = np.eye(n) - P.T @ P
    return f @ np.linalg.solve(L + 1/n, f-b)


def projected_difference(N, a):
    """Use only one orthogonal diagonalization to compare the two signs.

    Return contributions from C, the residual of off(K^2), and other modes.
    """
    K, t = model(N, a)
    n = len(t)
    w, V = np.linalg.eigh(K)
    P = V**2
    L = np.eye(n) - P.T @ P
    f_left = (V.T @ t)**2 / (t @ t)
    f_right = (V.T @ t[::-1])**2 / (t @ t)
    e_left, e_right = P[0], P[-1]
    modes = np.column_stack([f_right-f_left, e_right-e_left,
                             f_right+f_left-2/n, e_right+e_left-2/n])
    total = modes.T @ np.linalg.solve(L+1/n, modes)
    v = w-w.mean()
    u = v*v
    u -= (v @ L @ u)/(v @ L @ v)*v
    u -= u.mean()

    def coordinate(x):
        q = x @ modes
        return np.outer(q, q)/(x @ L @ x)

    def contribution(G):
        return G[0, 2] - G[0, 3]/2 + G[1, 2]/2

    C1 = coordinate(v)
    C2 = coordinate(u)
    return np.array([contribution(G) for G in (C1, C2, total-C1-C2)])


def finite_scaled_trace(N, a, g, r, k):
    """g/n times the centered trace, computed at positive g, finite r.

    Directly solve the n by n stationary internal block equation for W,
    retaining the full finite-exit inverse M. A trace equation replaces
    one redundant diagonal row and avoids subtracting divergent traces.
    """
    K, t = model(N, a)
    n = len(t)
    I = np.eye(n)
    alpha = 2/(g*(1+r)+k)
    M = np.linalg.inv(I + 1j * alpha * K)
    R, T = t @ t, np.outer(t, t)
    rhs = I[-1:, :].T @ I[-1:, :] - (M @ T + T @ M.conj().T)/(2*R)
    A = (1j/g)*(np.kron(K, I)-np.kron(I, K.T))
    A += np.diag((1-I).ravel())
    A += (alpha/g)*(np.kron(M, T.T) + np.kron(T, M.conj()))
    A[0] = ((T @ M + M.conj().T @ T)/2).T.ravel()
    rhs[0, 0] = (g*alpha/(2*R))*np.linalg.norm(M @ K @ t)**2
    W = np.linalg.solve(A, rhs.ravel()).reshape(n, n)
    if not np.allclose(W, W.conj().T, atol=1e-7):
        raise ArithmeticError("loss of Hermiticity in finite-g solve")
    return W.trace().real/n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, default=25)
    parser.add_argument("--a", type=float, default=0.4)
    parser.add_argument("--k", type=float, default=1.)
    parser.add_argument("--skip-finite", action="store_true",
                        help="omit the dense n^2 by n^2 check for large N")
    args = parser.parse_args()
    N, a, k = args.N, args.a, args.k
    if N < 4 or min(a, k) <= 0:
        parser.error("Use N >= 4, a > 0 and k > 0.")
    if N > 45 and not args.skip_finite:
        parser.error("Use --skip-finite for N > 45 to limit memory use.")
    target = coefficient(N, -a) - coefficient(N, a)
    parts = projected_difference(N, a)
    print(f"N={N} a={a} k={k}")
    print(f"F(-a)-F(a) = {target:.12g}")
    print("C, off(K^2) residual, other modes:", *[f"{p:.12g}" for p in parts])
    if not np.isclose(target, parts.sum(), atol=2e-8, rtol=1e-7):
        raise ArithmeticError("inconsistent numerical projection")
    if args.skip_finite:
        return
    print("g          r           scaled finite difference   error")
    for g in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4):
        r = g**-4
        val = finite_scaled_trace(N, -a, g, r, k) - finite_scaled_trace(N, a, g, r, k)
        print(f"{g:8.2g} {r:12.5g}    {val:20.12g}     {val-target:+.4g}")


if __name__ == "__main__":
    main()
